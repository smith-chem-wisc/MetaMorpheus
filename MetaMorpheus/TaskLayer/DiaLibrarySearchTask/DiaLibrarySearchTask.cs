#nullable enable
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Net.Http;
using Chromatography.RetentionTimeCalibration;
using System.Text;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using EngineLayer.DiaLibrarySearch;
using EngineLayer.FdrAnalysis;
using EngineLayer.Indexing;
using EngineLayer.Util;
using MassSpectrometry;
using MzLibUtil;
using Omics.BioPolymer;
using Omics.Digestion;
using Omics.Modifications;
using Omics.SpectralMatch.MslSpectralLibrary;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.Client;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;
using PredictionClients.SpectralLibraryGeneration;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using Readers.SpectralLibrary;
using UsefulProteomicsDatabases;
using UsefulProteomicsDatabases.EntrapmentGeneration;

namespace TaskLayer;

/// <summary>
/// Searches DIA runs against one spectral library (.msl), given as a database. Each run calibrates its own retention time
/// onto the library's iRT and its MS1 offset, then is searched and scored; results.txt reports the target precursors at
/// the q-value threshold, per run and in total, and the target peptides. A protein database is not needed; given one
/// (FASTA or XML, beside the library), the task also infers protein groups, and labels C the precursors and peptides
/// whose proteins are all in a contaminant database, and writes the precursors and peptides a second time in the search task's
/// own format (AllDiaPrecursors.psmtsv and AllDiaPeptides.psmtsv, <see cref="DiaSpectralMatches"/>).
/// <list type="bullet">
/// <item>Given proteins and no library, it predicts one from them first, complete with targets and decoys (Prosit 2025
/// through Koina, <see cref="PredictLibraryEntries"/>), and says so before it starts.</item>
/// <item>Given a library, it searches that library's spectra only: a protein database beside it adds none, and results.txt
/// says so.</item>
/// <item>It takes one library; two or more are refused, as is a library with no decoys.</item>
/// <item>Each run is searched with its own settings, the toml beside it, over the task's. Runs digested or fragmented
/// differently are each searched against a library predicted for them. The global precursor and peptide q-values are made once per
/// protease, over all of its runs, as in DDA; protein groups are inferred once, from every run.</item>
/// </list>
/// </summary>
public class DiaLibrarySearchTask : MetaMorpheusTask
{
    public DiaLibrarySearchTaskParameters Parameters { get; set; }

    /// <summary>
    /// The models a predicted library is built with: null in production, which asks Koina (<see cref="KoinaModels"/>); a test
    /// answers from memory.
    /// </summary>
    internal Func<(FragmentIntensityModel Intensity, RetentionTimeModel Irt)>? PredictionModels { get; set; }

    /// <summary>The memory free to build a predicted library in; a test sets it.</summary>
    internal Func<long> FreeMemory { get; set; } = IndexPartitioning.AvailableBytes;

    public DiaLibrarySearchTask(DiaLibrarySearchTaskParameters parameters) : base(MyTask.DiaLibrarySearch)
    {
        CommonParameters = new CommonParameters();
        Parameters = parameters;
    }

    /// <summary>Used when reading TOML and when `CMD -g` writes the default task.</summary>
    public DiaLibrarySearchTask() : this(new DiaLibrarySearchTaskParameters())
    {
    }

    /// <summary>
    /// A run's scans with every peak: never through <see cref="MyFileManager"/>'s filter, so CommonParameters' MS2
    /// trimming (on by default) can never reach DIA scans (user, 2026-09-30).
    /// </summary>
    public static MsDataScan[] LoadScans(string path) =>
        MsDataFileReader.GetDataFile(path).LoadAllStaticData().GetAllScansList().ToArray();

    /// <summary>
    /// A match as a row of AllDiaPrecursors.tsv (mzLib's <see cref="DiaPrecursorFromTsv"/>, the schema agreed with dataRepo).
    /// The run key is the file name as given. Each quantity, MS2 and MS1, carries its kind and floor (QuantProject's
    /// DEF-DIA-KIND), and is empty for every kind but a value; a match never quantified is nothing looked at.
    /// </summary>
    internal static DiaPrecursorFromTsv PrecursorRow(DiaPrecursorMatch match, string fileName, MslLibrary library, double globalQValue,
        IReadOnlySet<string>? contaminantAccessions = null)
    {
        var entry = library.GetEntry(match.PrecursorIndex, includeFragments: false);
        var ms2 = match.Ms2Quantity ?? NotLooked;
        var ms1 = match.Ms1Quantity ?? NotLooked;
        return new DiaPrecursorFromTsv
        {
            FileName = fileName,
            FullSequence = match.FullSequence,
            BaseSequence = entry?.BaseSequence ?? "",
            PrecursorCharge = match.Charge,
            PrecursorMz = match.PrecursorMz,
            ProteinAccession = entry?.ProteinAccession ?? "",
            Label = Label(match.IsDecoy, entry?.IsEntrapment ?? false, entry?.ProteinAccession, contaminantAccessions),
            Score = match.Score,
            QValuePrecursorRun = match.QValue,
            QValuePrecursorGlobal = globalQValue,
            LibraryIrt = match.LibraryIrt.Value,
            ApexIrt = match.ApexIrt.Value,
            ApexRtMin = match.ApexRt.Value,
            ApexScanNumber = match.ApexScanNumber,
            PrecursorQuantity = ms2.Kind == PrecursorQuantityKind.Value ? ms2.Value : null,
            QuantityState = ms2.Kind,
            QuantityFloor = ms2.Floor,
            Ms1Quantity = ms1.Kind == PrecursorQuantityKind.Value ? ms1.Value : null,
            Ms1QuantityState = ms1.Kind,
            Ms1QuantityFloor = ms1.Floor,
        };
    }

    /// <summary>
    /// A peptide as a row of AllDiaPeptides.tsv (mzLib's <see cref="DiaPeptideFromTsv"/>): its peptide q-value, and the run
    /// and charge of its best precursor, so the row joins the precursor table.
    /// </summary>
    internal static DiaPeptideFromTsv PeptideRow(DiaPeptideMatch peptide, DiaPrecursorMatch precursor, string fileName, MslLibrary library,
        IReadOnlySet<string>? contaminantAccessions = null)
    {
        var entry = library.GetEntry(precursor.PrecursorIndex, includeFragments: false);
        return new DiaPeptideFromTsv
        {
            FullSequence = peptide.FullSequence,
            BaseSequence = entry?.BaseSequence ?? "",
            ProteinAccession = entry?.ProteinAccession ?? "",
            Label = Label(peptide.IsDecoy, entry?.IsEntrapment ?? false, entry?.ProteinAccession, contaminantAccessions),
            Score = peptide.Score,
            QValuePeptideGlobal = peptide.QValue,
            FileName = fileName,
            PrecursorCharge = precursor.Charge,
        };
    }

    /// <summary>
    /// The Decoy/Contaminant/Target label of a library entry, in mzLib's vocabulary (<see cref="DecoyContaminantTargetLabel"/>):
    /// ET for an entrapment entry (.msl flag bit 3) and ED for its decoy, ahead of everything else; then D for a decoy; C for
    /// a target every one of whose proteins is in a contaminant database the search was given; otherwise T. With no
    /// contaminant database, nothing is C.
    /// </summary>
    internal static string Label(bool isDecoy, bool isEntrapment, string? proteinAccession, IReadOnlySet<string>? contaminantAccessions)
    {
        var accessions = (proteinAccession ?? "").Split('|', StringSplitOptions.RemoveEmptyEntries);
        bool isContaminant = contaminantAccessions is { Count: > 0 } && accessions.Length > 0 && accessions.All(contaminantAccessions.Contains);
        return DecoyContaminantTargetLabel.For(isDecoy, isContaminant, isEntrapment);
    }

    /// <summary>
    /// Opens the library index-only, whatever its size. Reading entries on demand costs a search no time it would notice
    /// (about 2 s a pass on 4 M reads), and a full load keeps several times the file in memory: 7.1 GB against 1.1 GB for
    /// a 2 GB library (results/msl_in_dia). A compressed library still opens in full (mzLib).
    /// </summary>
    /// <exception cref="MetaMorpheusException">
    /// A precursor's retention time is run minutes (rt_is_calibrated), not iRT; the search calibrates each run onto library iRT.
    /// </exception>
    internal static MslLibrary OpenLibrary(string path)
    {
        var library = MslLibrary.LoadIndexOnly(path);
        int precursors = library.PrecursorCount, inMinutes = 0;
        for (int i = 0; i < precursors; i++)
            if (library.GetEntry(i, includeFragments: false)?.RtIsCalibrated == true)
                inMinutes++;
        if (inMinutes == 0)
            return library;
        library.Dispose();
        throw new MetaMorpheusException($"{Path.GetFileName(path)} stores retention times as run minutes (rt_is_calibrated) for {inMinutes} of {precursors} " +
            "precursors. A DIA library search needs library retention times as iRT, since it calibrates each run onto them.");
    }

    /// <summary>
    /// The library precursors the search's peptide lengths keep, by library index, and how many they leave out: those whose
    /// base sequence has <see cref="IDigestionParams.MinLength"/> to <see cref="IDigestionParams.MaxLength"/> residues, as
    /// the search task's digestion keeps a protein database's peptides. An entry with no base sequence is kept, since its
    /// length is unknown. Null when nothing is left out, so a library within the lengths is searched exactly as before. A
    /// decoy that reverses or permutes its target has the target's length, so the two are kept or left out together.
    /// </summary>
    internal static (bool[]? Searched, int Outside) SearchedByLength(MslLibrary library, IDigestionParams digestion)
    {
        var searched = new bool[library.PrecursorCount];
        int outside = 0;
        for (int i = 0; i < searched.Length; i++)
        {
            string? sequence = library.GetEntry(i, includeFragments: false)?.BaseSequence;
            searched[i] = string.IsNullOrEmpty(sequence) || sequence.Length >= digestion.MinLength && sequence.Length <= digestion.MaxLength;
            if (!searched[i])
                outside++;
        }
        return (outside == 0 ? null : searched, outside);
    }

    /// <summary>The results.txt line saying how many library precursors the search's peptide lengths left out.</summary>
    internal static string OutsideTheLengths(IDigestionParams digestion, int outside, int precursors)
    {
        string lengths = digestion.MaxLength == int.MaxValue
            ? $"at least {digestion.MinLength} residues"
            : $"{digestion.MinLength} to {digestion.MaxLength} residues";
        return $"Library precursors outside the search's peptide lengths ({lengths}), not searched: {outside} of {precursors}";
    }

    /// <summary>The target precursors at or below the q-value threshold, which the headline counts and the table lists; never a decoy.</summary>
    public static IEnumerable<DiaPrecursorMatch> PassingTargets(IEnumerable<DiaPrecursorMatch> matches, double qValueThreshold) =>
        matches.Where(m => !m.IsDecoy && m.QValue <= qValueThreshold);

    /// <summary>
    /// A run's passing targets that are also reported (PLAN D4): those whose global q-value passes too.
    /// </summary>
    public static List<DiaPrecursorMatch> Reported(IEnumerable<DiaPrecursorMatch> runPassing,
        IReadOnlyDictionary<(string FullSequence, int Charge), double> globalQValues, double qValueThreshold) =>
        runPassing.Where(m => globalQValues[(m.FullSequence, m.Charge)] <= qValueThreshold).ToList();

    /// <summary>
    /// Each run's passing targets with their quantity (<see cref="DiaPrecursorMatch.Ms2Quantity"/>), from one set of fragments
    /// per precursor chosen over every run given: mzLib's FragmentQuantity.SelectAcrossRuns picks the
    /// <see cref="DiaLibrarySearchParameters.QuantityFragmentCount"/> with the highest mean correlation (every scored fragment
    /// when null), and FragmentQuantity.Quantify sums them in each run, a fragment correlating below
    /// <see cref="DiaLibrarySearchParameters.QuantityCorrelationGate"/> there counting as not measured. A target the engine
    /// did not read for its quantity is nothing looked at. Each run scores its own top fragments, so the runs are lined up by
    /// library ion (<see cref="DiaPrecursorMatch.FragmentIndices"/>) over every ion any of them scored, an ion a run did not
    /// score being not measured there.
    /// </summary>
    public static List<List<DiaPrecursorMatch>> QuantifyAcrossRuns(IReadOnlyList<IReadOnlyList<DiaPrecursorMatch>> runs,
        DiaLibrarySearchParameters parameters)
    {
        var selected = runs.SelectMany(run => run).Where(m => m.FragmentCorrelations is not null).GroupBy(m => m.PrecursorIndex)
            .ToDictionary(precursor => precursor.Key, precursor =>
            {
                int[] ions = precursor.SelectMany(IonsOf).Distinct().Order().ToArray();
                var correlations = precursor.Select(m => ByIon(m.FragmentCorrelations!, IonsOf(m), ions)).ToList();
                return (Ions: ions, Chosen: FragmentQuantity.SelectAcrossRuns(correlations, Math.Min(parameters.QuantityFragmentCount ?? ions.Length, ions.Length)));
            });
        return runs.Select(run => run.Select(m => m with
        {
            Ms2Quantity = m.FragmentAreas is { } areas && m.FragmentCorrelations is { } correlations
                ? FragmentQuantity.Quantify(ByIon(Gated(areas, correlations, parameters.QuantityCorrelationGate), IonsOf(m), selected[m.PrecursorIndex].Ions),
                    selected[m.PrecursorIndex].Chosen, DiaLibrarySearchEngine.QuantityFloor)
                : NotLooked,
        }).ToList()).ToList();
    }

    /// <summary>The library ions a match's fragment arrays are in the order of.</summary>
    private static int[] IonsOf(DiaPrecursorMatch match) => match.FragmentIndices ?? Enumerable.Range(0, match.FragmentCorrelations!.Length).ToArray();

    /// <summary>One run's values placed at their ions among <paramref name="allIons"/> (ascending); NaN at an ion it did not score.</summary>
    private static float[] ByIon(float[] values, int[] ions, int[] allIons)
    {
        var byIon = Enumerable.Repeat(float.NaN, allIons.Length).ToArray();
        for (int f = 0; f < ions.Length; f++)
            byIon[Array.BinarySearch(allIons, ions[f])] = values[f];
        return byIon;
    }

    /// <summary>The quantity of a match never read for one: nothing looked at.</summary>
    private static readonly PrecursorQuantity NotLooked = new(double.NaN, PrecursorQuantityKind.NotLooked, DiaLibrarySearchEngine.QuantityFloor);

    /// <summary>The areas, with each fragment correlating below the gate in this run as not measured (NaN).</summary>
    private static float[] Gated(float[] areas, float[] correlations, double gate) =>
        gate <= 0 ? areas : areas.Select((area, f) => correlations[f] < gate ? float.NaN : area).ToArray();

    /// <summary>
    /// The decoy precursors at or below the q-value threshold, each with its run q-value. The engine gives decoys none, so it
    /// is mzLib's <see cref="StatisticalModels.TargetDecoyQValues"/> at its rank among the run's matches, as each peptide's is.
    /// </summary>
    internal static List<DiaPrecursorMatch> PassingDecoys(IReadOnlyList<DiaPrecursorMatch> matches, double qValueThreshold)
    {
        var scored = matches.Where(m => double.IsFinite(m.Score)).ToList();
        double[] q = StatisticalModels.TargetDecoyQValues.Compute(scored.Select(m => m.Score).ToArray(), scored.Select(m => m.IsDecoy).ToArray());
        return scored.Select((m, i) => m with { QValue = q[i] }).Where(m => m.IsDecoy && m.QValue <= qValueThreshold).ToList();
    }

    /// <summary>How many <see cref="PassingTargets"/> there are.</summary>
    public static int CountPassingTargets(IEnumerable<DiaPrecursorMatch> matches, double qValueThreshold) =>
        PassingTargets(matches, qValueThreshold).Count();

    /// <summary>The columns of DiaCalibrationSummary.tsv, one row per run (<see cref="CalibrationSummaryRow"/>).</summary>
    public static readonly string CalibrationSummaryHeader = string.Join('\t', "File Name", "Anchors", "Rounds", "ResidualSdIrt",
        "IrtHalfWindow", "Ms1OffsetPpm", "Ms1SpreadPpm", "Ms1TolerancePpm", "FragmentTolerancePpm");

    /// <summary>
    /// One run's row of DiaCalibrationSummary.tsv: what its calibration settled on, and the tolerances the search used with it.
    /// The MS1 offset varies with retention time, so its median is written (<see cref="Ms1OffsetModel.MedianOffsetPpm"/>),
    /// beside the fit's residual spread. A cell with nothing measured is left empty: the MS1 offset when calibration ran a
    /// single round, and the spread of a constant offset.
    /// </summary>
    /// <param name="parameters">The search's parameters before the calibration is applied, as the task holds them.</param>
    public static string CalibrationSummaryRow(string fileName, DiaIrtCalibration calibration, DiaLibrarySearchParameters parameters)
    {
        static string Number(double value) => double.IsFinite(value) ? value.ToString("R", CultureInfo.InvariantCulture) : "";
        return string.Join('\t', fileName, calibration.AnchorCount.ToString(CultureInfo.InvariantCulture), calibration.Rounds.ToString(CultureInfo.InvariantCulture),
            Number(calibration.Model.ResidualSd), Number(calibration.IrtHalfWindow),
            Number(calibration.Ms1Offset?.MedianOffsetPpm ?? double.NaN), Number(calibration.Ms1Offset?.ResidualSpreadPpm ?? double.NaN),
            Number(calibration.ApplyTo(parameters).EffectiveMs1TolerancePpm), Number(parameters.FragmentTolerancePpm));
    }

    /// <summary>The runs searched against one library: those that share a digestion and, for a predicted library, a
    /// fragmentation.</summary>
    /// <param name="Settings">Those runs' settings: the task's, with their files' own over them.</param>
    /// <param name="Only">Whether every run is searched alike, so nothing written needs to say which runs it is about.</param>
    private sealed record RunGroup(List<(string File, DiaLibrarySearchParameters Parameters)> Runs, CommonParameters Settings, bool Only)
    {
        public DigestionAgent Agent => Settings.DigestionParams.DigestionAgent;
        public string Protease => Agent.Name;
        public string Name => $"{string.Join(", ", Runs.Select(run => Path.GetFileName(run.File)))} ({Protease})";
        public string Label => Only ? "" : Name + ": ";
    }

    /// <summary>
    /// What a group's runs gave, kept until every group with its protease is searched: their q-values are made together. A run
    /// is its file's full path, since two folders can hold files of one name.
    /// </summary>
    private sealed record SearchedGroup(RunGroup Group, MslLibrary Library, string FirstRun, List<(string Run, List<DiaPrecursorMatch> Matches, double Ms1ErrorLimitPpm)> Passing,
        List<(string Run, List<DiaPrecursorMatch> Matches)> PassingDecoys, DiaPeptideFdr.BestPrecursors Peptides, Dictionary<(string Run, int PrecursorIndex), SpectralMatch> AtApex);

    /// <summary>Libraries that are closed together.</summary>
    private sealed class OpenLibraries : List<MslLibrary>, IDisposable
    {
        public void Dispose()
        {
            ForEach(library => library.Dispose());
            Clear();
        }
    }

    /// <summary>The runs, grouped by the library they need, in the order given but for groups with one protease, which follow one another.</summary>
    /// <param name="predict">Whether libraries are predicted; a given one is the same whatever the fragmentation.</param>
    private List<RunGroup> GroupRuns(List<string> files, FileSpecificParameters?[] fileSettings, bool predict)
    {
        var groups = files.Select((file, i) => (File: file, Parameters: WithOwnTolerances(Parameters.ToEngineParameters(), fileSettings[i], file),
                Settings: SetAllFileSpecificCommonParams(CommonParameters, fileSettings[i], file)))
            .GroupBy(run => (run.Settings.DigestionParams, predict ? run.Settings.DissociationType : default)).ToList();
        return groups.Select(group => new RunGroup(group.Select(run => (run.File, run.Parameters)).ToList(), group.First().Settings, groups.Count == 1))
            .GroupBy(group => group.Agent).SelectMany(sameProtease => sameProtease).ToList();
    }

    /// <summary>A run's engine parameters: its file's own product and precursor mass tolerances, where it sets them, over the task's.</summary>
    /// <exception cref="MetaMorpheusException">The file sets a tolerance in daltons, and the engine's are in ppm.</exception>
    private static DiaLibrarySearchParameters WithOwnTolerances(DiaLibrarySearchParameters parameters, FileSpecificParameters? own, string file)
    {
        double Ppm(Tolerance? tolerance, double task) => tolerance switch
        {
            null => task,
            PpmTolerance ppm => ppm.Value,
            _ => throw new MetaMorpheusException($"The file-specific settings of {Path.GetFileName(file)} set a mass tolerance of {tolerance}, and a DIA library search takes its tolerances in ppm."),
        };
        return parameters with
        {
            FragmentTolerancePpm = Ppm(own?.ProductMassTolerance, parameters.FragmentTolerancePpm),
            Ms1TolerancePpm = Ppm(own?.PrecursorMassTolerance, parameters.Ms1TolerancePpm),
        };
    }

    protected override MyTaskResults RunSpecific(string OutputFolder, List<DbForTask> dbFilenameList, List<string> currentRawFileList, string taskId,
        FileSpecificParameters[] fileSettingsList)
    {
        MyTaskResults = new MyTaskResults(this);
        var libraries = dbFilenameList.Where(db => db.IsSpectralLibrary).ToList();
        var proteinDatabases = dbFilenameList.Where(db => !db.IsSpectralLibrary).ToList();
        // Given proteins and no library, the search predicts one from them (PredictLibrary)
        bool predict = libraries.Count == 0 && proteinDatabases.Count > 0;
        if (libraries.Count == 0 && !predict)
            throw new MetaMorpheusException("A DIA library search needs one .msl library, or a protein database (FASTA or XML) to predict one from; neither was given.");
        if (!predict && (libraries.Count != 1 || !string.Equals(Path.GetExtension(libraries[0].FilePath), ".msl", StringComparison.OrdinalIgnoreCase)))
            throw new MetaMorpheusException($"A DIA library search needs exactly one .msl library; {libraries.Count} spectral libraries were given.");

        // The manuscript prose names each database by its content, and a library is one
        foreach (var library in libraries)
            library.RecordIdentity();

        // With PredictProteinsNotInLibrary, the proteins a given library lacks are predicted for each group too
        bool addLacked = !predict && Parameters.PredictProteinsNotInLibrary && proteinDatabases.Count > 0;
        var groups = GroupRuns(currentRawFileList, fileSettingsList, predict || addLacked);
        if (!predict)
            foreach (var group in groups.Where(g => !g.Settings.DigestionParams.DigestionAgent.Equals(CommonParameters.DigestionParams.DigestionAgent)))
                Warn($"{group.Name}: the given library is searched as it is, whatever protease the file's own settings name{(addLacked ? "; only the proteins it lacks are predicted for that protease" : "")}. The peptide lengths, FDR and protein inference follow the file's settings.");
        // One threshold for every step, the search's identification filter threshold (MetaMorpheus #2982). Every filter
        // reads a DIA q-value: the search computes no PEP.
        double qValueThreshold = CommonParameters.FilterThreshold;
        string threshold = qValueThreshold.ToString(CultureInfo.InvariantCulture);

        // A protein database, if given, is loaded before any run is searched, so a bad one fails at once. Its targets are
        // for protein inference (and a predicted library); the library's decoys name their own decoy proteins, so none are generated.
        List<Protein>? proteins = null;
        List<Modification> fixedModifications = [], variableModifications = [];
        HashSet<string>? contaminantAccessions = null;
        if (proteinDatabases.Count > 0)
        {
            Status("Loading proteins...", taskId);
            LoadModifications(taskId, out variableModifications, out fixedModifications, out var localizableModificationTypes);
            var loaded = (DatabaseLoadingEngineResults)new DatabaseLoadingEngine(CommonParameters, FileSpecificParameters, [taskId], proteinDatabases,
                taskId, DecoyType.None, true, localizableModificationTypes).Run();
            proteins = loaded.BioPolymers.OfType<Protein>().ToList();
            contaminantAccessions = proteins.Where(p => p.IsContaminant).Select(p => p.Accession).ToHashSet();
        }

        // Every library is predicted before any run is searched, so a failure there costs no search
        var predicted = predict ? PredictLibraries(OutputFolder, taskId, proteins!, fixedModifications, variableModifications, groups)
            : addLacked && proteins is { Count: > 0 } ? AddProteinsNotInLibrary(OutputFolder, taskId, libraries[0].FilePath, proteins, fixedModifications, variableModifications, groups)
            : null;
        bool mixedDecoys = predicted?.Select(library => library.Decoys).Distinct().Count() > 1;
        bool anySearched = false;
        var calibrationLines = new List<string> { "File Name\tAnchorRtMin\tLibraryIrt\tCalibratedIrt\tResidualIrt" };
        var summaryLines = new List<string> { CalibrationSummaryHeader };
        // Runs calibration could not use (no DIA MS2 scans, too few anchors): the others are searched and written without them
        var skipped = new List<(string FileName, string Reason)>();
        var rows = new List<DiaPrecursorFromTsv>();
        var decoyRows = new List<DiaPrecursorFromTsv>();
        var passingPeptides = new List<(DiaPeptideMatch Peptide, DiaPeptideFromTsv Row, SpectralMatch? AtApex)>();
        // The precursors as the search task's table lists matches, when there are proteins to list them on
        var precursorMatches = new List<SpectralMatch>();
        var database = proteins?.DistinctBy(p => p.Accession).ToDictionary(p => p.Accession);
        var peptideSets = new List<DiaPeptideSet>();
        var reported = new HashSet<(string FullSequence, int Charge)>();
        var perRun = new List<string>();
        var librarySummaries = new List<string>();
        // Modified forms that are their unmodified form's signal, among the rows reported: flagged, not removed
        var coElutingLines = new List<string> { DiaCoElutingModifiedForms.Header };
        // Global q-values are made protease by protease, as FdrAnalysisEngine makes DDA's, over every group that has it
        var sameProtease = new List<SearchedGroup>();
        using var openLibraries = new OpenLibraries();
        var bestScores = new DiaPrecursorFdr.BestScores();
        for (int g = 0; g < groups.Count; g++)
        {
            var group = groups[g];
            Status("Loading library...", taskId);
            string libraryPath = predicted is null ? libraries[0].FilePath : predicted[g].Path;
            // A given library is the same one for every group
            if (predicted is not null || openLibraries.Count == 0)
                openLibraries.Add(OpenLibrary(libraryPath));
            var library = openLibraries[^1];
            // Refused once here, rather than by every run's calibration in turn
            RefuseWithoutDecoys(library, libraryPath);
            // A given library is searched as it is: say so, since a protein database beside it could be taken to add to it
            librarySummaries.Add(group.Label + (predicted?[g].Summary ??
                $"Library: {Path.GetFileName(libraryPath)}, as given: {library.PrecursorCount - library.DecoyCount} target and {library.DecoyCount} decoy precursors. " +
                "Only its spectra are searched" + (proteinDatabases.Count > 0 ? "; the protein databases add none." : ".")));
            // The search's peptide lengths keep the library's precursors, in calibration and in the search
            var (searched, outsideTheLengths) = SearchedByLength(library, group.Settings.DigestionParams);
            if (outsideTheLengths > 0)
                librarySummaries.Add(group.Label + OutsideTheLengths(group.Settings.DigestionParams, outsideTheLengths, library.PrecursorCount));

            // Each run's targets passing its own q-value, kept until the global q-values are known
            var passing = new List<(string Run, List<DiaPrecursorMatch> Matches, double Ms1ErrorLimitPpm)>();
            var bestPeptides = new DiaPeptideFdr.BestPrecursors();
            // Each run's decoys passing its q-value, kept likewise when WriteDecoys lists them
            var passingDecoys = new List<(string Run, List<DiaPrecursorMatch> Matches)>();
            string? firstRun = null;
            // Each passing match at its apex scan, made while its run's scans are in memory
            var atApex = new Dictionary<(string Run, int PrecursorIndex), SpectralMatch>();
            foreach (var (rawFile, runParameters) in group.Runs)
            {
                if (GlobalVariables.StopLoops)
                    break;
                string fileName = Path.GetFileName(rawFile);
                var parameters = runParameters with { SearchedPrecursors = searched };
                var ids = new List<string> { taskId, "Individual Spectra Files", rawFile };
                StartingDataFile(rawFile, ids);

                Status("Loading spectra file...", ids);
                var scans = LoadScans(rawFile);
                Status("Calibrating retention time...", ids);
                DiaIrtCalibration calibration;
                try
                {
                    calibration = DiaIrtSelfCalibration.Calibrate(scans, library, parameters, CommonParameters);
                }
                catch (MetaMorpheusException e)
                {
                    skipped.Add((fileName, e.Message));
                    Warn($"{fileName} is skipped, and the other runs are searched and written without it. {e.Message}");
                    FinishedDataFile(rawFile, ids);
                    continue;
                }
                summaryLines.Add(CalibrationSummaryRow(fileName, calibration, parameters));
                foreach (var (rt, irt) in calibration.Anchors)
                {
                    double calibrated = calibration.Model.ToIrt(rt).Value;
                    calibrationLines.Add(string.Join('\t', fileName, rt.Value.ToString("R", CultureInfo.InvariantCulture), irt.Value.ToString("R", CultureInfo.InvariantCulture),
                        calibrated.ToString("R", CultureInfo.InvariantCulture), (irt.Value - calibrated).ToString("R", CultureInfo.InvariantCulture)));
                }
                Status("Searching...", ids);
                var results = (DiaLibrarySearchResults)new DiaLibrarySearchEngine(scans, library, calibration.Model, calibration.ApplyTo(parameters),
                    CommonParameters, FileSpecificParameters, ids).Run();

                bestScores.Add(results.Matches);
                bestPeptides.Add(rawFile, results.Matches);
                if (Parameters.WriteDecoys)
                    passingDecoys.Add((rawFile, PassingDecoys(results.Matches, qValueThreshold)));
                firstRun ??= rawFile;
                passing.Add((rawFile, PassingTargets(results.Matches, qValueThreshold).ToList(), DiaCoElutingModifiedForms.Ms1ErrorLimitPpm(calibration.Ms1Offset)));
                if (database is not null)
                    AddAtApex(atApex, group, library, rawFile, scans, passing[^1].Matches.Concat(Parameters.WriteDecoys ? passingDecoys[^1].Matches : []), database);
                FinishedDataFile(rawFile, ids);
            }
            // Each passing target's quantity, from one set of fragments chosen over the runs it passed in
            var quantified = QuantifyAcrossRuns(passing.Select(run => (IReadOnlyList<DiaPrecursorMatch>)run.Matches).ToList(), Parameters.ToEngineParameters());
            for (int i = 0; i < passing.Count; i++)
                passing[i] = (passing[i].Run, quantified[i], passing[i].Ms1ErrorLimitPpm);
            if (passing.Count > 0)
                sameProtease.Add(new SearchedGroup(group, library, firstRun!, passing, passingDecoys, bestPeptides, atApex));
            anySearched |= passing.Count > 0;
            if (g + 1 < groups.Count && groups[g + 1].Agent.Equals(group.Agent))
                continue;

            // PLAN D4: a precursor is reported in a run when both its run q-value and its global q-value (best score across the
            // runs, then target-decoy competition) pass. The headline is the distinct precursors reported; with one run the
            // global q-value is the run's, so every run-passing target is reported.
            var global = bestScores.GlobalQValues();
            var decoyGlobal = Parameters.WriteDecoys ? bestScores.GlobalDecoyQValues() : [];
            // PLAN D4, "peptide, global": each peptide's best precursor over the runs, then a fresh competition among peptides
            var peptidesByGroup = DiaPeptideFdr.BestPrecursors.Assign(sameProtease.Select(searched => searched.Peptides).ToList());
            foreach (var (searchedGroup, peptides) in sameProtease.Zip(peptidesByGroup))
            {
                bool Passes(DiaPeptideMatch peptide) => (Parameters.WriteDecoys || !peptide.IsDecoy) && peptide.QValue <= qValueThreshold;
                // A peptide passes over all the runs, and its best precursor may not pass in its own run, which then made no match
                // for it: such a run is read again for the peptide's apex scan
                if (database is not null)
                    foreach (var run in peptides.Where(p => Passes(p.Peptide) && !searchedGroup.AtApex.ContainsKey((p.Run, p.Precursor.PrecursorIndex))).GroupBy(p => p.Run))
                    {
                        Status($"Reading {Path.GetFileName(run.Key)} again for the apex scans of {run.Count()} peptides...", taskId);
                        AddAtApex(searchedGroup.AtApex, searchedGroup.Group, searchedGroup.Library, run.Key, LoadScans(run.Key), run.Select(p => p.Precursor), database);
                    }
                void ListAtApex(string run, IEnumerable<DiaPrecursorMatch> reportedInRun, Dictionary<(string FullSequence, int Charge), double> globalQValues)
                {
                    foreach (var match in reportedInRun.Where(_ => database is not null))
                    {
                        var listed = searchedGroup.AtApex[(run, match.PrecursorIndex)];
                        listed.PsmFdrInfo = QValueOnly(globalQValues[(match.FullSequence, match.Charge)]);
                        precursorMatches.Add(listed);
                    }
                }
                SpectralMatch? AtApexOf(string run, DiaPrecursorMatch precursor) => searchedGroup.AtApex.GetValueOrDefault((run, precursor.PrecursorIndex));
                foreach (var (run, matches, ms1ErrorLimitPpm) in searchedGroup.Passing)
                {
                    string fileName = Path.GetFileName(run);
                    var kept = Reported(matches, global, qValueThreshold);
                    var keptRows = kept.Select(m => PrecursorRow(m, fileName, searchedGroup.Library, global[(m.FullSequence, m.Charge)], contaminantAccessions)).ToList();
                    rows.AddRange(keptRows);
                    var keptIndices = kept.Select(m => m.PrecursorIndex).ToHashSet();
                    coElutingLines.AddRange(DiaCoElutingModifiedForms.Find(matches, CommonParameters.ListOfModsFixed, ms1ErrorLimitPpm)
                        .Where(f => keptIndices.Contains(f.Form.PrecursorIndex)).Select(f => DiaCoElutingModifiedForms.Row(fileName, f, ms1ErrorLimitPpm)));
                    reported.UnionWith(kept.Select(m => (m.FullSequence, m.Charge)));
                    ListAtApex(run, kept.Where((_, i) => Listed(keptRows[i].Label)), global);
                    perRun.Add($"{fileName}: {kept.Count} target precursors with q-value <= {threshold}");
                }
                foreach (var (run, matches) in searchedGroup.PassingDecoys)
                {
                    var kept = Reported(matches, decoyGlobal, qValueThreshold);
                    decoyRows.AddRange(kept.Select(m => PrecursorRow(m, Path.GetFileName(run), searchedGroup.Library, decoyGlobal[(m.FullSequence, m.Charge)], contaminantAccessions)));
                    ListAtApex(run, kept, decoyGlobal);
                }

                passingPeptides.AddRange(peptides.Where(p => Passes(p.Peptide))
                    .Select(p => (p.Peptide, PeptideRow(p.Peptide, p.Precursor, Path.GetFileName(p.Run), searchedGroup.Library, contaminantAccessions), AtApexOf(p.Run, p.Precursor))));
                if (proteins is not null && Parameters.DoParsimony)
                {
                    var ionsOf = peptides.ToDictionary(p => (p.Peptide.FullSequence, p.Peptide.IsDecoy), p => AtApexOf(p.Run, p.Precursor)?.MatchedFragmentIons);
                    peptideSets.Add(PeptideSetOf(peptides, searchedGroup.Library, searchedGroup.Group.Settings, searchedGroup.FirstRun, mixedDecoys) with
                    {
                        IonsOf = peptide => ionsOf.GetValueOrDefault((peptide.FullSequence, peptide.IsDecoy)),
                    });
                }
            }
            sameProtease.Clear();
            openLibraries.Dispose();
            bestScores = new DiaPrecursorFdr.BestScores();
        }
        if (!anySearched && skipped.Count > 0)
            throw new MetaMorpheusException("No run could be searched. " +
                string.Join(" ", skipped.Select(s => $"{s.FileName}: {s.Reason}")));
        int total = reported.Count;

        bool contaminantsAssessed = dbFilenameList.Any(db => db.IsContaminant);
        // The tables list decoys and contaminants as the search task's do (WriteDecoys, WriteContaminants); results.txt counts
        // the targets either way
        bool Listed(string label) => Parameters.WriteContaminants || !DecoyContaminantTargetLabel.IsContaminant(label);
        string tablePath = Path.Combine(OutputFolder, "AllDiaPrecursors.tsv");
        new DiaPrecursorFile(tablePath, rows.Where(r => Listed(r.Label)).Concat(decoyRows).ToList(), contaminantsAssessed).WriteResults(tablePath);
        FinishedWritingFile(tablePath, new List<string> { taskId });

        // A peptide that two groups' libraries hold is listed once, from the group it passes best in: by q-value, and by score
        // among the groups of one protease, which share it
        passingPeptides = passingPeptides.GroupBy(p => (p.Peptide.FullSequence, p.Peptide.IsDecoy)).Select(p => p.MinBy(q => (q.Peptide.QValue, -q.Peptide.Score))).ToList();
        var peptideRows = passingPeptides.Where(p => !p.Peptide.IsDecoy).Select(p => p.Row).ToList();
        string peptidePath = Path.Combine(OutputFolder, "AllDiaPeptides.tsv");
        new DiaPeptideFile(peptidePath, peptideRows.Where(r => Listed(r.Label)).Concat(passingPeptides.Where(p => p.Peptide.IsDecoy).Select(p => p.Row)).ToList(), contaminantsAssessed).WriteResults(peptidePath);
        FinishedWritingFile(peptidePath, new List<string> { taskId });

        DiaProteinInferenceResult? inference = null;
        if (peptideSets.Count > 0)
        {
            Status("Inferring protein groups...", taskId);
            inference = DiaProteinInference.Infer(peptideSets, proteins!, CommonParameters, fixedModifications, variableModifications);
        }
        int? proteinGroupCount = inference is null ? null : WriteProteinGroups(OutputFolder, taskId, peptideSets, inference);

        if (database is not null)
        {
            // As the search task's, the matches keep the proteins parsimony kept, where it kept any of theirs
            var parsimonious = inference?.ProteinGroups.SelectMany(g => g.Proteins).ToHashSet() ?? [];
            foreach (var (peptide, _, match) in passingPeptides.Where(p => p.AtApex is not null))
                match!.PeptideFdrInfo = QValueOnly(peptide.QValue);
            var peptideMatches = passingPeptides.Where(p => Listed(p.Row.Label)).Select(p => p.AtApex).OfType<SpectralMatch>().ToList();
            foreach (var match in precursorMatches.Union(peptideMatches).Where(m => !m.IsDecoy && m.BestMatchingBioPolymersWithSetMods.Any(h => parsimonious.Contains(h.SpecificBioPolymer.Parent))))
                match.TrimProteinMatches(parsimonious);
            WriteAsSearchTask(precursorMatches, Path.Combine(OutputFolder, "AllDiaPrecursors.psmtsv"), taskId, peptideLevel: false);
            WriteAsSearchTask(peptideMatches, Path.Combine(OutputFolder, "AllDiaPeptides.psmtsv"), taskId, peptideLevel: true);
        }

        // Each run's calibration anchors (D12), so a bad retention-time fit can be seen
        string calibrationPath = Path.Combine(OutputFolder, "DiaIrtCalibration.tsv");
        File.WriteAllLines(calibrationPath, calibrationLines);
        FinishedWritingFile(calibrationPath, new List<string> { taskId });

        // What each run's calibration settled on, and the tolerances its search used, so a record of the search can say so
        string summaryPath = Path.Combine(OutputFolder, "DiaCalibrationSummary.tsv");
        File.WriteAllLines(summaryPath, summaryLines);
        FinishedWritingFile(summaryPath, new List<string> { taskId });

        // How the quantities in AllDiaPrecursors.tsv were made, beside them, as the search task writes it
        string methodsPath = Path.Combine(OutputFolder, QuantificationMethods.FileName);
        File.WriteAllText(methodsPath, QuantificationMethods.Text(GlobalVariables.MetaMorpheusVersion, null, null, null, null, new DiaQuantificationFacts
        {
            Settings = Parameters.ToEngineParameters(),
            Files = currentRawFileList.Count - skipped.Count,
            Library = predict ? null : Path.GetFileName(libraries[0].FilePath),
            Threshold = threshold,
            Precursors = rows.Where(r => Listed(r.Label)).ToList(),
            ContaminantsWritten = Parameters.WriteContaminants,
        }), new System.Text.UTF8Encoding(false));
        FinishedWritingFile(methodsPath, new List<string> { taskId });

        string coElutingPath = Path.Combine(OutputFolder, "AllDiaCoElutingModifiedForms.tsv");
        File.WriteAllLines(coElutingPath, coElutingLines);
        FinishedWritingFile(coElutingPath, new List<string> { taskId });

        MyTaskResults.AddTaskSummaryText($"All target precursors with q-value <= {threshold}: {total}");
        MyTaskResults.AddTaskSummaryText($"All target peptides with q-value <= {threshold}: {peptideRows.Count}");
        MyTaskResults.AddTaskSummaryText($"Modified target precursors flagged as their unmodified form's signal (AllDiaCoElutingModifiedForms.tsv): {coElutingLines.Count - 1} of {rows.Count} precursor rows");
        if (proteinGroupCount is int proteinGroups)
            MyTaskResults.AddTaskSummaryText($"All target protein groups with q-value <= {threshold}: {proteinGroups}");
        foreach (string line in perRun)
            MyTaskResults.AddTaskSummaryText(line);
        foreach (var (fileName, reason) in skipped)
            MyTaskResults.AddTaskSummaryText($"{fileName}: skipped. {reason}");
        if (groups.Count > 1)
            MyTaskResults.AddTaskSummaryText($"The files' own settings differ, so the runs were searched in {groups.Count} groups: {string.Join("; ", groups.Select(group => group.Name))}. " +
                "Global q-values were made for each protease, over all of its runs. Each group chose its own fragments to quantify, so compare quantities within a group, not between groups.");
        foreach (string line in librarySummaries)
            MyTaskResults.AddTaskSummaryText(line);
        ProseCreatedWhileRunning.Append(SearchProse(groups, predicted is not null, librarySummaries, proteins, fixedModifications, variableModifications, proteinGroupCount is not null, skipped));
        return MyTaskResults;
    }

    /// <summary>
    /// The search for the manuscript prose: the library, the settings, and what the results are held to. The settings are the
    /// ones each group of runs was searched with, a file's own included, not the task's.
    /// </summary>
    private string SearchProse(List<RunGroup> groups, bool predicted, List<string> librarySummaries, List<Protein>? proteins, List<Modification> fixedModifications,
        List<Modification> variableModifications, bool proteinGroupsWritten, List<(string FileName, string Reason)> skipped)
    {
        string threshold = CommonParameters.FilterThreshold.ToString(CultureInfo.InvariantCulture);
        var prose = new StringBuilder("The data-independent acquisition (DIA) data were searched against a spectral library. ");
        foreach (string library in librarySummaries)
            prose.Append(library.TrimEnd('.')).Append(". ");

        prose.Append("The following search settings were used: ");
        foreach (var group in groups)
        {
            prose.Append(group.Label);
            // With a given library and no proteins nothing is digested: only the lengths are used
            prose.Append(proteins is null ? LengthProse(group.Settings.DigestionParams)
                : $"protease = {group.Protease}; " + DigestionProse(group.Settings, fixedModifications, variableModifications));
            if (predicted)
                prose.Append($"dissociation type = {group.Settings.DissociationType}; ");
            var byTolerance = group.Runs.GroupBy(run => (run.Parameters.Ms1TolerancePpm, run.Parameters.FragmentTolerancePpm)).ToList();
            prose.AppendJoin("; ", byTolerance.Select(runs => $"precursor mass tolerance = {new PpmTolerance(runs.Key.Ms1TolerancePpm)}; product mass tolerance = {new PpmTolerance(runs.Key.FragmentTolerancePpm)}" +
                (byTolerance.Count == 1 ? "" : $" ({string.Join(", ", runs.Select(run => Path.GetFileName(run.File)))})"))).Append(". ");
        }
        if (!predicted && proteins is not null)
            prose.Append("The library was given, so its precursors do not depend on the digestion settings, which were used for the peptide lengths searched and for protein inference. ");
        if (proteins is not null)
            prose.Append($"The combined search database contained {proteins.Count} non-decoy protein entries including {proteins.Count(p => p.IsContaminant)} contaminant sequences. ");

        // DiaIrtSelfCalibration, then mzLib's TargetDecoyRescorer in DiaLibrarySearchEngine
        prose.Append("Each run's retention times were calibrated onto the library's iRT scale from its own confident identifications. ");
        prose.Append("Precursors were scored in each run by a classifier trained on that run's targets and decoys. ");
        // Reported, DiaPrecursorFdr and DiaPeptideFdr; each protease's runs are one pool
        string together = groups.DistinctBy(group => group.Agent).Count() == 1 ? "the runs" : "the runs of the same protease";
        prose.Append($"Precursors are reported at a q-value of at most {threshold} both in their run and across {together}, and peptides at a q-value of at most {threshold} across {together}. ");
        if (proteinGroupsWritten)
            prose.Append((Parameters.ProteinGroupsFromLibrary ? "Protein groups were fixed from the library" : "Protein groups were inferred by parsimony from the peptides of every run") +
                $" and are reported at a q-value of at most {threshold}. ");
        foreach (var (fileName, reason) in skipped)
            prose.Append($"{fileName} could not be searched: {reason.TrimEnd('.')}. ");
        if (predicted)
            prose.Append("Publications using a library predicted with Prosit through Koina should cite Gessulat et al., Nat. Methods 2019, 16, 509-518, https://doi.org/10.1038/s41592-019-0426-7; " +
                "Gabriel et al., bioRxiv 2025, https://doi.org/10.1101/2025.11.07.687302; and Lautenbacher et al., Nat. Commun. 2025, 16, 9933, https://doi.org/10.1038/s41467-025-64870-5. ");
        return prose.AppendLine().AppendLine().ToString();
    }

    /// <summary>Adds a run's matches at their apex scans (<see cref="DiaSpectralMatches.AtApex"/>), read from its scans.</summary>
    private void AddAtApex(Dictionary<(string Run, int PrecursorIndex), SpectralMatch> atApex, RunGroup group, MslLibrary library, string run, MsDataScan[] scans,
        IEnumerable<DiaPrecursorMatch> matches, IReadOnlyDictionary<string, Protein> database)
    {
        var scanOf = scans.ToDictionary(scan => scan.OneBasedScanNumber);
        double fragmentTolerancePpm = group.Runs.First(r => r.File == run).Parameters.FragmentTolerancePpm;
        foreach (var match in matches.AsParallel().AsOrdered().WithDegreeOfParallelism(CommonParameters.MaxThreadsToUsePerFile).Select(m =>
            DiaSpectralMatches.AtApex(m, library.GetEntry(m.PrecursorIndex)!, scanOf[m.ApexScanNumber], run, fragmentTolerancePpm, group.Settings, database)))
            atApex[(run, match.ScanIndex)] = match;
    }

    /// <summary>A match's FDR columns when only its q-value is known: no PEP, written as the search task writes one not computed.</summary>
    private static FdrInfo QValueOnly(double qValue) => new() { QValue = qValue, QValueNotch = qValue, PEP = double.NaN, PEP_QValue = 2 };

    /// <summary>
    /// Writes matches with the search task's own writer, best first. The cumulative target and decoy counts are over these rows.
    /// </summary>
    private void WriteAsSearchTask(IEnumerable<SpectralMatch> matches, string path, string taskId, bool peptideLevel)
    {
        var listed = matches.OrderByDescending(m => m).ToList();
        int targets = 0, decoys = 0;
        foreach (var match in listed)
        {
            var fdr = match.GetFdrInfo(peptideLevel);
            fdr.CumulativeDecoy = fdr.CumulativeDecoyNotch = match.IsDecoy ? ++decoys : decoys;
            fdr.CumulativeTarget = fdr.CumulativeTargetNotch = match.IsDecoy ? targets : ++targets;
        }
        if (!peptideLevel)
            FdrAnalysisEngine.CountPsm(listed, CommonParameters);
        WritePsmsToTsv(listed, path, SearchParameters.DefaultModsToWriteSelection(), peptideLevel, CommonParameters.MaxThreadsToUsePerFile);
        FinishedWritingFile(path, new List<string> { taskId });
    }

    /// <summary>A predicted library's file name in the task's output folder.</summary>
    internal const string PredictedLibraryFileName = "DiaPredictedLibrary.msl";

    /// <summary>
    /// With <see cref="DiaLibrarySearchTaskParameters.PredictProteinsNotInLibrary"/>, the given library and the proteins it
    /// lacks, merged, in the task's output folder.
    /// </summary>
    internal const string LibraryWithPredictedProteinsFileName = "DiaLibraryWithPredictedProteins.msl";

    /// <summary>The notice given before the proteins a library lacks are predicted.</summary>
    internal const string PredictedProteinsNotice = "PredictProteinsNotInLibrary is on, so the protein-database proteins the library names no target of " +
        "are predicted, complete with decoys: Prosit 2025 spectra and retention times through Koina (network access required), the times put on the " +
        "library's iRT scale. They are searched with the library.";

    /// <summary>Refuses a library with no decoys: they are what the search estimates its FDR from.</summary>
    private static void RefuseWithoutDecoys(MslLibrary library, string path)
    {
        if (library.DecoyCount == 0)
            throw new MetaMorpheusException($"{Path.GetFileName(path)} holds no decoys, so the search cannot estimate its FDR. Give a library that includes " +
                "decoy precursors, or give no library and a protein database (FASTA or XML) to predict one from, complete with targets and decoys.");
    }

    /// <summary>
    /// <see cref="DiaLibrarySearchTaskParameters.PredictProteinsNotInLibrary"/>: the proteins no target of the given library
    /// names, predicted as <see cref="PredictLibrary"/> predicts a library, their times put on the given library's iRT scale
    /// (<see cref="PutOntoLibraryIrt"/>; written as DiaPredictedProteinsNotInLibrary.msl),
    /// then merged after the given library by mzLib's <see cref="MslMerger"/>, which keeps the given entry where both hold
    /// one, as <see cref="LibraryWithPredictedProteinsFileName"/>. Returns each group's library to search, or null when the
    /// given one names every protein.
    /// </summary>
    private List<(string Path, string Summary, DiaLibraryDecoys Decoys)>? AddProteinsNotInLibrary(string outputFolder, string taskId, string libraryPath, List<Protein> proteins,
        List<Modification> fixedModifications, List<Modification> variableModifications, List<RunGroup> groups)
    {
        List<MslLibraryEntry> targets;
        using (var given = MslLibrary.LoadIndexOnly(libraryPath))
        {
            // Before the merge: the decoys predicted with the added proteins would hide that the given targets have none
            RefuseWithoutDecoys(given, libraryPath);
            targets = Enumerable.Range(0, given.PrecursorCount).Select(i => given.GetEntry(i, includeFragments: false)!).Where(e => !e.IsDecoy).ToList();
        }
        var named = targets.SelectMany(e => (e.ProteinAccession ?? "").Split('|', StringSplitOptions.RemoveEmptyEntries)).ToHashSet();
        var lacked = proteins.Where(p => !named.Contains(p.Accession)).ToList();
        if (lacked.Count == 0)
            return null;
        var libraryIrt = targets.DistinctBy(e => e.FullSequence).ToDictionary(e => e.FullSequence, e => e.RetentionTime);
        var predicted = PredictLibraries(outputFolder, taskId, lacked, fixedModifications, variableModifications, groups, "DiaPredictedProteinsNotInLibrary.msl", PredictedProteinsNotice,
            "PredictProteinsNotInLibrary is on, and the proteins the library lacks cannot be predicted: {0}. Turn it off to search the library as given.", libraryIrt);
        return PathsFor(outputFolder, LibraryWithPredictedProteinsFileName, groups).Zip(predicted, (merged, added) =>
        {
            var result = MslMerger.Merge([libraryPath, added.Path], merged);
            FinishedWritingFile(merged, new List<string> { taskId });
            return (merged, $"Library: {Path.GetFileName(libraryPath)}, as given, with the {lacked.Count} protein-database proteins it names no target of predicted " +
                $"and searched with it ({Path.GetFileName(merged)}: {result.OutputEntryCount} precursors; {result.DuplicatesSkipped} in both kept as given). " + added.Summary, added.Decoys);
        }).ToList();
    }

    /// <summary>
    /// The notice given before a library is predicted, so the user knows, before the long network step, that one is being
    /// made, that it is complete with targets and decoys, and where it will be.
    /// </summary>
    internal const string PredictedLibraryNotice = "No .msl library was given, so one is predicted from the protein databases, complete with targets and decoys: " +
        "Prosit 2025 spectra and retention times through Koina (network access required; a proteome takes tens of minutes). " +
        "It is written to the output folder as " + PredictedLibraryFileName + ", which later searches can be given as their library.";

    /// <summary>
    /// Predicts each group's library (<see cref="PredictLibrary"/>), once every group's is known to be predictable: Koina is
    /// asked for none when one file's own digestion or fragmentation would have its library refused. One group's library is
    /// <see cref="PredictedLibraryFileName"/>; several are named for their proteases. A library whose digestion cannot have
    /// permuted decoys (<see cref="CannotPermute"/>) gets reversed ones, with a warning, so any protease can be searched.
    /// </summary>
    private List<(string Path, string Summary, DiaLibraryDecoys Decoys)> PredictLibraries(string outputFolder, string taskId, List<Protein> proteins, List<Modification> fixedModifications,
        List<Modification> variableModifications, List<RunGroup> groups, string baseName = PredictedLibraryFileName, string notice = PredictedLibraryNotice,
        string refusal = "No .msl library was given, and one cannot be predicted from the proteins: {0}. Give the search an .msl library.",
        IReadOnlyDictionary<string, double>? libraryIrt = null)
    {
        var (intensity, irt) = PredictionModels?.Invoke() ?? KoinaModels();
        var paths = PathsFor(outputFolder, baseName, groups);
        var decoys = new List<DiaLibraryDecoys>();
        foreach (var group in groups)
        {
            string? unpredictable = PredictionUnsupported(group.Settings, Parameters, intensity);
            var digestion = unpredictable is null ? PredictableDigestion(group.Settings, intensity, irt) : null;
            if (digestion is not null && !proteins.Any(p => p.Digest(digestion, fixedModifications, variableModifications).Any()))
                unpredictable = $"{group.Protease}, with up to {digestion.MaxMissedCleavages} missed cleavages, gives no peptide of {digestion.MinLength} residues or more " +
                    $"that the models can predict (at most {digestion.MaxLength})";
            if (unpredictable is not null)
                throw new MetaMorpheusException(group.Label + string.Format(CultureInfo.InvariantCulture, refusal, unpredictable));
            if (LibrarySizeWarning(IndexPartitioning.EstimatePeptides(proteins, group.Settings, digestion!, fixedModifications, variableModifications),
                    Parameters.LibraryPrecursorCharges.Count, FreeMemory()) is string tooLarge)
                Warn(group.Label + tooLarge);

            string? why = Parameters.LibraryDecoys == DiaLibraryDecoys.Permuted ? CannotPermute(proteins, digestion!) : null;
            decoys.Add(why is null ? Parameters.LibraryDecoys : DiaLibraryDecoys.Reversed);
            if (why is not null)
                Warn($"{group.Label}Permuted decoys cannot be made for {group.Protease}, so this library's decoys are reversed proteins. Reversed decoys are easier to reject " +
                    $"than permuted ones, so expect somewhat more false matches than the q-values say. Why: {why}");
        }
        return groups.Select((group, g) => (paths[g], PredictLibrary(paths[g], taskId, proteins, group, decoys[g], fixedModifications, variableModifications, intensity, irt,
            notice.Replace(baseName, Path.GetFileName(paths[g])), libraryIrt), decoys[g])).ToList();
    }

    /// <summary>
    /// A file for each group: the name given for one group, and for several, the name with each one's protease, and a number
    /// where that is taken. A custom protease can have any name, so what a file name cannot hold (a '/' too) becomes '_'
    /// before it joins the path, and the number is part of the ending, which a name too long for a path keeps. What only
    /// Windows refuses becomes '_' everywhere, so a library made on Linux or macOS can be copied to Windows under its name.
    /// </summary>
    private static List<string> PathsFor(string outputFolder, string baseName, List<RunGroup> groups)
    {
        var paths = new List<string>();
        foreach (var group in groups)
        {
            string stem = Path.Combine(outputFolder, Path.GetFileNameWithoutExtension(baseName) +
                (groups.Count == 1 ? "" : "_" + string.Join('_', group.Protease.Split([.. Path.GetInvalidFileNameChars(), .. "\\/:*?\"<>|"]))));
            string path = PathSafety.MakeSafeOutputPath(stem, ".msl");
            for (int n = 2; paths.Contains(path, StringComparer.OrdinalIgnoreCase); n++)
                path = PathSafety.MakeSafeOutputPath(stem, $"_{n}.msl");
            paths.Add(path);
        }
        return paths;
    }

    /// <summary>A predicted library is called large from here: about 4 hours of Koina, at <see cref="PrecursorsPerHour"/>.</summary>
    internal const long LargeLibraryPrecursors = 20_000_000;

    // What a build costs, from the benchmark library of 5.25 million precursors: 57 minutes through Koina and a 3.6 GB file, so
    // about 27 fragments each. The builder keeps every entry until the library is saved, and an entry with 27 takes this much.
    private const double PrecursorsPerHour = 5.5e6;
    private const int FragmentsPerPrecursor = 27;
    private const long HeapBytesPerPrecursor = 3_400;

    /// <summary>
    /// What to tell the user of a library that will need more memory than is free, or hours of Koina, or null for any other.
    /// It goes by the library's size, not by a setting: many missed cleavages are no trouble with few proteins.
    /// </summary>
    /// <param name="peptides">The target peptides expected, modified forms included.</param>
    /// <param name="freeBytes">The memory free, or 0 when it is not known.</param>
    internal static string? LibrarySizeWarning(long peptides, int charges, long freeBytes)
    {
        // Each with a decoy
        long precursors = 2 * peptides * charges, heapBytes = precursors * HeapBytesPerPrecursor;
        bool outOfMemory = freeBytes > 0 && heapBytes > freeBytes;
        if (!outOfMemory && precursors < LargeLibraryPrecursors)
            return null;
        static string Gb(double bytes) => (bytes / (1L << 30)).ToString("N0", CultureInfo.InvariantCulture) + " GB";
        double fileBytes = precursors * (MslWriter.EstimateFileSize(1_000_000, FragmentsPerPrecursor, avgStringBytes: 20) / 1e6);
        return $"This predicted library will be large: about {(precursors / 1e6).ToString("N0", CultureInfo.InvariantCulture)} million precursors, decoys included. " +
            $"Expect about {(precursors / PrecursorsPerHour).ToString("N0", CultureInfo.InvariantCulture)} hours of Koina and a file of about {Gb(fileBytes)}. Building it takes about {Gb(heapBytes)} of memory" +
            (outOfMemory ? $", and this computer has {Gb(freeBytes)} free, so it is likely to fail. " : ". ") +
            "Fewer proteins, missed cleavages, variable modifications or precursor charges make it smaller.";
    }

    /// <summary>The least share of target peptides that must have a permuted decoy for a library's decoys to be permuted (<see cref="CannotPermute"/>).</summary>
    internal const double MinPermutedDecoyShare = 0.8;

    /// <summary>
    /// Why a library's decoys cannot be permuted under this digestion, or null when they can, asked of up to 200 of the
    /// proteins. The permuter holds every cleavage site in place, so it refuses a protease whose sites it cannot hold (a "not
    /// before P" rule, a motif of several residues, semi-specific digestion). One that cleaves at most residues it accepts,
    /// but with too little left to move: most decoys come out as their targets and are dropped, and an FDR resting on the few
    /// left would read far too low. The shipped proteases it accepts keep a decoy for 92% of peptides or more.
    /// </summary>
    internal static string? CannotPermute(IReadOnlyList<Protein> proteins, DigestionParams digestion)
    {
        var sample = proteins.Where((_, i) => i % (proteins.Count / 200 + 1) == 0).ToList();
        HashSet<string> Peptides(IEnumerable<Protein> from) => from.SelectMany(p => p.Digest(digestion, [], [])).Select(p => p.BaseSequence.Replace('I', 'L')).ToHashSet();
        try
        {
            var permuted = PermutedDecoys(sample, digestion);
            var targets = Peptides(sample);
            int decoys = Peptides(permuted).Count(sequence => !targets.Contains(sequence));
            return decoys >= MinPermutedDecoyShare * targets.Count ? null
                : $"it cleaves at so many residues that only {decoys} of {targets.Count} peptides sampled have a permuted decoy that is not itself a target.";
        }
        catch (MetaMorpheusException e) when (e.InnerException is MzLibException refusal)
        {
            return refusal.Message;
        }
    }

    /// <summary>
    /// Predicts a group's library from the proteins and writes it to the path given, so it can be searched again. The call
    /// blocks for as long as Koina takes (a proteome is tens of minutes). Returns its results.txt line.
    /// </summary>
    private string PredictLibrary(string path, string taskId, List<Protein> proteins, RunGroup group, DiaLibraryDecoys decoys, List<Modification> fixedModifications,
        List<Modification> variableModifications, FragmentIntensityModel intensity, RetentionTimeModel irt, string notice, IReadOnlyDictionary<string, double>? libraryIrt)
    {
        string fileName = Path.GetFileName(path);
        Warn(group.Label + notice);
        Status($"Predicting a library from {proteins.Count} proteins through Koina (network access required)...", taskId);
        var entries = PredictLibraryEntries(proteins, group.Settings, Parameters, decoys, fixedModifications, variableModifications, intensity, irt, out var result);
        var onto = libraryIrt is null ? null : PutOntoLibraryIrt(entries, libraryIrt, MslPredictedRetentionTimes.FromKoina(irt));
        MslLibrary.Save(path, entries);
        FinishedWritingFile(path, new List<string> { taskId });
        return $"Library: {fileName}, predicted from the protein databases ({proteins.Count} proteins), complete with targets and decoys: " +
            $"{result.TargetPrecursors} target and {result.DecoyPrecursors} {decoys.ToString().ToLowerInvariant()} decoy precursors; " +
            $"{intensity.ModelName} and {irt.ModelName} at {HTTP.ModelsURL}, NCE {Parameters.LibraryNce}, charges {string.Join(", ", Parameters.LibraryPrecursorCharges)}; " +
            $"{result.NotPredicted} precursors not predicted, {result.NoFragments} with no fragments, {result.DecoysDroppedAsTargetSequences} decoys dropped as target sequences" +
            (onto is null ? "" : $"; their iRT put on the library's scale by a fit to {onto.AnchorCount} of its targets " +
                $"(residual SD {onto.ResidualSd.ToString("F2", CultureInfo.InvariantCulture)} iRT)");
    }

    /// <summary>
    /// Puts predicted entries on a given library's iRT scale, which a .msl does not record, so that a library on another scale
    /// than the model's (the Biognosys kit's, another tool's) does not end up holding two. The model predicts the library's own
    /// targets (every n-th in sequence order, at most 2,000), a robust fit (mzLib's <see cref="IrtCalibration"/>, as
    /// <see cref="MslPredictedRetentionTimes.ChronologerOnIrtScale"/> puts Chronologer on a library's iRT) maps the model's iRT
    /// onto the library's, and every entry's time goes through it.
    /// </summary>
    /// <param name="libraryIrt">The given library's targets: each full sequence and its iRT (NaN where it has none).</param>
    /// <param name="predictIrt">The model that timed <paramref name="entries"/>; NaN where it cannot predict.</param>
    /// <exception cref="MetaMorpheusException">
    /// No fit can be made: fewer than 20 of the library's targets predicted, or times that do not rise with the model's.
    /// </exception>
    internal static IrtCalibrationModel PutOntoLibraryIrt(List<MslLibraryEntry> entries, IReadOnlyDictionary<string, double> libraryIrt,
        Func<IReadOnlyList<string>, IReadOnlyList<double>> predictIrt)
    {
        int stride = libraryIrt.Count / 2_000 + 1;
        var known = libraryIrt.OrderBy(kv => kv.Key, StringComparer.Ordinal).Where((_, i) => i % stride == 0).ToList();
        var predicted = predictIrt(known.Select(kv => kv.Key).ToList());
        var anchors = known.Select((kv, i) => (Rt: new RtMinutes(predicted[i]), Irt: new Irt(kv.Value)))
            .Where(a => double.IsFinite(a.Rt.Value) && double.IsFinite(a.Irt.Value)).ToList();
        IrtCalibrationModel map;
        try
        {
            map = IrtCalibration.Fit(anchors, new IrtCalibrationOptions(MinimumBinShare: 0));
        }
        catch (ArgumentException e)
        {
            throw new MetaMorpheusException("PredictProteinsNotInLibrary is on, and the proteins the library lacks cannot be put on its iRT scale: " +
                $"{e.Message} Turn it off to search the library as given.");
        }
        foreach (var entry in entries)
            entry.RetentionTime = map.ToIrt(new RtMinutes(entry.RetentionTime)).Value;
        return map;
    }

    /// <summary>
    /// The Prosit 2025 models on Koina, at most <see cref="PostSearchAnalysisTask.MaxConcurrentPredictionRequests"/> requests
    /// at once: Koina is a public academic service, and one failed batch fails the whole build.
    /// </summary>
    internal static (FragmentIntensityModel Intensity, RetentionTimeModel Irt) KoinaModels() =>
        (new Prosit2025Intensity40PTM(maxNumberOfBatchesPerRequest: PostSearchAnalysisTask.MaxConcurrentPredictionRequests),
         new Prosit2025iRT40PTM(maxNumberOfBatchesPerRequest: PostSearchAnalysisTask.MaxConcurrentPredictionRequests));

    /// <summary>
    /// Why a library cannot be predicted for this search with this model, or null when it can: the model's own fragmentation
    /// types and precursor charges (mzLib's), a protease's digestion, and a collision energy above 0. Checked before Koina is
    /// asked, since mzLib's builder would ask for every retention time first and then count each refused input as not predicted.
    /// </summary>
    /// <param name="commonParameters">The settings of the runs the library is for.</param>
    internal static string? PredictionUnsupported(CommonParameters commonParameters, DiaLibrarySearchTaskParameters parameters, FragmentIntensityModel intensityModel)
    {
        if (commonParameters.DigestionParams is not DigestionParams)
            return $"the library is digested with a protease, and this search digests with {commonParameters.DigestionParams.DigestionAgent.Name}";
        if (AsksForSeeds((DigestionParams)commonParameters.DigestionParams) || commonParameters.DigestionParams.DigestionAgent.CleavageSpecificity is CleavageSpecificity.SingleN or CleavageSpecificity.SingleC)
            return $"{commonParameters.DigestionParams.DigestionAgent.Name} digestion gives seeds, open at one end, and a library holds whole peptides";
        if (intensityModel.AllowedFragmentationTypes is { } allowed && !allowed.Contains(commonParameters.DissociationType.ToString()))
            return $"{intensityModel.ModelName} predicts {string.Join(" and ", allowed)} spectra, and this search uses {commonParameters.DissociationType}";
        var charges = intensityModel.AllowedPrecursorCharges;
        if (parameters.LibraryPrecursorCharges.Count == 0 || parameters.LibraryPrecursorCharges.Any(z => charges.Count > 0 && !charges.Contains(z)))
            return $"{intensityModel.ModelName} predicts precursor charges {string.Join(", ", charges.Order())}, and LibraryPrecursorCharges is [{string.Join(", ", parameters.LibraryPrecursorCharges)}]";
        if (parameters.LibraryNce <= 0)
            return $"LibraryNce, the collision energy (NCE) the spectra are predicted at, must be above 0, and it is {parameters.LibraryNce}";
        return null;
    }

    /// <summary>
    /// A predicted library's entries, targets and decoys (mzLib's <see cref="MslLibraryBuilder"/>), digested as the search's
    /// settings say but stopped at the longest peptide the models take. What Koina cannot predict is counted in <paramref name="result"/>.
    /// </summary>
    /// <exception cref="MetaMorpheusException">
    /// Permuted decoys cannot be made for these proteins (with the setting to use instead), or Koina could not be reached or
    /// did not answer in time (with what it needs, and the way round it: an .msl library). Koina refusing the inputs
    /// (<see cref="KoinaInputRejectedException"/>) and any other failure are thrown as they are.
    /// </exception>
    internal static List<MslLibraryEntry> PredictLibraryEntries(IReadOnlyList<Protein> proteins, CommonParameters commonParameters, DiaLibrarySearchTaskParameters parameters,
        DiaLibraryDecoys decoys, List<Modification> fixedModifications, List<Modification> variableModifications, FragmentIntensityModel intensityModel, RetentionTimeModel irtModel,
        out MslLibraryBuildResult result)
    {
        var digestion = PredictableDigestion(commonParameters, intensityModel, irtModel);
        var builder = new MslLibraryBuilder(intensityModel, irtModel)
        {
            DecoyProteins = decoys == DiaLibraryDecoys.Permuted ? targets => PermutedDecoys(targets, digestion) : null
        };
        try
        {
            return builder.Build(proteins, new MslLibraryBuildParameters(digestion, fixedModifications, variableModifications, parameters.LibraryPrecursorCharges,
                parameters.LibraryNce, commonParameters.DissociationType), out result);
        }
        catch (Exception e) when (e is (HttpRequestException and not KoinaInputRejectedException) or OperationCanceledException)
        {
            // Nothing in MetaMorpheus cancels the build, so a cancellation is Koina's own deadline running out
            throw new MetaMorpheusException($"The library could not be predicted through Koina ({e.GetType().Name}: {e.Message}). " +
                $"Predicting a library needs network access to Koina ({HTTP.ModelsURL}); without it, give the search an .msl library.", e);
        }
    }

    /// <summary>The search's digestion, stopped at the longest peptide both models take.</summary>
    private static DigestionParams PredictableDigestion(CommonParameters commonParameters, FragmentIntensityModel intensityModel, RetentionTimeModel irtModel)
    {
        var digestion = (DigestionParams)((DigestionParams)commonParameters.DigestionParams).Clone();
        digestion.MaxLength = Math.Min(digestion.MaxLength, Math.Min(intensityModel.MaxPeptideLength, irtModel.MaxPeptideLength));
        return digestion;
    }

    /// <summary>
    /// Each target's permuted decoy, the benchmark libraries' recipe: mzLib's entrapment generator, fold 1 of 3, seed 1, named
    /// DECOY_&lt;accession&gt;_f1, with no peptide equal to a target's. The generator makes entrapment, so each is marked a
    /// decoy instead, and it refuses a contaminant, so a contaminant goes in as a plain copy. The builder asks for them before
    /// it digests or asks Koina anything.
    /// </summary>
    /// <exception cref="MetaMorpheusException">The generator refuses these proteins or this digestion, with the setting to use instead.</exception>
    private static IReadOnlyList<Protein> PermutedDecoys(IReadOnlyList<Protein> targets, DigestionParams digestion)
    {
        try
        {
            var forbidden = EntrapmentProteinGenerator.TargetPeptides(targets, digestion);
            return targets.Select(target => new Protein(EntrapmentProteinGenerator.Create(target.IsContaminant ? new Protein(target, isContaminant: false) : target,
                digestion, forbidden, fold: 1, foldCount: 3, seed: 1, entrapmentIdentifier: "DECOY"), isDecoy: true, isEntrapment: false)).ToList();
        }
        catch (MzLibException e)
        {
            throw new MetaMorpheusException($"Permuted decoys cannot be made for these proteins: {e.Message} " +
                "Set LibraryDecoys = \"Reversed\" to predict the library with reversed decoys.", e);
        }
    }

    /// <summary>
    /// A reversed decoy protein's accession (DECOY_&lt;accession&gt;) as a permuted one's. One that is already a permuted one's,
    /// as in a given library, or has no decoy prefix, is left as it is.
    /// </summary>
    internal static string PermutedDecoyAccession(string accession)
    {
        const string prefix = "DECOY_";
        return accession.Length > prefix.Length && accession.StartsWith(prefix, StringComparison.Ordinal) && !EntrapmentAccession.TryParse(accession, out _, out _, "DECOY")
            ? EntrapmentAccession.Format(accession[prefix.Length..], fold: 1, "DECOY") : accession;
    }

    /// <summary>One group's peptides for protein inference, with the proteins its library records, read while the library is open.</summary>
    /// <param name="runPath">
    /// The path given to the stand-in spectral matches. The groups pool every run and nothing is read per run, so any run
    /// searched will do; the first is used.
    /// </param>
    /// <param name="renameDecoys">
    /// Whether reversed decoy proteins take the name a permuted one has (<see cref="PermutedDecoyAccession"/>), because the
    /// search's libraries hold both kinds: a target protein then has one decoy protein over every library, not one per kind.
    /// </param>
    private DiaPeptideSet PeptideSetOf(List<(DiaPeptideMatch Peptide, DiaPrecursorMatch Precursor, string Run)> peptides, MslLibrary library,
        CommonParameters settings, string runPath, bool renameDecoys)
    {
        string[] Accessions(MslLibraryEntry? entry) => (entry?.ProteinAccession ?? "").Split('|', StringSplitOptions.RemoveEmptyEntries)
            .Select(a => renameDecoys && entry!.IsDecoy ? PermutedDecoyAccession(a) : a).ToArray();
        var matches = peptides.Select(p => p.Peptide).ToList();
        // Every entry, seen or not: the groups are fixed by what the library records, before the data
        if (Parameters.ProteinGroupsFromLibrary)
            return new DiaPeptideSet(matches, settings, runPath, LibraryProteins: Enumerable.Range(0, library.PrecursorCount)
                .Select(i => library.GetEntry(i, includeFragments: false)!)
                .Select(e => new LibraryPeptideProteins(e.FullSequence, e.IsDecoy, Accessions(e))).ToList());
        var decoyAccessions = peptides.Where(p => p.Peptide.IsDecoy).ToDictionary(p => p.Peptide.FullSequence,
            p => Accessions(library.GetEntry(p.Precursor.PrecursorIndex, includeFragments: false)));
        return new DiaPeptideSet(matches, settings, runPath, DecoyAccessionsOf: sequence => decoyAccessions.GetValueOrDefault(sequence));
    }

    /// <summary>
    /// AllDiaProteinGroups.tsv (PLAN D4, "protein group, global"): protein groups inferred from the peptides of every run by
    /// MetaMorpheus's parsimony and picked protein FDR (<see cref="DiaProteinInference"/>), in MetaMorpheus's protein-group
    /// format, so mzLib's protein-group reader reads it. The groups at the threshold are written, decoys and contaminants as
    /// WriteDecoys and WriteContaminants say. Decoy peptides are placed on the decoy proteins their library entries name.
    /// Returns the target groups at the threshold, or null, writing nothing, when no decoy peptide names a decoy protein:
    /// the groups' q-values would rest on no decoy evidence.
    /// </summary>
    /// <remarks>
    /// With <see cref="DiaLibrarySearchTaskParameters.ProteinGroupsFromLibrary"/> the groups are fixed from the library instead.
    /// </remarks>
    private int? WriteProteinGroups(string outputFolder, string taskId, List<DiaPeptideSet> sets, DiaProteinInferenceResult inference)
    {
        int targetPeptides = sets.Sum(set => set.Peptides.Count(p => !p.IsDecoy));
        if (inference.UnmappedTargets > 0 && Parameters.ProteinGroupsFromLibrary)
        {
            Warn($"{inference.UnmappedTargets} of {targetPeptides} target peptides' library entries name no protein. They are not protein evidence.");
        }
        else if (inference.UnmappedTargets > 0)
        {
            // Their decoys still map by the library's accessions, so a library/database mismatch shrinks the target side alone
            Warn($"{inference.UnmappedTargets} of {targetPeptides} target peptides map to no protein in the protein database (a modification " +
                "or cleavage the search's settings do not allow, or a library built from another database). They are not protein evidence, " +
                "while their decoys still map by the library's accessions, so the protein groups rest on fewer targets than the library holds" +
                (inference.UnmappedTargets == targetPeptides ? ", and no target group can be reported." : "."));
        }
        if (!inference.SpectralMatches.Any(m => m.IsDecoy))
        {
            Warn($"No decoy peptide names a decoy protein in the library (of {sets.Sum(set => set.Peptides.Count(p => p.IsDecoy))} decoy peptides scored), so protein q-values would rest on no decoy evidence; " +
                "AllDiaProteinGroups.tsv is not written. Build the library with decoy protein accessions (mzLib's library builder records them).");
            return null;
        }

        // As the search task's ProteinGroupIsWritten: decoys and contaminants as WriteDecoys and WriteContaminants say
        var groups = inference.ProteinGroups.Where(g => (Parameters.WriteDecoys || !g.IsDecoy) && (Parameters.WriteContaminants || !g.IsContaminant)
            && g.QValue <= CommonParameters.FilterThreshold).ToList();
        string path = Path.Combine(outputFolder, "AllDiaProteinGroups.tsv");
        using (var writer = new StreamWriter(path))
        {
            // With no quantification the header does not depend on the group, so an empty table still has one
            var headerGroup = inference.ProteinGroups.FirstOrDefault() ?? new ProteinGroup([], [], []);
            writer.WriteLine(headerGroup.GetTabSeparatedHeader());
            foreach (var group in groups)
            {
                group.GetIdentifiedPeptidesOutput(null);
                writer.WriteLine(group);
            }
        }
        FinishedWritingFile(path, new List<string> { taskId });
        return inference.ProteinGroups.Count(g => !g.IsDecoy && g.QValue <= CommonParameters.FilterThreshold);
    }
}
