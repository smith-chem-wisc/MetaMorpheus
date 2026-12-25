#nullable enable
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Net.Http;
using Chromatography.RetentionTimeCalibration;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using EngineLayer.DiaLibrarySearch;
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
/// whose proteins are all in a contaminant database.
/// <list type="bullet">
/// <item>Given proteins and no library, it predicts one from them first, complete with targets and decoys (Prosit 2025
/// through Koina, <see cref="PredictLibraryEntries"/>), and says so before it starts.</item>
/// <item>Given a library, it searches that library's spectra only: a protein database beside it adds none, and results.txt
/// says so.</item>
/// <item>It takes one library; two or more are refused, as is a library with no decoys.</item>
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
    /// <param name="path">The spectra file</param>
    /// <param name="maxThreads">The most threads the reader may use; the scans are the same whatever it is</param>
    public static MsDataScan[] LoadScans(string path, int maxThreads = 1) =>
        MsDataFileReader.GetDataFile(path).LoadAllStaticData(maxThreads: maxThreads).GetAllScansList().ToArray();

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
    public static List<DiaPrecursorMatch> Reported(IEnumerable<DiaPrecursorMatch> runPassing, IReadOnlyDictionary<int, double> globalQValues,
        double qValueThreshold) =>
        runPassing.Where(m => globalQValues[m.PrecursorIndex] <= qValueThreshold).ToList();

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

        var parameters = Parameters.ToEngineParameters();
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

        string? librarySummary = null;
        string libraryPath = predict ? PredictLibrary(OutputFolder, taskId, proteins!, fixedModifications, variableModifications, out librarySummary)
            : libraries[0].FilePath;
        if (!predict && Parameters.PredictProteinsNotInLibrary && proteins is { Count: > 0 })
            libraryPath = AddProteinsNotInLibrary(OutputFolder, taskId, libraryPath, proteins, fixedModifications, variableModifications, out librarySummary);
        Status("Loading library...", taskId);
        using var library = OpenLibrary(libraryPath);
        // Refused once here, rather than by every run's calibration in turn
        RefuseWithoutDecoys(library, libraryPath);
        // The search's peptide lengths keep the library's precursors, in calibration and in the search
        var (searched, outsideTheLengths) = SearchedByLength(library, CommonParameters.DigestionParams);
        if (searched is not null)
            parameters = parameters with { SearchedPrecursors = searched };
        // A given library is searched as it is: say so, since a protein database beside it could be taken to add to it
        librarySummary ??= $"Library: {Path.GetFileName(libraryPath)}, as given: {library.PrecursorCount - library.DecoyCount} target and {library.DecoyCount} decoy precursors. " +
            "Only its spectra are searched" + (proteinDatabases.Count > 0 ? "; the protein databases add none." : ".");

        // Each run's targets passing its own q-value, kept until every run is in and the global q-values are known
        var passing = new List<(string FileName, List<DiaPrecursorMatch> Matches, double Ms1ErrorLimitPpm)>();
        var bestScores = new DiaPrecursorFdr.BestScores();
        var bestPeptides = new DiaPeptideFdr.BestPrecursors();
        // Each run's decoys passing its q-value, kept likewise when WriteDecoys lists them
        var passingDecoys = new List<(string FileName, List<DiaPrecursorMatch> Matches)>();
        string? firstRun = null;
        var calibrationLines = new List<string> { "File Name\tAnchorRtMin\tLibraryIrt\tCalibratedIrt\tResidualIrt" };
        var summaryLines = new List<string> { CalibrationSummaryHeader };
        // Runs calibration could not use (no DIA MS2 scans, too few anchors): the others are searched and written without them
        var skipped = new List<(string FileName, string Reason)>();
        foreach (string rawFile in currentRawFileList)
        {
            if (GlobalVariables.StopLoops)
                break;
            string fileName = Path.GetFileName(rawFile);
            var ids = new List<string> { taskId, "Individual Spectra Files", rawFile };
            StartingDataFile(rawFile, ids);

            Status("Loading spectra file...", ids);
            var scans = LoadScans(rawFile, CommonParameters.MaxThreadsToUsePerFile);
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
            bestPeptides.Add(fileName, results.Matches);
            if (Parameters.WriteDecoys)
                passingDecoys.Add((fileName, PassingDecoys(results.Matches, qValueThreshold)));
            firstRun ??= rawFile;
            passing.Add((fileName, PassingTargets(results.Matches, qValueThreshold).ToList(), DiaCoElutingModifiedForms.Ms1ErrorLimitPpm(calibration.Ms1Offset)));
            FinishedDataFile(rawFile, ids);
        }
        if (passing.Count == 0 && skipped.Count > 0)
            throw new MetaMorpheusException("No run could be searched. " +
                string.Join(" ", skipped.Select(s => $"{s.FileName}: {s.Reason}")));

        // PLAN D4: a precursor is reported in a run when both its run q-value and its global q-value (best score across the
        // runs, then target-decoy competition) pass. The headline is the distinct precursors reported; with one run the
        // global q-value is the run's, so every run-passing target is reported.
        var global = bestScores.GlobalQValues();
        // Each passing target's quantity, from one set of fragments chosen over the runs it passed in
        var quantified = QuantifyAcrossRuns(passing.Select(run => (IReadOnlyList<DiaPrecursorMatch>)run.Matches).ToList(), parameters);
        for (int i = 0; i < passing.Count; i++)
            passing[i] = (passing[i].FileName, quantified[i], passing[i].Ms1ErrorLimitPpm);
        var rows = new List<DiaPrecursorFromTsv>();
        var reported = new HashSet<int>();
        var perRun = new List<string>();
        // Modified forms that are their unmodified form's signal, among the rows reported: flagged, not removed
        var coElutingLines = new List<string> { DiaCoElutingModifiedForms.Header };
        foreach (var (fileName, matches, ms1ErrorLimitPpm) in passing)
        {
            var kept = Reported(matches, global, qValueThreshold);
            rows.AddRange(kept.Select(m => PrecursorRow(m, fileName, library, global[m.PrecursorIndex], contaminantAccessions)));
            var keptIndices = kept.Select(m => m.PrecursorIndex).ToHashSet();
            coElutingLines.AddRange(DiaCoElutingModifiedForms.Find(matches, CommonParameters.ListOfModsFixed, ms1ErrorLimitPpm)
                .Where(f => keptIndices.Contains(f.Form.PrecursorIndex)).Select(f => DiaCoElutingModifiedForms.Row(fileName, f, ms1ErrorLimitPpm)));
            reported.UnionWith(keptIndices);
            perRun.Add($"{fileName}: {kept.Count} target precursors with q-value <= {threshold}");
        }
        int total = reported.Count;

        bool contaminantsAssessed = dbFilenameList.Any(db => db.IsContaminant);
        // The tables list decoys and contaminants as the search task's do (WriteDecoys, WriteContaminants); results.txt counts
        // the targets either way
        bool Listed(string label) => Parameters.WriteContaminants || !DecoyContaminantTargetLabel.IsContaminant(label);
        var decoyGlobal = Parameters.WriteDecoys ? bestScores.GlobalDecoyQValues() : [];
        var decoyRows = passingDecoys.SelectMany(run => Reported(run.Matches, decoyGlobal, qValueThreshold)
            .Select(m => PrecursorRow(m, run.FileName, library, decoyGlobal[m.PrecursorIndex], contaminantAccessions)));
        string tablePath = Path.Combine(OutputFolder, "AllDiaPrecursors.tsv");
        new DiaPrecursorFile(tablePath, rows.Where(r => Listed(r.Label)).Concat(decoyRows).ToList(), contaminantsAssessed).WriteResults(tablePath);
        FinishedWritingFile(tablePath, new List<string> { taskId });

        // PLAN D4, "peptide, global": each peptide's best precursor over the runs, then a fresh competition among peptides
        var peptides = bestPeptides.Assign();
        var peptideRows = peptides.Where(p => !p.Peptide.IsDecoy && p.Peptide.QValue <= qValueThreshold)
            .Select(p => PeptideRow(p.Peptide, p.Precursor, p.Run, library, contaminantAccessions)).ToList();
        var decoyPeptideRows = peptides.Where(p => Parameters.WriteDecoys && p.Peptide.IsDecoy && p.Peptide.QValue <= qValueThreshold)
            .Select(p => PeptideRow(p.Peptide, p.Precursor, p.Run, library, contaminantAccessions));
        string peptidePath = Path.Combine(OutputFolder, "AllDiaPeptides.tsv");
        new DiaPeptideFile(peptidePath, peptideRows.Where(r => Listed(r.Label)).Concat(decoyPeptideRows).ToList(), contaminantsAssessed).WriteResults(peptidePath);
        FinishedWritingFile(peptidePath, new List<string> { taskId });

        int? proteinGroupCount = proteins is null || firstRun is null || !Parameters.DoParsimony ? null
            : WriteProteinGroups(OutputFolder, taskId, peptides, proteins, library, firstRun, fixedModifications, variableModifications);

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
        if (proteinGroupCount is int groups)
            MyTaskResults.AddTaskSummaryText($"All target protein groups with q-value <= {threshold}: {groups}");
        foreach (string line in perRun)
            MyTaskResults.AddTaskSummaryText(line);
        foreach (var (fileName, reason) in skipped)
            MyTaskResults.AddTaskSummaryText($"{fileName}: skipped. {reason}");
        MyTaskResults.AddTaskSummaryText(librarySummary);
        if (outsideTheLengths > 0)
            MyTaskResults.AddTaskSummaryText(OutsideTheLengths(CommonParameters.DigestionParams, outsideTheLengths, library.PrecursorCount));
        return MyTaskResults;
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
    /// one, as <see cref="LibraryWithPredictedProteinsFileName"/>. Returns the library to search: the given one, with no
    /// summary, when it names every protein.
    /// </summary>
    private string AddProteinsNotInLibrary(string outputFolder, string taskId, string libraryPath, List<Protein> proteins,
        List<Modification> fixedModifications, List<Modification> variableModifications, out string? summary)
    {
        summary = null;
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
            return libraryPath;
        var libraryIrt = targets.DistinctBy(e => e.FullSequence).ToDictionary(e => e.FullSequence, e => e.RetentionTime);
        string predicted = PredictLibrary(outputFolder, taskId, lacked, fixedModifications, variableModifications, out string predictedSummary,
            "DiaPredictedProteinsNotInLibrary.msl", PredictedProteinsNotice,
            "PredictProteinsNotInLibrary is on, and the proteins the library lacks cannot be predicted: {0}. Turn it off to search the library as given.", libraryIrt);
        string merged = Path.Combine(outputFolder, LibraryWithPredictedProteinsFileName);
        var result = MslMerger.Merge([libraryPath, predicted], merged);
        FinishedWritingFile(merged, new List<string> { taskId });
        summary = $"Library: {Path.GetFileName(libraryPath)}, as given, with the {lacked.Count} protein-database proteins it names no target of predicted " +
            $"and searched with it ({LibraryWithPredictedProteinsFileName}: {result.OutputEntryCount} precursors; {result.DuplicatesSkipped} in both kept as given). " +
            predictedSummary;
        return merged;
    }

    /// <summary>
    /// The notice given before a library is predicted, so the user knows, before the long network step, that one is being
    /// made, that it is complete with targets and decoys, and where it will be.
    /// </summary>
    internal const string PredictedLibraryNotice = "No .msl library was given, so one is predicted from the protein databases, complete with targets and decoys: " +
        "Prosit 2025 spectra and retention times through Koina (network access required; a proteome takes tens of minutes). " +
        "It is written to the output folder as " + PredictedLibraryFileName + ", which later searches can be given as their library.";

    /// <summary>
    /// Predicts a library from the proteins, writes it to the output folder as <see cref="PredictedLibraryFileName"/>, so it
    /// can be searched again, and returns its path. The call blocks for as long as Koina takes (a proteome is tens of
    /// minutes); <paramref name="summary"/> is its results.txt line.
    /// </summary>
    /// <param name="fileName">The library's file name in the output folder.</param>
    /// <param name="notice">The warning given before Koina is asked.</param>
    /// <param name="refusal">The error when the models cannot predict for this search, with {0} for the reason.</param>
    /// <param name="libraryIrt">A given library's targets (full sequence, iRT), whose scale the predicted times are put on.</param>
    private string PredictLibrary(string outputFolder, string taskId, List<Protein> proteins, List<Modification> fixedModifications,
        List<Modification> variableModifications, out string summary, string fileName = PredictedLibraryFileName, string notice = PredictedLibraryNotice,
        string refusal = "No .msl library was given, and one cannot be predicted from the proteins: {0}. Give the search an .msl library.",
        IReadOnlyDictionary<string, double>? libraryIrt = null)
    {
        var (intensity, irt) = PredictionModels?.Invoke() ?? KoinaModels();
        if (PredictionUnsupported(CommonParameters, FileSpecificParameters?.Select(f => f.Parameters.DissociationType) ?? [], Parameters, intensity) is string unpredictable)
            throw new MetaMorpheusException(string.Format(CultureInfo.InvariantCulture, refusal, unpredictable));
        Warn(notice);
        Status($"Predicting a library from {proteins.Count} proteins through Koina (network access required)...", taskId);
        var entries = PredictLibraryEntries(proteins, CommonParameters, Parameters, fixedModifications, variableModifications, intensity, irt, out var result);
        var onto = libraryIrt is null ? null : PutOntoLibraryIrt(entries, libraryIrt, MslPredictedRetentionTimes.FromKoina(irt));
        string path = Path.Combine(outputFolder, fileName);
        MslLibrary.Save(path, entries);
        FinishedWritingFile(path, new List<string> { taskId });
        summary = $"Library: {fileName}, predicted from the protein databases ({proteins.Count} proteins), complete with targets and decoys: " +
            $"{result.TargetPrecursors} target and {result.DecoyPrecursors} {Parameters.LibraryDecoys.ToString().ToLowerInvariant()} decoy precursors; " +
            $"{intensity.ModelName} and {irt.ModelName} at {HTTP.ModelsURL}, NCE {Parameters.LibraryNce}, charges {string.Join(", ", Parameters.LibraryPrecursorCharges)}; " +
            $"{result.NotPredicted} precursors not predicted, {result.NoFragments} with no fragments, {result.DecoysDroppedAsTargetSequences} decoys dropped as target sequences" +
            (onto is null ? "" : $"; their iRT put on the library's scale by a fit to {onto.AnchorCount} of its targets " +
                $"(residual SD {onto.ResidualSd.ToString("F2", CultureInfo.InvariantCulture)} iRT)");
        return path;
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
    /// <param name="fileDissociationTypes">The fragmentation any spectra file sets for itself; one library serves them all.</param>
    internal static string? PredictionUnsupported(CommonParameters commonParameters, IEnumerable<DissociationType> fileDissociationTypes,
        DiaLibrarySearchTaskParameters parameters, FragmentIntensityModel intensityModel)
    {
        if (commonParameters.DigestionParams is not DigestionParams)
            return $"the library is digested with a protease, and this search digests with {commonParameters.DigestionParams.DigestionAgent.Name}";
        var unsupported = fileDissociationTypes.Prepend(commonParameters.DissociationType).Distinct()
            .Where(d => intensityModel.AllowedFragmentationTypes is { } allowed && !allowed.Contains(d.ToString())).ToList();
        if (unsupported.Count > 0)
            return $"{intensityModel.ModelName} predicts {string.Join(" and ", intensityModel.AllowedFragmentationTypes!)} spectra, and this search uses {string.Join(", ", unsupported)}";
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
        List<Modification> fixedModifications, List<Modification> variableModifications, FragmentIntensityModel intensityModel, RetentionTimeModel irtModel,
        out MslLibraryBuildResult result)
    {
        var digestion = (DigestionParams)((DigestionParams)commonParameters.DigestionParams).Clone();
        digestion.MaxLength = Math.Min(digestion.MaxLength, Math.Min(intensityModel.MaxPeptideLength, irtModel.MaxPeptideLength));
        var builder = new MslLibraryBuilder(intensityModel, irtModel)
        {
            DecoyProteins = parameters.LibraryDecoys == DiaLibraryDecoys.Permuted ? targets => PermutedDecoys(targets, digestion) : null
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
    /// <param name="runPath">
    /// The path given to the stand-in spectral matches. The groups pool every run and nothing is read per run, so any run
    /// searched will do; the first is used.
    /// </param>
    private int? WriteProteinGroups(string outputFolder, string taskId, List<(DiaPeptideMatch Peptide, DiaPrecursorMatch Precursor, string Run)> peptides,
        List<Protein> proteins, MslLibrary library, string runPath, List<Modification> fixedModifications, List<Modification> variableModifications)
    {
        Status("Inferring protein groups...", taskId);
        var decoyAccessions = peptides.Where(p => p.Peptide.IsDecoy).ToDictionary(p => p.Peptide.FullSequence,
            p => (IReadOnlyList<string>)(library.GetEntry(p.Precursor.PrecursorIndex, includeFragments: false)?.ProteinAccession ?? "").Split('|', StringSplitOptions.RemoveEmptyEntries));
        // Every entry, seen or not: the groups are fixed by what the library records, before the data
        var libraryProteins = !Parameters.ProteinGroupsFromLibrary ? null : Enumerable.Range(0, library.PrecursorCount)
            .Select(i => library.GetEntry(i, includeFragments: false)!)
            .Select(e => new LibraryPeptideProteins(e.FullSequence, e.IsDecoy, e.ProteinAccession.Split('|', StringSplitOptions.RemoveEmptyEntries))).ToList();
        var inference = DiaProteinInference.Infer(peptides.Select(p => p.Peptide).ToList(), proteins, CommonParameters, runPath,
            fixedModifications, variableModifications, decoyAccessionsOf: libraryProteins is not null ? null : sequence => decoyAccessions.GetValueOrDefault(sequence) is { Count: > 0 } a ? a : null,
            libraryProteins: libraryProteins);
        int targetPeptides = peptides.Count(p => !p.Peptide.IsDecoy);
        if (inference.UnmappedTargets > 0 && libraryProteins is not null)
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
            Warn($"No decoy peptide names a decoy protein in the library (of {peptides.Count(p => p.Peptide.IsDecoy)} decoy peptides scored), so protein q-values would rest on no decoy evidence; " +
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
