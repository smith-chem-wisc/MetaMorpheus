using Chemistry;
using EngineLayer;
using EngineLayer.Indexing;
using MassSpectrometry;
using MzLibUtil;
using Nett;
using Omics;
using Omics.BioPolymer;
using Omics.Digestion;
using Omics.Modifications;
using Omics.SpectrumMatch;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using Readers.SpectralLibrary;
using SpectralAveraging;
using System;
using System.Collections.Concurrent;
using System.Runtime.InteropServices;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Text;
using System.Threading.Tasks;
using EngineLayer.DatabaseLoading;
using EngineLayer.SpectrumMatch;
using UsefulProteomicsDatabases;
using Transcriptomics;
using Transcriptomics.Digestion;
using EngineLayer.Util;
using EngineLayer.DIA;
using Omics.Fragmentation;
using EngineLayer.Deconvolution;
using TaskLayer.Util;

namespace TaskLayer
{
    public enum MyTask
    {
        Search,
        Gptmd,
        Calibrate,
        XLSearch,
        GlycoSearch,
        Average,
        ParallelSearch,
        DiaLibrarySearch
    }

    public abstract class MetaMorpheusTask
    {
        #region Digestion settings that ask for seed peptides

        /// <summary>
        /// Whether these settings make digestion return seeds rather than peptides: SearchModeType None with any terminus, or
        /// Semi with FragmentationTerminus N or C.
        /// </summary>
        /// <remarks>
        /// In mzLib, <c>SearchModeType</c> Full gives fully specific peptides, and Semi with <c>FragmentationTerminus</c> Both
        /// gives semi-specific peptides (since mzLib #1303). The other combinations give seeds: long stretches fixed at one
        /// terminus whose other end the search engine decides afterwards, from the precursor mass. See
        /// <c>DigestionParams.SearchModeType</c> in mzLib for the full table.
        /// </remarks>
        public static bool AsksForSeeds(DigestionParams digestionParams) =>
            digestionParams.SearchModeType == CleavageSpecificity.None
            || (digestionParams.SearchModeType == CleavageSpecificity.Semi && digestionParams.FragmentationTerminus is FragmentationTerminus.N or FragmentationTerminus.C);

        /// <summary>
        /// Whether these settings make digestion return seed oligos rather than oligos: the rnase singleN or singleC,
        /// SearchModeType None with any terminus, or Semi (from SearchModeType or the rnase's own specificity) with a single
        /// terminus.
        /// </summary>
        /// <remarks>
        /// Since mzLib 1.0.592 (#1318) nucleic acid digestion follows <c>SearchModeType</c> as protein digestion does.
        /// With None, <c>RnaDigestionParams</c> swaps the rnase for singleN (terminus N or FivePrime) or singleC and keeps the
        /// named one as <c>SpecificRnase</c>, so the rnase's specificity covers None and a named singleN or singleC alike.
        /// Semi with FivePrime or ThreePrime gives the longest oligo from each cleavage site, fixed at that end. mzLib's
        /// <c>Rnase.GetUnmodifiedOligos</c> takes Semi from SearchModeType or, failing that, from the rnase, so an rnase
        /// defined as semi (rnase_custom.tsv allows it) does the same under SearchModeType Full. Each leaves the other end
        /// to a search engine that decides it from the precursor mass. Semi with Both asks for semi-specific oligos, not
        /// seeds; mzLib 1.0.595 does not digest it for nucleic acids yet, so <see cref="GetSeedDigestionRefusal"/> refuses it
        /// separately.
        /// </remarks>
        public static bool AsksForSeeds(RnaDigestionParams digestionParams) =>
            digestionParams.Rnase.CleavageSpecificity is CleavageSpecificity.SingleN or CleavageSpecificity.SingleC
            || ((digestionParams.SearchModeType == CleavageSpecificity.Semi || digestionParams.Rnase.CleavageSpecificity == CleavageSpecificity.Semi)
                && digestionParams.FragmentationTerminus is FragmentationTerminus.N or FragmentationTerminus.C
                    or FragmentationTerminus.FivePrime or FragmentationTerminus.ThreePrime);

        /// <summary>
        /// Why this task cannot run with its digestion settings, or null when it can. The GUI's Run button and the command
        /// line check it for every task before a run starts; the task itself assumes its settings are valid.
        /// </summary>
        /// <remarks>
        /// Only the non-specific search engine, which a Search task runs for <see cref="SearchType.NonSpecific"/>, can use seeds
        /// (it makes its own N and C passes). Classic and Modern search, Glyco, crosslink, GPTMD and calibration score digestion
        /// products as they are, so given seeds they finish normally and report far fewer, wrong identifications. A spectral
        /// averaging task digests nothing, so its digestion settings are never used and are not checked, as it is already
        /// exempt from needing a protein database. Nucleic acid digestion with Semi and FragmentationTerminus Both is refused
        /// too: mzLib does not digest it for nucleic acids yet, and throws from inside the task.
        /// <para>Each spectra file is digested with what <see cref="GetFileSpecificDigestionParams"/> builds from its
        /// file-specific toml, and for nucleic acids that takes the rnase from the file. So when the spectra files are given,
        /// each file's digestion is checked as well, and the message names the file. A toml that cannot be read is left to the
        /// run, which warns about it and digests that file with the task's settings.</para>
        /// </remarks>
        /// <param name="taskName">The name the user knows the task by, included in the message when given.</param>
        /// <param name="spectraFilePaths">The spectra files the task will run on, whose file-specific tomls are checked.</param>
        public string GetSeedDigestionRefusal(string taskName = null, IReadOnlyList<string> spectraFilePaths = null)
        {
            if (TaskType == MyTask.Average // averaging does not digest, so its digestion settings are never used
                || this is SearchTask { SearchParameters.SearchType: SearchType.NonSpecific } // the non-specific search engine trims seeds
                || CommonParameters == null) // nothing to check
            {
                return null;
            }

            string which = taskName == null ? "This task" : $"Task \"{taskName}\"";
            string refusal = DescribeSeedDigestionRefusal(CommonParameters.DigestionParams, which);
            if (refusal != null || spectraFilePaths == null)
            {
                return refusal;
            }

            foreach (string spectraFilePath in spectraFilePaths)
            {
                string fileSpecificTomlPath = Path.Combine(Directory.GetParent(spectraFilePath).ToString(), Path.GetFileNameWithoutExtension(spectraFilePath)) + ".toml";
                if (!File.Exists(fileSpecificTomlPath))
                {
                    continue;
                }

                IDigestionParams fileDigestion;
                try
                {
                    var fileSpecificParameters = new FileSpecificParameters(Toml.ReadFile(fileSpecificTomlPath, tomlConfig));
                    fileDigestion = GetFileSpecificDigestionParams(CommonParameters, fileSpecificParameters);
                }
                catch (Exception e) when (e is MetaMorpheusException or KeyNotFoundException)
                {
                    continue; // RunTask warns about this toml and digests the file with the task's settings
                }

                refusal = DescribeSeedDigestionRefusal(fileDigestion, $"{which}, with the file-specific parameters of {Path.GetFileName(spectraFilePath)},");
                if (refusal != null)
                {
                    return refusal;
                }
            }
            return null;
        }

        /// <summary>
        /// The refusal for one set of digestion settings, or null when a task that cannot use seeds can run with them.
        /// </summary>
        /// <param name="which">Whose settings these are, as the subject of the message.</param>
        private static string DescribeSeedDigestionRefusal(IDigestionParams digestion, string which)
        {
            if (digestion is RnaDigestionParams rnaDigestionParams)
            {
                Rnase rnase = rnaDigestionParams.Rnase;
                string terminus = $"FragmentationTerminus {rnaDigestionParams.FragmentationTerminus}";
                if (!AsksForSeeds(rnaDigestionParams))
                {
                    // Semi with Both asks for semi-specific oligos, which mzLib's Rnase.GetUnmodifiedOligos throws on
                    bool semi = rnaDigestionParams.SearchModeType == CleavageSpecificity.Semi || rnase.CleavageSpecificity == CleavageSpecificity.Semi;
                    if (!semi || rnaDigestionParams.FragmentationTerminus != FragmentationTerminus.Both)
                    {
                        return null;
                    }
                    string semiSetting = rnaDigestionParams.SearchModeType == CleavageSpecificity.Semi
                        ? $"has SearchModeType Semi with {terminus}"
                        : $"uses the semi-specific rnase {rnase.Name} with {terminus}";
                    return $"Cannot proceed. {which} {semiSetting}, and semi-specific digestion is not yet supported for nucleic acids. " +
                           "Choose a fully specific rnase with SearchModeType Full.";
                }

                // Name what AsksForSeeds decided on. Rnase, not SpecificRnase: a task file saved before mzLib 1.0.592 has no
                // SpecificRnase, so it reads back as top-down there while Rnase is singleN or singleC.
                string setting = rnase.CleavageSpecificity is CleavageSpecificity.SingleN or CleavageSpecificity.SingleC
                    ? rnaDigestionParams.SearchModeType == CleavageSpecificity.None
                        ? "has SearchModeType None (non-specific)"
                        : $"uses the rnase {rnase.Name}"
                    : rnaDigestionParams.SearchModeType == CleavageSpecificity.Semi
                        ? $"has SearchModeType Semi with {terminus}"
                        : $"uses the semi-specific rnase {rnase.Name} with {terminus}";
                return $"Cannot proceed. {which} {setting}, which gives seed oligos that only a non-specific search could use, " +
                       "and non-specific search is not yet implemented for nucleic acids. Choose a fully specific rnase with SearchModeType Full.";
            }

            if (digestion is not DigestionParams digestionParams || !AsksForSeeds(digestionParams))
            {
                return null;
            }

            return digestionParams.SearchModeType == CleavageSpecificity.None
                ? $"Cannot proceed. {which} has SearchModeType None (non-specific), which gives seed peptides that only the non-specific search can use. " +
                  "Use a Search task with the non-specific search type, or choose fully or semi-specific digestion."
                : $"Cannot proceed. {which} has SearchModeType Semi with FragmentationTerminus {digestionParams.FragmentationTerminus}, which gives seed peptides that only the non-specific search can use. " +
                  "For semi-specific peptides, set FragmentationTerminus Both.";
        }

        #endregion

        #region Settings files that name a protease mzLib no longer ships

        /// <summary>
        /// Semi-specific proteases mzLib used to ship, with the cleavage motifs each had. mzLib #1005 (February 2026) removed
        /// "semi-trypsin", the only one, because a semi-specific search is asked for with <c>SearchModeType = Semi</c> on
        /// the fully specific protease. Settings files written before that still name it, including the O-Pair Search
        /// paper's glyco settings.
        /// </summary>
        private static readonly (string Name, string Motifs)[] RemovedSemiSpecificProteases =
        {
            ("semi-trypsin", "K|,R|"),
        };

        /// <summary>
        /// Reads protein digestion parameters from a settings file with the normal reader. A file that names a removed
        /// semi-specific protease (see <see cref="RemovedSemiSpecificProteases"/>) first has that name replaced, in the parsed
        /// table, by the shipped fully specific protease with the same cleavage motifs, and its search mode made
        /// semi-specific; the user is warned. Every other file is read exactly as before.
        /// </summary>
        /// <remarks>
        /// <para><b>Why a translation is still needed.</b> mzLib 1.0.591 has no "semi-trypsin", so the Protease converter
        /// throws for these files. What mzLib #1303 changed is that trypsin with <c>SearchModeType = Semi</c> and
        /// FragmentationTerminus Both now digests into the semi-specific peptides "semi-trypsin" meant, so the translation
        /// below is exact. A name change alone is not enough: the file says <c>SearchModeType = Full</c>, because its
        /// semi-specificity came from the protease.</para>
        /// <para><b>Search mode.</b> Full (or missing) becomes Semi. The FragmentationTerminus is kept; in glyco, crosslink and
        /// classic settings it is Both. A file that already said Semi or None is a non-specific search asking for seeds,
        /// with the removed name in SpecificProtease only, so its search mode and terminus are kept as they are.</para>
        /// <para><b>Replacement.</b> Found by motif, not by name, because the name of the no-proline-rule trypsin is itself
        /// changing (mzLib #1186). A protease the user has defined under the old name is in the dictionary and is used as
        /// defined; nothing is translated.</para>
        /// </remarks>
        private static DigestionParams ReadProteinDigestionParams(TomlTable table)
        {
            string ReadString(string key) => table.ContainsKey(key) ? table.Get<string>(key) : null;
            void SetString(string key, string value)
            {
                if (table.ContainsKey(key))
                    table.Update(key, value);
                else
                    table.Add(key, value);
            }

            string protease = ReadString(nameof(DigestionParams.Protease));
            string specificProtease = ReadString(nameof(DigestionParams.SpecificProtease));

            // For a non-specific search the file's Protease is singleN or singleC and the removed name is in SpecificProtease.
            string removedName = protease;
            Protease replacement = FindReplacementForRemovedProtease(protease);
            if (replacement == null)
            {
                removedName = specificProtease;
                replacement = FindReplacementForRemovedProtease(specificProtease);
            }
            if (replacement == null)
            {
                return table.Get<DigestionParams>(); // unchanged behaviour, including the exception for an unknown protease
            }

            if (protease == removedName)
            {
                SetString(nameof(DigestionParams.Protease), replacement.Name);
                SetString(nameof(DigestionParams.SpecificProtease), replacement.Name);
                string searchModeType = ReadString(nameof(DigestionParams.SearchModeType));
                if (searchModeType == null || searchModeType == nameof(CleavageSpecificity.Full))
                {
                    SetString(nameof(DigestionParams.SearchModeType), nameof(CleavageSpecificity.Semi));
                }
            }
            else
            {
                SetString(nameof(DigestionParams.SpecificProtease), replacement.Name);
            }

            var digestionParams = table.Get<DigestionParams>();
            Warn($"These settings name the protease \"{removedName}\", which is no longer available. They were read as \"{replacement.Name}\" " +
                 $"with SearchModeType {digestionParams.SearchModeType} and FragmentationTerminus {digestionParams.FragmentationTerminus}, which digests the same peptides. " +
                 "Save the task to update its settings.");
            return digestionParams;
        }

        /// <summary>
        /// The fully specific protease that, with <c>SearchModeType = Semi</c>, replaces a semi-specific protease mzLib no longer
        /// ships (see <see cref="RemovedSemiSpecificProteases"/>). Null for every other name, including a removed name the user
        /// has defined as a protease of their own.
        /// </summary>
        internal static Protease FindReplacementForRemovedProtease(string name)
        {
            var removed = RemovedSemiSpecificProteases.FirstOrDefault(r => r.Name == name);
            return removed.Name == null || ProteaseDictionary.Dictionary.ContainsKey(removed.Name)
                ? null
                : FindShippedFullySpecificProtease(removed.Motifs);
        }

        /// <summary>
        /// The shipped fully specific protease that cleaves exactly like the removed one, or null if there is none.
        /// </summary>
        /// <remarks>
        /// A candidate matches on its cleavage motifs and on its cleavage modification. The removed proteases modified
        /// nothing when they cleaved, so a protease that carries a modification is a different digestion even with the same
        /// motifs: it would add that modification at every terminus it cuts. The modification has to be part of the
        /// comparison because the candidates are every protease in the dictionary, including the user's own custom ones, and
        /// the tie-break is ordinal by name, which puts every capitalised name ahead of "trypsin".
        /// </remarks>
        private static Protease FindShippedFullySpecificProtease(string motifs)
        {
            static string Signature(IEnumerable<DigestionMotif> m, Modification cleavageMod) => string.Join(";", m
                .Select(x => $"{x.InducingCleavage}|{x.PreventingCleavage}|{x.CutIndex}|{x.ExcludeFromWildcard}")
                .OrderBy(s => s, StringComparer.Ordinal)) + "#" + cleavageMod?.IdWithMotif;

            string wanted = Signature(DigestionMotif.ParseDigestionMotifsFromString(motifs), null);
            return ProteaseDictionary.Dictionary.Values
                .Where(p => p.CleavageSpecificity == CleavageSpecificity.Full && Signature(p.DigestionMotifs, p.CleavageMod) == wanted)
                .OrderBy(p => p.Name, StringComparer.Ordinal)
                .FirstOrDefault();
        }

        // Blank means "use the mzLib default", but unreadable text must not silently become the default chemistry.
        private static ChemicalFormula ParseTerminalCap(string value)
        {
            ChemicalFormula cap = CommonParameters.TryParseFormula(value);
            if (cap == null && !string.IsNullOrWhiteSpace(value))
                throw new MetaMorpheusException($"Invalid RNA terminal cap '{value}'. Expected a chemical formula.");
            return cap;
        }

        private static DoubleRange ParseRetentionTimeRange(string value)
        {
            string[] bounds = value.Trim().Trim('[', ']').Split(';');
            if (bounds.Length != 2)
                throw new MetaMorpheusException($"Invalid retention time range '{value}'. Expected 'minimum;maximum'.");

            bool minimumParsed = double.TryParse(bounds[0].Trim(), NumberStyles.Float, CultureInfo.InvariantCulture, out double minimum);
            bool maximumIsMaxValue = bounds[1].Trim().Equals("MaxValue", StringComparison.OrdinalIgnoreCase);
            double maximum = 0;
            bool maximumParsed = maximumIsMaxValue
                || double.TryParse(bounds[1].Trim(), NumberStyles.Float, CultureInfo.InvariantCulture, out maximum);
            if (maximumIsMaxValue)
            {
                maximum = double.MaxValue;
            }

            if (!minimumParsed || !maximumParsed || !double.IsFinite(minimum) || !double.IsFinite(maximum)
                || minimum < 0 || maximum < 0 || maximum < minimum)
            {
                throw new MetaMorpheusException($"Invalid retention time range '{value}'. Expected 'minimum;maximum'.");
            }

            return new DoubleRange(minimum, maximum);
        }

        #endregion

        // The settings every task-TOML read uses. A file written before FilterThreshold existed names its filter and
        // threshold through the old QValueThreshold/PepQValueThreshold keys; OnTargetPropertyNotFound maps them onto the
        // resolved properties as the task is bound, so functional code and CommonParameters carry no legacy awareness.
        public static readonly TomlSettings tomlConfig = TomlSettings.Create(cfg => cfg
            .ConfigureType<Tolerance>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .FromToml(tmlString => Tolerance.ParseToleranceString(tmlString.Value))))
            .ConfigureType<PpmTolerance>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => custom.ToString())))
            .ConfigureType<AbsoluteTolerance>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => custom.ToString())))
            .ConfigureType<DoubleRange>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(range => range.Maximum == double.MaxValue
                        ? $"{range.Minimum.ToString("R", CultureInfo.InvariantCulture)};MaxValue"
                        : $"{range.Minimum.ToString("R", CultureInfo.InvariantCulture)};{range.Maximum.ToString("R", CultureInfo.InvariantCulture)}")
                    .FromToml(tomlString => ParseRetentionTimeRange(tomlString.Value))))
            .ConfigureType<List<string>>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => string.Join("\t", custom))
                    .FromToml(tmlString => GetModsTypesFromString(tmlString.Value))))
            .ConfigureType<List<(string, string)>>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => string.Join("\t\t", custom.Select(b => b.Item1 + "\t" + b.Item2)))
                    .FromToml(tmlString => GetModsFromString(tmlString.Value))))
            .ConfigureType<SpectraFileAveragingType>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => custom.ToString())
                    .FromToml(tmlString =>
                        tmlString.Value == "AverageDdaScansWithOverlap"
                            ? SpectraFileAveragingType.AverageDdaScans
                            : Enum.Parse<SpectraFileAveragingType>(tmlString.Value))))
            .ConfigureType<IDigestionParams>(type => type
                .WithConversionFor<TomlTable>(c => c
                    .FromToml(tmlTable =>
                        tmlTable.ContainsKey("Protease")
                            ? ReadProteinDigestionParams(tmlTable)
                            : tmlTable.Get<RnaDigestionParams>())))
            // Protease, Rnase, DigestionParams and RnaDigestionParams. Defined in EngineLayer, because the index
            // cache key writes digestion parameters with the same configuration; see DigestionTomlSettings.
            .ConfigureDigestionTypes()
            // RNA terminal caps
            .ConfigureType<ChemicalFormula>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(formula => formula.Formula)
                    .FromToml(tmlString => ParseTerminalCap(tmlString.Value))))
            // Switch on DeconvolutionParameters
            .ConfigureType<DeconvolutionParameters>(type => type
                .WithConversionFor<TomlTable>(c => c
                    .FromToml(tmlTable => tmlTable.Get<string>("DeconvolutionType") switch
                    {
                        "ClassicDeconvolution" => tmlTable.Get<ClassicDeconvolutionParameters>(),
                        "IsoDecDeconvolution" => tmlTable.Get<IsoDecDeconvolutionParameters>(),
                        "Multiple" => tmlTable.Get<MultipleDeconParameters>(),
                        "FromFile" => tmlTable.ContainsKey("FeatureFileMap")
                            ? tmlTable.Get<FeatureMappedFromFileDeconvolutionParameters>()
                            : tmlTable.Get<FromFileDeconvolutionParameters>(),
                        _ => throw new MetaMorpheusException($"Toml Parsing Failure - Unknown Deconvolution Type: {tmlTable.Get<string>("DeconvolutionType")}")
                    })))
            // Ignore all properties that are not user settable, instantiate with defaults. If the toml differs, defaults will be overridden. 
            .ConfigureType<ClassicDeconvolutionParameters>(type => type
                .CreateInstance(() => new ClassicDeconvolutionParameters(1, 20, 4, 3)))
            .ConfigureType<IsoDecDeconvolutionParameters>(type => type
                .CreateInstance(() => new IsoDecDeconvolutionParameters())
                .IgnoreProperty(p => p.Verbose)
                .IgnoreProperty(p => p.PeakWindow)
                .IgnoreProperty(p => p.PeakThreshold)
                .IgnoreProperty(p => p.MinPeaks)
                .IgnoreProperty(p => p.PlusOneIntWindow)
                .IgnoreProperty(p => p.MinScoreDiff)
                .IgnoreProperty(p => p.IsoLength)
                .IgnoreProperty(p => p.MassDiffC)
                .IgnoreProperty(p => p.MinusOneAreasZero)
                .IgnoreProperty(p => p.IsotopeThreshold)
                .IgnoreProperty(p => p.ZScoreThreshold))
            .ConfigureType<MultipleDeconParameters>(type => type
                .CreateInstance(() => new MultipleDeconParameters(
                    [new ClassicDeconvolutionParameters(1, 20, 4, 3)],
                    1,
                    20,
                    Polarity.Positive,
                    new Averagine(),
                    1.0033548381)))
            .ConfigureType<FromFileDeconvolutionParameters>(type => type
                .CreateInstance(() => new FromFileDeconvolutionParameters(string.Empty, 1, 20))
                .IgnoreProperty(p => p.Features))
            .ConfigureType<FeatureMappedFromFileDeconvolutionParameters>(type => type
                .CreateInstance(() => new FeatureMappedFromFileDeconvolutionParameters()))
            .ConfigureType<SearchFeatureFileMap>(type => type
                .WithConversionFor<TomlTable>(convert => convert
                    .FromToml(table => SearchFeatureFileMap.FromString(Toml.WriteString(table)))))

            // Convert average residue models to simple strings instead of tables, Nett makes all objects tables by default
            // The base class AverageResidue is used for Toml Reading. The derived classes are used for toml writing. 
            .ConfigureType<AverageResidue>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .FromToml(tmlString =>
                        tmlString.Value switch
                        {
                            "Averagine" => new Averagine(),
                            "OxyriboAveragine" => new OxyriboAveragine(),
                            _ => throw new MetaMorpheusException($"Toml Parsing Failure - Unknown AverageResidueModel: {tmlString.Value}")
                        }
                    )))
            .ConfigureType<Averagine>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => custom.GetType().Name)))
            .ConfigureType<OxyriboAveragine>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => custom.GetType().Name)))
            .ConfigureType<List<IGptmdFilter>>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(filters => string.Join("\t", filters.Select(f => f.GetType().Name)))
                    .FromToml(tmlString => tmlString.Value
                        .Split('\t', StringSplitOptions.RemoveEmptyEntries)
                        .Select(typeName =>
                            // Find the type in the current AppDomain by name
                            AppDomain.CurrentDomain.GetAssemblies()
                                .SelectMany(a => a.GetTypes())
                                .FirstOrDefault(t => t.Name == typeName && typeof(IGptmdFilter).IsAssignableFrom(t))
                        )
                        .Where(t => t != null)
                        .Select(t => Activator.CreateInstance(t) as IGptmdFilter)
                        .Where(f => f != null)
                        .ToList()
                    )
                )
            )
            .ConfigureType<List<MIonLoss>>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(custom => string.Join("\t", custom.Select(f => f.Annotation)))
                    .FromToml(tmlString => tmlString.Value
                        .Split('\t', StringSplitOptions.RemoveEmptyEntries)
                        .Select(typeName => MIonLoss.AllMIonLosses.GetValueOrDefault(typeName, null))
                        .Where(t => t != null)
                        .ToList()
                    )
                )
            )
            .ConfigureType<IFragmentationParams>(type => type
                .WithConversionFor<TomlTable>(c => c
                    .FromToml(tmlTable =>
                        tmlTable.ContainsKey("ModificationsCanSuppressBaseLossIons")
                            ? tmlTable.Get<RnaFragmentationParams>()
                            : tmlTable.Get<FragmentationParams>())))
            .ConfigureType<RnaFragmentationParams>(type => type
                .CreateInstance(() => RnaFragmentationParams.Default))
            .ConfigureType<FragmentationParams>(type => type
                .CreateInstance(() => new()))
            .ConfigureType<List<DbForTask>>(type => type
                .WithConversionFor<TomlString>(convert => convert
                    .ToToml(dbs => string.Join("\t", dbs.Select(db => db.FilePath)))
                    .FromToml(tmlString => tmlString.Value
                        .Split('\t', StringSplitOptions.RemoveEmptyEntries)
                        .Select(filePath => new DbForTask(filePath, false))
                        .ToList())))
            .ConfigurePropertyMapping(mapping => mapping
                .OnTargetPropertyNotFound(ResolveLegacyCommonParametersKey))
        );

        /// <summary>
        /// Resolves the released legacy filter keys while Nett binds CommonParameters. Threshold keys select the filter
        /// when present. In the pre-#2285 files, PepQValueOutputFilter was 1.0 and marked the old notch-at-0.01 behavior;
        /// in transitional files it copied the active PEP threshold, so that key is ignored when below 1.0.
        /// </summary>
        private static void ResolveLegacyCommonParametersKey(string[] path, object target, TomlObject node)
        {
            if (target is not CommonParameters commonParameters || path.Length == 0 || node is not TomlFloat value)
            {
                return;
            }

            string key = path[^1];
            FilterType? filter = null;
            double threshold = value.Value;
            if (threshold < 1)
            {
                filter = key switch
                {
                    "QValueThreshold" => FilterType.QValueNotch,
                    "PepQValueThreshold" => FilterType.PepQValue,
                    _ => null
                };
            }
            else if (key == "PepQValueOutputFilter")
            {
                filter = FilterType.QValueNotch;
                threshold = CommonParameters.DefaultFilterThreshold;
            }

            if (filter is FilterType resolved)
            {
                typeof(CommonParameters).GetProperty(nameof(CommonParameters.IdentificationFilter))!.SetValue(commonParameters, resolved);
                typeof(CommonParameters).GetProperty(nameof(CommonParameters.FilterThreshold))!.SetValue(commonParameters, threshold);
            }
        }

       

        protected readonly StringBuilder ProseCreatedWhileRunning = new StringBuilder();

        [TomlIgnore]
        public virtual string OutputFolder { get; private set; }

        /// <summary>
        /// The spectra files the whole run started from, before a Calibrate or Average task replaced them with
        /// -calib / -averaged derivatives. Set by <see cref="EverythingRunnerEngine"/>; null when a task is run on
        /// its own, in which case the files it is given are the acquired ones. An SDRF names these in
        /// comment[data file] and the file the search read in comment[searched data file] (sdrf D46).
        /// </summary>
        [TomlIgnore]
        public List<string> AcquiredSpectraFiles { get; set; }

        /// <summary>
        /// For each file an Average task (DDA averaging) wrote earlier in the run, the file it was averaged from, keyed by
        /// full path, case-insensitively. Set by <see cref="EverythingRunnerEngine"/>, as <see cref="AcquiredSpectraFiles"/>
        /// is; empty when no averaged file is among the files this task is given, and null when a task is run on its own.
        /// A search reads it to quantify averaged files from their un-averaged spectra
        /// (<see cref="SearchParameters.QuantifyUnaveragedSpectra"/>).
        /// </summary>
        [TomlIgnore]
        public IReadOnlyDictionary<string, string> UnaveragedSpectraFiles { get; set; }

        /// <summary>
        /// The SDRF beside the run's spectra files, for this run only. Set by <see cref="EverythingRunnerEngine"/>, as
        /// <see cref="AcquiredSpectraFiles"/> is, and never written to the task file, so the task's own settings stay as the
        /// user saved them. A search reads it as its input SDRF unless the task names its own, and writes its own SDRF
        /// (<see cref="SdrfForRun"/>). Null when the run has none, or when a task is run on its own.
        /// </summary>
        [TomlIgnore]
        public SdrfForRun RunSdrf { get; set; }

        protected MyTaskResults MyTaskResults;

        protected MetaMorpheusTask(MyTask taskType)
        {
            this.TaskType = taskType;
        }

        public static event EventHandler<SingleTaskEventArgs> FinishedSingleTaskHandler;

        public static event EventHandler<SingleFileEventArgs> FinishedWritingFileHandler;

        public static event EventHandler<SingleTaskEventArgs> StartingSingleTaskHander;

        public static event EventHandler<StringEventArgs> StartingDataFileHandler;

        public static event EventHandler<StringEventArgs> FinishedDataFileHandler;

        public static event EventHandler<StringEventArgs> OutLabelStatusHandler;

        public static event EventHandler<StringEventArgs> WarnHandler;

        public static event EventHandler<StringEventArgs> LogHandler;

        public static event EventHandler<StringEventArgs> NewCollectionHandler;

        public static event EventHandler<ProgressEventArgs> OutProgressHandler;

        public MyTask TaskType { get; set; }

        public CommonParameters CommonParameters { get; set; }
        public List<(string FileName, CommonParameters Parameters)> FileSpecificParameters { get; set; }

        #region Deconvolution

        public static List<Ms2ScanWithSpecificMass>[] _GetMs2Scans(MsDataFile myMSDataFile, string fullFilePath, CommonParameters commonParameters)
        {
            var msNScans = myMSDataFile.GetAllScansList().Where(x => x.MsnOrder > 1 && commonParameters.RetentionTimeRange.Contains(x.RetentionTime)).ToArray();
            var ms2Scans = msNScans.Where(p => p.MsnOrder == 2).ToArray();
            var ms3Scans = msNScans.Where(p => p.MsnOrder == 3).ToArray();
            List<Ms2ScanWithSpecificMass>[] scansWithPrecursors = new List<Ms2ScanWithSpecificMass>[ms2Scans.Length];

            if (!ms2Scans.Any())
            {
                return scansWithPrecursors;
            }

            // Tallied across threads and reported once per file below; a damaged raw file can have thousands of these.
            int emptyPrecursorScanCount = 0;
            int unrefinablePrecursorScanCount = 0;
            string firstUnrefinableReason = null;

            Parallel.ForEach(Partitioner.Create(0, ms2Scans.Length), new ParallelOptions { MaxDegreeOfParallelism = commonParameters.MaxThreadsToUsePerFile },
                (partitionRange, loopState) =>
                {
                    var precursorSet = new PrecursorSet(commonParameters.DeconvolutionMassTolerance);

                    for (int i = partitionRange.Item1; i < partitionRange.Item2; i++)
                    {
                        if (GlobalVariables.StopLoops) { break; }

                        precursorSet.Clear();
                        MsDataScan ms2scan = ms2Scans[i];

                        if (ms2scan.OneBasedPrecursorScanNumber.HasValue)
                        {
                            MsDataScan precursorSpectrum = myMSDataFile.GetOneBasedScan(ms2scan.OneBasedPrecursorScanNumber.Value);

                            if (precursorSpectrum is null)
                                goto PrecursorFromScanHeader;

                            // A precursor MS1 that exists but holds no peaks (e.g. zero-filled by a damaged file
                            // transfer) has nothing to refine or deconvolute, so treat it like a missing one and
                            // fall back on the scan header rather than letting mzLib throw.
                            if (precursorSpectrum.MassSpectrum.Size == 0)
                            {
                                System.Threading.Interlocked.Increment(ref emptyPrecursorScanCount);
                                goto PrecursorFromScanHeader;
                            }

                            try
                            {
                                ms2scan.RefineSelectedMzAndIntensity(precursorSpectrum.MassSpectrum);
                            }
                            catch (MzLibException ex)
                            {
                                // Drop this scan, but leave an empty entry: callers read every slot and a null one
                                // used to crash the whole task.
                                System.Threading.Interlocked.Increment(ref unrefinablePrecursorScanCount);
                                System.Threading.Interlocked.CompareExchange(ref firstUnrefinableReason,
                                    "MS2 scan #" + ms2scan.OneBasedScanNumber + ": " + ex.Message, null);
                                scansWithPrecursors[i] = new List<Ms2ScanWithSpecificMass>();
                                continue;
                            }

                            if (ms2scan.SelectedIonMonoisotopicGuessMz.HasValue)
                            {
                                ms2scan.ComputeMonoisotopicPeakIntensity(precursorSpectrum.MassSpectrum);
                            }

                            if (commonParameters.DoPrecursorDeconvolution)
                            {
                                foreach (IsotopicEnvelope envelope in ms2scan.GetIsolatedMassesAndCharges(
                                    precursorSpectrum, commonParameters.PrecursorDeconvolutionParameters))
                                {
                                    double? intensity = null;
                                    if (commonParameters.UseMostAbundantPrecursorIntensity)
                                        intensity = envelope.Peaks.Max(p => p.intensity);

                                    var fractionalIntensity = envelope.TotalIntensity /
                                          precursorSpectrum.MassSpectrum.YArray
                                          [
                                              precursorSpectrum.MassSpectrum.GetClosestPeakIndex(ms2scan.IsolationRange.Minimum)
                                              ..
                                              precursorSpectrum.MassSpectrum.GetClosestPeakIndex(ms2scan.IsolationRange.Maximum)
                                          ].Sum();

                                    // Method-agnostic envelope-quality score from mzLib (idempotent: caches on the
                                    // envelope, so re-asking the same envelope is cheap).
                                    double genericScore = envelope.GetOrComputeGenericScore(
                                        commonParameters.PrecursorDeconvolutionParameters);

                                    precursorSet.Add(new Precursor(envelope, intensity, fractionalIntensity)
                                    {
                                        DeconvolutionScore = genericScore
                                    });
                                }
                            }
                        }

                         // If using precursor info from scan header and scan header has charge state.
                         // MsAlign uses this conditional to construct its precursors. 
                        PrecursorFromScanHeader:
                        if (commonParameters.UseProvidedPrecursorInfo && ms2scan.SelectedIonChargeStateGuess.HasValue && ms2scan.SelectedIonChargeStateGuess != 0) 
                        {
                            int precursorCharge = ms2scan.SelectedIonChargeStateGuess.Value;
                            double precursorIntensity = ms2scan.SelectedIonMonoisotopicGuessIntensity ?? ms2scan.SelectedIonIntensity ?? 1.0;
                            double precursorMz = ms2scan.SelectedIonMonoisotopicGuessMz ?? ms2scan.SelectedIonMZ.Value;

                            precursorSet.Add(new Precursor(precursorMz, precursorCharge, precursorIntensity, 1, null));
                        }

                        scansWithPrecursors[i] = new List<Ms2ScanWithSpecificMass>();
                        IsotopicEnvelope[] neutralExperimentalFragments = null;

                        if (commonParameters.DissociationType != DissociationType.LowCID)
                        {
                            neutralExperimentalFragments = Ms2ScanWithSpecificMass.GetNeutralExperimentalFragments(ms2scan, commonParameters);
                        }

                        // get child scans
                        List<MsDataScan> ms2ChildScans = null;
                        List<MsDataScan> ms3ChildScans = null;
                        if (commonParameters.MS2ChildScanDissociationType != DissociationType.Unknown 
                            || commonParameters.MS3ChildScanDissociationType != DissociationType.Unknown)
                        {
                            ms3ChildScans = ms3Scans.Where(p => p.OneBasedPrecursorScanNumber == ms2scan.OneBasedScanNumber).ToList();

                            ms2ChildScans = ms2Scans.Where(p => p.OneBasedPrecursorScanNumber == ms2scan.OneBasedScanNumber ||
                            (p.OneBasedPrecursorScanNumber == ms2scan.OneBasedPrecursorScanNumber
                                && p.OneBasedScanNumber > ms2scan.OneBasedScanNumber
                                && Math.Abs(p.IsolationMz.Value - ms2scan.IsolationMz.Value) < 0.01)).ToList();
                        }

                        foreach (var precursor in precursorSet)
                        {
                            // The most-abundant (tallest) isotopologue mass of the deconvoluted envelope. Recorded
                            // for every search, alongside the monoisotopic mass, because it is an observation and
                            // not a search decision — the MassDiffAcceptor decides which of the two a search
                            // matches on. Null when there is no envelope, or when the envelope reports no
                            // most-abundant peak (the -1 sentinel, e.g. a neutral mass read from a pre-deconvoluted
                            // file). (Isotopically unresolved high-mass species, which would instead be matched on
                            // the average/centroid mass, are future work.)
                            double? precursorMostAbundantMass = precursor.Envelope?.MostAbundantObservedNeutralMass > 0
                                ? precursor.Envelope.MostAbundantObservedNeutralMass
                                : null;

                            // assign precursor for this MS2 scan
                            var scan = new Ms2ScanWithSpecificMass(ms2scan, precursor.MonoisotopicPeakMz,
                                precursor.Charge, fullFilePath, commonParameters, neutralExperimentalFragments,
                                precursor.Intensity, precursor.EnvelopePeakCount, precursor.FractionalIntensity,
                                precursorMostAbundantMass: precursorMostAbundantMass,
                                precursorDeconvolutionScore: precursor.DeconvolutionScore);

                            // assign precursors for MS2 child scans
                            if (ms2ChildScans != null)
                            {
                                foreach (var ms2ChildScan in ms2ChildScans)
                                {
                                    IsotopicEnvelope[] childNeutralExperimentalFragments = null;

                                    if (commonParameters.MS2ChildScanDissociationType != DissociationType.LowCID)
                                    {
                                        childNeutralExperimentalFragments = Ms2ScanWithSpecificMass.GetNeutralExperimentalFragments(ms2ChildScan, commonParameters);
                                    }
                                    var theChildScan = new Ms2ScanWithSpecificMass(ms2ChildScan, precursor.MonoisotopicPeakMz,
                                        precursor.Charge, fullFilePath, commonParameters, childNeutralExperimentalFragments,
                                        precursor.Intensity, precursor.EnvelopePeakCount, precursor.FractionalIntensity,
                                        precursorMostAbundantMass: precursorMostAbundantMass);
                                    scan.ChildScans.Add(theChildScan);
                                }
                            }

                            // assign precursors for MS3 child scans
                            if (ms3ChildScans != null)
                            {
                                foreach (var ms3ChildScan in ms3ChildScans)
                                {
                                    int precursorCharge = 1;
                                    double precursorMz = 0;

                                    if (ms3ChildScan.SelectedIonMonoisotopicGuessMz.HasValue)
                                    {
                                        precursorMz = ms3ChildScan.SelectedIonMonoisotopicGuessMz.Value;
                                    }
                                    else if (ms3ChildScan.SelectedIonMZ.HasValue)
                                    {
                                        precursorMz = ms3ChildScan.SelectedIonMZ.Value;
                                    }

                                    if (ms3ChildScan.SelectedIonChargeStateGuess.HasValue)
                                    {
                                        precursorCharge = ms3ChildScan.SelectedIonChargeStateGuess.Value;
                                    }

                                    IsotopicEnvelope[] childNeutralExperimentalFragments = null;

                                    if (commonParameters.MS3ChildScanDissociationType != DissociationType.LowCID)
                                    {
                                        childNeutralExperimentalFragments = Ms2ScanWithSpecificMass.GetNeutralExperimentalFragments(ms3ChildScan, commonParameters);
                                    }
                                    var theChildScan = new Ms2ScanWithSpecificMass(ms3ChildScan, precursorMz,
                                        precursorCharge, fullFilePath, commonParameters, childNeutralExperimentalFragments);

                                    scan.ChildScans.Add(theChildScan);
                                }
                            }

                            scansWithPrecursors[i].Add(scan);
                        }
                    }
                });

            string fileName = Path.GetFileName(fullFilePath);
            if (emptyPrecursorScanCount > 0)
            {
                Warn(fileName + ": " + emptyPrecursorScanCount + " MS2 scan(s) have a precursor MS1 scan with no peaks; " +
                    (commonParameters.UseProvidedPrecursorInfo
                        ? "their precursor was taken from the scan header where it had a charge state, otherwise they were skipped."
                        : "they were skipped because the scan-header precursor is not in use.") +
                    " The spectra file may be damaged.");
            }
            if (unrefinablePrecursorScanCount > 0)
            {
                Warn(fileName + ": " + unrefinablePrecursorScanCount + " MS2 scan(s) were skipped because their precursor ion could not be determined (first: " + firstUnrefinableReason + ").");
            }

            return scansWithPrecursors;
        }

        public static IEnumerable<Ms2ScanWithSpecificMass> GetMs2Scans(MsDataFile myMSDataFile, string fullFilePath, CommonParameters commonParameters)
        {
            if (commonParameters.DIAparameters != null)
            {
                IEnumerable<Ms2ScanWithSpecificMass> pseudoMs2Scans;
                switch (commonParameters.DIAparameters.AanalysisType)
                {
                    case DIAanalysisType.DIA:
                        var diaEngine = new DIAEngine(myMSDataFile, commonParameters);
                        pseudoMs2Scans = diaEngine.GetPseudoMs2Scans();
                        break;
                    case DIAanalysisType.ISD:
                        var isdEngine = new ISDEngine(myMSDataFile, commonParameters);
                        pseudoMs2Scans = isdEngine.GetPseudoMs2Scans();
                        break;
                    default:
                        throw new NotImplementedException("DIA analysis type not implemented.");
                }

                // TODO: Move the retention time filtering to the inside of the engines. Currently, we do all the work then throw away the scans outside of the retention time range. This is inefficient, but it is a quick fix to get the retention time filtering working for DIA and ISD by someone who knows what is going on there. 
                return pseudoMs2Scans.Where(scan => commonParameters.RetentionTimeRange.Contains(scan.RetentionTime));
            }
            var scansWithPrecursors = _GetMs2Scans(myMSDataFile, fullFilePath, commonParameters);

            if (scansWithPrecursors.Length == 0)
            {
                return new List<Ms2ScanWithSpecificMass>();
            }

            // A slot is left null when the scan loop is stopped part-way (GlobalVariables.StopLoops); skip those.
            var childScanNumbers = new HashSet<int>(scansWithPrecursors.Where(p => p != null).SelectMany(p => p.SelectMany(v => v.ChildScans.Select(x => x.OneBasedScanNumber))));
            var parentScans = scansWithPrecursors.Where(p => p != null && p.Any() && !childScanNumbers.Contains(p.First().OneBasedScanNumber))
                .SelectMany(v => v)
                .OrderBy(p => p.OneBasedScanNumber)
                .ToArray();

            // XCorr pre-processing for low-res data. this is here because the parent/child scans may have different
            // resolutions, so this pre-processing must take place after the parent/child scans have been determined
            if (commonParameters.DissociationType == DissociationType.LowCID || commonParameters.MS2ChildScanDissociationType == DissociationType.LowCID || commonParameters.MS3ChildScanDissociationType == DissociationType.LowCID)
            {
                Parallel.ForEach(Partitioner.Create(0, parentScans.Length), new ParallelOptions { MaxDegreeOfParallelism = commonParameters.MaxThreadsToUsePerFile },
                    (partitionRange, loopState) =>
                    {
                        for (int i = partitionRange.Item1; i < partitionRange.Item2; i++)
                        {
                            if (GlobalVariables.StopLoops) { break; }

                            var parentScan = parentScans[i];

                            if (commonParameters.DissociationType == DissociationType.LowCID)
                            {
                                lock (parentScan.TheScan)
                                {
                                    if (!parentScan.TheScan.MassSpectrum.XcorrProcessed)
                                    {
                                        parentScan.TheScan.MassSpectrum.XCorrPrePreprocessing(0, 1969, parentScan.TheScan.IsolationMz.Value);
                                    }

                                    // Chimeric precursors share one spectrum but each carries its own
                                    // metadata, so every wrapper has to re-read the count, not just the
                                    // one that happened to do the pre-processing. Inside the lock so the
                                    // count never comes from a half-rewritten spectrum.
                                    parentScan.RefreshPeakCount();
                                }
                            }

                            foreach (var childScan in parentScan.ChildScans)
                            {
                                if ((childScan.TheScan.MsnOrder == 2 && commonParameters.MS2ChildScanDissociationType == DissociationType.LowCID)
                                    || (childScan.TheScan.MsnOrder == 3 && commonParameters.MS3ChildScanDissociationType == DissociationType.LowCID))
                                { 
                                    lock (childScan.TheScan)
                                    {
                                        if (!childScan.TheScan.MassSpectrum.XcorrProcessed)
                                        {
                                            childScan.TheScan.MassSpectrum.XCorrPrePreprocessing(0, 1969, childScan.TheScan.IsolationMz.Value);
                                        }

                                        childScan.RefreshPeakCount();
                                    }
                                }
                            }
                        }
                    });
            }

            return parentScans;
        }

        public static List<Ms2ScanWithSpecificMass> GetMs2ScansWrapByScanNum(MsDataFile myMSDataFile, string fullFilePath, CommonParameters commonParameters, out List<List<(double, int, double)>> precursors)
        {
            var scansWithPrecursors = _GetMs2Scans(myMSDataFile, fullFilePath, commonParameters);

            var parentScans = new List<Ms2ScanWithSpecificMass>();
            precursors = new List<List<(double, int, double)>>();

            if (scansWithPrecursors.Length == 0)
            {
                return parentScans;
            }

            // A slot is left null when the scan loop is stopped part-way (GlobalVariables.StopLoops); skip those.
            var childScanNumbers = new HashSet<int>(scansWithPrecursors.Where(p => p != null).SelectMany(p => p.SelectMany(v => v.ChildScans.Select(x => x.OneBasedScanNumber))));

            for (int i = 0; i < scansWithPrecursors.Length; i++)
            {
                if (scansWithPrecursors[i] != null && scansWithPrecursors[i].Any() &&!childScanNumbers.Contains(scansWithPrecursors[i].First().OneBasedScanNumber))
                {
                    parentScans.Add(scansWithPrecursors[i].First());
                    precursors.Add(scansWithPrecursors[i].Select(p => (p.PrecursorMass, p.PrecursorCharge, p.PrecursorMonoisotopicPeakMz)).ToList());
                }
            }

            return parentScans;
        }

        #endregion

        /// <summary>
        /// The digestion a spectra file gets: the task's, with whatever the file's own toml overrides. This is the digestion
        /// part of <see cref="SetAllFileSpecificCommonParams"/>, which the seed-digestion refusal also checks before a run,
        /// without resolving the rest of the file's settings (deconvolution may load a feature file).
        /// </summary>
        /// <param name="fileSpecificParams">The file's own settings, or null when it has no toml.</param>
        public static IDigestionParams GetFileSpecificDigestionParams(CommonParameters commonParams, FileSpecificParameters fileSpecificParams)
        {
            // set file-specific digestion parameters
            int minPeptideLength = fileSpecificParams?.MinPeptideLength ?? commonParams.DigestionParams.MinLength;
            int maxPeptideLength = fileSpecificParams?.MaxPeptideLength ?? commonParams.DigestionParams.MaxLength;
            int maxMissedCleavages = fileSpecificParams?.MaxMissedCleavages ?? commonParams.DigestionParams.MaxMissedCleavages;
            int maxModsForPeptide = fileSpecificParams?.MaxModsForPeptide ?? commonParams.DigestionParams.MaxMods;

            // set file-specific digestion params based upon the type of digestion params
            IDigestionParams fileSpecificDigestionParams;
            switch (commonParams.DigestionParams)
            {
                case DigestionParams digestionParams:
                    // A task that asks for seeds is a non-specific search, whose engine decides each peptide's other end; a file
                    // cannot turn that off, so it changes only the protease.
                    CleavageSpecificity searchModeType = AsksForSeeds(digestionParams)
                        ? digestionParams.SearchModeType
                        : fileSpecificParams?.SearchModeType ?? digestionParams.SearchModeType;

                    // Every digestion setting a file does not override must be carried from the task. A field left out of
                    // this list silently falls back to its constructor default for every file with file-specific settings;
                    // the glycopeptide and SILAC flags used to be (see FileSpecificDigestionParamsTests).
                    fileSpecificDigestionParams = new DigestionParams(
                        protease: (fileSpecificParams?.DigestionAgent ?? digestionParams.SpecificProtease).Name,
                        maxMissedCleavages: maxMissedCleavages, minPeptideLength: minPeptideLength,
                        maxPeptideLength: maxPeptideLength, maxModsForPeptides: maxModsForPeptide,
                        maxModificationIsoforms: digestionParams.MaxModificationIsoforms,
                        initiatorMethionineBehavior: digestionParams.InitiatorMethionineBehavior,
                        fragmentationTerminus: digestionParams.FragmentationTerminus,
                        searchModeType: searchModeType,
                        generateUnlabeledProteinsForSilac: digestionParams.GeneratehUnlabeledProteinsForSilac,
                        keepNGlycopeptide: digestionParams.KeepNGlycopeptide,
                        keepOGlycopeptide: digestionParams.KeepOGlycopeptide,
                        respectCleavageBlockingModifications: digestionParams.RespectCleavageBlockingModifications,
                        respectCleavagePromotingModifications: digestionParams.RespectCleavagePromotingModifications);
                    break;
                case RnaDigestionParams:
                    fileSpecificDigestionParams = new RnaDigestionParams(
                        rnase: (fileSpecificParams?.DigestionAgent ?? commonParams.DigestionParams.DigestionAgent).Name,
                        maxMissedCleavages: maxMissedCleavages, minLength: minPeptideLength,
                        maxLength: maxPeptideLength, maxMods: maxModsForPeptide,
                        maxModificationIsoforms: commonParams.DigestionParams.MaxModificationIsoforms,
                        fragmentationTerminus: commonParams.DigestionParams.FragmentationTerminus);
                    break;
                default:
                    throw new MetaMorpheusException(
                        $"Unrecognized digestion parameters of type {commonParams.DigestionParams.GetType().FullName} in MetaMorpheusTask.GetFileSpecificDigestionParams");
            }
            return fileSpecificDigestionParams;
        }

        /// <summary>
        /// Sets all file-specific common parameters for a given raw file path, using the provided common parameters and file-specific parameters. Any non-null file specific parameter will override the value in the common params. 
        /// </summary>
        /// <param name="commonParams">The template to override</param>
        /// <param name="fileSpecificParams">Specific parameters to override common paramms. Null when no file specific toml is next to the raw file.</param>
        /// <param name="rawFilePath"></param>
        /// <returns></returns>
        /// <exception cref="MetaMorpheusException"></exception>
        public static CommonParameters SetAllFileSpecificCommonParams(CommonParameters commonParams, FileSpecificParameters fileSpecificParams, string rawFilePath)
        {
            // If no toml next to raw files and we are not doing file specific decon 
            if (fileSpecificParams == null && commonParams.PrecursorDeconvolutionParameters is not FeatureMappedFromFileDeconvolutionParameters)
            {
                return commonParams;
            }

            IDigestionParams fileSpecificDigestionParams = GetFileSpecificDigestionParams(commonParams, fileSpecificParams);

            // must be set in this manner as CommonParameters constructor will pull from this dictionary, then clear dictionary
            fileSpecificDigestionParams.ProductsFromDissociationType()[DissociationType.Custom] =
                fileSpecificParams?.CustomIons ?? commonParams.CustomIons;

            // set the rest of the file-specific parameters
            Tolerance precursorMassTolerance = fileSpecificParams?.PrecursorMassTolerance ?? commonParams.PrecursorMassTolerance;
            Tolerance productMassTolerance = fileSpecificParams?.ProductMassTolerance ?? commonParams.ProductMassTolerance;
            Tolerance productMassTolerance_LowRes = fileSpecificParams?.ProductMassTolerance_LowRes ?? commonParams.ProductMassTolerance_LowRes;
            DissociationType dissociationType = fileSpecificParams?.DissociationType ?? commonParams.DissociationType;
            string separationType = fileSpecificParams?.SeparationType ?? commonParams.SeparationType;

            DeconvolutionParameters precursorDeconParams = fileSpecificParams?.PrecursorDeconvolutionParameters ?? commonParams.PrecursorDeconvolutionParameters;

            // mzLib loads a native FromFile feature file lazily on first use. Force that load here, before
            // scan processing, so a missing/unreadable/unrecognized/malformed/empty source is diagnosed once
            // and isolated to its own raw file; the memoized verdict keeps the 4-5 later calls for this raw
            // from retrying a transiently-loadable file and contradicting the fallback already warned about.
            // Deliberately not applied to the task-wide embedded map resolved below: that route must keep
            // surfacing its own resolution errors.
            if (fileSpecificParams?.PrecursorDeconvolutionParameters is FromFileDeconvolutionParameters fileSpecificFromFile)
            {
                FileSpecificDeconvolutionPreflight.PreflightDecision preflight =
                    FileSpecificDeconvolutionPreflight.Resolve(fileSpecificParams, fileSpecificFromFile, rawFilePath);

                if (!preflight.Succeeded)
                {
                    string rawPathForWarning = rawFilePath ?? "<unknown raw file>";
                    if (preflight.TryConsumeWarning())
                    {
                        string featurePath = string.IsNullOrWhiteSpace(fileSpecificFromFile.FilePath)
                            ? "<not set>"
                            : fileSpecificFromFile.FilePath;
                        Warn($"File-specific precursor deconvolution for '{rawPathForWarning}' cannot use " +
                             $"feature file '{featurePath}': {preflight.FailureReason}. Falling back to the task-wide precursor " +
                             $"deconvolution parameters ({commonParams.PrecursorDeconvolutionParameters?.GetType().Name ?? "none"}).");
                    }

                    precursorDeconParams = commonParams.PrecursorDeconvolutionParameters;
                }
            }

            if (precursorDeconParams is FeatureMappedFromFileDeconvolutionParameters mapped)
            {
                if (rawFilePath == null)
                    throw new MetaMorpheusException("Raw file path must be provided for feature-mapped file specific deconvolution parameters.");
                else
                    precursorDeconParams = mapped.ToDeconvolutionParameters(rawFilePath);
            }
            DeconvolutionParameters productDeconParams = fileSpecificParams?.ProductDeconvolutionParameters ?? commonParams.ProductDeconvolutionParameters;

            // DoPrecursorDeconvolution flows from CommonParameters only, and PrecursorDeconvolutionParameters
            // take effect only when it is true. There is no DoProductDeconvolution; GetMs2Scans skips
            // product deconvolution for scans whose dissociation type is LowCID.
            CommonParameters returnParams = new CommonParameters(
                dissociationType: dissociationType,
                precursorMassTolerance: precursorMassTolerance,
                productMassTolerance: productMassTolerance,
                productMassTolerance_LowRes: productMassTolerance_LowRes,
                digestionParams: fileSpecificDigestionParams,
                separationType: separationType,

                //NEED THESE OR THEY'LL BE OVERWRITTEN
                ms2childScanDissociationType: commonParams.MS2ChildScanDissociationType,
                ms3childScanDissociationType: commonParams.MS3ChildScanDissociationType,
                doPrecursorDeconvolution: commonParams.DoPrecursorDeconvolution,
                useProvidedPrecursorInfo: commonParams.UseProvidedPrecursorInfo,
                deconvolutionIntensityRatio: commonParams.DeconvolutionIntensityRatio,
                deconvolutionMaxAssumedChargeState: commonParams.DeconvolutionMaxAssumedChargeState,
                reportAllAmbiguity: commonParams.ReportAllAmbiguity,
                addCompIons: commonParams.AddCompIons,
                totalPartitions: commonParams.TotalPartitions,
                identificationFilter: commonParams.IdentificationFilter,
                filterThreshold: commonParams.FilterThreshold,
                qValueCutoffForPepCalculation: commonParams.QValueCutoffForPepCalculation,
                scoreCutoff: commonParams.ScoreCutoff,
                numberOfPeaksToKeepPerWindow: commonParams.NumberOfPeaksToKeepPerWindow,
                minimumAllowedIntensityRatioToBasePeak: commonParams.MinimumAllowedIntensityRatioToBasePeak,
                windowWidthThomsons: commonParams.WindowWidthThomsons,
                numberOfWindows: commonParams.NumberOfWindows,
                trimMs1Peaks: commonParams.TrimMs1Peaks,
                trimMsMsPeaks: commonParams.TrimMsMsPeaks,
                normalizePeaksAccrossAllWindows: commonParams.NormalizePeaksAccrossAllWindows,
                deconvolutionMassTolerance: commonParams.DeconvolutionMassTolerance,
                maxThreadsToUsePerFile: commonParams.MaxThreadsToUsePerFile,
                listOfModsVariable: commonParams.ListOfModsVariable,
                listOfModsFixed: commonParams.ListOfModsFixed,
                taskDescriptor: commonParams.TaskDescriptor,
                assumeOrphanPeaksAreZ1Fragments: commonParams.AssumeOrphanPeaksAreZ1Fragments,
                maxHeterozygousVariants: commonParams.MaxHeterozygousVariants,
                minVariantDepth: commonParams.MinVariantDepth,
                addTruncations: commonParams.AddTruncations,
                precursorDeconParams: precursorDeconParams,
                productDeconParams: productDeconParams,
                useMostAbundantPrecursorIntensity: commonParams.UseMostAbundantPrecursorIntensity,
                diaParameters: commonParams.DIAparameters,
                fragmentationParams: commonParams.FragmentationParameters,
                precursorMassMatchMode: commonParams.PrecursorMassMatchMode,
                rtPredictorName: commonParams.RTPredictorName,
                retentionTimeRange: commonParams.RetentionTimeRange,
                fivePrimeTerminus: commonParams.FivePrimeTerminus?.Formula,
                threePrimeTerminus: commonParams.ThreePrimeTerminus?.Formula);

            return returnParams;
        }

        public MyTaskResults RunTask(string output_folder, List<DbForTask> currentProteinDbFilenameList, List<string> currentRawDataFilepathList, string displayName)
        {
            this.OutputFolder = output_folder;
            MetaMorpheusEngine.DetermineAnalyteType(CommonParameters);
            StartingSingleTask(displayName);

            var tomlFileName = Path.Combine(Directory.GetParent(output_folder).ToString(), "Task Settings", displayName + "config.toml");
            Toml.WriteFile(this, tomlFileName, tomlConfig);
            FinishedWritingFile(tomlFileName, new List<string> { displayName });

            FileSpecificParameters = new List<(string FileName, CommonParameters Parameters)>();

            // The GUI re-runs the same task objects, so this survives between runs and would otherwise
            // append a second copy of every sentence to AutoGeneratedManuscriptProse.txt.
            ProseCreatedWhileRunning.Clear();

            MetaMorpheusEngine.FinishedSingleEngineHandler += SingleEngineHandlerInTask;
            try
            {
                var stopWatch = new Stopwatch();
                stopWatch.Start();

                FileSpecificParameters[] fileSettingsList = new FileSpecificParameters[currentRawDataFilepathList.Count];
                for (int i = 0; i < currentRawDataFilepathList.Count; i++)
                {
                    if (GlobalVariables.StopLoops) { break; }
                    string rawFilePath = currentRawDataFilepathList[i];
                    string directory = Directory.GetParent(rawFilePath).ToString();
                    string fileSpecificTomlPath = Path.Combine(directory, Path.GetFileNameWithoutExtension(rawFilePath)) + ".toml";
                    if (File.Exists(fileSpecificTomlPath))
                    {
                        try
                        {
                            TomlTable fileSpecificSettings = Toml.ReadFile(fileSpecificTomlPath, tomlConfig);
                            fileSettingsList[i] = new FileSpecificParameters(fileSpecificSettings);
                            FileSpecificParameters.Add((currentRawDataFilepathList[i], SetAllFileSpecificCommonParams(CommonParameters, fileSettingsList[i], rawFilePath)));
                            if (fileSettingsList[i].RemovedProteaseName is { } removedProtease)
                            {
                                Warn($"The file-specific toml {Path.GetFileName(fileSpecificTomlPath)} names the protease \"{removedProtease}\", which is no longer available. " +
                                     $"It was read as \"{fileSettingsList[i].DigestionAgent.Name}\" with SearchModeType {FileSpecificParameters[^1].Parameters.DigestionParams.SearchModeType}, which digests the same peptides.");
                            }
                        }
                        catch (MetaMorpheusException e)
                        {
                            //file - specific toml has already been validated in the GUI when the spectra files were added, so...
                            // probably the only time you can get here is if the user modifies the file-specific parameter file in the middle of a run...
                            Warn("Problem parsing the file-specific toml " + Path.GetFileName(fileSpecificTomlPath) + "; " + e.Message + "; is the toml from an older version of MetaMorpheus?");
                        }
                        catch (KeyNotFoundException e)
                        {
                            Warn("Problem parsing the file-specific toml " + Path.GetFileName(fileSpecificTomlPath) + "; " + e.Message + "; please update the proteases.tsv file and restart MetaMorpheus to use this file-specific toml.");
                        }
                    }
                    else // just used common parameters for file specific.
                    {
                        FileSpecificParameters.Add((currentRawDataFilepathList[i], SetAllFileSpecificCommonParams(CommonParameters, null, rawFilePath)));
                    }
                }

                RunSpecific(output_folder, currentProteinDbFilenameList, currentRawDataFilepathList, displayName, fileSettingsList);
                stopWatch.Stop();
                MyTaskResults.Time = stopWatch.Elapsed;
                var resultsFileName = Path.Combine(output_folder, "results.txt");
                using (StreamWriter file = new StreamWriter(resultsFileName))
                {
                    file.WriteLine("MetaMorpheus: version " + GlobalVariables.MetaMorpheusVersion);
                    file.Write(MyTaskResults.ToString());
                }
                FinishedWritingFile(resultsFileName, new List<string> { displayName });
                FinishedSingleTask(displayName);
            }
            catch (Exception e)
            {
                MetaMorpheusEngine.FinishedSingleEngineHandler -= SingleEngineHandlerInTask;
                // A task that failed mid-search keeps no index for its next run (the GUI runs the same object again; the index
                // kept for the next file is gigabytes) and leaves no cache write running. A write that failed too is not the
                // failure to report.
                try
                {
                    FinishWritingIndexCache();
                }
                catch
                {
                }
                var resultsFileName = Path.Combine(output_folder, "results.txt");
                e.Data.Add("folder", output_folder);
                using (StreamWriter file = new StreamWriter(resultsFileName))
                {
                    file.WriteLine(GlobalVariables.MetaMorpheusVersion.Equals("1.0.0.0") ? "MetaMorpheus: Not a release version" : "MetaMorpheus: version " + GlobalVariables.MetaMorpheusVersion);
                    file.WriteLine(SystemInfo.CompleteSystemInfo()); //OS, OS Version, .Net Version, RAM, processor count, MSFileReader .dll versions X3
                    file.Write("e: " + e);
                    file.Write("e.Message: " + e.Message);
                    file.Write("e.InnerException: " + e.InnerException);
                    file.Write("e.Source: " + e.Source);
                    file.Write("e.StackTrace: " + e.StackTrace);
                    file.Write("e.TargetSite: " + e.TargetSite);
                }
                throw;
            }

            var proseFilePath = Path.Combine(output_folder, "AutoGeneratedManuscriptProse.txt");
            using (StreamWriter file = new StreamWriter(proseFilePath))
            {
                file.WriteLine("The data analysis was performed using MetaMorpheus version " + GlobalVariables.MetaMorpheusVersion + ", available at " + "https://github.com/smith-chem-wisc/MetaMorpheus.");
		        file.WriteLine();
                file.Write(ProseCreatedWhileRunning.ToString());
                file.WriteLine(SystemInfo.SystemProse().Replace(Environment.NewLine, "") + " ");
		        file.WriteLine();
                file.WriteLine("The total time to perform the " + TaskType + " task on " + currentRawDataFilepathList.Count + " spectra file(s) was " + String.Format("{0:0.00}", MyTaskResults.Time.TotalMinutes) + " minutes.");
                file.WriteLine();
                file.WriteLine("Published works using MetaMorpheus software are encouraged to cite the appropriate publications listed in the reference guide, found here: https://github.com/smith-chem-wisc/MetaMorpheus/blob/master/README.md.");
                file.WriteLine();
                // UniDec's licence requires software that redistributes IsoDec to tell its users so and to
                // pass on the citation request, so this is an obligation rather than a courtesy. Written
                // when the parameters say IsoDec ran, including for individual files; the inference can
                // over-cite in the cases listed in UsedIsoDecDeconvolution. Worded so it stays true when
                // only some files used IsoDec, which Any(...) admits.
                if (UsedIsoDecDeconvolution(currentRawDataFilepathList.Count))
                {
                    file.WriteLine("IsoDec, part of UniDec (https://github.com/michaelmarty/UniDec), was used for isotopic envelope deconvolution in this analysis. Publications using these results should cite Marty et al. Anal. Chem. 2015, DOI: 10.1021/acs.analchem.5b00140.");
                    file.WriteLine();
                }
                file.WriteLine("Spectra files: ");
                file.WriteLine(string.Join(Environment.NewLine, currentRawDataFilepathList.Select(b => '\t' + b)));
                file.WriteLine("Databases:");

                // One line per database (they used to run together on one line), each naming the file's content
                // as well as its path: the same path can hold a different database from one run to the next.
                foreach (var proteinDb in currentProteinDbFilenameList)
                {
                    string line = '\t' + (proteinDb.IsContaminant ? "Contaminants " : "") + proteinDb.FilePath
                        + " Downloaded on: " + File.GetCreationTime(proteinDb.FilePath).ToString()
                        + " (" + proteinDb.IdentityText() + ")";
                    if (proteinDb.DerivedFromText() is { } derivedFrom)
                        line += "; " + derivedFrom;
                    file.WriteLine(line);
                }
            }
            FinishedWritingFile(proseFilePath, new List<string> { displayName });
            MetaMorpheusEngine.FinishedSingleEngineHandler -= SingleEngineHandlerInTask;
            return MyTaskResults;
        }

        /// <summary>
        /// Whether this run deconvoluted with IsoDec, for either precursors or products, at the task level
        /// or for any individual file. Drives the UniDec citation in the manuscript prose, which its licence
        /// requires be passed on to end users rather than left implicit.
        /// </summary>
        /// <param name="spectraFileCount">
        /// How many spectra files the task was given. A file whose settings failed to parse is absent from
        /// FileSpecificParameters but still runs on CommonParameters, so a short list means the task-level
        /// value governed at least one file.
        /// </param>
        private bool UsedIsoDecDeconvolution(int spectraFileCount)
        {
            // MultipleDeconParameters reports its own type rather than the ones it wraps, so an equality
            // test alone would miss IsoDec nested inside it. Unreachable from a toml today (the converter
            // accepts only Classic and IsoDec) but selectable in memory, and missing it would under-cite.
            static bool ContainsIsoDec(DeconvolutionParameters parameters) => parameters switch
            {
                null => false,
                MultipleDeconParameters multiple => multiple.Parameters.Any(ContainsIsoDec),
                _ => parameters.DeconvolutionType == DeconvolutionType.IsoDecDeconvolution
            };

            // SearchTask sets MS3ChildScanDissociationType = HCD on a transient copy for multiplex quant
            // when a file has MS3 scans, so those children are deconvoluted even under LowCID.
            bool multiplexMs3MayBeDeconvoluted = this is SearchTask { SearchParameters.DoMultiplexQuantification: true };

            // Mirrors GetMs2Scans: a parent scan is deconvoluted unless DissociationType is LowCID; child
            // scans are gathered only when a child type is set, then deconvoluted unless theirs is LowCID.
            // DIA pseudo-MS2 scans are counted regardless.
            bool ProductsDeconvoluted(CommonParameters parameters)
            {
                if (parameters.DIAparameters is not null || parameters.DissociationType != DissociationType.LowCID)
                    return true;
                bool childScansGathered = parameters.MS2ChildScanDissociationType != DissociationType.Unknown
                    || parameters.MS3ChildScanDissociationType != DissociationType.Unknown;
                return (childScansGathered
                        && (parameters.MS2ChildScanDissociationType != DissociationType.LowCID
                            || parameters.MS3ChildScanDissociationType != DissociationType.LowCID))
                    || multiplexMs3MayBeDeconvoluted;
            }

            // Precursor parameters only apply when DoPrecursorDeconvolution is set, and product parameters
            // only when some scan's products are deconvoluted, so IsoDec in a parameter set that never runs
            // is not grounds for a citation.
            // Can still over-cite: SearchTask force-disables precursor deconvolution for Mgf/Ms2Align inputs
            // on a transient copy that never reaches these lists; a LowCID multiplex search of a file with
            // no MS3 scans, or one with a child type set but no child scans, deconvolutes no products.
            // Closing those needs the citation recorded where deconvolution is dispatched.
            bool IsIsoDec(CommonParameters parameters) =>
                parameters is not null
                && ((parameters.DoPrecursorDeconvolution && ContainsIsoDec(parameters.PrecursorDeconvolutionParameters))
                    || (ProductsDeconvoluted(parameters) && ContainsIsoDec(parameters.ProductDeconvolutionParameters)));

            // FileSpecificParameters holds each file's settings already merged over CommonParameters, so a
            // file-specific toml can turn IsoDec on for one file and can equally turn it off for every file,
            // in which case the task-level value never applied and citing IsoDec would be wrong.
            List<(string FileName, CommonParameters Parameters)> perFileParameters = FileSpecificParameters ?? [];
            if (perFileParameters.Any(fileAndParameters => IsIsoDec(fileAndParameters.Parameters)))
            {
                return true;
            }

            // One entry per file means the per-file list is the whole story. Short of that, a toml failed to
            // parse (or the run is aborting) and those files ran on CommonParameters, which still counts.
            return perFileParameters.Count < spectraFileCount && IsIsoDec(CommonParameters);
        }

        #region Database Loading

        protected SpectralLibrary LoadSpectralLibraries(string taskId, List<DbForTask> dbFilenameList)
        {
            Status("Loading spectral libraries...", new List<string> { taskId });

            var paths = dbFilenameList.Where(p => p.IsSpectralLibrary).Select(p => p.FilePath).ToList();

            if (!paths.Any())
            {
                return null;
            }

            var lib = new SpectralLibrary(paths);

            Status("Done loading spectral libraries", new List<string> { taskId });
            return lib;
        }

        protected void LoadModifications(string taskId, out List<Modification> variableModifications, out List<Modification> fixedModifications, out List<string> localizableModificationTypes)
        {
            // load modifications
            Status("Loading modifications...", taskId);
            switch (GlobalVariables.AnalyteType)
            {
                case AnalyteType.Oligo:
                    variableModifications = GlobalVariables.AllRnaModsKnown
                        .Where(b => CommonParameters.ListOfModsVariable.Contains((b.ModificationType, b.IdWithMotif)))
                        .ToList();
                    fixedModifications = GlobalVariables.AllRnaModsKnown
                        .Where(b => CommonParameters.ListOfModsFixed.Contains((b.ModificationType, b.IdWithMotif)))
                        .ToList();
                    localizableModificationTypes = GlobalVariables.AllRnaModTypesKnown.ToList();
                    break;

                case AnalyteType.Peptide:
                case AnalyteType.Proteoform:
                default:
                    variableModifications = GlobalVariables.AllModsKnown
                        .Where(b => CommonParameters.ListOfModsVariable.Contains((b.ModificationType, b.IdWithMotif)))
                        .ToList();
                    fixedModifications = GlobalVariables.AllModsKnown
                        .Where(b => CommonParameters.ListOfModsFixed.Contains((b.ModificationType, b.IdWithMotif)))
                        .ToList();
                    localizableModificationTypes = GlobalVariables.AllModTypesKnown.ToList();
                    break;
            }

            var recognizedVariable = variableModifications.Select(p => p.IdWithMotif);
            var recognizedFixed = fixedModifications.Select(p => p.IdWithMotif);
            var unknownMods = CommonParameters.ListOfModsVariable.Select(p => p.Item2).Except(recognizedVariable).ToList();
            unknownMods.AddRange(CommonParameters.ListOfModsFixed.Select(p => p.Item2).Except(recognizedFixed));
            foreach (var unrecognizedMod in unknownMods)
            {
                Warn("Unrecognized mod " + unrecognizedMod + "; are you using an old .toml?");
            }
            foreach (string conflict in FixedModificationConflicts.Describe(fixedModifications))
            {
                Warn(conflict);
            }
        }

        protected void WritePrunedDatabase(List<SpectralMatch> allSpectralMatches, List<IBioPolymer> bioPolymersToWrite, Dictionary<string, int> modificationsToWrite, List<DbForTask> inputDatabases, string outputDirectory, string taskId)
        {
            Status("Writing Pruned Database...", new List<string> { taskId });
            HashSet<Modification> modificationsToWriteIfBoth = new HashSet<Modification>();
            HashSet<Modification> modificationsToWriteIfInDatabase = new HashSet<Modification>();
            HashSet<Modification> modificationsToWriteIfObserved = new HashSet<Modification>();

            var filteredPsms = FilteredPsms.Filter(allSpectralMatches,
                CommonParameters,
                includeDecoys: false,
                includeContaminants: true,
                includeAmbiguous: false,
                includeHighQValuePsms: false);

            var proteinToConfidentBaseSequences = new Dictionary<IBioPolymer, List<IBioPolymerWithSetMods>>();

            // associate all confident PSMs with all possible proteins they could be digest products of (before or after parsimony)
            foreach (SpectralMatch psm in filteredPsms)
            {
                var myPepsWithSetMods = psm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer);

                foreach (IBioPolymerWithSetMods peptide in myPepsWithSetMods)
                {
                    if (proteinToConfidentBaseSequences.TryGetValue(peptide.Parent.ConsensusVariant, out var myPepList))
                    {
                        myPepList.Add(peptide);
                    }
                    else
                    {
                        proteinToConfidentBaseSequences.Add(peptide.Parent.ConsensusVariant, new List<IBioPolymerWithSetMods> { peptide });
                    }
                }
            }

            // Add user mod selection behavours to Pruned DB
            foreach (var modType in modificationsToWrite)
            {
                foreach (Modification mod in GlobalVariables.AllModsKnown.Where(b => b.ModificationType.Equals(modType.Key)))
                {
                    if (modType.Value == 1) // Write if observed and in database
                    {
                        modificationsToWriteIfBoth.Add(mod);
                    }
                    if (modType.Value == 2) // Write if in database
                    {
                        modificationsToWriteIfInDatabase.Add(mod);
                    }
                    if (modType.Value == 3) // Write if observed
                    {
                        modificationsToWriteIfObserved.Add(mod);
                    }
                }
            }

            //generates dictionary of proteins with only localized modifications
            var originalModPsms = FilteredPsms.Filter(filteredPsms,
                CommonParameters,
                includeDecoys: false,
                includeContaminants: true,
                includeAmbiguous: false,
                includeAmbiguousMods: false,
                includeHighQValuePsms: false);


            var proteinToConfidentModifiedSequences = new Dictionary<IBioPolymer, List<IBioPolymerWithSetMods>>();

            HashSet<string> modPsmsFullSeq = originalModPsms.Select(p => p.FullSequence).ToHashSet();
            HashSet<string> originalModPsmsFullSeq = originalModPsms.Select(p => p.FullSequence).ToHashSet();
            modPsmsFullSeq.ExceptWith(originalModPsmsFullSeq);

            foreach (SpectralMatch psm in originalModPsms)
            {
                var myPepsWithSetMods = psm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer);

                foreach (IBioPolymerWithSetMods peptide in myPepsWithSetMods)
                {
                    if (proteinToConfidentModifiedSequences.TryGetValue(peptide.Parent.ConsensusVariant, out var myPepList))
                    {
                        myPepList.Add(peptide);
                    }
                    else
                    {
                        proteinToConfidentModifiedSequences.Add(peptide.Parent.ConsensusVariant, new List<IBioPolymerWithSetMods> { peptide });
                    }
                }
            }

            Dictionary<IBioPolymer, Dictionary<int, List<Modification>>> proteinsOriginalModifications = new Dictionary<IBioPolymer, Dictionary<int, List<Modification>>>();
            Dictionary<SequenceVariation, Dictionary<int, List<Modification>>> originalSequenceVariantModifications = new Dictionary<SequenceVariation, Dictionary<int, List<Modification>>>();

            // mods included in pruned database will only be confidently localized mods (peptide's FullSequence != null)
            foreach (var nonVariantProtein in bioPolymersToWrite.Select(p => p.ConsensusVariant).Distinct())
            {
                if (!nonVariantProtein.IsDecoy)
                {
                    proteinToConfidentModifiedSequences.TryGetValue(nonVariantProtein, out var psms);
                    HashSet<(int, Modification, SequenceVariation)> modsObservedOnThisProtein = new HashSet<(int, Modification, SequenceVariation)>(); // sequence variant is null if mod is not on a variant
                    foreach (IBioPolymerWithSetMods psm in psms ?? new List<IBioPolymerWithSetMods>())
                    {
                        foreach (var idxModKV in psm.AllModsOneIsNterminus)
                        {
                            int proteinIdx = GetOneBasedIndexInProtein(idxModKV.Key, psm);
                            SequenceVariation relevantVariant = psm.Parent.AppliedSequenceVariations.FirstOrDefault(sv => VariantApplication.IsSequenceVariantModification(sv, proteinIdx));
                            SequenceVariation unappliedVariant =
                                relevantVariant == null ? null : // it's not a sequence variant mod
                                    psm.Parent.SequenceVariations.FirstOrDefault(sv => sv.Description != null && sv.Description.Equals(relevantVariant.Description));
                            modsObservedOnThisProtein.Add((VariantApplication.RestoreModificationIndex(psm.Parent, proteinIdx), idxModKV.Value, unappliedVariant));
                        }
                    }

                    IDictionary<(SequenceVariation, int), List<Modification>> modsToWrite = new Dictionary<(SequenceVariation, int), List<Modification>>();

                    //Add if observed (regardless if in database)
                    foreach (var observedMod in modsObservedOnThisProtein)
                    {
                        var tempMod = observedMod.Item2;

                        if (modificationsToWriteIfObserved.Contains(tempMod))
                        {
                            var svIdxKey = (observedMod.Item3, observedMod.Item1);
                            if (!modsToWrite.ContainsKey(svIdxKey))
                            {
                                modsToWrite.Add(svIdxKey, new List<Modification> { observedMod.Item2 });
                            }
                            else
                            {
                                modsToWrite[svIdxKey].Add(observedMod.Item2);
                            }
                        }
                    }

                    // Add modification if in database (two cases: always or if observed)
                    foreach (var modkv in nonVariantProtein.OneBasedPossibleLocalizedModifications)
                    {
                        foreach (var mod in modkv.Value)
                        {
                            //Add if always In Database or if was observed and in database and not set to not include
                            if (modificationsToWriteIfInDatabase.Contains(mod) ||
                                (modificationsToWriteIfBoth.Contains(mod) && modsObservedOnThisProtein.Contains((modkv.Key, mod, null))))
                            {
                                if (!modsToWrite.ContainsKey((null, modkv.Key)))
                                {
                                    modsToWrite.Add((null, modkv.Key), new List<Modification> { mod });
                                }
                                else
                                {
                                    modsToWrite[(null, modkv.Key)].Add(mod);
                                }
                            }
                        }
                    }

                    //TODO add unit test here
                    // Add variant modification if in database (two cases: always or if observed)
                    foreach (SequenceVariation sv in nonVariantProtein.SequenceVariations)
                    {
                        foreach (var modkv in sv.OneBasedModifications)
                        {
                            foreach (var mod in modkv.Value)
                            {
                                //Add if always In Database or if was observed and in database and not set to not include
                                if (modificationsToWriteIfInDatabase.Contains(mod) ||
                                    (modificationsToWriteIfBoth.Contains(mod) && modsObservedOnThisProtein.Contains((modkv.Key, mod, sv))))
                                {
                                    if (!modsToWrite.ContainsKey((sv, modkv.Key)))
                                    {
                                        modsToWrite.Add((sv, modkv.Key), new List<Modification> { mod });
                                    }
                                    else
                                    {
                                        modsToWrite[(sv, modkv.Key)].Add(mod);
                                    }
                                }
                            }
                        }
                    }

                    var oldMods = nonVariantProtein.OneBasedPossibleLocalizedModifications.ToDictionary(p => p.Key, v => v.Value);
                    if (proteinsOriginalModifications.ContainsKey(nonVariantProtein.ConsensusVariant))
                    {
                        foreach (var entry in oldMods)
                        {
                            if (proteinsOriginalModifications[nonVariantProtein.ConsensusVariant].ContainsKey(entry.Key))
                            {
                                proteinsOriginalModifications[nonVariantProtein.ConsensusVariant][entry.Key].AddRange(entry.Value);
                            }
                            else
                            {
                                proteinsOriginalModifications[nonVariantProtein.ConsensusVariant].Add(entry.Key, entry.Value);
                            }
                        }
                    }
                    else
                    {
                        proteinsOriginalModifications.Add(nonVariantProtein.ConsensusVariant, oldMods);
                    }

                    // adds confidently localized and identified mods
                    nonVariantProtein.OneBasedPossibleLocalizedModifications.Clear();
                    foreach (var kvp in modsToWrite.Where(kv => kv.Key.Item1 == null))
                    {
                        nonVariantProtein.OneBasedPossibleLocalizedModifications.Add(kvp.Key.Item2, kvp.Value);
                    }
                    foreach (var sv in nonVariantProtein.SequenceVariations)
                    {
                        var oldVariantModifications = sv.OneBasedModifications.ToDictionary(p => p.Key, v => v.Value);
                        if (originalSequenceVariantModifications.ContainsKey(sv))
                        {
                            foreach (var entry in oldVariantModifications)
                            {
                                if (originalSequenceVariantModifications[sv].ContainsKey(entry.Key))
                                {
                                    originalSequenceVariantModifications[sv][entry.Key].AddRange(entry.Value);
                                }
                                else
                                {
                                    originalSequenceVariantModifications[sv].Add(entry.Key, entry.Value);
                                }
                            }
                        }
                        else
                        {
                            originalSequenceVariantModifications.Add(sv, oldVariantModifications);
                        }

                        sv.OneBasedModifications.Clear();
                        foreach (var kvp in modsToWrite.Where(kv => kv.Key.Item1 != null && kv.Key.Item1.Equals(sv)))
                        {
                            sv.OneBasedModifications.Add(kvp.Key.Item2, kvp.Value);
                        }
                    }
                }
            }

            //writes all proteins
            if (inputDatabases.Any(b => !b.IsContaminant))
            {
                string outputXMLdbFullName = Path.Combine(outputDirectory, string.Join("-", inputDatabases.Where(b => !b.IsContaminant).Select(b => Path.GetFileNameWithoutExtension(b.FilePath))) + "pruned.xml");
                ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), bioPolymersToWrite.Select(p => p.ConsensusVariant).Where(b => !b.IsDecoy && !b.IsContaminant).ToList(), outputXMLdbFullName);
                FinishedWritingFile(outputXMLdbFullName, new List<string> { taskId });
            }
            if (inputDatabases.Any(b => b.IsContaminant))
            {
                string outputXMLdbFullNameContaminants = Path.Combine(outputDirectory, string.Join("-", inputDatabases.Where(b => b.IsContaminant).Select(b => Path.GetFileNameWithoutExtension(b.FilePath))) + "pruned.xml");
                ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), bioPolymersToWrite.Select(p => p.ConsensusVariant).Where(b => !b.IsDecoy && b.IsContaminant).ToList(), outputXMLdbFullNameContaminants);
                FinishedWritingFile(outputXMLdbFullNameContaminants, new List<string> { taskId });
            }

            //writes only detected proteins
            if (inputDatabases.Any(b => !b.IsContaminant))
            {
                string outputXMLdbFullName = Path.Combine(outputDirectory, string.Join("-", inputDatabases.Where(b => !b.IsContaminant).Select(b => Path.GetFileNameWithoutExtension(b.FilePath))) + "proteinPruned.xml");
                ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), proteinToConfidentBaseSequences.Keys.Where(b => !b.IsDecoy && !b.IsContaminant).ToList(), outputXMLdbFullName);
                FinishedWritingFile(outputXMLdbFullName, new List<string> { taskId });
            }
            if (inputDatabases.Any(b => b.IsContaminant))
            {
                string outputXMLdbFullNameContaminants = Path.Combine(outputDirectory, string.Join("-", inputDatabases.Where(b => b.IsContaminant).Select(b => Path.GetFileNameWithoutExtension(b.FilePath))) + "proteinPruned.xml");
                ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), proteinToConfidentBaseSequences.Keys.Where(b => !b.IsDecoy && b.IsContaminant).ToList(), outputXMLdbFullNameContaminants);
                FinishedWritingFile(outputXMLdbFullNameContaminants, new List<string> { taskId });
            }

            foreach (var nonVariantProtein in bioPolymersToWrite.Select(p => p.ConsensusVariant).Distinct())
            {
                if (!nonVariantProtein.IsDecoy)
                {
                    nonVariantProtein.OneBasedPossibleLocalizedModifications.Clear();
                    foreach (var originalMod in proteinsOriginalModifications[nonVariantProtein.ConsensusVariant])
                    {
                        nonVariantProtein.OneBasedPossibleLocalizedModifications.Add(originalMod.Key, originalMod.Value);
                    }
                    foreach (var sv in nonVariantProtein.SequenceVariations)
                    {
                        sv.OneBasedModifications.Clear();
                        foreach (var originalVariantMods in originalSequenceVariantModifications[sv])
                        {
                            sv.OneBasedModifications.Add(originalVariantMods.Key, originalVariantMods.Value);
                        }
                    }
                }
            }
        }

        // Pruned Database Helper
        private static int GetOneBasedIndexInProtein(int oneIsNterminus, IBioPolymerWithSetMods peptideWithSetModifications)
        {
            if (oneIsNterminus == 1)
            {
                return peptideWithSetModifications.OneBasedStartResidue;
            }
            if (oneIsNterminus == peptideWithSetModifications.Length + 2)
            {
                return peptideWithSetModifications.OneBasedEndResidue;
            }
            return peptideWithSetModifications.OneBasedStartResidue + oneIsNterminus - 2;
        }

        #endregion

        #region IO 

        /// <param name="maxThreads">Threads that build the rows (see <see cref="OrderedLines"/>); the file is the same for any number.</param>
        protected static void WritePsmsToTsv(IEnumerable<SpectralMatch> psms, string filePath, IReadOnlyDictionary<string, int> modstoWritePruned, bool writePeptideLevelResults = false,
            int maxThreads = 1)
        {
            // enumerated once: the column checks below and the rows read the same list
            IReadOnlyList<SpectralMatch> rows = psms as IReadOnlyList<SpectralMatch> ?? psms.ToList();
            using (StreamWriter output = new StreamWriter(filePath))
            {
                bool includeOneOverK0Column = rows.Any(p => p.ScanOneOverK0.HasValue);
                bool includeCollisionalEnergyColumn = rows.Any(p => p.CollisionalEnergy.HasValue);
                // Only emit the most-abundant mass-error column when a run actually used most-abundant
                // selection (its property is null otherwise), mirroring the data-driven gating above.
                bool includeMostAbundantColumn = rows.Any(p => p.MostAbundantMassErrorPpm != null);
                output.WriteLine(SpectralMatch.GetTabSeparatedHeader(includeOneOverK0Column, includeCollisionalEnergyColumn, includeMostAbundantColumn));
                OrderedLines.Write(output, rows,
                    psm => psm.ToString(modstoWritePruned, writePeptideLevelResults, includeOneOverK0Column, includeCollisionalEnergyColumn, includeMostAbundantColumn),
                    maxThreads);
            }
        }

        protected static void WriteSpectrumLibrary(List<LibrarySpectrum> spectrumLibrary, string outputFolder)
        {
            var startTimeForAllFilenames = DateTime.Now.ToString("yyyy-MM-dd-HH-mm-ss", CultureInfo.InvariantCulture);
            string spectrumFilePath = outputFolder + "\\SpectralLibrary" + "_" + startTimeForAllFilenames + ".msp";
            using (StreamWriter output = new StreamWriter(spectrumFilePath))
            {
                foreach (var x in spectrumLibrary)
                {
                    output.WriteLine(x.ToString());
                }

            }
        }

        protected string UpdateSpectralLibrary(List<LibrarySpectrum> spectrumLibrary, string outputFolder)
        {
            var startTimeForAllFilenames = DateTime.Now.ToString("yyyy-MM-dd-HH-mm-ss", CultureInfo.InvariantCulture);
            string spectrumFilePath = outputFolder + "\\updateSpectralLibrary" +"_" + startTimeForAllFilenames + ".msp";
            using (StreamWriter output = new StreamWriter(spectrumFilePath))
            {

                foreach (var x in spectrumLibrary)
                {
                    output.WriteLine(x.ToString());
                }

            }
            return spectrumFilePath;
        }

        #endregion

        protected abstract MyTaskResults RunSpecific(string OutputFolder, List<DbForTask> dbFilenameList, List<string> currentRawFileList, string taskId, FileSpecificParameters[] fileSettingsList);

        #region Event Handlers
        protected void ReportProgress(ProgressEventArgs v)
        {
            OutProgressHandler?.Invoke(this, v);
        }

        protected void FinishedWritingFile(string path, List<string> nestedIDs)
        {
            FinishedWritingFileHandler?.Invoke(this, new SingleFileEventArgs(path, nestedIDs));
        }

        protected void StartingDataFile(string v, List<string> nestedIDs)
        {
            StartingDataFileHandler?.Invoke(this, new StringEventArgs(v, nestedIDs));
        }

        protected void FinishedDataFile(string v, List<string> nestedIDs)
        {
            FinishedDataFileHandler?.Invoke(this, new StringEventArgs(v, nestedIDs));
        }

        protected void Status(string v, string id)
        {
            OutLabelStatusHandler?.Invoke(this, new StringEventArgs(v, new List<string> { id }));
        }

        protected void Status(string v, List<string> nestedIds)
        {
            OutLabelStatusHandler?.Invoke(this, new StringEventArgs(v, nestedIds));
        }

        /// <summary>
        /// Returns <paramref name="parameters"/>, or a copy with a raised TotalPartitions when one index
        /// build would not fit in available memory. Only ever raises, so a user who deliberately asked for
        /// more partitions keeps them. Returning a copy rather than mutating matters:
        /// SetAllFileSpecificCommonParams hands back the task's own CommonParameters when a file has no
        /// file-specific settings, so mutating would rewrite the settings the task reports.
        ///
        /// Callers must use the returned instance for *every* read of TotalPartitions in the partition
        /// loop — the loop bound and the protein-range slicing included — or the two will disagree and the
        /// search will silently cover only part of the database.
        /// </summary>
        protected CommonParameters RaisePartitionsToFitMemory(IReadOnlyList<IBioPolymer> proteinList, CommonParameters parameters,
            List<Modification> fixedModifications, List<Modification> variableModifications,
            List<SilacLabel> silacLabels, SilacLabel startLabel, SilacLabel endLabel, double maxFragmentSize,
            ref int? decidedPartitions)
        {
            // Decide once per task, not once per spectra file. Available memory shrinks as PSMs accumulate
            // and each file's spectra are loaded, so re-deriving per file could index file 1 in one partition
            // and file 5 in four. That would invalidate the disk cache for every partition (the count is part
            // of IndexingEngine.ToString(), which is the cache key) and leave files within one run searched
            // under different partitionings, whose PSM-level statistics are then not comparable.
            if (decidedPartitions == null)
            {
                int suggested = IndexPartitioning.SuggestTotalPartitions(proteinList, parameters, fixedModifications,
                    variableModifications, silacLabels, startLabel, endLabel, maxFragmentSize, parameters.TotalPartitions,
                    out long estimatedBytes, out long budgetBytes, out bool cappedByMemory, out long estimatedFragmentEntries);

                decidedPartitions = suggested;

                if (suggested > parameters.TotalPartitions)
                {
                    foreach (string warning in IndexPartitioning.PartitionWarnings(parameters.TotalPartitions,
                                 suggested, estimatedBytes, budgetBytes, cappedByMemory, estimatedFragmentEntries,
                                 proteinList.Count))
                    {
                        Warn(warning);
                    }
                }
            }

            return decidedPartitions.Value <= parameters.TotalPartitions
                ? parameters
                : parameters.CloneWithNewTotalPartitions(decidedPartitions.Value);
        }

        /// <summary>
        /// Re-writes TmtDesign.txt, if there is one beside the spectra files, for the files this task wrote, each named
        /// <c>{file name}{derivedSuffix}.mzML</c> in <paramref name="outputFolder"/>: calibration's -calib and averaging's
        /// -averaged files. The search looks for it beside the files it searches, so without this a TMT search after
        /// either task quantified no channel. <paramref name="derivedFilesAre"/> says what the files are in a warning
        /// ("calibrated", "averaged").
        /// </summary>
        protected void UpdateTmtDesignFile(List<string> currentRawFileList, string outputFolder, string derivedSuffix, string derivedFilesAre)
        {
            string designPath = Path.Combine(Directory.GetParent(currentRawFileList.First()).FullName, GlobalVariables.TmtExperimentalDesignFileName);
            if (!File.Exists(designPath))
            {
                DeleteEarlierTmtDesign(designPath, outputFolder);
                return;
            }

            List<TmtFileInfo> originalDesign = TmtExperimentalDesign.Read(designPath, currentRawFileList, out var errors);
            if (errors.Any())
            {
                Warn($"{GlobalVariables.TmtExperimentalDesignFileName} was not re-written for the {derivedFilesAre} files: " + string.Join(" ", errors));
                DeleteEarlierTmtDesign(designPath, outputFolder);
                return;
            }

            List<TmtFileInfo> derivedDesign = originalDesign
                .Select(file => new TmtFileInfo(DerivedFilePath(file.FullFilePathWithExtension, outputFolder, derivedSuffix),
                    file.Plex, file.Fraction, file.TechnicalReplicate, file.Annotations))
                .ToList();

            if (!SamePath(Path.Combine(outputFolder, GlobalVariables.TmtExperimentalDesignFileName), designPath))
            {
                // Into the output folder by name: a file this task wrote nothing for keeps its original path, so the first
                // file's folder can be the input folder, and the input design must not be overwritten.
                _ = TmtExperimentalDesign.Write(derivedDesign, outputFolder);
                return;
            }

            // The output folder holds the input design. Its rows describe the input files, which are still there, so they
            // are kept and the written files' rows are added below them.
            List<TmtFileInfo> derivedFiles = derivedDesign
                .Where((file, i) => !SamePath(file.FullFilePathWithExtension, originalDesign[i].FullFilePathWithExtension))
                .ToList();
            if (derivedFiles.Any())
            {
                _ = TmtExperimentalDesign.AddRows(designPath, derivedFiles);
            }
        }

        private static bool SamePath(string a, string b) =>
            string.Equals(Path.GetFullPath(a), Path.GetFullPath(b), StringComparison.OrdinalIgnoreCase);

        /// <summary>
        /// Deletes a TmtDesign.txt an earlier run wrote into <paramref name="outputFolder"/>, for a run that writes none.
        /// Nothing empties a task folder before a run, so the search after this task would read it as describing this
        /// run's files. The input design <paramref name="inputDesignPath"/> is never deleted, even when the output folder
        /// is the input folder.
        /// </summary>
        private static void DeleteEarlierTmtDesign(string inputDesignPath, string outputFolder)
        {
            string earlierDesign = Path.Combine(outputFolder, GlobalVariables.TmtExperimentalDesignFileName);
            if (!SamePath(earlierDesign, inputDesignPath))
            {
                File.Delete(earlierDesign);
            }
        }

        /// <summary>
        /// The file the next task searches in place of <paramref name="originalFilePath"/>: the <paramref name="derivedSuffix"/>
        /// mzML this run wrote for it, or the original itself for a file it wrote none for. EverythingRunnerEngine passes
        /// the original on for any file missing from MyTaskResults.NewSpectra: one calibration could not calibrate (not
        /// the copy calibration writes to its output folder), a type the task skips, and a file a cancelled run never
        /// reached. The derived name goes through ToSafeOutputPath, as both tasks' run loops do, so a name trimmed to fit
        /// the path cap is named trimmed.
        /// </summary>
        private string DerivedFilePath(string originalFilePath, string outputFolder, string derivedSuffix)
        {
            string derived = Path.Combine(outputFolder, Path.GetFileNameWithoutExtension(originalFilePath) + derivedSuffix + ".mzML")
                .ToSafeOutputPath(derivedSuffix + ".mzML");
            // ignoring case, as TmtExperimentalDesign.Read matches the design's File column to the spectra files
            return MyTaskResults.NewSpectra.FirstOrDefault(written => SamePath(written, derived)) ?? originalFilePath;
        }

        protected static void Warn(string v)
        {
            WarnHandler?.Invoke(null, new StringEventArgs(v, null));
        }

        protected void Log(string v, List<string> nestedIds)
        {
            LogHandler?.Invoke(this, new StringEventArgs(v, nestedIds));
        }

        protected void NewCollection(string displayName, List<string> nestedIds)
        {
            NewCollectionHandler?.Invoke(this, new StringEventArgs(displayName, nestedIds));
        }

        private static List<string> GetModsTypesFromString(string value)
        {
            return value.Split(new string[] { "\t" }, StringSplitOptions.RemoveEmptyEntries).ToList();
        }

        private static List<(string, string)> GetModsFromString(string value)
        {
            return value.Split(new string[] { "\t\t" }, StringSplitOptions.RemoveEmptyEntries).Select(b => (b.Split('\t').First(), b.Split('\t').Last())).ToList();
        }

        private void SingleEngineHandlerInTask(object sender, SingleEngineFinishedEventArgs e)
        {
            MyTaskResults.AddResultText(e.ToString());
        }

        private void FinishedSingleTask(string displayName)
        {
            FinishedSingleTaskHandler?.Invoke(this, new SingleTaskEventArgs(displayName));
        }

        private void StartingSingleTask(string displayName)
        {
            StartingSingleTaskHander?.Invoke(this, new SingleTaskEventArgs(displayName));
        }

        #endregion

        private static IEnumerable<Type> GetSubclassesAndItself(Type type)
        {
            yield return type;
        }

        private static bool SameSettings(string pathToOldParamsFile, IndexingEngine indexEngine)
        {
            using (StreamReader reader = new StreamReader(pathToOldParamsFile))
            {
                if (reader.ReadToEnd().Equals(indexEngine.ToString()))
                {
                    return true;
                }
            }
            return false;
        }

        protected void EngineCrashed(string engineName, Exception e)
        {
            var outPath = Path.Combine(OutputFolder, $"{engineName}_crash.txt");
            e.Data.Add("folder", OutputFolder);
            using (StreamWriter file = new StreamWriter(outPath))
            {
                file.WriteLine(GlobalVariables.MetaMorpheusVersion.Equals("1.0.0.0") ? "MetaMorpheus: Not a release version" : "MetaMorpheus: version " + GlobalVariables.MetaMorpheusVersion);
                file.WriteLine(SystemInfo.CompleteSystemInfo()); //OS, OS Version, .Net Version, RAM, processor count, MSFileReader .dll versions X3
                file.Write("e: " + e);
                file.Write("e.Message: " + e.Message);
                file.Write("e.InnerException: " + e.InnerException);
                file.Write("e.Source: " + e.Source);
                file.Write("e.StackTrace: " + e.StackTrace);
                file.Write("e.TargetSite: " + e.TargetSite);
            }

            Warn($"{engineName} engine Crashed! Error written to {outPath}");
        }

        #region Peptide Indexing

        public const string IndexFolderName = "DatabaseIndex";
        public const string IndexEngineParamsFileName = "indexEngine.params";
        public const string PeptideIndexFileName = "peptideIndex.bin";
        public const string FragmentIndexFileName = "fragmentIndex.bin";
        public const string SecondIndexEngineParamsFileName = "secondIndexEngine.params";
        public const string SecondFragmentIndexFileName = "secondFragmentIndex.bin";
        public const string PrecursorIndexFileName = "precursorIndex.bin";
        private static void WritePeptideIndex(List<IBioPolymerWithSetMods> peptideIndex, string peptideIndexFileName)
            => WritePeptideIndex(peptideIndex.Cast<PeptideWithSetModifications>().ToList(), peptideIndexFileName);

        private static void WritePeptideIndex(List<PeptideWithSetModifications> peptideIndex, string peptideIndexFileName)
        {
            // The full sequence is the only part of a peptide's modifications that is written: ReadPeptideIndex rebuilds
            // them from it. Digestion may leave it to be built when first read (mzLib builds it lazily for the many
            // peptides a search never reports), so read it for every peptide before writing any.
            foreach (PeptideWithSetModifications peptide in peptideIndex)
            {
                _ = peptide.FullSequence;
            }

            var messageTypes = GetSubclassesAndItself(typeof(List<PeptideWithSetModifications>));
            var ser = new NetSerializer.Serializer(messageTypes);

            WriteThroughTemporaryFile(peptideIndexFileName, file => ser.Serialize(file, peptideIndex));
        }

        /// <summary>
        /// Cast rather than OfType, to match the write side one method up. Both respond to the same
        /// violated precondition -- a cached index is only reachable when indexIsCacheable, which is
        /// AnalyteType != Oligo -- and they must fail the same way. OfType here would drop the oligos
        /// and carry on with whatever proteins remained, returning a plausible index silently built
        /// from a subset of the database; the write side already throws on the first oligo.
        /// </summary>
        private static List<IBioPolymerWithSetMods> ReadPeptideIndex(string peptideIndexFileName, IEnumerable<IBioPolymer> allKnownBioPolymers, int maxThreads)
            => ReadPeptideIndex(peptideIndexFileName, allKnownBioPolymers.Cast<Protein>().ToList(), maxThreads)
                .Cast<IBioPolymerWithSetMods>().ToList();

        private static List<PeptideWithSetModifications> ReadPeptideIndex(string peptideIndexFileName, List<Protein> allKnownProteins, int maxThreads)
        {
            var messageTypes = GetSubclassesAndItself(typeof(List<PeptideWithSetModifications>));
            var ser = new NetSerializer.Serializer(messageTypes);
            List<PeptideWithSetModifications> peptideIndex;
            using (var file = File.OpenRead(peptideIndexFileName))
            {
                peptideIndex = (List<PeptideWithSetModifications>)ser.Deserialize(file);
            }

            // populate dictionaries of known proteins for deserialization
            Dictionary<string, Protein> proteinDictionary = new Dictionary<string, Protein>();
            foreach (Protein protein in allKnownProteins)
            {
                if (!proteinDictionary.ContainsKey(protein.Accession))
                {
                    proteinDictionary.Add(protein.Accession, protein);
                }
                else if (proteinDictionary[protein.Accession].BaseSequence != protein.BaseSequence)
                {
                    throw new MetaMorpheusException($"The protein database contained multiple proteins with accession {protein.Accession} ! This is not allowed for index-based searches (modern, non-specific, crosslink searches)");
                }
            }

            // get digestion info from file
            var storedDigestParams = GetDigestionParamsFromFile(Path.Combine(Path.GetDirectoryName(peptideIndexFileName), "DigestionParameters.toml"));

            // get non-serialized information for the peptides (proteins, mod info)
            //
            // Each peptide is restored from its own fields and three lookups that nothing writes to from here on, so the peptides are
            // independent of each other and the result does not depend on how they are shared out between threads. Restoring them on
            // one thread was about half of reading back an index: 7 of 13 s for the bottom-up nightly's 9.25 M peptides, all on one
            // core. A peptide that cannot be restored stops the read with the exception the one-thread loop threw, the one at the
            // lowest position, so a stale or damaged cache is reported exactly as before.
            if (peptideIndex.Count > 0)
            {
                int firstFailedPosition = int.MaxValue;
                Exception firstFailure = null;
                object failureLock = new object();
                Parallel.ForEach(Partitioner.Create(0, peptideIndex.Count), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, maxThreads) }, range =>
                {
                    for (int i = range.Item1; i < range.Item2; i++)
                    {
                        try
                        {
                            peptideIndex[i].SetNonSerializedPeptideInfo(GlobalVariables.AllModsKnownDictionary, proteinDictionary, storedDigestParams);
                        }
                        catch (Exception e)
                        {
                            lock (failureLock)
                            {
                                if (i < firstFailedPosition)
                                {
                                    firstFailedPosition = i;
                                    firstFailure = e;
                                }
                            }
                            return; // nothing later in this range can be the first failure
                        }
                    }
                });

                if (firstFailure != null)
                {
                    System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(firstFailure).Throw();
                }
            }

            return peptideIndex;
        }

        private static DigestionParams GetDigestionParamsFromFile(string path)
        {
            var digestionParams = Toml.ReadFile<DigestionParams>(path, MetaMorpheusTask.tomlConfig);

            return digestionParams;
        }

        // "MMFI" — guards against reading a file written by a different layout. The file name also changed
        // when this replaced NetSerializer, so an index cached by an older version is simply not found and
        // gets rebuilt rather than misread.
        private const int FragmentIndexMagic = 0x4946_4D4D;
        // "MMPI"
        private const int PrecursorIndexMagic = 0x4950_4D4D;
        // 2: the fragment index went from bin counts + concatenated ids to the compressed sparse row pair
        private const int FragmentIndexFormatVersion = 2;

        /// <summary>
        /// The two arrays behind a <see cref="FragmentIndex"/>, written as raw little-endian int32 in bulk.
        /// NetSerializer walked every list and every element individually; a fragment index has millions of
        /// bins and hundreds of millions of entries, so the per-object cost dominated. Now that the in-memory
        /// form is already flat, reading it back is a pair of array fills rather than a rebuild.
        /// </summary>
        private static void WriteFragmentIndex(FragmentIndex fragmentIndex, string fragmentIndexFileName)
        {
            WriteThroughTemporaryFile(fragmentIndexFileName, file =>
            {
                Span<int> header = stackalloc int[4];
                header[0] = FragmentIndexMagic;
                header[1] = FragmentIndexFormatVersion;
                header[2] = fragmentIndex.BinStart.Length;
                header[3] = fragmentIndex.PeptideIds.Length;
                file.Write(MemoryMarshal.AsBytes(header));

                WriteInt32Bulk(file, fragmentIndex.BinStart);
                WriteInt32Bulk(file, fragmentIndex.PeptideIds);
            });
        }

        /// <summary>
        /// Writes under a temporary name and moves the file into place only once the write has finished, so a
        /// cached index under its real name is always complete. Written straight to the real name, a write cut
        /// short -- a killed process, a full disk -- left a valid header over a short payload, which the header
        /// check in CheckFiles accepted: GenerateIndexes then rebuilt on every run, and GenerateSecondIndexes,
        /// which has no recovery, crashed.
        ///
        /// A failed write deletes its partial file before the exception goes on. The partial file is as large as the
        /// index, and a full disk is the likeliest reason for the failure.
        /// </summary>
        private static void WriteThroughTemporaryFile(string fileName, Action<FileStream> write)
        {
            string partialFileName = fileName + ".partial";
            try
            {
                using (var file = new FileStream(partialFileName, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20))
                {
                    write(file);
                }
            }
            catch
            {
                File.Delete(partialFileName);
                throw;
            }
            File.Move(partialFileName, fileName, overwrite: true);
        }

        private static FragmentIndex ReadFragmentIndex(string fragmentIndexFileName)
        {
            using var file = new FileStream(fragmentIndexFileName, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20);

            Span<int> header = stackalloc int[4];
            file.ReadExactly(MemoryMarshal.AsBytes(header));
            if (header[0] != FragmentIndexMagic || header[1] != FragmentIndexFormatVersion)
            {
                throw new MetaMorpheusException($"{fragmentIndexFileName} is not a fragment index this version can read.");
            }

            var binStart = new int[header[2]];
            var peptideIds = new int[header[3]];
            ReadInt32Bulk(file, binStart);
            ReadInt32Bulk(file, peptideIds);

            return new FragmentIndex(binStart, peptideIds);
        }

        /// <summary>
        /// The precursor index is still a <see cref="List{T}"/> array: it is appended to after construction by
        /// AddInteriorTerminalModsToPrecursorIndex, so it cannot be built with the count-then-fill pass a
        /// compressed layout needs. Kept in the same flat format as before.
        /// </summary>
        private static void WritePrecursorIndex(List<int>[] precursorIndex, string precursorIndexFileName)
            => WriteThroughTemporaryFile(precursorIndexFileName, file => WritePrecursorIndexPayload(precursorIndex, file));

        private static void WritePrecursorIndexPayload(List<int>[] precursorIndex, FileStream file)
        {
            var counts = new int[precursorIndex.Length];
            for (int i = 0; i < precursorIndex.Length; i++)
            {
                counts[i] = precursorIndex[i]?.Count ?? 0;
            }

            Span<int> header = stackalloc int[3];
            header[0] = PrecursorIndexMagic;
            header[1] = FragmentIndexFormatVersion;
            header[2] = precursorIndex.Length;
            file.Write(MemoryMarshal.AsBytes(header));
            WriteInt32Bulk(file, counts);

            var buffer = new int[1 << 20];
            int staged = 0;
            foreach (List<int> bin in precursorIndex)
            {
                if (bin == null || bin.Count == 0)
                {
                    continue;
                }

                ReadOnlySpan<int> ids = CollectionsMarshal.AsSpan(bin);
                while (!ids.IsEmpty)
                {
                    if (staged == buffer.Length)
                    {
                        file.Write(MemoryMarshal.AsBytes(buffer.AsSpan(0, staged)));
                        staged = 0;
                    }

                    int take = Math.Min(buffer.Length - staged, ids.Length);
                    ids.Slice(0, take).CopyTo(buffer.AsSpan(staged));
                    staged += take;
                    ids = ids.Slice(take);
                }
            }

            if (staged > 0)
            {
                file.Write(MemoryMarshal.AsBytes(buffer.AsSpan(0, staged)));
            }
        }

        private static List<int>[] ReadPrecursorIndex(string precursorIndexFileName)
        {
            using var file = new FileStream(precursorIndexFileName, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20);

            Span<int> header = stackalloc int[3];
            file.ReadExactly(MemoryMarshal.AsBytes(header));
            if (header[0] != PrecursorIndexMagic || header[1] != FragmentIndexFormatVersion)
            {
                throw new MetaMorpheusException($"{precursorIndexFileName} is not a precursor index this version can read.");
            }

            var counts = new int[header[2]];
            ReadInt32Bulk(file, counts);

            var precursorIndex = new List<int>[counts.Length];
            for (int i = 0; i < counts.Length; i++)
            {
                if (counts[i] == 0)
                {
                    continue;
                }

                var bin = new List<int>(counts[i]);
                CollectionsMarshal.SetCount(bin, counts[i]);
                ReadInt32Bulk(file, CollectionsMarshal.AsSpan(bin));
                precursorIndex[i] = bin;
            }

            return precursorIndex;
        }

        private static void WriteInt32Bulk(Stream stream, int[] values)
        {
            // Span byte length is an int, so a >512 M-element array has to go out in chunks
            const int chunk = 1 << 24;
            for (int offset = 0; offset < values.Length; offset += chunk)
            {
                int count = Math.Min(chunk, values.Length - offset);
                stream.Write(MemoryMarshal.AsBytes(values.AsSpan(offset, count)));
            }
        }

        private static void ReadInt32Bulk(Stream stream, Span<int> destination)
        {
            const int chunk = 1 << 24;
            while (!destination.IsEmpty)
            {
                int count = Math.Min(chunk, destination.Length);
                stream.ReadExactly(MemoryMarshal.AsBytes(destination.Slice(0, count)));
                destination = destination.Slice(count);
            }
        }

        internal static string GetExistingFolderWithIndices(IndexingEngine indexEngine, List<DbForTask> dbFilenameList)
        {
            foreach (var database in dbFilenameList)
            {
                string baseDir = Path.GetDirectoryName(database.FilePath);
                DirectoryInfo indexDirectory = new DirectoryInfo(Path.Combine(baseDir, IndexFolderName));

                if (!Directory.Exists(indexDirectory.FullName))
                {
                    // Keep looking, as the loop already does when this folder holds no match. Returning
                    // here made whether a later database's index is found depend on whether the first
                    // database happens to have an index folder of its own.
                    continue;
                }

                // all directories in the same directory as the bioPolymer database
                DirectoryInfo[] directories = indexDirectory.GetDirectories();

                // look in each subdirectory to find indexes folder
                foreach (DirectoryInfo possibleFolder in directories)
                {
                    string result = CheckFiles(indexEngine, possibleFolder);

                    if (result != null)
                    {
                        return result;
                    }
                }
            }

            return null;
        }

        /// <summary>
        /// A folder is a cache hit only if its binary indexes carry a header this build can read. On existence
        /// alone a stale folder fails in the reader instead, which GenerateSecondIndexes does not recover from.
        /// </summary>
        private static string CheckFiles(IndexingEngine indexEngine, DirectoryInfo folder)
        {
            string paramsFile = Path.Combine(folder.FullName, IndexEngineParamsFileName);
            string fragmentIndexFile = Path.Combine(folder.FullName, FragmentIndexFileName);
            string precursorIndexFile = Path.Combine(folder.FullName, PrecursorIndexFileName);
            string secondFragmentIndexFile = Path.Combine(folder.FullName, SecondFragmentIndexFileName);

            if (File.Exists(paramsFile) &&
                File.Exists(Path.Combine(folder.FullName, PeptideIndexFileName)) &&
                File.Exists(fragmentIndexFile) &&
                (File.Exists(precursorIndexFile) || !indexEngine.GeneratePrecursorIndex) &&
                SameSettings(paramsFile, indexEngine) &&
                HasReadableIndexHeader(fragmentIndexFile, FragmentIndexMagic) &&
                (!indexEngine.GeneratePrecursorIndex || HasReadableIndexHeader(precursorIndexFile, PrecursorIndexMagic)) &&
                // written on demand by GenerateSecondIndexes, so absent is fine and stale is not
                (!File.Exists(secondFragmentIndexFile) || HasReadableIndexHeader(secondFragmentIndexFile, FragmentIndexMagic)))
            {
                return folder.FullName;
            }
            return null;
        }

        /// <summary>
        /// The magic and format version the readers check, read at folder-selection time, and a file at least as
        /// long as the header says its payload is. Any failure to get at them is a miss, since the reader would
        /// fail on the same file.
        ///
        /// The length is what catches a truncated file: a write cut short keeps a valid header. The fragment index
        /// is exactly its header plus two arrays whose lengths the header gives. The precursor index's bins are
        /// variable, so only its counts array is known from the header, which still catches a file cut off
        /// before the bins; reading every count to size the rest would cost a full read at selection time.
        /// </summary>
        private static bool HasReadableIndexHeader(string indexFileName, int expectedMagic)
        {
            bool isFragmentIndex = expectedMagic == FragmentIndexMagic;
            Span<int> header = stackalloc int[isFragmentIndex ? 4 : 3];
            long fileLength;
            try
            {
                using var file = new FileStream(indexFileName, FileMode.Open, FileAccess.Read, FileShare.Read);
                fileLength = file.Length;
                file.ReadExactly(MemoryMarshal.AsBytes(header));
            }
            catch
            {
                return false;
            }

            if (header[0] != expectedMagic || header[1] != FragmentIndexFormatVersion)
            {
                return false;
            }

            long headerBytes = header.Length * sizeof(int);
            if (isFragmentIndex)
            {
                // FragmentIndex needs at least one bin offset
                return header[2] >= 1 && header[3] >= 0 &&
                       fileLength == headerBytes + sizeof(int) * ((long)header[2] + header[3]);
            }

            return header[2] >= 0 && fileLength >= headerBytes + sizeof(int) * (long)header[2];
        }

        private static void WriteIndexEngineParams(IndexingEngine indexEngine, string fileName)
        {
            using (StreamWriter output = new StreamWriter(fileName))
            {
                output.Write(indexEngine);
            }

            Toml.WriteFile(indexEngine.CommonParameters.DigestionParams, Path.Combine(Path.GetDirectoryName(fileName), "DigestionParameters.toml"), tomlConfig);
        }

        private static string GenerateOutputFolderForIndices(List<DbForTask> dbFilenameList)
        {
            var pathToIndexes = Path.Combine(Path.GetDirectoryName(dbFilenameList.First().FilePath), IndexFolderName);
            if (!File.Exists(pathToIndexes))
            {
                Directory.CreateDirectory(pathToIndexes);
            }
            // The folder name is a timestamp with one-second resolution, so two partitions indexed within
            // the same second used to land in the same folder and overwrite each other's indexEngine.params
            // and peptideIndex.ind. That leaves the earlier partition's index unfindable, which is fatal for
            // XL search: its second round re-reads each partition's peptide index and gets null instead.
            // Only reachable when indexing is fast enough for two partitions to finish inside one second.
            string stamp = DateTime.Now.ToString("yyyy-MM-dd-HH-mm-ss", CultureInfo.InvariantCulture);
            var folder = Path.Combine(pathToIndexes, stamp);
            for (int disambiguator = 1; Directory.Exists(folder); disambiguator++)
            {
                folder = Path.Combine(pathToIndexes, $"{stamp}-{disambiguator}");
            }
            Directory.CreateDirectory(folder);
            return folder;
        }

        /// <summary>
        /// Convenience overload for the protein-only tasks (cross-link, glyco, calibration, non-specific),
        /// which index peptides and want them back typed as peptides. Distinguished by the ref parameter,
        /// so it cannot be ambiguous with the general one.
        /// </summary>
        public void GenerateIndexes(IndexingEngine indexEngine, List<DbForTask> dbFilenameList, ref List<PeptideWithSetModifications> peptideIndex,
            ref FragmentIndex fragmentIndex, ref List<int>[] precursorIndex, IEnumerable<IBioPolymer> allKnownProteins, string taskId)
        {
            List<IBioPolymerWithSetMods> bioPolymerIndex = null;
            GenerateIndexes(indexEngine, dbFilenameList, ref bioPolymerIndex, ref fragmentIndex, ref precursorIndex, allKnownProteins, taskId);
            peptideIndex = bioPolymerIndex?.Cast<PeptideWithSetModifications>().ToList();
        }

        /// <param name="writeCacheInBackground">Return as soon as the index is built and write its cache on another thread; see
        /// <see cref="FinishWritingIndexCache"/>, which a caller passing true must reach before its task ends.</param>
        public void GenerateIndexes(IndexingEngine indexEngine, List<DbForTask> dbFilenameList, ref List<IBioPolymerWithSetMods> peptideIndex, ref FragmentIndex fragmentIndex, ref List<int>[] precursorIndex, IEnumerable<IBioPolymer> allKnownProteins, string taskId,
            bool writeCacheInBackground = false)
        {
            if (writeCacheInBackground && TryReadIndexBeingCached(indexEngine, allKnownProteins, taskId, ref peptideIndex, ref fragmentIndex))
            {
                return;
            }

            // a cache still being written cannot be found yet, so it would be built and written again
            FinishWritingIndexCache();

            bool successfullyReadIndices = false;

            // The on-disk peptide index only round-trips peptides: OligoWithSetMods is neither
            // [Serializable] nor able to restore its parent the way SetNonSerializedPeptideInfo does for
            // PeptideWithSetModifications. Nucleic acid databases are small, so build in memory each
            // time rather than block oligo searches on an mzLib serialization change.
            bool indexIsCacheable = GlobalVariables.AnalyteType != AnalyteType.Oligo;

            string pathToFolderWithIndices = indexIsCacheable ? GetExistingFolderWithIndices(indexEngine, dbFilenameList) : null;

            if (pathToFolderWithIndices != null) //if indexes exist
            {
                try
                {
                    Status("Reading peptide index...", new List<string> { taskId });
                    peptideIndex = ReadPeptideIndex(Path.Combine(pathToFolderWithIndices, PeptideIndexFileName), allKnownProteins, indexEngine.CommonParameters.MaxThreadsToUsePerFile);

                    Status("Reading fragment index...", new List<string> { taskId });
                    fragmentIndex = ReadFragmentIndex(Path.Combine(pathToFolderWithIndices, FragmentIndexFileName));

                    if (indexEngine.GeneratePrecursorIndex)
                    {
                        Status("Reading precursor index...", new List<string> { taskId });
                        precursorIndex = ReadPrecursorIndex(Path.Combine(pathToFolderWithIndices, PrecursorIndexFileName));
                    }

                    successfullyReadIndices = true;
                }
                catch (Exception e)
                {
                    // a new one is generated below; CheckFiles cannot anticipate every way a cached index
                    // goes bad, so report why rather than losing the reason
                    Warn("Could not read the existing index, so it is being rebuilt. Reason: " + e.Message);
                }
            }

            if (!successfullyReadIndices) //if we didn't find indexes with the same params
            {
                if (!indexIsCacheable)
                {
                    Status("Running Index Engine...", new List<string> { taskId });
                    var inMemoryResults = (IndexingResults)indexEngine.Run();
                    peptideIndex = inMemoryResults.PeptideIndex;
                    fragmentIndex = inMemoryResults.FragmentIndex;
                    precursorIndex = inMemoryResults.PrecursorIndex;
                    return;
                }

                var output_folderForIndices = GenerateOutputFolderForIndices(dbFilenameList);
                Status("Writing params...", new List<string> { taskId });
                var paramsFile = Path.Combine(output_folderForIndices, IndexEngineParamsFileName);
                WriteIndexEngineParams(indexEngine, paramsFile);
                FinishedWritingFile(paramsFile, new List<string> { taskId });

                Status("Running Index Engine...", new List<string> { taskId });
                var indexResults = (IndexingResults)indexEngine.Run();
                peptideIndex = indexResults.PeptideIndex;
                fragmentIndex = indexResults.FragmentIndex;
                precursorIndex = indexResults.PrecursorIndex;

                // the write may outlive this call, and a ref parameter cannot be captured
                List<IBioPolymerWithSetMods> peptidesToWrite = peptideIndex;
                FragmentIndex fragmentsToWrite = fragmentIndex;
                List<int>[] precursorsToWrite = precursorIndex;
                var peptideIndexWritten = new TaskCompletionSource(TaskCreationOptions.RunContinuationsAsynchronously);

                void WriteIndexCache()
                {
                    Status("Writing peptide index...", new List<string> { taskId });
                    //ShrinkPeptideIndex(peptideIndex);
                    var peptideIndexFile = Path.Combine(output_folderForIndices, PeptideIndexFileName);
                    try
                    {
                        WritePeptideIndex(peptidesToWrite, peptideIndexFile);
                    }
                    catch (Exception e)
                    {
                        peptideIndexWritten.TrySetException(e);
                        throw;
                    }
                    // written: the rest of the write must not keep millions of peptides reachable through post-search
                    peptidesToWrite = null;
                    FinishedWritingFile(peptideIndexFile, new List<string> { taskId });
                    peptideIndexWritten.TrySetResult();

                    Status("Writing fragment index...", new List<string> { taskId });
                    var fragmentIndexFile = Path.Combine(output_folderForIndices, FragmentIndexFileName);
                    WriteFragmentIndex(fragmentsToWrite, fragmentIndexFile);
                    FinishedWritingFile(fragmentIndexFile, new List<string> { taskId });

                    if (indexEngine.GeneratePrecursorIndex) //If a precursor index is specified (used for speedy semi and non-specific searches)
                    {
                        Status("Writing precursor index...", new List<string> { taskId });
                        var precursorIndexFile = Path.Combine(output_folderForIndices, PrecursorIndexFileName);
                        WritePrecursorIndex(precursorsToWrite, precursorIndexFile);
                        FinishedWritingFile(precursorIndexFile, new List<string> { taskId });
                    }
                }

                if (writeCacheInBackground)
                {
                    StartWritingIndexCache(WriteIndexCache);

                    // Kept only when no cache folder matched these settings, so the task's next lookup would find exactly the folder
                    // being written. After a cached index failed to read, the next lookup can find that folder again, as before.
                    if (pathToFolderWithIndices == null && !indexEngine.GeneratePrecursorIndex)
                    {
                        _indexBeingCached = new IndexBeingCached(indexEngine.ToString(), output_folderForIndices, fragmentIndex,
                            peptideIndexWritten.Task);
                    }
                }
                else
                {
                    WriteIndexCache();
                }
            }
        }

        /// <summary>
        /// The index this task built and is writing to its cache in the background, for the task's next lookup of the same settings.
        /// </summary>
        private sealed class IndexBeingCached
        {
            internal IndexBeingCached(string settings, string folder, FragmentIndex fragmentIndex, Task peptideIndexWritten)
            {
                Settings = settings;
                Folder = folder;
                FragmentIndex = fragmentIndex;
                PeptideIndexWritten = peptideIndexWritten;
            }

            /// <summary>What <see cref="WriteIndexEngineParams"/> wrote, and what <see cref="SameSettings"/> compares.</summary>
            internal string Settings { get; }
            internal string Folder { get; }
            internal FragmentIndex FragmentIndex { get; }
            /// <summary>Completes once the peptide index is in place under its real name.</summary>
            internal Task PeptideIndexWritten { get; }
        }

        private IndexBeingCached _indexBeingCached;

        /// <summary>
        /// Gives the next file of a Modern search the index the previous file built, without waiting for the whole cache to be
        /// written and reading it back. The peptides are read from the cache's peptide file, as a lookup that found the finished
        /// cache would read them, so they are the same objects that lookup returns. The fragment index is the built one itself:
        /// it is never changed after it is built, and the cache's fragment file holds its two arrays verbatim.
        ///
        /// The lookup this replaces would find the folder being written, and only that one: the index was built because no folder
        /// matched these settings, and a folder this task writes matches them. The cache write still goes on and is still finished
        /// before the task works out its results. Most of it is the fragment file, 2.3 GB for the bottom-up nightly's mouse
        /// database against 1.2 GB of peptides, and every file after the first read it back in full.
        ///
        /// Anything other than a clean reuse returns false, and the caller then does what it did before: finishes the write, which
        /// throws if the write failed, and looks the cache up on disk.
        /// </summary>
        private bool TryReadIndexBeingCached(IndexingEngine indexEngine, IEnumerable<IBioPolymer> allKnownProteins, string taskId,
            ref List<IBioPolymerWithSetMods> peptideIndex, ref FragmentIndex fragmentIndex)
        {
            IndexBeingCached kept = _indexBeingCached;
            if (kept == null || indexEngine.GeneratePrecursorIndex || !kept.Settings.Equals(indexEngine.ToString()))
            {
                return false;
            }

            try
            {
                kept.PeptideIndexWritten.Wait();
            }
            catch (AggregateException)
            {
                return false;
            }

            List<IBioPolymerWithSetMods> peptides;
            try
            {
                Status("Reading peptide index...", new List<string> { taskId });
                peptides = ReadPeptideIndex(Path.Combine(kept.Folder, PeptideIndexFileName), allKnownProteins, indexEngine.CommonParameters.MaxThreadsToUsePerFile);
            }
            catch (Exception)
            {
                return false;
            }

            peptideIndex = peptides;
            fragmentIndex = kept.FragmentIndex;
            return true;
        }

        /// <summary>
        /// The index cache write that GenerateIndexes left running on another thread, or null.
        /// </summary>
        private Task _indexCacheWrite;

        /// <summary>
        /// Writes an index cache on another thread, so the search can use the index while it is written.
        ///
        /// The write is the cost of keeping the index for a later task or run, and nothing in this task needs it. It is several
        /// gigabytes for a mammalian proteome: the bottom-up nightly's mouse database writes 3.5 GB, which took 151 s on a busy
        /// hard disk and 11 to 16 s on an NVMe drive, all of it before the first spectrum was searched.
        ///
        /// The files written are the ones a write on the calling thread makes. The index is not changed while it is searched,
        /// and nothing the search computes is part of the cache. A write still goes through a temporary file that is moved into
        /// place only once it is complete, so a write cut short leaves nothing under the real name. An earlier write still
        /// running is finished first.
        /// </summary>
        internal void StartWritingIndexCache(Action write)
        {
            FinishWritingIndexCache();
            _indexCacheWrite = Task.Run(write);
        }

        /// <summary>
        /// Stops keeping the index built for the task's next lookup (<see cref="TryReadIndexBeingCached"/>), without waiting for
        /// its cache write. For a task whose lookups are done and whose write may go on.
        /// </summary>
        protected internal void LetGoOfIndexBeingCached()
        {
            _indexBeingCached = null;
        }

        /// <summary>
        /// Waits for the index cache write left running on another thread, if there is one. If the write failed, this rethrows
        /// its exception as itself, not wrapped, and only once: the failure a write on the calling thread would have thrown,
        /// reported later. Every method that looks for a cache folder calls this first, because a cache still being written
        /// cannot be found. A task that writes in the background calls it before the task ends, so the cache is complete for
        /// the next task.
        /// </summary>
        protected internal void FinishWritingIndexCache()
        {
            // the index kept for the next lookup goes with the write that cached it
            _indexBeingCached = null;

            Task write = _indexCacheWrite;
            if (write == null)
            {
                return;
            }

            _indexCacheWrite = null;
            write.GetAwaiter().GetResult();
        }

        public void GenerateIndexes_PeptideOnly(IndexingEngine indexEngine, List<DbForTask> dbFilenameList, ref List<PeptideWithSetModifications> peptideIndex, ref List<int>[] precursorIndex, List<Protein> allKnownProteins, string taskId)
        {
            // a cache still being written cannot be found yet
            FinishWritingIndexCache();

            bool successfullyReadIndices = false;
            Exception readFailure = null;
            string pathToFolderWithIndices = GetExistingFolderWithIndices(indexEngine, dbFilenameList);

            if (pathToFolderWithIndices != null) //if indexes exist
            {
                try
                {
                    Status("Reading peptide index...", new List<string> { taskId });
                    peptideIndex = ReadPeptideIndex(Path.Combine(pathToFolderWithIndices, PeptideIndexFileName), allKnownProteins, indexEngine.CommonParameters.MaxThreadsToUsePerFile);

                    if (indexEngine.GeneratePrecursorIndex)
                    {
                        Status("Reading precursor index...", new List<string> { taskId });
                        precursorIndex = ReadPrecursorIndex(Path.Combine(pathToFolderWithIndices, PrecursorIndexFileName));
                    }

                    successfullyReadIndices = true;
                }
                catch (Exception e)
                {
                    // an old index may not be readable because it lacks information required by newer
                    // versions of MetaMorpheus, or because the database cannot be indexed at all --
                    // ReadPeptideIndex rejects duplicate accessions, for one. The index is rebuilt below
                    // either way; the reason is kept so it can be reported rather than disappearing.
                    readFailure = e;
                }
            }

            if (!successfullyReadIndices) //if we didn't find indexes with the same params
            {
                if (readFailure != null)
                {
                    Warn("Could not read the existing peptide index, so it is being rebuilt. Reason: " + readFailure.Message);
                }

                // Rebuilt in memory and deliberately not written to disk: a folder holding a peptide
                // index but no fragment index is never matched by CheckFiles, so writing one would only
                // leave an unusable directory behind on every run.
                Status("Running Index Engine...", new List<string> { taskId });
                var indexResults = (IndexingResults)indexEngine.Run();
                peptideIndex = indexResults.PeptideIndex.Cast<PeptideWithSetModifications>().ToList();

                if (indexEngine.GeneratePrecursorIndex)
                {
                    precursorIndex = indexResults.PrecursorIndex;
                }
            }
        }

        public void GenerateSecondIndexes(IndexingEngine indexEngine, IndexingEngine secondIndexEngine, List<DbForTask> dbFilenameList, ref FragmentIndex secondFragmentIndex, List<Protein> allKnownProteins, string taskId)
        {
            // a cache still being written cannot be found yet
            FinishWritingIndexCache();

            string pathToFolderWithIndices = GetExistingFolderWithIndices(indexEngine, dbFilenameList);
            if (!File.Exists(Path.Combine(pathToFolderWithIndices, SecondFragmentIndexFileName))) //if no indexes exist
            {
                Status("Writing params...", new List<string> { taskId });
                var paramsFile = Path.Combine(pathToFolderWithIndices, SecondIndexEngineParamsFileName);
                WriteIndexEngineParams(secondIndexEngine, paramsFile);
                FinishedWritingFile(paramsFile, new List<string> { taskId });

                Status("Running Index Engine...", new List<string> { taskId });
                var indexResults = (IndexingResults)secondIndexEngine.Run();
                secondFragmentIndex = indexResults.FragmentIndex;

                Status("Writing fragment index...", new List<string> { taskId });
                var fragmentIndexFile = Path.Combine(pathToFolderWithIndices, SecondFragmentIndexFileName);
                WriteFragmentIndex(secondFragmentIndex, fragmentIndexFile);
                FinishedWritingFile(fragmentIndexFile, new List<string> { taskId });
            }
            else //if we found indexes with the same params
            {
                Status("Reading fragment index...", new List<string> { taskId });
                secondFragmentIndex = ReadFragmentIndex(Path.Combine(pathToFolderWithIndices, SecondFragmentIndexFileName));
            }
        }

        #endregion

        /// <summary>
        /// Handle ambiguity when two theoretical bioPolymers in the
        /// search space have the same accession number.
        /// The accession must be unique for indexed searches
        ///
        /// RemoveAll is important because it references the location in memory, not the Equals
        /// </summary>
        protected static void SanitizeBioPolymerDatabase<TBioPolymer>(List<TBioPolymer> bioPolymers, TargetContaminantAmbiguity tcAmbiguity)
            where TBioPolymer : IBioPolymer
        {
            List<TBioPolymer> toRemove = new();
            bioPolymers.RemoveAll(p => p == null);
            foreach (var accessionGroup in bioPolymers.GroupBy(p => p.Accession)
                         .Where(group => group.Count() > 1) // only keep the ones with multiple entries sharing an accession
                         .Select(group => group.OrderBy(p => p.OneBasedPossibleLocalizedModifications.Count) // order by mods then truncation products (this is what was here before)
                             .ThenBy(p => p.TruncationProducts.Count)
                             .ToList()) // Individual ordered accession group to list from IEnumerable
                         .ToList()) // Collapse entire group and sort enumerable to a list so we can modify the bioPolymers collection. 
            {
                toRemove.Clear();
                string accession = accessionGroup.First().Accession;
                
                if (tcAmbiguity == TargetContaminantAmbiguity.RenameProtein)
                {
                    int bioPolymerNumber = 1;
                    Warn("The protein '" + accession + "' has multiple entries. Protein accessions must be unique. Protein " + accession + " was renamed.");
                    foreach (var originalBioPolymer in accessionGroup)
                    {
                        //accession is private and there's no clone method, so we need to make a whole new bioPolymer... TODO: put this in mzlib
                        //use PROTEIN_D1 instead of PROTEIN_1 so it doesn't look like an isoform (D for Duplicate)
                        IBioPolymer renamed;
                        if (originalBioPolymer is RNA r)
                        {
                            renamed = new RNA(originalBioPolymer.BaseSequence, originalBioPolymer.Accession + "_D" + bioPolymerNumber,
                                r.OneBasedPossibleLocalizedModifications, r.FivePrimeTerminus, r.ThreePrimeTerminus, r.Name, r.Organism,
                                r.DatabaseFilePath, r.IsContaminant, r.IsDecoy, r.GeneNames, r.AdditionalDatabaseFields, r.TruncationProducts,
                                r.SequenceVariations, r.AppliedSequenceVariations, r.SampleNameForVariants, r.FullName);
                        }
                        else
                        {
                            Protein p = originalBioPolymer as Protein ?? throw new ArgumentException($"Database sanitization assumed BioPolymer was a protein when it was {originalBioPolymer.GetType()}");
                            renamed = new Protein(originalBioPolymer.BaseSequence, originalBioPolymer.Accession + "_D" + bioPolymerNumber, originalBioPolymer.Organism,
                                originalBioPolymer.GeneNames, originalBioPolymer.OneBasedPossibleLocalizedModifications, p.TruncationProducts, originalBioPolymer.Name, originalBioPolymer.FullName,
                                originalBioPolymer.IsDecoy, originalBioPolymer.IsContaminant, p.DatabaseReferences, p.SequenceVariations, p.AppliedSequenceVariations,
                                p.SampleNameForVariants, p.DisulfideBonds, p.SpliceSites, originalBioPolymer.DatabaseFilePath);
                        }

                        bioPolymers.Add((TBioPolymer)renamed);
                        bioPolymers.RemoveAll(m => ReferenceEquals(m, originalBioPolymer));
                        bioPolymerNumber++;
                    }

                    continue;
                }

                // if we are not renaming, we need to remove the duplicates
                if (tcAmbiguity == TargetContaminantAmbiguity.RemoveContaminant)
                {
                    // remove contaminants
                    toRemove.AddRange(accessionGroup.Where(p => p.IsContaminant));
                    if (toRemove.Any())
                    {
                        Warn($"The {GlobalVariables.AnalyteType.GetBioPolymerLabel()}s '" + accession + $"' has multiple entries. {GlobalVariables.AnalyteType.GetBioPolymerLabel()}s accessions must be unique. Contaminant {GlobalVariables.AnalyteType.GetBioPolymerLabel()}s " + accession + " was ignored.");
                    }
                }
                else if (tcAmbiguity == TargetContaminantAmbiguity.RemoveTarget)
                {
                    // remove targets
                    toRemove.AddRange(accessionGroup.Where(p => !p.IsDecoy && !p.IsContaminant));
                    if (toRemove.Any())
                    {
                        Warn($"The {GlobalVariables.AnalyteType.GetBioPolymerLabel()}s '" + accession + $"' has multiple entries. {GlobalVariables.AnalyteType.GetBioPolymerLabel()}s accessions must be unique. Target {GlobalVariables.AnalyteType.GetBioPolymerLabel()}s " + accession + " was ignored.");
                    }
                }

                //remove the bioPolymers specified above
                foreach (var bioPolymer in toRemove.Where(_ => accessionGroup.Count > 1))
                {
                    bioPolymers.RemoveAll(p => ReferenceEquals(p, bioPolymer));
                    accessionGroup.RemoveAll(p => ReferenceEquals(p, bioPolymer));
                }

                // most ambiguity should be handled by now, but for edge cases and decoys:
                // remove bioPolymers so that only 1 bioPolymer with this accession remains
                for (int i = 0; i < accessionGroup.Count - 1; i++) //-1 to keep the last one (most mods)
                {
                    bioPolymers.RemoveAll(p => ReferenceEquals(p, accessionGroup[i]));
                }
            }
        }

        /// <summary>
        /// Legacy TOML compatibility when ProductMassTolerance_LowRes is omitted, the helper falls back to ProductMassTolerance to keep constant result.
        /// </summary>
        /// <typeparam name="TTask"></typeparam>
        /// <param name="filePath"></param>
        /// <returns></returns>
        public static TTask ReadTaskTomlWithLowResFallback<TTask>(string filePath) where TTask : MetaMorpheusTask
        {
            TomlTable raw = Toml.ReadFile(filePath, tomlConfig);
            TTask task = raw.Get<TTask>();

            if (raw.ContainsKey(nameof(CommonParameters)))
            {
                TomlTable common = raw.Get<TomlTable>(nameof(CommonParameters));
                if (!common.ContainsKey(nameof(CommonParameters.ProductMassTolerance_LowRes)))
                {
                    // Legacy TOML behavior: omitted low-res follows product tolerance
                    task.CommonParameters.ProductMassTolerance_LowRes = task.CommonParameters.ProductMassTolerance;
                }
            }

            return task;
        }
    }
}


