using CommandLine;
using EngineLayer;
using EngineLayer.Util;
using Nett;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using TaskLayer;
using TaskLayer.ParallelSearch;

namespace MetaMorpheusCommandLine
{
    public class CommandLineSettings
    {
        public List<string> Spectra { get; private set; }
        public List<string> Tasks { get; private set; }
        public List<string> Databases { get; private set; }

        [Option('t', HelpText = "Single-task TOMLs (.toml file format); space-delimited")]
        public IEnumerable<string> _tasks { get; set; }

        [Option('d', HelpText = "Protein sequence databases (.fasta, .xml, .fasta.gz, .xml.gz file formats); space-delimited")]
        public IEnumerable<string> _databases { get; set; }

        [Option('s', HelpText = "Spectra to analyze (.raw, .mzML, .mgf, ms2.msalign file formats) or folder(s) containing spectra; space-delimited")]
        public IEnumerable<string> _spectra { get; set; }

        [Option('o', HelpText = "[Optional] Output folder")]
        public string OutputFolder { get; set; }

        [Option('g', HelpText = "[Optional] Generate default task tomls")]
        public bool GenerateDefaultTomls { get; set; }

        [Option('v', Default = VerbosityType.normal, HelpText = "[Optional] Determines how much text is written. Options are no output ('none'), minimal output and errors  ('minimal'), or normal ('normal')")]
        public VerbosityType Verbosity { get; set; }

        [Option("test", HelpText = "[Optional] Runs a small test search using a database and yeast data file included with this MetaMorpheus installation")]
        public bool RunMicroVignette { get; set; }

        [Option("mmsettings", HelpText = "[Optional] Path to MetaMorpheus settings")]
        public string CustomDataDirectory { get; set; }

        [Option("acceptThermoLicence", HelpText = "[Optional] Agree to the Thermo RawFileReader licence, which is required to read .raw files, and record the agreement. Prints the licence and does not prompt, so it can be used where no console is available to answer one. May be given on its own as a setup step, or alongside a run.")]
        public bool AcceptThermoLicence { get; set; }

        [Option("downloadPredictionWeights", HelpText = "[Optional] Download the weights that predicted spectral angles need (SearchParameters.UsePredictedSpectraForSpectralAngle), about 14 MB, from https://doi.org/10.5281/zenodo.25064622. They are kept per user, so this is done once and every later version of MetaMorpheus that uses the same weights finds them. The download is checked against the published file's size and SHA-256, and a file already there and correct is left alone. May be given on its own as a setup step, or alongside a run.")]
        public bool DownloadPredictionWeights { get; set; }

        [Option("auditSdrf", HelpText = "[Optional] Path to an SDRF file to audit for what it says about quantification. Read-only: prints a report and exits without running anything. Reports whether the design is channel-level, kit-only or not isobaric at all; the channels found and the plex they imply; where the plex came from; whether an isobaric modification is declared; and which of the eleven per-channel facts are present, absent or unparseable. Runs on its own: no task, database or spectra file is required, and it cannot be given alongside a run.")]
        public string AuditSdrf { get; set; }

        [Option("auditData", HelpText = "[Optional] Folder of downloaded data files to check the SDRF's comment[data file] entries against, reported as found or missing. Only meaningful with --auditSdrf.")]
        public string AuditDataDirectory { get; set; }

        [Option("sdrfDesign", HelpText = "[Optional] Path to a label-free SDRF file to turn into an ExperimentalDesign.tsv, which is written beside the first spectra file given with -s, where a run looks for it. It is read with mzLib's SdrfSearchDesign, the same check a pipeline can run before a search. The SDRF is first restricted to the spectra files with mzLib's SdrfSearchScope: a spectra file finds its rows by file name without extension, ignoring case and the -calib and -averaged suffixes MetaMorpheus adds, so a row naming X.raw stands for X.mzML or X-calib.mzML. Every spectra file must have a row; rows for other files are dropped, and what the restriction set aside is printed. A spectra file must find rows naming one file only: an SDRF that lists one run under two names (X.raw and X.mzML) is refused, so keep one row per run. Two spectra files that find the same rows (X.raw and X.mzML both given) are refused too: the first in name order keeps the rows and the other has none. Biological replicates and fractions are copied as the SDRF numbers them; a replicate number is added only where the SDRF gives none, and every added number is printed, as is any gap in a condition's replicate numbers. If the SDRF describes a design MetaMorpheus would reject, nothing is written and every reason is printed. An existing design file is never overwritten. Runs on its own: give -s, but no task or database. -o is ignored, with a warning, because a run reads the design only from beside its first spectra file. With --sdrfTag, a TMT, iTRAQ or DiLeu SDRF is read instead and TmtDesign.txt is written, its biological replicates copied as given. Exits 0 when the design was written, 2 for a settings error, 4 when the SDRF could not be read and 5 when the design was refused or a design file is already there.")]
        public string SdrfDesign { get; set; }

        [Option("sdrfCondition", HelpText = "[Optional] The SDRF columns the condition is built from, in order; space-delimited. A bare name such as 'genotype' means 'factor value[genotype]'; the 'factor value[' prefix may be given in any case; any other name with a '[', such as 'characteristics[cell type]', is that column. Values are joined with '_'. Without it, every factor value column makes the condition, in the SDRF's order, and the report says so; an SDRF with no factor value column is refused, naming any characteristic that differs between the samples, unless --sdrfSingleCondition states one condition. With --sdrfDesign, or in a run whose spectra files have an SDRF beside them, which then makes the run's experimental design (in a run, when none of these switches is given, the grouping stated when MetaMorpheus last wrote that design, kept in DesignFromSdrf.txt beside it, is used again, and the run says so).")]
        public IEnumerable<string> SdrfConditionColumns { get; set; }

        [Option("sdrfSingleCondition", HelpText = "[Optional] States that every sample is one condition, with this name. Never assumed: an SDRF with no factor value column is refused without it. Any factor value columns the SDRF has are set aside, and the report names them. Cannot be given with --sdrfCondition. With --sdrfDesign, or in a run whose spectra files have an SDRF beside them, which then makes the run's experimental design (in a run, when none of these switches is given, the grouping stated when MetaMorpheus last wrote that design, kept in DesignFromSdrf.txt beside it, is used again, and the run says so).")]
        public string SdrfSingleCondition { get; set; }

        [Option("sdrfUnknownFactorIsCondition", HelpText = "[Optional] States that files whose condition cell says nobody stated it ('not available', 'not applicable', or blank, read as 'not available') are a condition of their own. Without it, each such file is refused by name. With --sdrfDesign, or in a run whose spectra files have an SDRF beside them, which then makes the run's experimental design (in a run, when none of these switches is given, the grouping stated when MetaMorpheus last wrote that design, kept in DesignFromSdrf.txt beside it, is used again, and the run says so).")]
        public bool SdrfUnknownFactorIsCondition { get; set; }

        [Option("sdrfTag", HelpText = "[Optional] The isobaric kit the search uses, which makes --sdrfDesign read a TMT, iTRAQ or DiLeu SDRF and write TmtDesign.txt instead of ExperimentalDesign.tsv. Give the kit as the search names it: TMT6, TMT10, TMT11, TMT16, TMT18, iTRAQ4, iTRAQ8, diLeu4, diLeu12, or the search's multiplex modification (e.g. 'TMT11 on K'). TMTpro 16-plex may be given as TMT16, which checks the SDRF against its sixteen channels; MetaMorpheus searches it with its TMT18 label, and the design written reads as is under that. The kit is never guessed from the SDRF's labels: one kit's labels can be a subset of another's. The plex is read from the SDRF's comment[plex] column; give one of --sdrfPlexColumn, --sdrfPlexPattern, --sdrfSinglePlex to read it elsewhere.")]
        public string SdrfTag { get; set; }

        [Option("sdrfPlexColumn", HelpText = "[Optional] The SDRF column each row's plex is read from, by its exact name; without this, --sdrfPlexPattern or --sdrfSinglePlex, comment[plex] is read. With --sdrfTag, or in a run of an isobaric search whose spectra files have an SDRF beside them.")]
        public string SdrfPlexColumn { get; set; }

        [Option("sdrfPlexPattern", HelpText = "[Optional] A regular expression matched against each row's file name; the plex is its group named 'plex', else its first group. With --sdrfTag, or in a run of an isobaric search whose spectra files have an SDRF beside them.")]
        public string SdrfPlexPattern { get; set; }

        [Option("sdrfSinglePlex", HelpText = "[Optional] The name of the one plex every file belongs to. With --sdrfTag, or in a run of an isobaric search whose spectra files have an SDRF beside them.")]
        public string SdrfSinglePlex { get; set; }

        public enum VerbosityType { none, minimal, normal };

        public void ValidateCommandLineSettings()
        {
            Spectra = _spectra == null ? new List<string>() : _spectra.ToList();
            Tasks = _tasks == null ? new List<string>() : _tasks.ToList();
            Databases = _databases == null ? new List<string>() : _databases.ToList();

            // --auditSdrf reads one file, prints what it says and runs nothing else, so anything asking
            // for work alongside it is a contradiction. Refused rather than resolved by precedence, for
            // the same reason --auditData alone is refused below: honouring one flag and silently
            // dropping the other looks identical to honouring both, and exit 0 over an empty output
            // folder is indistinguishable from a successful run to anything checking the exit code.
            // Checked before every other rule so that it holds even for the flags that return early.
            // -o, -v and --mmsettings stay allowed: they modify a run, they do not ask for one.
            if (AuditSdrf != null)
            {
                List<string> asksForWorkAsWell = new List<string>();

                if (Tasks.Count > 0) { asksForWorkAsWell.Add("-t"); }
                if (Databases.Count > 0) { asksForWorkAsWell.Add("-d"); }
                if (Spectra.Count > 0) { asksForWorkAsWell.Add("-s"); }
                if (GenerateDefaultTomls) { asksForWorkAsWell.Add("-g"); }
                if (RunMicroVignette) { asksForWorkAsWell.Add("--test"); }
                if (AcceptThermoLicence) { asksForWorkAsWell.Add("--acceptThermoLicence"); }
                if (DownloadPredictionWeights) { asksForWorkAsWell.Add("--downloadPredictionWeights"); }
                if (SdrfDesign != null) { asksForWorkAsWell.Add("--sdrfDesign"); }

                if (asksForWorkAsWell.Count > 0)
                {
                    throw new MetaMorpheusException("--auditSdrf reads one file and runs nothing else, so it cannot be given with "
                        + string.Join(", ", asksForWorkAsWell) + ". Run the audit on its own.");
                }
            }

            // --auditData without --auditSdrf says to check data files against nothing. Rejected rather
            // than ignored, because silently dropping it looks identical to auditing with it. Checked
            // here, above the early return below, so that it holds for -g and --test too: those return
            // before any later rule runs, so a guard placed after them refuses the bare flag and lets
            // the same flag through unmentioned beside them.
            if (AuditDataDirectory != null && AuditSdrf == null)
            {
                throw new MetaMorpheusException("--auditData is only meaningful with --auditSdrf.");
            }

            // --sdrfDesign writes one design file and runs nothing, for the same reasons as --auditSdrf
            // above: a search given alongside it would be dropped or run design-less, and either looks
            // like success. -s is not work here: it names the files the design is for.
            if (SdrfDesign != null)
            {
                List<string> asksForWorkAsWell = new List<string>();

                if (Tasks.Count > 0) { asksForWorkAsWell.Add("-t"); }
                if (Databases.Count > 0) { asksForWorkAsWell.Add("-d"); }
                if (GenerateDefaultTomls) { asksForWorkAsWell.Add("-g"); }
                if (RunMicroVignette) { asksForWorkAsWell.Add("--test"); }
                if (AcceptThermoLicence) { asksForWorkAsWell.Add("--acceptThermoLicence"); }
                if (DownloadPredictionWeights) { asksForWorkAsWell.Add("--downloadPredictionWeights"); }

                if (asksForWorkAsWell.Count > 0)
                {
                    throw new MetaMorpheusException("--sdrfDesign writes a design file and runs nothing else, so it cannot be given with "
                        + string.Join(", ", asksForWorkAsWell) + ". Write the design, then run the search.");
                }
            }

            // These say how a design made from an SDRF is grouped: by --sdrfDesign, or by a run whose spectra files have an
            // SDRF beside them (the automatic design). Anything else has no design to group.
            bool makesADesign = SdrfDesign != null || Tasks.Count > 0;
            if (SdrfConditionColumns != null && SdrfConditionColumns.Any() && !makesADesign)
            {
                throw new MetaMorpheusException("--sdrfCondition is only meaningful with --sdrfDesign, or in a run.");
            }

            if (SdrfSingleCondition != null && !makesADesign)
            {
                throw new MetaMorpheusException("--sdrfSingleCondition is only meaningful with --sdrfDesign, or in a run.");
            }

            if (SdrfUnknownFactorIsCondition && !makesADesign)
            {
                throw new MetaMorpheusException("--sdrfUnknownFactorIsCondition is only meaningful with --sdrfDesign, or in a run.");
            }

            // Two answers to one question: which columns make the condition, or that there is one condition. Refused
            // rather than resolved by precedence, as the plex options are below.
            if (SdrfSingleCondition != null && SdrfConditionColumns != null && SdrfConditionColumns.Any())
            {
                throw new MetaMorpheusException("--sdrfCondition and --sdrfSingleCondition were both given. Give one: the columns "
                    + "build the condition from the SDRF, and a single condition makes every sample one condition.");
            }

            ValidateIsobaricSdrfDesignOptions();

            // -g writes the default tomls and stops, so the download would be dropped without a word.
            if (GenerateDefaultTomls && DownloadPredictionWeights)
            {
                throw new MetaMorpheusException("-g writes the default tomls and runs nothing else, so it cannot be given with "
                    + "--downloadPredictionWeights. Give each on its own.");
            }

            if ((GenerateDefaultTomls || RunMicroVignette) && OutputFolder == null)
            {
                throw new MetaMorpheusException("An output path must be specified with the -o parameter.");
            }

            if (GenerateDefaultTomls || RunMicroVignette)
            {
                return;
            }

            // --auditSdrf reads one file and prints what it found. It runs nothing, writes nothing and
            // needs no output folder, so holding it to a run's requirements would only stop it working.
            // Its own inputs are checked here rather than at the point of use, so a typo comes back as
            // a settings error before any setup happens.
            if (AuditSdrf != null)
            {
                if (!File.Exists(AuditSdrf))
                {
                    throw new MetaMorpheusException("The SDRF file to audit was not found: " + AuditSdrf);
                }

                if (AuditDataDirectory != null && !Directory.Exists(AuditDataDirectory))
                {
                    throw new MetaMorpheusException("The data folder to audit against was not found: " + AuditDataDirectory);
                }

                return;
            }

            // The design is checked against the files a run given the same -s would search, expanded the
            // same way, so that run reads it without error. No output folder: the file goes where the run
            // looks for it, beside the first spectra file.
            if (SdrfDesign != null)
            {
                if (!File.Exists(SdrfDesign))
                {
                    throw new MetaMorpheusException("The SDRF file was not found: " + SdrfDesign);
                }

                if (Spectra.Count < 1)
                {
                    throw new MetaMorpheusException("--sdrfDesign needs -s: the spectra files, or the folder of them, that the design is for.");
                }

                ExpandSpectraFolders();

                if (Spectra.Count < 1)
                {
                    throw new MetaMorpheusException("No spectra files were found in: " + string.Join(", ", _spectra));
                }

                return;
            }

            // --acceptThermoLicence on its own is a setup step - record the agreement and stop - so it
            // must not be held to the requirements of a run. Given alongside one it is only a modifier,
            // and falls through to the usual validation.
            if (AcceptThermoLicence && Tasks.Count < 1 && Databases.Count < 1 && Spectra.Count < 1)
            {
                return;
            }

            // --downloadPredictionWeights is a setup step in the same way: fetch a file once and stop.
            if (DownloadPredictionWeights && Tasks.Count < 1 && Databases.Count < 1 && Spectra.Count < 1)
            {
                return;
            }

            if (OutputFolder == null && Spectra.Count < 1 && Tasks.Count < 1 && Databases.Count < 1 && Spectra.Count < 1)
            {
                throw new MetaMorpheusException("Use the --help parameter to view all parameters (e.g., \"CMD.exe --help\")");
            }

            if (OutputFolder == null && Spectra.Count > 0)
            {
                var pathOfFirstSpectraFile = Path.GetDirectoryName(Spectra.First());
                OutputFolder = Path.Combine(pathOfFirstSpectraFile, @"$DATETIME");
            }

            if (Tasks.Count < 1)
            {
                throw new MetaMorpheusException("At least one task must be specified.");
            }

            if (Databases.Count < 1)
            {
                throw new MetaMorpheusException("At least one protein database must be specified.");
            }

            if (Spectra.Count < 1)
            {
                throw new MetaMorpheusException("At least one spectra file must be specified.");
            }

            ExpandSpectraFolders();

            IEnumerable<string> fileNames = Tasks.Concat(Databases).Concat(Spectra);

            foreach (string filename in fileNames)
            {
                // .d folders are directories, so we need to check for both files and .d directories
                bool isDotDDirectory = BrukerDataDirectory.IsDotDPath(filename) && Directory.Exists(filename);
                if (!File.Exists(filename) && !isDotDDirectory)
                {
                    throw new MetaMorpheusException("The following file does not exist: " + filename);
                }
            }

            foreach (string filename in Tasks)
            {
                string ext = Path.GetExtension(filename).ToLowerInvariant();

                if (ext != ".toml")
                {
                    throw new MetaMorpheusException("Tasks must be in .toml file format. Unrecognized file format: " + ext);
                }
            }

            foreach (string filename in Databases)
            {
                string ext = Path.GetExtension(filename).ToLowerInvariant();
                bool compressed = ext.EndsWith("gz"); // allows for .bgz and .tgz, too which are used on occasion
                ext = compressed ? Path.GetExtension(Path.GetFileNameWithoutExtension(filename)).ToLowerInvariant() : ext;

                if (!GlobalVariables.AcceptedDatabaseFormats.Contains(ext))
                {
                    throw new MetaMorpheusException("Unrecognized protein database file format: " + ext);
                }
            }

            foreach (string filename in Spectra)
            {
                string ext = Path.GetExtension(filename).ToLowerInvariant();

                if (!GlobalVariables.AcceptedSpectraFormats.Contains(ext))
                {
                    throw new MetaMorpheusException("Unrecognized spectra file format: " + ext);
                }
            }
        }

        public static void GenerateDefaultTaskTomls(string folderLocation)
        {
            try
            {
                if (!Directory.Exists(folderLocation))
                {
                    Directory.CreateDirectory(folderLocation);
                }

                CalibrationTask c = new CalibrationTask();
                Toml.WriteFile(c, Path.Combine(folderLocation, @"CalibrationTask.toml"), MetaMorpheusTask.tomlConfig);

                GptmdTask g = new GptmdTask();
                Toml.WriteFile(g, Path.Combine(folderLocation, @"GptmdTask.toml"), MetaMorpheusTask.tomlConfig);

                SearchTask s = new SearchTask();
                Toml.WriteFile(s, Path.Combine(folderLocation, @"SearchTask.toml"), MetaMorpheusTask.tomlConfig);

                XLSearchTask xl = new XLSearchTask();
                Toml.WriteFile(xl, Path.Combine(folderLocation, @"XLSearchTask.toml"), MetaMorpheusTask.tomlConfig);

                GlycoSearchTask glyco = new GlycoSearchTask();
                Toml.WriteFile(glyco, Path.Combine(folderLocation, @"GlycoSearchTask.toml"), MetaMorpheusTask.tomlConfig);

                // The filename stem matches the output folder Program.cs creates for this task
                // ("Task{N}AveragingTask"), keeping it consistent with the five above.
                SpectralAveragingTask averaging = new SpectralAveragingTask();
                Toml.WriteFile(averaging, Path.Combine(folderLocation, @"AveragingTask.toml"), MetaMorpheusTask.tomlConfig);

                ParallelSearchTask parallelSearch = new ParallelSearchTask();
                Toml.WriteFile(parallelSearch, Path.Combine(folderLocation, @"ParallelSearchTask.toml"), MetaMorpheusTask.tomlConfig);

                DiaLibrarySearchTask dia = new DiaLibrarySearchTask();
                Toml.WriteFile(dia, Path.Combine(folderLocation, @"DiaLibrarySearchTask.toml"), MetaMorpheusTask.tomlConfig);
            }
            catch (Exception e)
            {
                throw new MetaMorpheusException("Default tomls could not be written: " + e.Message);
            }
        }

        /// <summary>
        /// The options that make --sdrfDesign read an isobaric SDRF: each only with what it modifies, a kit
        /// MetaMorpheus knows, and at most one place to read the plex from; with none, the SDRF's comment[plex] column. The
        /// plex is never guessed.
        /// </summary>
        private void ValidateIsobaricSdrfDesignOptions()
        {
            var plexOptions = new List<string>();
            if (SdrfPlexColumn != null) { plexOptions.Add("--sdrfPlexColumn"); }
            if (SdrfPlexPattern != null) { plexOptions.Add("--sdrfPlexPattern"); }
            if (SdrfSinglePlex != null) { plexOptions.Add("--sdrfSinglePlex"); }

            if (SdrfTag == null)
            {
                // A run's automatic design takes its kit from the search task's multiplex label, so in a run a plex source
                // needs no --sdrfTag; it still needs to be one.
                if (plexOptions.Count > 0 && (SdrfDesign != null || Tasks.Count == 0))
                {
                    throw new MetaMorpheusException(string.Join(", ", plexOptions) + " " + (plexOptions.Count == 1 ? "is" : "are")
                        + " only meaningful with --sdrfTag, which names the isobaric kit, or in a run, whose search task names it.");
                }
                if (plexOptions.Count > 1)
                {
                    throw new MetaMorpheusException("Give at most one of --sdrfPlexColumn, --sdrfPlexPattern and --sdrfSinglePlex, "
                        + "to say where each file's plex is written; " + string.Join(" and ", plexOptions) + " were given.");
                }
                return;
            }

            if (SdrfDesign == null)
            {
                throw new MetaMorpheusException("--sdrfTag is only meaningful with --sdrfDesign.");
            }

            if (!Omics.Modifications.IsobaricMassTag.TryGetTagType(SdrfTag, out _))
            {
                throw new MetaMorpheusException("--sdrfTag '" + SdrfTag + "' is not an isobaric kit MetaMorpheus knows. Give one of "
                    + string.Join(", ", Enum.GetNames(typeof(Omics.Modifications.IsobaricMassTagType)))
                    + ", or the search's multiplex modification.");
            }

            // With none, the plex is read from the SDRF's comment[plex] column (ruled 2026-11-13).
            if (plexOptions.Count > 1)
            {
                throw new MetaMorpheusException("--sdrfTag takes at most one of --sdrfPlexColumn, --sdrfPlexPattern and --sdrfSinglePlex, "
                    + "to say where each file's plex is written (with none, comment[plex] is read); "
                    + string.Join(" and ", plexOptions) + " were given.");
            }
        }

        /// <summary>
        /// Replaces each folder in <see cref="Spectra"/> with the spectra files found in it, the way a run
        /// finds them. Shared by a run and by --sdrfDesign, so a design is written for exactly the files a
        /// run given the same -s will search.
        /// </summary>
        private void ExpandSpectraFolders()
        {
            // add spectra files from specified directories
            List<string> spectraFromDirectories = new List<string>();
            foreach (string item in Spectra)
            {
                if (Directory.Exists(item))
                {
                    FindSpectraFilesRecursive(item, spectraFromDirectories, Verbosity);
                }
                else if (!File.Exists(item))
                {
                    throw new MetaMorpheusException("The following is not a known file or directory: " + item);
                }
            }

            Spectra.AddRange(spectraFromDirectories);

            // Correct Bruker inner-file paths (analysis.baf, analysis.tdf/.tdf_bin, analysis.tsf/.tsf_bin) to their
            // parent .d directory. This handles the case where a user provides a path to one of these files directly.
            for (int i = 0; i < Spectra.Count; i++)
            {
                if (BrukerDataDirectory.TryGetParentDotDFolder(Spectra[i], out string dotDFolder))
                {
                    Spectra[i] = dotDFolder;
                }
            }

            // Remove duplicate spectra entries (can occur if both .tdf and .tdf_bin were specified)
            Spectra = Spectra.Distinct().ToList();

            // remove spectra directories, after their spectra files have been added
            // but keep .d directories as they are valid Bruker spectra folders
            Spectra.RemoveAll(p => Directory.Exists(p) && !BrukerDataDirectory.IsDotDPath(p));
        }

        /// <summary>
        /// Recursively finds spectra files in a directory.
        /// For .d folders (Bruker data), only adds them if they hold data mzLib can read.
        /// If a .d folder is invalid, recurses into it to find nested valid .d folders.
        /// </summary>
        private static void FindSpectraFilesRecursive(string path, List<string> spectraFiles, VerbosityType verbosity)
        {
            if (File.Exists(path))
            {
                if (GlobalVariables.AcceptedSpectraFormats.Contains(GlobalVariables.GetFileExtension(path).ToLowerInvariant()))
                {
                    // If a Bruker inner file is found, add its parent .d folder instead of the individual file
                    if (BrukerDataDirectory.TryGetParentDotDFolder(path, out string dotDFolder))
                    {
                        path = dotDFolder;
                    }

                    spectraFiles.Add(path);

                    if (verbosity == VerbosityType.normal)
                    {
                        Console.WriteLine("Found spectra file: " + path);
                    }
                }
                return;
            }

            if (Directory.Exists(path))
            {
                // Check if this is a .d folder
                if (BrukerDataDirectory.IsDotDPath(path))
                {
                    // Check if it's a valid Bruker data folder (qTOF or timsTOF)
                    if (BrukerDataDirectory.IsValid(path))
                    {
                        spectraFiles.Add(path);

                        if (verbosity == VerbosityType.normal)
                        {
                            Console.WriteLine("Found spectra file: " + path);
                        }
                        return; // Valid .d folder - don't recurse into it
                    }
                    // Invalid .d folder - fall through to recurse and find nested valid .d folders
                }

                // Recurse into directory
                foreach (var entry in Directory.EnumerateFileSystemEntries(path))
                {
                    FindSpectraFilesRecursive(entry, spectraFiles, verbosity);
                }
            }
        }

    }
}
