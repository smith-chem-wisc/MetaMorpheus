using EngineLayer;
using EngineLayer.Calibration;
using EngineLayer.ClassicSearch;
using EngineLayer.FdrAnalysis;
using EngineLayer.Indexing;
using EngineLayer.ModernSearch;
using EngineLayer.SpectrumMatch;
using EngineLayer.Util;
using MassSpectrometry;
using MzLibUtil;
using Nett;
using Omics;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using EngineLayer.DatabaseLoading;
using UsefulProteomicsDatabases;

namespace TaskLayer
{
    public class CalibrationTask : MetaMorpheusTask
    {
        public CalibrationTask() : base(MyTask.Calibrate)
        {
            CommonParameters = new CommonParameters(
                trimMsMsPeaks: false,
                doPrecursorDeconvolution: false,
                productMassTolerance: new PpmTolerance(InitialProductTolerance),
                precursorMassTolerance: new PpmTolerance(InitialPrecursorTolerance)
                );


            CalibrationParameters = new CalibrationParameters();
        }

        public CalibrationParameters CalibrationParameters { get; set; }
        private static readonly int NumRequiredPsms = 16;
        private static readonly int NumRequiredMs1Datapoints = 40;
        private static readonly int NumRequiredMs2Datapoints = 80;
        private static readonly double InitialSearchToleranceMultiplier = 2.0;
        private static readonly double PrecursorMultiplierForToml = 3;
        private static readonly double ProductMultiplierForToml = 6;
        private static readonly double InitialPrecursorTolerance = 10;
        private static readonly double InitialProductTolerance = 30;

        public const string CalibSuffix = "-calib";


        private List<string> _unsuccessfullyCalibratedFilePaths;
        private string _taskId;
        private List<IBioPolymer> _proteinList;
        private Task<MetaMorpheusEngineResults> _databaseLoadingTask;
        // every round of every file searches the whole database; its digestion products are kept for the next search
        private ClassicSearchDigestionCache _digestionCache;
        private bool _digestionCacheDecided;
        private int _filesToCalibrate;
        private List<Modification> _variableModifications;
        private List<Modification> _fixedModifications;
        private MyFileManager _myFileManager;
        private List<DbForTask> _dbFilenameList;
        private OnePendingFileWrite _calibratedFileWrite;

        // Modern Search indexing fields
        private List<IBioPolymerWithSetMods> _peptideIndex;
        private FragmentIndex _fragmentIndex;

        protected override MyTaskResults RunSpecific(string outputFolder, List<DbForTask> dbFilenameList, List<string> currentRawFileList, string taskId, FileSpecificParameters[] fileSettingsList)
        {
            try
            {
                return CalibrateFiles(outputFolder, dbFilenameList, currentRawFileList, taskId, fileSettingsList);
            }
            finally
            {
                // The searches are done, or the task failed: let the kept digestion products go either way. The task object
                // outlives its run (the GUI runs the same object again), so after an exception they would stay reachable.
                _digestionCache?.Release();
                _digestionCache = null;
            }
        }

        private MyTaskResults CalibrateFiles(string outputFolder, List<DbForTask> dbFilenameList, List<string> currentRawFileList, string taskId, FileSpecificParameters[] fileSettingsList)
        {
            Initialize(taskId, dbFilenameList);
            _filesToCalibrate = currentRawFileList.Count;
            Status("Calibrating...", new List<string> { _taskId });

            // each calibrated file is written while the next one is calibrated; disposing waits for a write still
            // running if the task leaves by an exception
            using var calibratedFileWrite = new OnePendingFileWrite();
            _calibratedFileWrite = calibratedFileWrite;

            for (int spectraFileIndex = 0; spectraFileIndex < currentRawFileList.Count; spectraFileIndex++)
            {
                if (GlobalVariables.StopLoops) { break; }

                // Can't calibrate .mgf, .d, or .msalign files
                if (!CanFileTypeBeCalibrated(currentRawFileList[spectraFileIndex]))
                {
                    continue;
                }

                // Reset indexes so they are regenerated with this file's combinedParams
                _peptideIndex = null;
                _fragmentIndex = null;

                // get original file name, and file names for potential outputs
                string originalUncalibratedFilePath = currentRawFileList[spectraFileIndex];
                string uncalibratedNewFullFilePath = Path.Combine(outputFolder, Path.GetFileName(currentRawFileList[spectraFileIndex]));
                string originalUncalibratedFilenameWithoutExtension = Path.GetFileNameWithoutExtension(originalUncalibratedFilePath);
                string calibratedNewFullFilePath = Path.Combine(OutputFolder, originalUncalibratedFilenameWithoutExtension + CalibSuffix + ".mzML")
                    .ToSafeOutputPath(CalibSuffix + ".mzML");

                // mark the file as in-progress
                StartingDataFile(originalUncalibratedFilePath, new List<string> { _taskId, "Individual Spectra Files", originalUncalibratedFilePath });

                // carry over file-specific parameters from the uncalibrated file to the calibrated one and update combined params
                FileSpecificParameters fileSpecificParams = fileSettingsList[spectraFileIndex] == null
                    ? new()
                    : fileSettingsList[spectraFileIndex].Clone();
                CommonParameters combinedParams = SetAllFileSpecificCommonParams(CommonParameters, fileSpecificParams, originalUncalibratedFilePath);

                // load the file. Calibration works on the unfiltered spectra: this used to read the file filtered through the
                // file manager and then read every scan again, unfiltered, into the same object, which is the state it kept.
                Status("Loading spectra file...", new List<string> { _taskId, "Individual Spectra Files" });
                MsDataFile myMsDataFile = MsDataFileReader.GetDataFile(originalUncalibratedFilePath).LoadAllStaticData();

                // the database has been loading while the first file was read
                WaitForDatabase();

                // First round of calibration
                Status("Acquiring calibration data points...", new List<string> { _taskId, "Individual Spectra Files" });
                DataPointAquisitionResults acquisitionResultsFirst = GetDataAcquisitionResults(myMsDataFile, combinedParams, originalUncalibratedFilePath);

                //not enough points on the first go so try again with a little wider tolerance
                if (!SufficientAcquisitionResults(acquisitionResultsFirst, combinedParams))
                {
                    UpdateCombinedParameters(combinedParams,
                        combinedParams.PrecursorMassTolerance.Value * InitialSearchToleranceMultiplier,
                        combinedParams.ProductMassTolerance.Value * InitialSearchToleranceMultiplier);
                    WarnForWiderTolerance(combinedParams.PrecursorMassTolerance.Value, combinedParams.ProductMassTolerance.Value, Path.GetFileName(originalUncalibratedFilePath));
                    acquisitionResultsFirst = GetDataAcquisitionResults(myMsDataFile, combinedParams, originalUncalibratedFilePath);
                }
                // If there still aren't enough points, give up
                if (!SufficientAcquisitionResults(acquisitionResultsFirst, combinedParams))
                {
                    WriteUncalibratedFile(originalUncalibratedFilePath, uncalibratedNewFullFilePath, _unsuccessfullyCalibratedFilePaths, acquisitionResultsFirst, _taskId);
                    continue;
                }

                UpdateCombinedParameters(combinedParams, acquisitionResultsFirst);

                // generate calibration function and shift data points
                Status("Calibrating...", new List<string> { taskId, "Individual Spectra Files" });
                CalibrationEngine engine = new(myMsDataFile, acquisitionResultsFirst, combinedParams, FileSpecificParameters, new List<string> { taskId, "Individual Spectra Files", originalUncalibratedFilenameWithoutExtension });
                _ = engine.Run();

                // Second round of calibration
                DataPointAquisitionResults acquisitionResultsSecond = GetDataAcquisitionResults(engine.CalibratedDataFile, combinedParams, originalUncalibratedFilePath);

                // If the second acquisition results are worse, then calibration made things worse. So we should give up 
                // and write the uncalibrated file
                // TODO: We should check if calibration made things better, and if so keep the calibrated file
                // this if statement only checks if things got worse
                if (!SufficientAcquisitionResults(acquisitionResultsSecond, combinedParams))
                {
                    WriteUncalibratedFile(originalUncalibratedFilePath, uncalibratedNewFullFilePath, _unsuccessfullyCalibratedFilePaths, acquisitionResultsFirst, taskId);
                    continue;
                }

                myMsDataFile = engine.CalibratedDataFile; // Start with the calibrated data from round 2
                UpdateCombinedParameters(combinedParams, acquisitionResultsSecond);

                // generate calibration function and shift data points
                Status("Calibrating...", new List<string> { taskId, "Individual Spectra Files" });
                engine = new(myMsDataFile, acquisitionResultsSecond, combinedParams, FileSpecificParameters, new List<string> { taskId, "Individual Spectra Files", originalUncalibratedFilenameWithoutExtension });
                _ = engine.Run();

                // Third round of calibration
                DataPointAquisitionResults acquisitionResultsThird = GetDataAcquisitionResults(engine.CalibratedDataFile, combinedParams, originalUncalibratedFilePath);

                if (CalibrationHasValue(acquisitionResultsSecond, acquisitionResultsThird))
                {
                    myMsDataFile = engine.CalibratedDataFile;
                    UpdateCombinedParameters(combinedParams, acquisitionResultsThird);
                }

                // Update file specific params to reflect the new tolerances, then write them out
                fileSpecificParams.PrecursorMassTolerance = combinedParams.PrecursorMassTolerance;
                fileSpecificParams.ProductMassTolerance = combinedParams.ProductMassTolerance;

                // LowCID searches XCorr-process MS2 spectra in place (MetaMorpheusTask.GetMs2Scans) and CalibrationEngine
                // leaves MS2 scans unchanged in that mode, so write them from the file as read, not the processed copies
                if (combinedParams.DissociationType == DissociationType.LowCID)
                {
                    myMsDataFile = WithUnprocessedMsnScans(myMsDataFile, originalUncalibratedFilePath, combinedParams);
                }

                // write toml settings for the calibrated file
                string calibratedTomlFilename = Path.Combine(outputFolder, originalUncalibratedFilenameWithoutExtension + CalibSuffix + ".toml");
                CalibrationOutput(myMsDataFile, calibratedNewFullFilePath, fileSpecificParams, calibratedTomlFilename, taskId, originalUncalibratedFilenameWithoutExtension,
                    originalUncalibratedFilePath);

                // finished calibrating this file; it is reported done once its calibrated file is written
                _myFileManager.DoneWithFile(originalUncalibratedFilePath);
            }

            // every calibrated file is complete, and reported, before the task goes on
            calibratedFileWrite.Finish();

            // a task none of whose files could be calibrated still loads the database and writes its prose
            WaitForDatabase();

            // re-write experimental design (if it has been defined) with new calibrated file names
            UpdateExperimentalDesignFile(currentRawFileList, outputFolder);
            UpdateTmtDesignFile(currentRawFileList, outputFolder, CalibSuffix, "calibrated");

            // finished calibrating all files for the task
            ReportProgress(new ProgressEventArgs(100, "Done!", new List<string> { taskId, "Individual Spectra Files" }));

            return MyTaskResults;
        }

        private void UpdateExperimentalDesignFile(List<string> currentRawFileList, string outputFolder)
        {
            string assumedPathToExperDesign = Directory.GetParent(currentRawFileList.First()).FullName;
            assumedPathToExperDesign = Path.Combine(assumedPathToExperDesign, GlobalVariables.ExperimentalDesignFileName);
            if (File.Exists(assumedPathToExperDesign))
            {
                WriteNewExperimentalDesignFile(assumedPathToExperDesign, outputFolder, currentRawFileList, _unsuccessfullyCalibratedFilePaths);
            }
        }

        private DataPointAquisitionResults GetDataAcquisitionResults(MsDataFile myMsDataFile, CommonParameters combinedParameters, string originalDataFile)
        {
            string fileNameWithoutExtension = Path.GetFileNameWithoutExtension(originalDataFile);
            // In most-abundant mode, find calibration PSMs with the apex acceptor. The calibration error
            // itself is recomputed per-isotope from the identified peptide's theoretical distribution
            // (DataPointAcquisitionEngine) and is independent of the precursor-matching convention.
            // The apex acceptor is only usable when a most-abundant peak was actually observed, which
            // requires precursor deconvolution. Calibration can run with deconvolution off (see ctor),
            // and the scans then carry no most-abundant mass at all — so use the standard zero-centered
            // (monoisotopic) acceptor there, and the scans' monoisotopic mass is what gets matched.
            MassDiffAcceptor searchMode;
            if (combinedParameters.UsesMostAbundantPeak()
                && combinedParameters.DoPrecursorDeconvolution)
            {
                searchMode = new MostAbundantMassDiffAcceptor("mostAbundant", combinedParameters.PrecursorMassTolerance,
                    combinedParameters.GetAverageResidue(),
                    expectedIsotopeSpacing: combinedParameters.IsotopeSpacing());
            }
            else
            {
                searchMode = combinedParameters.PrecursorMassTolerance is PpmTolerance ?
                    new SinglePpmAroundZeroSearchMode(combinedParameters.PrecursorMassTolerance.Value) :
                    new SingleAbsoluteAroundZeroSearchMode(combinedParameters.PrecursorMassTolerance.Value);
            }

            Ms2ScanWithSpecificMass[] listOfSortedms2Scans = GetMs2Scans(myMsDataFile, originalDataFile, combinedParameters).OrderBy(b => b.GetPrecursorMassForSearch(combinedParameters)).ToArray();
            // A most-abundant search falls back to the monoisotopic mass for any scan with no observed apex.
            // That is intended, but silent — report how often it happens so it is noticed.
            string fallbackWarning = listOfSortedms2Scans.GetMonoisotopicFallbackWarning(combinedParameters, Path.GetFileName(originalDataFile));
            if (fallbackWarning != null) { Warn(fallbackWarning); }
            SpectralMatch[] allPsmsArray = new SpectralMatch[listOfSortedms2Scans.Length];

            Log("Searching with searchMode: " + searchMode, new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension });
            Log("Searching with searchType: " + CalibrationParameters.SearchType, new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension });
            Log("Searching with precursorMassTolerance: " + combinedParameters.PrecursorMassTolerance, new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension });
            Log("Searching with productMassTolerance: " + combinedParameters.ProductMassTolerance, new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension });

            if (CalibrationParameters.SearchType == SearchType.Classic)
            {
                if (!_digestionCacheDecided)
                {
                    _digestionCacheDecided = true;
                    // at least three rounds for every file
                    _digestionCache = ClassicSearchDigestionCache.Create(_proteinList, combinedParameters.DigestionParams, _fixedModifications, _variableModifications,
                        3 * _filesToCalibrate);
                }
                _ = new ClassicSearchEngine(allPsmsArray, listOfSortedms2Scans, _variableModifications, _fixedModifications, null, null, null, _proteinList, searchMode, combinedParameters,
                    FileSpecificParameters, null, new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension }, false, digestionCache: _digestionCache).Run();
            }
            else // Modern Search
            {
                // Regenerate indexes whenever tolerances change to keep fragment index in sync with current parameters
                GenerateIndexes(combinedParameters, fileNameWithoutExtension);

                _ = new ModernSearchEngine(allPsmsArray, listOfSortedms2Scans, _peptideIndex, _fragmentIndex, 0, combinedParameters,
                    FileSpecificParameters, searchMode, SearchParameters.DefaultMaxFragmentSize, new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension }).Run();
            }

            List<SpectralMatch> allPsms = allPsmsArray.Where(b => b != null).OrderByDescending(b => b.Score)
                // Rank equal-scoring matches by how close the precursor is to the candidate. The isotope
                // offset a most-abundant search allowed is not "closeness" - left in, it would rank a match
                // with a 1-neutron apex misprediction behind an inferior one.
                .ThenBy(b => b.BioPolymerWithSetModsMonoisotopicMass.HasValue ? Math.Abs(b.GetObservedMonoisotopicMass(b.BioPolymerWithSetModsMonoisotopicMass.Value, combinedParameters) - b.BioPolymerWithSetModsMonoisotopicMass.Value) : double.MaxValue)
                .GroupBy(b => (b.FullFilePath, b.ScanNumber, b.BioPolymerWithSetModsMonoisotopicMass)).Select(b => b.First()).ToList();

            _ = new FdrAnalysisEngine(allPsms, searchMode.NumNotches, CommonParameters, FileSpecificParameters, new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension }, doPEP: false).Run();

            List<SpectralMatch> goodIdentifications = FilteredPsms.Filter(allPsms, null,
                includeDecoys: false,
                includeContaminants: true,
                includeAmbiguous: true,
                includeAmbiguousMods: false,
                filterType: FilterType.QValueNotch,
                filterThreshold: CalibrationParameters.QValueCutoffForCalibratingPSMs).FilteredPsmsList;

            if (!goodIdentifications.Any())
            {
                return new DataPointAquisitionResults(null, new List<SpectralMatch>(), new List<LabeledDataPoint>(), new List<LabeledDataPoint>(), 0, 0, 0, 0);
            }

            //get the deconvoluted ms2scans for the good identifications
            List<Ms2ScanWithSpecificMass> goodScans = new List<Ms2ScanWithSpecificMass>();
            // A PSM's slot in allPsmsArray is the index of its scan. Looking each slot up in a map, built with the same
            // equality List.IndexOf uses and keeping the first slot as IndexOf would, replaces a linear scan per PSM.
            var slotOfPsm = new Dictionary<SpectralMatch, int>();
            for (int slot = 0; slot < allPsmsArray.Length; slot++)
            {
                if (allPsmsArray[slot] != null)
                {
                    slotOfPsm.TryAdd(allPsmsArray[slot], slot);
                }
            }
            foreach (SpectralMatch psm in goodIdentifications)
            {
                goodScans.Add(listOfSortedms2Scans[slotOfPsm[psm]]);
            }

            DataPointAquisitionResults currentResult = (DataPointAquisitionResults)new DataPointAcquisitionEngine(
                    goodIdentifications,
                    goodScans,
                    myMsDataFile,
                    combinedParameters.PrecursorMassTolerance,
                    combinedParameters.ProductMassTolerance,
                    CalibrationParameters.MinMS1IsotopicPeaksNeededForConfirmedIdentification,
                    CommonParameters,
                    FileSpecificParameters,
                    new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension }).Run();

            return currentResult;
        }


        /// <summary>
        /// Initializes the following private fields used by the calibration engine, and starts loading the database:
        /// _taskId, _variableModifications, _fixedModifications, _myFileManager, _unsuccessfullyCalibratedFilePaths.
        /// <see cref="WaitForDatabase"/> sets _proteinList and writes the prose settings.
        /// </summary>
        private void Initialize(string taskId, List<DbForTask> dbFilenameList)
        {
            MyTaskResults = new MyTaskResults(this)
            {
                NewSpectra = new List<string>(),
                NewFileSpecificTomls = new List<string>()
            };
            _taskId = taskId;
            LoadModifications(_taskId, out _variableModifications, out _fixedModifications, out var localizeableModificationTypes);
            // start loading proteins in the background, while the first spectra file is read
            var dbLoader = new DatabaseLoadingEngine(CommonParameters, this.FileSpecificParameters, [taskId], dbFilenameList, taskId, DecoyType.Reverse, true, localizeableModificationTypes);
            _proteinList = null;
            _databaseLoadingTask = dbLoader.RunAsync();
            _digestionCache?.Release();
            _digestionCache = null;
            _digestionCacheDecided = false;

            _myFileManager = new MyFileManager(true);
            _unsuccessfullyCalibratedFilePaths = new List<string>();
            _dbFilenameList = dbFilenameList;

            // Reset indexes for Modern Search (will be generated on first use)
            _peptideIndex = null;
            _fragmentIndex = null;
        }

        /// <summary>
        /// Waits, the first time it is called, for the database <see cref="Initialize"/> started loading, then sets
        /// _proteinList and writes the prose settings, which name the database. Nothing else writes prose in between,
        /// so the prose is the same as when the database was loaded before the first file.
        /// </summary>
        private void WaitForDatabase()
        {
            if (_proteinList != null)
            {
                return;
            }

            // GetResult rather than Result, so a failed load throws its own exception, as it did when loaded synchronously
            var loadingResults = _databaseLoadingTask.GetAwaiter().GetResult() as DatabaseLoadingEngineResults;
            _proteinList = loadingResults!.BioPolymers;

            // write prose settings
            WriteProse(_fixedModifications, _variableModifications, _proteinList);
        }

        /// <summary>
        /// Filters a mixed biopolymer list down to <see cref="Protein"/> entries only, returning
        /// the filtered list and the number of non-protein entries that were excluded.
        /// Does not throw or warn — callers are responsible for acting on the returned counts.
        /// </summary>
        /// <param name="bioPolymers">The full list of biopolymers loaded from the database.</param>
        /// <returns>
        /// A tuple of the filtered <see cref="Protein"/> list and the count of excluded non-protein entries.
        /// </returns>
        public static (List<Protein> Proteins, int ExcludedCount) FilterBiopolymersForModernSearch(
            List<IBioPolymer> bioPolymers)
        {
            var proteins = bioPolymers.OfType<Protein>().ToList();
            int excludedCount = bioPolymers.Count - proteins.Count;
            return (proteins, excludedCount);
        }

        /// <summary>
        /// Generates peptide and fragment indexes for Modern Search.
        /// Delegates biopolymer filtering to <see cref="FilterBiopolymersForModernSearch"/>.
        /// Throws <see cref="MetaMorpheusException"/> if no Protein entries remain after filtering.
        /// Warns if non-protein biopolymers were excluded.
        /// </summary>
        /// <param name="combinedParameters">The combined common parameters for the current search.</param>
        /// <param name="fileNameWithoutExtension">The spectra file name (without extension) for status reporting.</param>
        /// <exception cref="MetaMorpheusException">Thrown when the database contains no Protein entries compatible with Modern Search.</exception>
        private void GenerateIndexes(CommonParameters combinedParameters, string fileNameWithoutExtension)
        {
            Status("Generating indexes for Modern Search...", new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension });

            var (proteinList, excludedCount) = FilterBiopolymersForModernSearch(_proteinList);

            if (proteinList.Count == 0)
            {
                throw new MetaMorpheusException(
                    "Modern Search calibration requires protein sequences, but the loaded database contains no Protein entries " +
                    $"({excludedCount} non-protein biopolymer(s) were filtered out). " +
                    "Use Classic Search calibration for non-protein analytes, or provide a protein sequence database.");
            }

            if (excludedCount > 0)
            {
                Warn($"Modern Search calibration: {excludedCount} non-protein biopolymer(s) were excluded from the search index. " +
                     "Only protein sequences are supported by Modern Search.");
            }

            var indexingEngine = new IndexingEngine(
                proteinList,
                _variableModifications,
                _fixedModifications,
                null, // silacLabels
                null, // startLabel
                null, // endLabel
                0,    // currentPartition (using single partition for calibration)
                DecoyType.Reverse,
                combinedParameters,
                FileSpecificParameters,
                SearchParameters.DefaultMaxFragmentSize,
                false, // generatePrecursorIndex
                _dbFilenameList.Select(p => new FileInfo(p.FilePath)).ToList(),
                TargetContaminantAmbiguity.RemoveContaminant,
                new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension });

            var indexingResults = (IndexingResults)indexingEngine.Run();
            _peptideIndex = indexingResults.PeptideIndex;
            _fragmentIndex = indexingResults.FragmentIndex;

            Status("Indexing complete.", new List<string> { _taskId, "Individual Spectra Files", fileNameWithoutExtension });
        }

        public void WriteProse(List<Modification> fixedModifications, List<Modification> variableModifications, List<IBioPolymer> bioPolymerList)
        {
            // write prose settings
            _ = ProseCreatedWhileRunning.Append("The following calibration settings were used: ");
            _ = ProseCreatedWhileRunning.Append($"{GlobalVariables.AnalyteType.GetDigestionAgentLabel()} = " + CommonParameters.DigestionParams.DigestionAgent + "; ");
            _ = ProseCreatedWhileRunning.Append("maximum missed cleavages = " + CommonParameters.DigestionParams.MaxMissedCleavages + "; ");
            _ = ProseCreatedWhileRunning.Append($"minimum {GlobalVariables.AnalyteType.GetUniqueFormLabel().ToLower()} length = " + CommonParameters.DigestionParams.MinLength + "; ");
            _ = ProseCreatedWhileRunning.Append(CommonParameters.DigestionParams.MaxLength == int.MaxValue ?
                $"maximum {GlobalVariables.AnalyteType.GetUniqueFormLabel().ToLower()} length = unspecified; " :
                $"maximum {GlobalVariables.AnalyteType.GetUniqueFormLabel().ToLower()} length = " + CommonParameters.DigestionParams.MaxLength + "; ");
            if (CommonParameters.DigestionParams is DigestionParams digestionParams)
                _ = ProseCreatedWhileRunning.Append("initiator methionine behavior = " + digestionParams.InitiatorMethionineBehavior + "; ");
            _ = ProseCreatedWhileRunning.Append("fixed modifications = " + string.Join(", ", fixedModifications.Select(m => m.IdWithMotif)) + "; ");
            _ = ProseCreatedWhileRunning.Append("variable modifications = " + string.Join(", ", variableModifications.Select(m => m.IdWithMotif)) + "; ");
            _ = ProseCreatedWhileRunning.Append($"max mods per {GlobalVariables.AnalyteType.GetUniqueFormLabel().ToLower()} = " + CommonParameters.DigestionParams.MaxMods + "; ");
            _ = ProseCreatedWhileRunning.Append("max modification isoforms = " + CommonParameters.DigestionParams.MaxModificationIsoforms + "; ");
            _ = ProseCreatedWhileRunning.Append("precursor mass tolerance = " + CommonParameters.PrecursorMassTolerance + "; ");
            _ = ProseCreatedWhileRunning.Append("product mass tolerance = " + CommonParameters.ProductMassTolerance + ". ");
            _ = ProseCreatedWhileRunning.Append("The combined search database contained " + bioPolymerList.Count(p => !p.IsDecoy) + $" non-decoy {GlobalVariables.AnalyteType.GetBioPolymerLabel().ToLower()} entries including " + bioPolymerList.Count(p => p.IsContaminant) + " contaminant sequences. ");
        }

        public bool CanFileTypeBeCalibrated(string originalUncalibratedFilePath)
        {
            string fileExtension = Path.GetExtension(originalUncalibratedFilePath);
            string originalUncalibratedFilenameWithoutExtension = Path.GetFileNameWithoutExtension(originalUncalibratedFilePath);
            if (fileExtension.Equals(".mgf", StringComparison.OrdinalIgnoreCase) || fileExtension.Equals(".d", StringComparison.OrdinalIgnoreCase) || fileExtension.Equals(".msalign", StringComparison.OrdinalIgnoreCase) || BrukerDataDirectory.IsInnerFileExtension(fileExtension))
            {
                _unsuccessfullyCalibratedFilePaths.Add(originalUncalibratedFilePath);
                // provide a message indicating why we couldn't calibrate
                Warn(SpectraFilePrefix(Path.GetFileName(originalUncalibratedFilePath)) + "Calibration for " + fileExtension + " files is not supported.");
                FinishedDataFile(originalUncalibratedFilePath, new List<string> { _taskId, "Individual Spectra Files", originalUncalibratedFilePath });
                ReportProgress(new ProgressEventArgs(100, "Done!", new List<string> { _taskId, "Individual Spectra Files", originalUncalibratedFilenameWithoutExtension }));
                return false;
            }
            return true;
        }

        /// <summary>
        /// Update the combined params such that the precursor and product mass tolerances are equal to
        /// (Precursor = 3/Product = 6)MultiplierForToml * acquisitionResults.PsmPrecursorIqrPpmError + |acquisitionResults.PsmPrecursorMedianPpmError|
        /// 
        /// Currently, this coerces the tolerance values to ppm tolerance. In the future, we should add support for absolute tolerance
        /// Under LowCID the product tolerance is left as given, because MS2 scans are not calibrated in that mode.
        /// </summary>
        public static void UpdateCombinedParameters(CommonParameters combinedParams, DataPointAquisitionResults acquisitionResults)
        {
            double newPrecursorPpmTolerance = Math.Round(PrecursorMultiplierForToml * acquisitionResults.PsmPrecursorIqrPpmError + Math.Abs(acquisitionResults.PsmPrecursorMedianPpmError), 1);
            double newProductPpmTolerance = Math.Round(ProductMultiplierForToml * acquisitionResults.PsmProductIqrPpmError + Math.Abs(acquisitionResults.PsmProductMedianPpmError), 1);

            // Guardrail (most-abundant mode only): the neutron-misassignment error distribution can be
            // pathologically wide there, and calibration must never write a tolerance wider than the one
            // it searched with (that would explode the candidate space and memory in downstream
            // GPTMD/Search). In default Monoisotopic mode the tolerance is left unclamped, preserving the
            // historical multi-round calibration behavior.
            if (combinedParams.UsesMostAbundantPeak())
            {
                newPrecursorPpmTolerance = Math.Min(newPrecursorPpmTolerance, combinedParams.PrecursorMassTolerance.Value);
                newProductPpmTolerance = Math.Min(newProductPpmTolerance, combinedParams.ProductMassTolerance.Value);
            }

            UpdateCombinedParameters(combinedParams, newPrecursorPpmTolerance, newProductPpmTolerance);
        }

        public static void UpdateCombinedParameters(CommonParameters combinedParameters, double newPrecursorTolerance, double newProductTolerance)
        {
            combinedParameters.PrecursorMassTolerance = new PpmTolerance(newPrecursorTolerance);
            if (combinedParameters.DissociationType != DissociationType.LowCID)
            {
                combinedParameters.ProductMassTolerance = new PpmTolerance(newProductTolerance);
            }
        }

        private void WriteUncalibratedFile(string originalUncalibratedFilePath, string uncalibratedNewFullFilePath, List<string> unsuccessfullyCalibratedFilePaths,
            DataPointAquisitionResults acquisitionResults, string taskId)
        {
            // the file before this one is reported done first, as it was when its write happened in the loop
            _calibratedFileWrite?.Finish();

            // if we didn't calibrate, write the uncalibrated file to the output folder as an mzML
            File.Copy(originalUncalibratedFilePath, uncalibratedNewFullFilePath, true);
            // and add it to the list of all unsuccessfully calibrated files
            unsuccessfullyCalibratedFilePaths.Add(uncalibratedNewFullFilePath);

            // provide a message indicating why we couldn't calibrate
            CalibrationWarnMessage(acquisitionResults, Path.GetFileName(originalUncalibratedFilePath));

            // mark the file as done
            FinishedDataFile(originalUncalibratedFilePath, new List<string> { taskId, "Individual Spectra Files", originalUncalibratedFilePath });
            _myFileManager.DoneWithFile(originalUncalibratedFilePath);

            //Update progress
            ReportProgress(new ProgressEventArgs(100, "Done!", new List<string> { taskId, "Individual Spectra Files", Path.GetFileNameWithoutExtension(originalUncalibratedFilePath) }));
        }

        private bool CalibrationHasValue(DataPointAquisitionResults acquisitionResultsFirst, DataPointAquisitionResults acquisitionResultsSecond)
        {
            int psmsCountFirst = acquisitionResultsFirst.Psms.Count;
            int psmsCountSecond = acquisitionResultsSecond.Psms.Count;
            int peptidesCountFirst = acquisitionResultsFirst.Psms.Select(p => p.FullSequence).Distinct().Count();
            int peptidesCountSecond = acquisitionResultsSecond.Psms.Select(p => p.FullSequence).Distinct().Count();
            bool improvedCounts = psmsCountSecond > psmsCountFirst && peptidesCountSecond > peptidesCountFirst;
            if (improvedCounts)
            {
                return true;
            }
            bool numPsmsIncreased = psmsCountSecond >= psmsCountFirst;
            bool numPeptidesIncreased = peptidesCountSecond >= peptidesCountFirst;
            bool psmPrecursorMedianPpmErrorDecreased = Math.Abs(acquisitionResultsSecond.PsmPrecursorMedianPpmError) <= 1 || Math.Abs(acquisitionResultsSecond.PsmPrecursorMedianPpmError) <= Math.Abs(acquisitionResultsFirst.PsmPrecursorMedianPpmError);
            bool psmProductMedianPpmErrorDecreased = Math.Abs(acquisitionResultsSecond.PsmProductMedianPpmError) <= 1 || Math.Abs(acquisitionResultsSecond.PsmProductMedianPpmError) <= Math.Abs(acquisitionResultsFirst.PsmProductMedianPpmError);

            return (numPsmsIncreased && numPeptidesIncreased && psmPrecursorMedianPpmErrorDecreased && psmProductMedianPpmErrorDecreased);
        }

        /// <summary>
        /// Returns the calibrated file with every MSn scan (n > 1) replaced by the same scan read fresh from disk.
        /// </summary>
        private static MsDataFile WithUnprocessedMsnScans(MsDataFile calibratedFile, string originalFilePath, CommonParameters combinedParams)
        {
            Dictionary<int, MsDataScan> unprocessedScans = MsDataFileReader.GetDataFile(originalFilePath)
                .LoadAllStaticData(null, combinedParams.MaxThreadsToUsePerFile)
                .GetAllScansList()
                .ToDictionary(scan => scan.OneBasedScanNumber);

            MsDataScan[] scans = calibratedFile.GetAllScansList()
                .Select(scan => scan.MsnOrder == 1 ? scan : unprocessedScans[scan.OneBasedScanNumber])
                .ToArray();
            return new GenericMsDataFile(scans, calibratedFile.SourceFile);
        }

        private bool SufficientAcquisitionResults(DataPointAquisitionResults acquisitionResults, CommonParameters combinedParams)
        {
            // LowCID calibrates MS1 only, so it collects no MS2 datapoints
            return acquisitionResults.Psms.Count >= NumRequiredPsms
                && acquisitionResults.Ms1List.Count >= NumRequiredMs1Datapoints
                && (combinedParams.DissociationType == DissociationType.LowCID
                    || acquisitionResults.Ms2List.Count >= NumRequiredMs2Datapoints);
        }

        /// <summary>
        /// Prefixes a warning with the spectra file it refers to, so a notification list covering many
        /// files can be read file by file. Returns an empty prefix when no file name is available.
        /// </summary>
        private static string SpectraFilePrefix(string spectraFileName)
        {
            return string.IsNullOrWhiteSpace(spectraFileName) ? "" : spectraFileName + ": ";
        }

        public void WarnForWiderTolerance(double newPrecursorTolerance, double newProductTolerance, string spectraFileName = null)
        {
            Warn(SpectraFilePrefix(spectraFileName) + "Could not find enough PSMs to calibrate with; opening up tolerances to " +
                 Math.Round(newPrecursorTolerance, 2) + " ppm precursor and " +
                 Math.Round(newProductTolerance, 2) + " ppm product");
        }

        public void CalibrationWarnMessage(DataPointAquisitionResults acquisitionResults, string spectraFileName = null)
        {
            // provide a message indicating why we couldn't calibrate
            string prefix = SpectraFilePrefix(spectraFileName);
            if (acquisitionResults.Psms.Count < NumRequiredPsms)
            {
                Warn(prefix + $"Calibration failure! Could not find enough high-quality {GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s. Required " + NumRequiredPsms + ", saw " + acquisitionResults.Psms.Count);
            }
            else if (acquisitionResults.Ms1List.Count < NumRequiredMs1Datapoints)
            {
                Warn(prefix + "Calibration failure! Could not find enough MS1 datapoints. Required " + NumRequiredMs1Datapoints + ", saw " + acquisitionResults.Ms1List.Count);
            }
            else if (acquisitionResults.Ms2List.Count < NumRequiredMs2Datapoints)
            {
                Warn(prefix + "Calibration failure! Could not find enough MS2 datapoints. Required " + NumRequiredMs2Datapoints + ", saw " + acquisitionResults.Ms2List.Count);
            }
        }

        /// <summary>
        /// Writes the calibrated file in the background and, once it is complete, its toml, and reports both and the
        /// spectra file as done - in the same order as when the write happened here.
        /// </summary>
        private void CalibrationOutput(MsDataFile msDataFile, string mzFilePath, FileSpecificParameters fileParams, string tomlName, string taskId, string mzFilenameNoExtension,
            string originalUncalibratedFilePath)
        {
            _calibratedFileWrite.Start(
                () => msDataFile.ExportAsMzML(mzFilePath, CalibrationParameters.WriteIndexedMzml),
                () =>
                {
                    MyTaskResults.NewSpectra.Add(mzFilePath);
                    Toml.WriteFile(fileParams, tomlName, tomlConfig);
                    FinishedWritingFile(tomlName, new List<string> { taskId, "Individual Spectra Files", mzFilenameNoExtension });
                    FinishedWritingFile(mzFilePath, new List<string> { taskId, "Individual Spectra Files", mzFilenameNoExtension });
                    MyTaskResults.NewFileSpecificTomls.Add(tomlName);

                    FinishedDataFile(originalUncalibratedFilePath, new List<string> { taskId, "Individual Spectra Files", originalUncalibratedFilePath });
                    ReportProgress(new ProgressEventArgs(100, "Done!", new List<string> { taskId, "Individual Spectra Files", mzFilenameNoExtension }));
                });
        }

        private static void WriteNewExperimentalDesignFile(string pathToOldExperDesign, string outputFolder, List<string> originalUncalibratedFileNamesWithExtension,
            List<string> unsuccessfullyCalibratedFilePaths)
        {
            List<SpectraFileInfo> oldExperDesign = ExperimentalDesign.ReadExperimentalDesign(pathToOldExperDesign, originalUncalibratedFileNamesWithExtension, out var errors);

            if (errors.Any())
            {
                foreach (string error in errors)
                {
                    Warn(error);
                }

                return;
            }

            List<SpectraFileInfo> newExperDesign = new();

            foreach (SpectraFileInfo originalSpectraFile in oldExperDesign)
            {
                var originalFileName = originalSpectraFile.FilenameWithoutExtension;
                var k = unsuccessfullyCalibratedFilePaths.FirstOrDefault(fn => fn.Contains(originalFileName));
                if (k != null)
                {
                    newExperDesign.Add(new SpectraFileInfo(k, originalSpectraFile.Condition, originalSpectraFile.BiologicalReplicate, originalSpectraFile.TechnicalReplicate, originalSpectraFile.Fraction));
                }
                else
                {
                    SpectraFileInfo calibratedSpectraFile = new(Path.Combine(outputFolder, originalFileName + CalibSuffix + ".mzML"),
                    originalSpectraFile.Condition, originalSpectraFile.BiologicalReplicate, originalSpectraFile.TechnicalReplicate, originalSpectraFile.Fraction);
                    newExperDesign.Add(calibratedSpectraFile);
                }
            }

            _ = ExperimentalDesign.WriteExperimentalDesignToFile(newExperDesign);
        }
    }
}
