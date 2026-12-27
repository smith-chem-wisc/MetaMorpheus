using EngineLayer;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;
using EngineLayer.DatabaseLoading;
using EngineLayer.Util;
using SpectralAveraging;

namespace TaskLayer
{
    public class EverythingRunnerEngine
    {
        private readonly List<(string, MetaMorpheusTask)> TaskList;
        private string OutputFolder;
        private List<string> CurrentRawDataFilenameList;

        /// <summary>The files the run started from; CurrentRawDataFilenameList moves on to derivatives.</summary>
        private readonly List<string> AcquiredRawDataFilenameList;
        private List<DbForTask> CurrentXmlDbFilenameList;
        private List<string> _warnings;

        /// <summary>
        /// Each file a DDA Average task wrote in this run, by full path, and the file it was averaged from. A file averaged
        /// twice maps to the file the first average was made from. See <see cref="MetaMorpheusTask.UnaveragedSpectraFiles"/>.
        /// </summary>
        private readonly Dictionary<string, string> _unaveragedSpectraFiles = new(StringComparer.OrdinalIgnoreCase);

        /// <summary>The SDRF beside the run's spectra files, handed to every search task for this run only; null with none.</summary>
        private readonly SdrfForRun _runSdrf;

        /// <param name="runSdrf">
        /// The SDRF beside the spectra files, from <see cref="SdrfAutomaticDesign.Resolve"/>
        /// (<see cref="SdrfDesignOutcome.RunSdrf"/>), which every search task reads for this run only
        /// (<see cref="MetaMorpheusTask.RunSdrf"/>); null when the run has none, or the front end does not look for one.
        /// </param>
        public EverythingRunnerEngine(List<(string, MetaMorpheusTask)> taskList, List<string> startingRawFilenameList, List<DbForTask> startingXmlDbFilenameList, string outputFolder,
            SdrfForRun runSdrf = null)
        {
            TaskList = taskList;
            OutputFolder = outputFolder.Trim('"');
            _runSdrf = runSdrf;

            CurrentRawDataFilenameList = startingRawFilenameList;
            AcquiredRawDataFilenameList = startingRawFilenameList?.ToList();
            CurrentXmlDbFilenameList = startingXmlDbFilenameList;
            _warnings = new();
        }

        public static event EventHandler<StringEventArgs> FinishedWritingAllResultsFileHandler;

        public static event EventHandler StartingAllTasksEngineHandler;

        public static event EventHandler<StringEventArgs> FinishedAllTasksEngineHandler;

        public static event EventHandler<XmlForTaskListEventArgs> NewDbsHandler;

        public static event EventHandler<StringListEventArgs> NewSpectrasHandler;

        public static event EventHandler<StringListEventArgs> NewFileSpecificTomlHandler;

        public static event EventHandler<StringEventArgs> WarnHandler;

        public List<string> Warnings { get { return _warnings; } private set { } }

        public void Run()
        {
            StartingAllTasks();
            var stopWatch = new Stopwatch();
            stopWatch.Start();

            if (!CurrentRawDataFilenameList.Any())
            {
                Warn("No spectra files selected");
                FinishedAllTasks(null);
                return;
            }

            var startTimeForAllFilenames = DateTime.Now.ToString("yyyy-MM-dd-HH-mm-ss", CultureInfo.InvariantCulture);

            OutputFolder = OutputFolder.Replace("$DATETIME", startTimeForAllFilenames);

            StringBuilder allResultsText = new StringBuilder();

            for (int i = 0; i < TaskList.Count; i++)
            {
                if (!CurrentRawDataFilenameList.Any())
                {
                    Warn("Cannot proceed. No spectra files selected.");
                    FinishedAllTasks(OutputFolder);
                    return;
                }
                if (!CurrentXmlDbFilenameList.Any() && !(TaskList.Count == 1 && TaskList.First().Item2 is SpectralAveragingTask))
                {
                    Warn("Cannot proceed. No protein database files selected.");
                    FinishedAllTasks(OutputFolder);
                    return;
                }
                else if (CurrentXmlDbFilenameList.Where(p => p.IsSpectralLibrary).ToList().Count == CurrentXmlDbFilenameList.Count
                             && !(TaskList.Count == 1 && TaskList.First().Item2 is SpectralAveragingTask)
                             && !TaskList.All(t => t.Item2 is DiaLibrarySearchTask)) // a DIA library search needs only its library
                {
                    Warn("Cannot proceed. No protein database files selected.");
                    FinishedAllTasks(OutputFolder);
                    return;
                }
               
                var ok = TaskList[i];

                // Non-specific search is built around proteases -- terminal mod placement, the "single"
                // agents, the FDR categories -- none of which have a nucleic acid counterpart yet.
                // Refused here rather than only in SearchTask because a MetaMorpheusException out of
                // RunSpecific is dumped into results.txt with a stack trace and rethrown, and the GUI
                // routes the faulted task to EverythingRunnerExceptionHandler -- so the user is told
                // MetaMorpheus crashed and invited to file a bug, and never sees the message that says
                // what to do instead. The throw in SearchTask stays as a backstop for a caller invoking
                // RunTask directly.
                if (ok.Item2 is SearchTask nonSpecificCandidate
                    && nonSpecificCandidate.SearchParameters.SearchType == SearchType.NonSpecific
                    && GlobalVariables.AnalyteType == AnalyteType.Oligo)
                {
                    Warn("Cannot proceed. Non-specific search is only implemented for proteins. " +
                         "Use Classic or Modern search for nucleic acid databases.");
                    FinishedAllTasks(OutputFolder);
                    return;
                }

                // reset product types for custom fragmentation
                ok.Item2.CommonParameters.SetCustomProductTypes();

                var outputFolderForThisTask = Path.Combine(OutputFolder, ok.Item1);

                if (!Directory.Exists(outputFolderForThisTask))
                    Directory.CreateDirectory(outputFolderForThisTask);

                // Actual task running code
                ok.Item2.AcquiredSpectraFiles = AcquiredRawDataFilenameList;
                ok.Item2.RunSdrf = _runSdrf;
                ok.Item2.UnaveragedSpectraFiles = UnaveragedSpectraFilesFor(CurrentRawDataFilenameList);
                var inputSpectra = CurrentRawDataFilenameList.ToList();
                var myTaskResults = ok.Item2.RunTask(outputFolderForThisTask, CurrentXmlDbFilenameList, CurrentRawDataFilenameList, ok.Item1);

                if (myTaskResults.NewDatabases != null)
                {
                    CurrentXmlDbFilenameList = myTaskResults.NewDatabases;
                    NewDBs(myTaskResults.NewDatabases);
                }
                if (myTaskResults.NewSpectra != null)
                {
                    if (CurrentRawDataFilenameList.Count == myTaskResults.NewSpectra.Count)
                    {
                        CurrentRawDataFilenameList = myTaskResults.NewSpectra;
                    }
                    else
                    {
                        // at least one file was skipped or not successfully calibrated, so it is passed on as it was
                        var unsuccessfulFilePaths = CurrentRawDataFilenameList
                            .Where(p => !myTaskResults.NewSpectra.Any(written => WasWrittenFor(written, p, ok.Item2, outputFolderForThisTask)))
                            .ToList();
                        CurrentRawDataFilenameList = myTaskResults.NewSpectra;
                        CurrentRawDataFilenameList.AddRange(unsuccessfulFilePaths);
                    }

                    RecordUnaveragedSpectraFiles(ok.Item2, inputSpectra, myTaskResults.NewSpectra, outputFolderForThisTask, TaskList.Skip(i + 1));
                    NewSpectras(myTaskResults.NewSpectra);
                }
                if (myTaskResults.NewFileSpecificTomls != null)
                {
                    NewFileSpecificToml(myTaskResults.NewFileSpecificTomls);
                }
                allResultsText.AppendLine(Environment.NewLine + Environment.NewLine + Environment.NewLine + Environment.NewLine + myTaskResults.ToString());
            }
            stopWatch.Stop();
            var resultsFileName = Path.Combine(OutputFolder, "allResults.txt");
            using (StreamWriter file = new StreamWriter(resultsFileName))
            {
                file.WriteLine("MetaMorpheus: version " + GlobalVariables.MetaMorpheusVersion);
                file.WriteLine("Total time: " + stopWatch.Elapsed);
                file.Write(allResultsText.ToString());
            }
            CopySdrfDesignMarker();
            FinishedWritingAllResultsFileHandler?.Invoke(this, new StringEventArgs(resultsFileName, null));
            FinishedAllTasks(OutputFolder);
        }

        /// <summary>
        /// When the run's experimental design was written from the SDRF beside the spectra files, copies its
        /// <see cref="SdrfDesignMarker"/> into the run's output folder, beside Task Settings, so the results keep the whole
        /// record of how the design was made: which SDRF, by sha256, and the grouping the user stated. It is read from the
        /// folder of the spectra files the run started from, because a Calibrate or Average task moves the spectra and not
        /// the marker. A copy that fails is warned about, and the results stand without it.
        /// </summary>
        private void CopySdrfDesignMarker()
        {
            if (_runSdrf?.Provenance == null)
                return;

            string marker = SdrfDesignMarker.PathIn(Path.GetDirectoryName(Path.GetFullPath(AcquiredRawDataFilenameList[0])));
            try
            {
                File.Copy(marker, Path.Combine(OutputFolder, SdrfDesignMarker.FileName), overwrite: true);
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
                Warn($"Could not copy {marker} into the output folder: {e.Message}");
            }
        }

        private void Warn(string v)
        {
            WarnHandler?.Invoke(this, new StringEventArgs(v, null));
            _warnings.Add(v);
        }

        private void StartingAllTasks()
        {
            StartingAllTasksEngineHandler?.Invoke(this, EventArgs.Empty);
        }

        private void FinishedAllTasks(string rootOutputDir)
        {
            FinishedAllTasksEngineHandler?.Invoke(this, new StringEventArgs(rootOutputDir, null));
        }

        private void NewSpectras(List<string> newSpectra)
        {
            NewSpectrasHandler?.Invoke(this, new StringListEventArgs(newSpectra));
        }

        private void NewFileSpecificToml(List<string> newFileSpecificTomls)
        {
            NewFileSpecificTomlHandler?.Invoke(this, new StringListEventArgs(newFileSpecificTomls));
        }

        private void NewDBs(List<DbForTask> newDatabases)
        {
            NewDbsHandler?.Invoke(this, new XmlForTaskListEventArgs(newDatabases));
        }

        /// <summary>
        /// The entries of <see cref="_unaveragedSpectraFiles"/> for the files a task is about to be given: an averaged file
        /// that a later task replaced (Calibrate after Average) is no longer among them, and is quantified from its own spectra.
        /// </summary>
        private IReadOnlyDictionary<string, string> UnaveragedSpectraFilesFor(IEnumerable<string> spectraFiles)
        {
            var forTheseFiles = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
            foreach (string file in spectraFiles)
            {
                if (_unaveragedSpectraFiles.TryGetValue(Path.GetFullPath(file), out string source))
                    forTheseFiles[Path.GetFullPath(file)] = source;
            }
            return forTheseFiles;
        }

        /// <summary>
        /// After a task that wrote spectra: a DDA Average task's files are recorded with the file each was averaged from.
        /// Only DDA averaging qualifies, because it alone keeps every MS1 scan's number and retention time; the other modes
        /// average across MS1 and MS2 scans alike and leave a different time axis. Any other task that rewrote an averaged
        /// file (Calibrate after Average) leaves its file to be quantified from its own spectra, which is said when a later
        /// search would otherwise have quantified it from the un-averaged spectra.
        /// </summary>
        private void RecordUnaveragedSpectraFiles(MetaMorpheusTask task, List<string> inputs, List<string> written, string taskOutputFolder,
            IEnumerable<(string, MetaMorpheusTask)> laterTasks)
        {
            bool ddaAveraging = task is SpectralAveragingTask { Parameters.SpectraFileAveragingType: SpectraFileAveragingType.AverageDdaScans };
            bool laterSearchWouldQuantifyUnaveraged = laterTasks.Any(t => t.Item2 is SearchTask
            {
                SearchParameters: { DoLabelFreeQuantification: true, QuantifyUnaveragedSpectra: true }
            });

            foreach (string input in inputs)
            {
                string writtenForInput = written.FirstOrDefault(w => WasWrittenFor(w, input, task, taskOutputFolder));
                if (writtenForInput == null)
                    continue;

                string inputPath = Path.GetFullPath(input);
                bool inputWasAveraged = _unaveragedSpectraFiles.TryGetValue(inputPath, out string inputSource);
                if (ddaAveraging)
                {
                    _unaveragedSpectraFiles[Path.GetFullPath(writtenForInput)] = inputWasAveraged ? inputSource : input;
                }
                else if (inputWasAveraged && laterSearchWouldQuantifyUnaveraged)
                {
                    Warn($"{Path.GetFileName(writtenForInput)} was written from the averaged file {Path.GetFileName(input)}, " +
                         $"so it is quantified from its own spectra rather than from {Path.GetFileName(inputSource)}. " +
                         "To quantify from un-averaged spectra, run Calibrate before Average.");
                }
            }
        }

        /// <summary>
        /// Whether <paramref name="task"/> wrote <paramref name="written"/> for its input <paramref name="input"/>. Calibration
        /// and averaging, the tasks that write spectra, name the file they write for an input as the input's name plus the
        /// one suffix the task adds (-calib, -averaged), in the task's output folder, through ToSafeOutputPath; this builds
        /// that name and compares. Stripping both suffixes from the written name instead missed every input that was itself
        /// a -calib file (x-calib-averaged strips to x, not x-calib) and every name trimmed to the path cap, and such an
        /// input was then searched again beside the file written for it (#2942).
        /// </summary>
        private static bool WasWrittenFor(string written, string input, MetaMorpheusTask task, string taskOutputFolder)
        {
            string suffix = task is SpectralAveragingTask ? SpectralAveragingTask.AveragingSuffix : CalibrationTask.CalibSuffix;
            string writtenForInput = Path.Combine(taskOutputFolder, Path.GetFileNameWithoutExtension(input) + suffix + ".mzML")
                .ToSafeOutputPath(suffix + ".mzML");
            return string.Equals(Path.GetFullPath(written), Path.GetFullPath(writtenForInput), StringComparison.OrdinalIgnoreCase);
        }
    }
}