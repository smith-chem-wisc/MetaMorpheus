using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using Nett;
using NUnit.Framework;
using SpectralAveraging;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// SearchParameters.QuantifyUnaveragedSpectra: a search after a DDA Average task identifies from the averaged file and
    /// quantifies from the file it was averaged from (the calibrated file after Calibrate -> Average). Results and output
    /// names stay those of the averaged file.
    /// </summary>
    [TestFixture]
    public static class UnaveragedQuantificationTests
    {
        private const string SummaryStart = "Label-free quantification read the un-averaged spectra of";

        private static string TestData(string name) => Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData", name);

        private static List<DbForTask> YeastDatabase() => new() { new DbForTask(TestData("smalldb.fasta"), false) };

        private static string Fresh(string name)
        {
            string folder = Path.Combine(TestContext.CurrentContext.TestDirectory, name);
            if (Directory.Exists(folder)) Directory.Delete(folder, true);
            Directory.CreateDirectory(Path.Combine(folder, "TaskOutput"));
            return folder;
        }

        private static MetaMorpheusTask Task(string kind) => kind switch
        {
            "calibrate" => new CalibrationTask(),
            "average" => new SpectralAveragingTask(new SpectralAveragingParameters
            {
                SpectraFileAveragingType = SpectraFileAveragingType.AverageDdaScans,
                NumberOfScansToAverage = 5
            })
            {
                CommonParameters = new CommonParameters(taskDescriptor: "AveragingTask", maxThreadsToUsePerFile: 2)
            },
            _ => throw new ArgumentException(kind)
        };

        /// <summary>Runs the tasks named, then a label-free search, on one copy of the yeast file. Returns the run's warnings.</summary>
        private static List<string> Run(string outputFolder, string spectraFile, SearchTask search, params string[] before)
        {
            var tasks = before.Select(kind => (kind, Task(kind))).ToList();
            tasks.Add(("search", search));

            var warnings = new List<string>();
            EventHandler<StringEventArgs> onWarn = (_, e) => warnings.Add(e.S);
            EverythingRunnerEngine.WarnHandler += onWarn;
            MetaMorpheusTask.WarnHandler += onWarn;
            try
            {
                new EverythingRunnerEngine(tasks, new List<string> { spectraFile }, YeastDatabase(), outputFolder).Run();
            }
            finally
            {
                EverythingRunnerEngine.WarnHandler -= onWarn;
                MetaMorpheusTask.WarnHandler -= onWarn;
            }
            return warnings;
        }

        private static string Results(string outputFolder) => File.ReadAllText(Path.Combine(outputFolder, "search", "results.txt"));

        /// <summary>(file name, full sequence, retention time) -> peak intensity, from AllQuantifiedPeaks.tsv.</summary>
        private static Dictionary<(string, string, string), double> Peaks(string outputFolder)
        {
            string[] lines = File.ReadAllLines(Path.Combine(outputFolder, "search", "AllQuantifiedPeaks.tsv"));
            string[] header = lines[0].Split('\t');
            int file = Array.IndexOf(header, "File Name");
            int sequence = Array.IndexOf(header, "Full Sequence");
            int time = Array.IndexOf(header, "MS2 Retention Time");
            int intensity = Array.IndexOf(header, "Peak intensity");
            Assert.That(new[] { file, sequence, time, intensity }, Has.None.EqualTo(-1), lines[0]);

            var peaks = new Dictionary<(string, string, string), double>();
            foreach (string[] row in lines.Skip(1).Select(line => line.Split('\t')))
                peaks[(row[file], row[sequence], row[time])] = double.Parse(row[intensity], System.Globalization.CultureInfo.InvariantCulture);
            return peaks;
        }

        /// <summary>
        /// Average -> Search, with the option on and off. On, the search says it quantified the averaged file from the file it
        /// was averaged from, and the peaks (still filed under the averaged file) are measured in other spectra than off.
        /// </summary>
        [Test]
        public static void AverageThenSearch_QuantifiesFromTheAcquiredFile()
        {
            string folder = Fresh("UnaveragedQuantAverageSearch");
            string spectraFile = Path.Combine(folder, "filename1.mzML");
            File.Copy(TestData("SmallCalibratible_Yeast.mzML"), spectraFile, true);
            string outputOn = Path.Combine(folder, "TaskOutput", "on");
            string outputOff = Path.Combine(folder, "TaskOutput", "off");

            try
            {
                var on = new SearchTask();
                Assert.That(on.SearchParameters.QuantifyUnaveragedSpectra, Is.True, "on by default");
                Run(outputOn, spectraFile, on, "average");

                var off = new SearchTask();
                off.SearchParameters.QuantifyUnaveragedSpectra = false;
                Run(outputOff, spectraFile, off, "average");

                Assert.That(Results(outputOn), Does.Contain($"{SummaryStart} 1 averaged file(s): filename1-averaged.mzML from filename1.mzML"));
                Assert.That(Results(outputOff), Does.Not.Contain(SummaryStart));

                var peaksOn = Peaks(outputOn);
                var peaksOff = Peaks(outputOff);
                Assert.That(peaksOn.Keys.Select(k => k.Item1).Distinct(), Is.EqualTo(new[] { "filename1-averaged" }));
                Assert.That(peaksOff.Keys.Select(k => k.Item1).Distinct(), Is.EqualTo(new[] { "filename1-averaged" }));

                // the same identifications, measured in different MS1 spectra
                var shared = peaksOn.Keys.Intersect(peaksOff.Keys).Where(k => peaksOn[k] > 0 && peaksOff[k] > 0).ToList();
                Assert.That(shared, Is.Not.Empty);
                Assert.That(shared.Count(k => peaksOn[k] != peaksOff[k]), Is.GreaterThan(shared.Count / 2));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>Calibrate -> Average -> Search quantifies from the calibrated file, not the acquired one.</summary>
        [Test]
        public static void CalibrateThenAverageThenSearch_QuantifiesFromTheCalibratedFile()
        {
            string folder = Fresh("UnaveragedQuantCalibrateAverageSearch");
            string spectraFile = Path.Combine(folder, "filename1.mzML");
            File.Copy(TestData("SmallCalibratible_Yeast.mzML"), spectraFile, true);
            string output = Path.Combine(folder, "TaskOutput");

            try
            {
                Run(output, spectraFile, new SearchTask(), "calibrate", "average");

                Assert.That(File.Exists(Path.Combine(output, "average", "filename1-calib-averaged.mzML")),
                    "the fixture only means anything if calibration and averaging both write a file");
                Assert.That(Results(output),
                    Does.Contain($"{SummaryStart} 1 averaged file(s): filename1-calib-averaged.mzML from filename1-calib.mzML"));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// Average -> Calibrate -> Search: the file searched was calibrated after averaging, so there is no un-averaged file
        /// with its calibration. It is quantified from its own spectra, and the run says so.
        /// </summary>
        [Test]
        public static void AverageThenCalibrate_QuantifiesFromItsOwnSpectraAndWarns()
        {
            string folder = Fresh("UnaveragedQuantAverageCalibrate");
            string spectraFile = Path.Combine(folder, "filename1.mzML");
            File.Copy(TestData("SmallCalibratible_Yeast.mzML"), spectraFile, true);
            string output = Path.Combine(folder, "TaskOutput");

            try
            {
                var warnings = Run(output, spectraFile, new SearchTask(), "average", "calibrate");

                Assert.That(File.Exists(Path.Combine(output, "calibrate", "filename1-averaged-calib.mzML")),
                    "the fixture only means anything if averaging and calibration both write a file");
                Assert.That(Results(output), Does.Not.Contain(SummaryStart));
                Assert.That(warnings, Has.One.Contains("filename1-averaged-calib.mzML was written from the averaged file filename1-averaged.mzML"));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>A source file deleted before the search is warned about, in results.txt too, and the averaged file quantified from itself.</summary>
        [Test]
        public static void MissingSource_QuantifiesFromTheAveragedFileAndWarns()
        {
            string folder = Fresh("UnaveragedQuantMissingSource");
            string spectraFile = Path.Combine(folder, "filename1.mzML");
            File.Copy(TestData("SmallCalibratible_Yeast.mzML"), spectraFile, true);
            string output = Path.Combine(folder, "TaskOutput");

            try
            {
                // calibration writes the source; this task deletes it after averaging reads it
                var search = new SearchTask();
                var tasks = new List<(string, MetaMorpheusTask)>
                {
                    ("calibrate", Task("calibrate")),
                    ("average", Task("average")),
                    ("search", search),
                };
                var warnings = new List<string>();
                EventHandler<StringEventArgs> onWarn = (_, e) => warnings.Add(e.S);
                EventHandler<StringListEventArgs> deleteSource = (_, e) =>
                {
                    if (e.StringList.Any(f => f.EndsWith("-calib-averaged.mzML", StringComparison.OrdinalIgnoreCase)))
                        File.Delete(Path.Combine(output, "calibrate", "filename1-calib.mzML"));
                };
                MetaMorpheusTask.WarnHandler += onWarn;
                EverythingRunnerEngine.NewSpectrasHandler += deleteSource;
                try
                {
                    new EverythingRunnerEngine(tasks, new List<string> { spectraFile }, YeastDatabase(), output).Run();
                }
                finally
                {
                    MetaMorpheusTask.WarnHandler -= onWarn;
                    EverythingRunnerEngine.NewSpectrasHandler -= deleteSource;
                }

                Assert.That(Results(output), Does.Not.Contain(SummaryStart));
                Assert.That(warnings, Has.One.Contains("which filename1-calib-averaged.mzML was averaged from, could not be found"));
                Assert.That(Results(output), Does.Contain("which filename1-calib-averaged.mzML was averaged from, could not be found"));
                Assert.That(File.Exists(Path.Combine(output, "search", "AllQuantifiedPeaks.tsv")));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>The setting is written to and read from the task file; a task file from before it existed reads as on.</summary>
        [Test]
        public static void SettingRoundTripsThroughToml()
        {
            string folder = Fresh("UnaveragedQuantToml");
            try
            {
                var task = new SearchTask();
                task.SearchParameters.QuantifyUnaveragedSpectra = false;
                string path = Path.Combine(folder, "search.toml");
                Toml.WriteFile(task, path, MetaMorpheusTask.tomlConfig);
                Assert.That(Toml.ReadFile<SearchTask>(path, MetaMorpheusTask.tomlConfig).SearchParameters.QuantifyUnaveragedSpectra, Is.False);

                string older = Path.Combine(folder, "older.toml");
                File.WriteAllLines(older, File.ReadAllLines(path).Where(line => !line.TrimStart().StartsWith("QuantifyUnaveragedSpectra")));
                Assert.That(File.ReadAllText(older), Does.Not.Contain("QuantifyUnaveragedSpectra"));
                Assert.That(Toml.ReadFile<SearchTask>(older, MetaMorpheusTask.tomlConfig).SearchParameters.QuantifyUnaveragedSpectra, Is.True);
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }
    }
}
