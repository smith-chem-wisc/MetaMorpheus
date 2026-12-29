using NUnit.Framework; using Assert = NUnit.Framework.Legacy.ClassicAssert;
using CommandLine;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Reflection;
using EngineLayer;
using MetaMorpheusCommandLine;
using Nett;
using TaskLayer;

namespace Test
{
    [TestFixture]
    public static class TestCmd
    {
        private static GlobalSettings GlobalSettingsBeforeTest;
        private static string ScratchDataDirectory;

        [OneTimeSetUp]
        public static void Setup()
        {
            Environment.CurrentDirectory = TestContext.CurrentContext.TestDirectory;
        }

        /// <summary>
        /// The licence tests below write a settings.toml and set GlobalVariables.GlobalSettings. Each gets
        /// a private scratch directory to stand in for the data directory, and the process-wide settings
        /// object is put back afterwards, so nothing they do is visible to the rest of the suite.
        /// </summary>
        [SetUp]
        public static void PerTestSetup()
        {
            GlobalSettingsBeforeTest = GlobalVariables.GlobalSettings;
            ScratchDataDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory,
                "ThermoLicenceScratch_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(ScratchDataDirectory);
        }

        [TearDown]
        public static void PerTestTearDown()
        {
            GlobalVariables.GlobalSettings = GlobalSettingsBeforeTest;
            LocalModelWeights.FolderForTests = null;
            LocalModelWeights.PublishedForTests = null;
            LocalModelWeights.HandlerForTests = null;

            if (Directory.Exists(ScratchDataDirectory))
            {
                Directory.Delete(ScratchDataDirectory, true);
            }
        }

        [Test]
        [Ignore("Ignored on AppVeyor")]
        public static void TestCommandLineMicroVignette()
        {
            //Stopwatch s = new Stopwatch();
            //s.Start();

            //string path = Path.Combine(TestContext.CurrentContext.TestDirectory, @"CommandLineMicroVignette");

            //// run the micro vignette via command-line
            //MetaMorpheusCommandLine.Program.Main(new string[] {
            //    "-v",
            //    "-o" + path } );

            //s.Stop();
            //Console.WriteLine("Command-line microvignette took: " + s.ToString());

            //Directory.Delete(path, true);
        }

        /// <summary>
        /// Regression test for nested .d folders (e.g., UnzippedFile.d/UnzippedFile.d).
        /// When users unzip timsTOF data, they sometimes end up with a nested structure
        /// where the outer .d folder is just a container and the inner .d folder is the actual data.
        /// </summary>
        [Test]
        public static void TestNestedDotDFolderDiscovery()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestNestedDotD");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create nested .d structure: outer.d/inner.d with valid timsTOF files in inner
                string outerDotD = Path.Combine(tempFolder, "UnzippedFile.d");
                string innerDotD = Path.Combine(outerDotD, "UnzippedFile.d");
                Directory.CreateDirectory(innerDotD);

                // Create valid timsTOF files in the inner .d folder
                File.WriteAllText(Path.Combine(innerDotD, "analysis.tdf"), "fake tdf content");
                File.WriteAllText(Path.Combine(innerDotD, "analysis.tdf_bin"), "fake tdf_bin content");

                // Test the recursive discovery - should find the inner valid .d folder
                List<string> spectraFiles = new List<string>();

                // Use reflection or create a test-accessible method to call FindSpectraFilesRecursive
                // For now, we'll test the public behavior through CommandLineSettings
                var settings = new CommandLineSettings
                {
                    _spectra = new[] { tempFolder },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
                };

                // This should not throw and should find the nested .d folder
                settings.ValidateCommandLineSettings();

                // Verify the inner .d folder was found
                Assert.That(settings.Spectra.Any(s => s.EndsWith("UnzippedFile.d")), Is.True,
                    "Should find the nested valid .d folder");

                // The outer invalid .d folder should not be in the list
                var dotDFolders = settings.Spectra.Where(s => s.EndsWith(".d")).ToList();
                Assert.That(dotDFolders.Count, Is.EqualTo(1), 
                    "Should find exactly one .d folder (the valid nested one)");
                Assert.That(dotDFolders[0], Does.EndWith(Path.Combine("UnzippedFile.d", "UnzippedFile.d")),
                    "The found .d folder should be the inner nested one");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// Test that files inside a valid .d folder are not picked up separately.
        /// </summary>
        [Test]
        public static void TestFilesInsideValidDotDFolderAreNotAddedSeparately()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestDotDFilesNotAddedCmd");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create a valid .d folder with additional files inside that should NOT be picked up
                string validDotD = Path.Combine(tempFolder, "valid_data.d");
                Directory.CreateDirectory(validDotD);

                // Create valid timsTOF files
                File.WriteAllText(Path.Combine(validDotD, "analysis.tdf"), "fake tdf content");
                File.WriteAllText(Path.Combine(validDotD, "analysis.tdf_bin"), "fake tdf_bin content");

                // Create other files inside that should NOT be added separately
                File.WriteAllText(Path.Combine(validDotD, "some_file.mzML"), "<mzML></mzML>");

                var settings = new CommandLineSettings
                {
                    _spectra = new[] { tempFolder },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
                };

                settings.ValidateCommandLineSettings();

                // Should only have the .d folder, not the .mzML file inside it
                Assert.That(settings.Spectra.Count, Is.EqualTo(1), "Should find exactly one spectra entry");
                Assert.That(settings.Spectra[0], Does.EndWith("valid_data.d"), 
                    "Should be the .d folder, not files inside it");
                Assert.That(settings.Spectra.Any(s => s.EndsWith(".mzML")), Is.False,
                    "Should NOT find the mzML file inside the .d folder");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// Test that when a user provides a path to a .tdf file directly,
        /// the CMD corrects it to use the parent .d directory instead.
        /// </summary>
        [Test]
        public static void TestTdfFilePathCorrectedToParentDotDDirectory()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestTdfPathCorrection");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create a valid .d folder with timsTOF files
                string validDotD = Path.Combine(tempFolder, "data.d");
                Directory.CreateDirectory(validDotD);

                string tdfFilePath = Path.Combine(validDotD, "analysis.tdf");
                string tdfBinFilePath = Path.Combine(validDotD, "analysis.tdf_bin");
                File.WriteAllText(tdfFilePath, "fake tdf content");
                File.WriteAllText(tdfBinFilePath, "fake tdf_bin content");

                // User provides the .tdf file path directly instead of the .d folder
                var settings = new CommandLineSettings
                {
                    _spectra = new[] { tdfFilePath },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
                };

                settings.ValidateCommandLineSettings();

                // Should have corrected the path to the parent .d directory
                Assert.That(settings.Spectra.Count, Is.EqualTo(1), "Should have exactly one spectra entry");
                Assert.That(settings.Spectra[0], Does.EndWith("data.d"),
                    "Should have corrected the .tdf path to the parent .d directory");
                Assert.That(settings.Spectra[0], Does.Not.Contain("analysis.tdf"),
                    "Should not contain the .tdf filename");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// Test that when a user provides a path to a .tdf_bin file directly,
        /// the CMD corrects it to use the parent .d directory instead.
        /// </summary>
        [Test]
        public static void TestTdfBinFilePathCorrectedToParentDotDDirectory()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestTdfBinPathCorrection");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create a valid .d folder with timsTOF files
                string validDotD = Path.Combine(tempFolder, "data.d");
                Directory.CreateDirectory(validDotD);

                string tdfFilePath = Path.Combine(validDotD, "analysis.tdf");
                string tdfBinFilePath = Path.Combine(validDotD, "analysis.tdf_bin");
                File.WriteAllText(tdfFilePath, "fake tdf content");
                File.WriteAllText(tdfBinFilePath, "fake tdf_bin content");

                // User provides the .tdf_bin file path directly instead of the .d folder
                var settings = new CommandLineSettings
                {
                    _spectra = new[] { tdfBinFilePath },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
                };

                settings.ValidateCommandLineSettings();

                // Should have corrected the path to the parent .d directory
                Assert.That(settings.Spectra.Count, Is.EqualTo(1), "Should have exactly one spectra entry");
                Assert.That(settings.Spectra[0], Does.EndWith("data.d"),
                    "Should have corrected the .tdf_bin path to the parent .d directory");
                Assert.That(settings.Spectra[0], Does.Not.Contain("analysis.tdf_bin"),
                    "Should not contain the .tdf_bin filename");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// Regression test that a regular (non-tims) Bruker TOF .d folder, identified by an
        /// analysis.baf file, is discovered as a spectra file when its parent directory is provided.
        /// </summary>
        [Test]
        public static void TestBrukerBafDotDFolderDiscovery()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestBrukerBafDiscovery");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create a valid regular-TOF .d folder (identified by analysis.baf)
                string validDotD = Path.Combine(tempFolder, "baf_data.d");
                Directory.CreateDirectory(validDotD);
                File.WriteAllText(Path.Combine(validDotD, "analysis.baf"), "fake baf content");

                // Also drop a file inside the .d that must NOT be picked up separately
                File.WriteAllText(Path.Combine(validDotD, "some_file.mzML"), "<mzML></mzML>");

                var settings = new CommandLineSettings
                {
                    _spectra = new[] { tempFolder },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
                };

                settings.ValidateCommandLineSettings();

                Assert.That(settings.Spectra.Count, Is.EqualTo(1), "Should find exactly one spectra entry");
                Assert.That(settings.Spectra[0], Does.EndWith("baf_data.d"),
                    "Should discover the regular-TOF .d folder");
                Assert.That(settings.Spectra.Any(s => s.EndsWith(".mzML")), Is.False,
                    "Should NOT find the mzML file inside the .d folder");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// Test that when a user provides a path to an analysis.baf file directly,
        /// the CMD corrects it to use the parent .d directory instead.
        /// </summary>
        [Test]
        public static void TestBafFilePathCorrectedToParentDotDDirectory()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestBafPathCorrection");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create a valid regular-TOF .d folder (identified by analysis.baf)
                string validDotD = Path.Combine(tempFolder, "data.d");
                Directory.CreateDirectory(validDotD);

                string bafFilePath = Path.Combine(validDotD, "analysis.baf");
                File.WriteAllText(bafFilePath, "fake baf content");

                // User provides the .baf file path directly instead of the .d folder
                var settings = new CommandLineSettings
                {
                    _spectra = new[] { bafFilePath },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
                };

                settings.ValidateCommandLineSettings();

                Assert.That(settings.Spectra.Count, Is.EqualTo(1), "Should have exactly one spectra entry");
                Assert.That(settings.Spectra[0], Does.EndWith("data.d"),
                    "Should have corrected the .baf path to the parent .d directory");
                Assert.That(settings.Spectra[0], Does.Not.Contain("analysis.baf"),
                    "Should not contain the .baf filename");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// Test that Bruker inner files encountered during recursive directory search are collapsed
        /// to their parent .d folder. A trailing directory separator on the .d path (which shells add
        /// during tab-completion) prevents the .d folder from being recognized up front, so the search
        /// recurses into it and reaches analysis.tdf/analysis.tdf_bin as individual files.
        /// Both inner files map to the same .d folder, so the result must also be de-duplicated.
        /// </summary>
        [Test]
        public static void TestInnerBrukerFilesFoundByRecursionCollapseToParentDotDDirectory()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestRecursiveInnerFileCollapse");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create a valid timsTOF .d folder
                string validDotD = Path.Combine(tempFolder, "data.d");
                Directory.CreateDirectory(validDotD);
                File.WriteAllText(Path.Combine(validDotD, "analysis.tdf"), "fake tdf content");
                File.WriteAllText(Path.Combine(validDotD, "analysis.tdf_bin"), "fake tdf_bin content");

                // The .d folder is given with a trailing separator, e.g. "data.d\"
                var settings = new CommandLineSettings
                {
                    _spectra = new[] { validDotD + Path.DirectorySeparatorChar },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") },
                    Verbosity = CommandLineSettings.VerbosityType.normal
                };

                settings.ValidateCommandLineSettings();

                Assert.That(settings.Spectra.Count, Is.EqualTo(1),
                    "Both inner files should collapse to a single .d folder entry");
                Assert.That(settings.Spectra[0], Does.EndWith("data.d"),
                    "Should have collapsed the inner Bruker files to the parent .d directory");
                Assert.That(settings.Spectra.Any(s => s.Contains("analysis.tdf")), Is.False,
                    "Should not contain the individual inner Bruker files");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// Test that a Bruker inner file inside an *invalid* .d folder is not promoted to that folder.
        /// An incomplete timsTOF folder (analysis.tdf with no analysis.tdf_bin) is not a readable .d
        /// folder, so the .tdf file itself is kept. Non-spectra files in the same folder are ignored.
        /// </summary>
        [Test]
        public static void TestInnerBrukerFileInInvalidDotDFolderIsNotCollapsed()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestInvalidDotDInnerFile");

            try
            {
                // Clean up if exists from previous failed run
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                // Create an incomplete .d folder: analysis.tdf present, analysis.tdf_bin missing
                string invalidDotD = Path.Combine(tempFolder, "incomplete.d");
                Directory.CreateDirectory(invalidDotD);
                File.WriteAllText(Path.Combine(invalidDotD, "analysis.tdf"), "fake tdf content");

                // A non-spectra file that must be ignored by the recursive search
                File.WriteAllText(Path.Combine(invalidDotD, "notes.txt"), "not a spectra file");

                var settings = new CommandLineSettings
                {
                    _spectra = new[] { tempFolder },
                    _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                    _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
                };

                settings.ValidateCommandLineSettings();

                Assert.That(settings.Spectra.Count, Is.EqualTo(1), "Should find exactly one spectra entry");
                Assert.That(settings.Spectra[0], Does.EndWith(Path.Combine("incomplete.d", "analysis.tdf")),
                    "Should keep the .tdf file, since its parent .d folder is not a readable Bruker folder");
                Assert.That(settings.Spectra.Any(s => s.EndsWith(".txt")), Is.False,
                    "Should not pick up non-spectra files");
            }
            finally
            {
                // Cleanup
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// -g must emit a default toml for every MyTask type. Averaging was omitted, which left
        /// spectral averaging as the one task whose settings could not be discovered from the
        /// command line at all - the enum has six members and Program.cs runs all six.
        /// </summary>
        [Test]
        public static void TestGenerateDefaultTaskTomlsCoversEveryTaskType()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestGenerateDefaultTomls");

            try
            {
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                CommandLineSettings.GenerateDefaultTaskTomls(tempFolder);

                string[] expected =
                {
                    "CalibrationTask.toml", "GptmdTask.toml", "SearchTask.toml",
                    "XLSearchTask.toml", "GlycoSearchTask.toml", "AveragingTask.toml",
                    "ParallelSearchTask.toml", "DiaLibrarySearchTask.toml"
                };

                foreach (string name in expected)
                {
                    Assert.That(File.Exists(Path.Combine(tempFolder, name)), Is.True,
                        $"-g did not write {name}");
                }

                // One file per MyTask member, no more: a task type added to the enum without a
                // generated default is exactly the gap this test exists to catch.
                Assert.That(Directory.GetFiles(tempFolder, "*.toml").Length,
                    Is.EqualTo(Enum.GetValues(typeof(MyTask)).Length),
                    "-g should write exactly one default toml per MyTask member");
            }
            finally
            {
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// The generated averaging toml must be runnable, not merely present. Unlike its five
        /// siblings, SpectralAveragingTask's parameterless constructor initialised nothing, so a
        /// default-constructed task would have serialised null sections - a file that exists,
        /// looks plausible, and fails when someone tries to use it.
        /// </summary>
        [Test]
        public static void TestGeneratedAveragingTomlRoundTripsWithPopulatedParameters()
        {
            string tempFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestAveragingTomlRoundTrip");

            try
            {
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }

                CommandLineSettings.GenerateDefaultTaskTomls(tempFolder);
                string averagingToml = Path.Combine(tempFolder, "AveragingTask.toml");

                // The TaskType string is what Program.cs switches on to dispatch the task.
                var raw = Toml.ReadFile(averagingToml, MetaMorpheusTask.tomlConfig);
                Assert.That(raw.Get<string>("TaskType"), Is.EqualTo(MyTask.Average.ToString()));

                var task = Toml.ReadFile<SpectralAveragingTask>(averagingToml, MetaMorpheusTask.tomlConfig);
                Assert.That(task.Parameters, Is.Not.Null, "generated toml carried no [Parameters]");
                Assert.That(task.CommonParameters, Is.Not.Null, "generated toml carried no [CommonParameters]");
                Assert.That(task.TaskType, Is.EqualTo(MyTask.Average));
            }
            finally
            {
                if (Directory.Exists(tempFolder))
                {
                    Directory.Delete(tempFolder, true);
                }
            }
        }

        /// <summary>
        /// The option name is the whole interface here - it is what goes in a Dockerfile and a job
        /// script - so a rename or a typo in the attribute has to fail loudly rather than quietly
        /// leaving the flag unbound and the run back at the interactive prompt.
        /// </summary>
        [Test]
        public static void TestAcceptThermoLicenceFlagBindsFromTheCommandLine()
        {
            bool bound = false;

            CommandLine.Parser.Default
                .ParseArguments<CommandLineSettings>(new[] { "--acceptThermoLicence" })
                .WithParsed(options => bound = options.AcceptThermoLicence);

            Assert.That(bound, Is.True, "--acceptThermoLicence was not bound by the command line parser");
        }

        /// <summary>
        /// --acceptThermoLicence on its own is a setup step, not a run, so it must not be held to the
        /// task/database/spectra requirements. Without the exemption the invocation that a container
        /// build or a first-time macOS user needs most is rejected before it reaches Program.Run.
        /// </summary>
        [Test]
        public static void TestAcceptThermoLicenceValidatesWithoutARunSpecified()
        {
            var settings = new CommandLineSettings { AcceptThermoLicence = true };

            Assert.DoesNotThrow(() => settings.ValidateCommandLineSettings());

            Assert.That(settings.Tasks.Count, Is.EqualTo(0));
            Assert.That(settings.Databases.Count, Is.EqualTo(0));
            Assert.That(settings.Spectra.Count, Is.EqualTo(0));
        }

        /// <summary>
        /// The exemption above is conditional on the flag. An empty command line is still an error.
        /// </summary>
        [Test]
        public static void TestEmptyCommandLineIsStillRejectedWithoutTheLicenceFlag()
        {
            var settings = new CommandLineSettings();

            Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
        }

        /// <summary>
        /// Given alongside a run the flag is only a modifier, so the run itself is validated as usual.
        /// A half-specified search must not become valid just because the licence was accepted with it.
        /// </summary>
        [Test]
        public static void TestAcceptThermoLicenceDoesNotExemptARunFromValidation()
        {
            var settings = new CommandLineSettings
            {
                AcceptThermoLicence = true,
                _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") }
            };

            var exception = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());

            Assert.That(exception.Message, Does.Contain("task"),
                "a run given with --acceptThermoLicence should still be rejected for having no task");
        }

        /// <summary>
        /// Without the flag this must do nothing at all - not print, not write, and above all not stop
        /// the run - since it sits on the path of every single command line invocation.
        /// </summary>
        [Test]
        public static void TestAgreeToThermoLicenceIsANoOpWithoutTheFlag()
        {
            var settings = new CommandLineSettings { AcceptThermoLicence = false };
            var output = new StringWriter();

            bool nothingToRun = Program.AgreeToThermoLicence(settings, ScratchDataDirectory, output);

            Assert.That(nothingToRun, Is.False, "a run without the flag must not be stopped");
            Assert.That(output.ToString(), Is.Empty);
            Assert.That(File.Exists(Path.Combine(ScratchDataDirectory, "settings.toml")), Is.False,
                "nothing should have been written without the flag");
        }

        /// <summary>
        /// The flag on an unagreed machine: the licence is printed, the agreement is recorded on disk and
        /// applied to the running process, and the caller is told there is no run to continue into.
        /// WriteExcelCompatibleTSVs starts true and is asserted true afterwards because it is the other
        /// half of settings.toml - recording an agreement must not quietly reset an unrelated setting.
        /// </summary>
        [Test]
        public static void TestAgreeToThermoLicencePrintsAndRecordsWhenNotYetAgreed()
        {
            GlobalVariables.GlobalSettings = new GlobalSettings
            {
                UserHasAgreedToThermoRawFileReaderLicence = false,
                WriteExcelCompatibleTSVs = true
            };

            var settings = new CommandLineSettings
            {
                AcceptThermoLicence = true,
                Verbosity = CommandLineSettings.VerbosityType.normal
            };
            settings.ValidateCommandLineSettings();
            var output = new StringWriter();

            bool nothingToRun = Program.AgreeToThermoLicence(settings, ScratchDataDirectory, output);

            Assert.That(nothingToRun, Is.True, "the flag on its own is a setup step, not a run");
            Assert.That(output.ToString(), Does.Contain("SOFTWARE LICENSE AGREEMENT"),
                "the licence itself must be printed, so what was agreed to is in the log");
            Assert.That(output.ToString(), Does.Contain("Recorded in"));

            var recorded = Toml.ReadFile<GlobalSettings>(Path.Combine(ScratchDataDirectory, "settings.toml"));
            Assert.That(recorded.UserHasAgreedToThermoRawFileReaderLicence, Is.True,
                "the agreement was not written to settings.toml");
            Assert.That(recorded.WriteExcelCompatibleTSVs, Is.True,
                "recording the agreement reset the other setting in settings.toml");
            Assert.That(GlobalVariables.GlobalSettings.UserHasAgreedToThermoRawFileReaderLicence, Is.True,
                "the agreement was written but not applied to the running process");
        }

        /// <summary>
        /// On a machine that has already agreed there is nothing to record and nothing to re-read, so the
        /// licence is not printed again and settings.toml is left alone. It still reports success.
        /// </summary>
        [Test]
        public static void TestAgreeToThermoLicenceDoesNotReprintOnceAlreadyAgreed()
        {
            GlobalVariables.GlobalSettings = new GlobalSettings
            {
                UserHasAgreedToThermoRawFileReaderLicence = true,
                WriteExcelCompatibleTSVs = false
            };

            var settings = new CommandLineSettings
            {
                AcceptThermoLicence = true,
                Verbosity = CommandLineSettings.VerbosityType.normal
            };
            settings.ValidateCommandLineSettings();
            var output = new StringWriter();

            bool nothingToRun = Program.AgreeToThermoLicence(settings, ScratchDataDirectory, output);

            Assert.That(nothingToRun, Is.True);
            Assert.That(output.ToString(), Does.Not.Contain("SOFTWARE LICENSE AGREEMENT"),
                "the licence should not be reprinted to someone who has already agreed");
            Assert.That(output.ToString(), Does.Contain("Agreed to the Thermo RawFileReader licence"));
            Assert.That(File.Exists(Path.Combine(ScratchDataDirectory, "settings.toml")), Is.False,
                "an already-agreed machine should not have its settings.toml rewritten");
        }

        /// <summary>
        /// -v none means no output, and that applies to the confirmation as much as to anything else.
        /// </summary>
        [Test]
        public static void TestAgreeToThermoLicenceSaysNothingAtVerbosityNone()
        {
            GlobalVariables.GlobalSettings = new GlobalSettings { UserHasAgreedToThermoRawFileReaderLicence = true };

            var settings = new CommandLineSettings
            {
                AcceptThermoLicence = true,
                Verbosity = CommandLineSettings.VerbosityType.none
            };
            settings.ValidateCommandLineSettings();
            var output = new StringWriter();

            Program.AgreeToThermoLicence(settings, ScratchDataDirectory, output);

            Assert.That(output.ToString(), Is.Empty, "-v none should suppress the confirmation");
        }

        /// <summary>
        /// -v minimal is the other half of that condition, and does report the agreement.
        /// </summary>
        [Test]
        public static void TestAgreeToThermoLicenceReportsAtVerbosityMinimal()
        {
            GlobalVariables.GlobalSettings = new GlobalSettings { UserHasAgreedToThermoRawFileReaderLicence = true };

            var settings = new CommandLineSettings
            {
                AcceptThermoLicence = true,
                Verbosity = CommandLineSettings.VerbosityType.minimal
            };
            settings.ValidateCommandLineSettings();
            var output = new StringWriter();

            Program.AgreeToThermoLicence(settings, ScratchDataDirectory, output);

            Assert.That(output.ToString(), Does.Contain("Agreed to the Thermo RawFileReader licence"));
        }

        /// <summary>
        /// Given alongside a real run the flag is only a modifier: the agreement is recorded and the
        /// caller is told to carry on into the search rather than stopping at the setup step.
        /// </summary>
        [Test]
        public static void TestAgreeToThermoLicenceContinuesIntoARunWhenOneWasGiven()
        {
            GlobalVariables.GlobalSettings = new GlobalSettings { UserHasAgreedToThermoRawFileReaderLicence = false };

            var settings = new CommandLineSettings
            {
                AcceptThermoLicence = true,
                _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") },
                _spectra = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\SpectralLibrarySearch\SmallCalibratible_Yeast.mzML") },
                OutputFolder = ScratchDataDirectory
            };
            settings.ValidateCommandLineSettings();
            var output = new StringWriter();

            bool nothingToRun = Program.AgreeToThermoLicence(settings, ScratchDataDirectory, output);

            Assert.That(nothingToRun, Is.False, "a run was given, so the flag must not stop it");
            Assert.That(Toml.ReadFile<GlobalSettings>(Path.Combine(ScratchDataDirectory, "settings.toml"))
                .UserHasAgreedToThermoRawFileReaderLicence, Is.True,
                "the agreement should still have been recorded on the way through");
        }

        /// <summary>
        /// The point of the flag is what it writes, so this drives the real entry point rather than a
        /// stand-in: an unagreed settings.toml goes in, MetaMorpheusCommandLine.Program.Main runs with
        /// nothing but the flag, and the agreement comes out recorded on disk and in memory.
        ///
        /// Given on its own the flag returns before Run() subscribes any engine or task handlers, so the
        /// only global state this touches is settings.toml and GlobalVariables.GlobalSettings, both of
        /// which are restored below. WriteExcelCompatibleTSVs is set beforehand and asserted afterwards
        /// because it is the other half of that file: recording an agreement must not quietly reset the
        /// one unrelated setting sharing it.
        /// </summary>
        [Test]
        [NonParallelizable]
        public static void TestAcceptThermoLicenceRecordsTheAgreementThroughMain()
        {
            string settingsPath = Path.Combine(GlobalVariables.DataDir, @"settings.toml");
            string settingsBackup = File.Exists(settingsPath) ? File.ReadAllText(settingsPath) : null;
            GlobalSettings globalSettingsBackup = GlobalVariables.GlobalSettings;

            try
            {
                // a machine that has never agreed, and that has something to lose in the same file
                Toml.WriteFile(new GlobalSettings
                {
                    UserHasAgreedToThermoRawFileReaderLicence = false,
                    WriteExcelCompatibleTSVs = true
                }, settingsPath);

                int exitCode = Program.Main(new[] { "--acceptThermoLicence" });

                Assert.That(exitCode, Is.EqualTo(0), "--acceptThermoLicence on its own should succeed");

                var recorded = Toml.ReadFile<GlobalSettings>(settingsPath);
                Assert.That(recorded.UserHasAgreedToThermoRawFileReaderLicence, Is.True,
                    "the agreement was not written to settings.toml");
                Assert.That(recorded.WriteExcelCompatibleTSVs, Is.True,
                    "recording the agreement reset the other setting in settings.toml");
                Assert.That(GlobalVariables.GlobalSettings.UserHasAgreedToThermoRawFileReaderLicence, Is.True,
                    "the agreement was written but not applied to the running process");

                // Running it again on an already-agreed machine takes the other branch: nothing to
                // record, nothing to re-print, and still a success rather than a complaint.
                int secondExitCode = Program.Main(new[] { "--acceptThermoLicence" });

                Assert.That(secondExitCode, Is.EqualTo(0), "--acceptThermoLicence should be idempotent");
                Assert.That(Toml.ReadFile<GlobalSettings>(settingsPath).UserHasAgreedToThermoRawFileReaderLicence,
                    Is.True);
            }
            finally
            {
                if (settingsBackup == null)
                {
                    File.Delete(settingsPath);
                }
                else
                {
                    File.WriteAllText(settingsPath, settingsBackup);
                }

                GlobalVariables.GlobalSettings = globalSettingsBackup;
            }
        }

        /// <summary>
        /// Regression test for #2788. MetaMorpheusEngine's and MetaMorpheusTask's events are static, so
        /// handlers a command line run leaves attached fire for whatever the process runs next: CMD
        /// wrote console output into unrelated runs, and threw inside them, because GetId() joins
        /// NestedIds and NestedIds is null for an engine no task started. Eleven unrelated tests failed
        /// that way once a CMD test ran ahead of them in the same session.
        ///
        /// The run here is deliberately a no-op - one task file with a TaskType CMD does not recognise,
        /// which it skips, leaving no task to read the spectra or the database. Those two are stubs with
        /// the extensions validation insists on, and everything lives in a scratch folder because
        /// MetaMorpheus writes beside its inputs.
        /// </summary>
        [Test]
        [NonParallelizable]
        public static void TestCommandLineDetachesItsEventHandlers()
        {
            string scratch = Path.Combine(TestContext.CurrentContext.TestDirectory,
                "CmdEventSubscriptions_" + Guid.NewGuid().ToString("N"));
            string outputFolder = Path.Combine(scratch, "output");
            Directory.CreateDirectory(outputFolder);

            string spectra = Path.Combine(scratch, "NoTaskReadsThis.mzML");
            string database = Path.Combine(scratch, "NoTaskReadsThis.fasta");
            string taskToml = Path.Combine(scratch, "UnknownTaskType.toml");
            File.WriteAllText(spectra, string.Empty);
            File.WriteAllText(database, string.Empty);
            File.WriteAllText(taskToml, "TaskType = \"NotATaskType\"" + Environment.NewLine);

            var analyteTypeBeforeTest = GlobalVariables.AnalyteType;

            try
            {
                int exitCode = Program.Main(new[]
                    { "-s", spectra, "-d", database, "-t", taskToml, "-o", outputFolder });

                // the run has to reach the event wiring for anything below to mean something
                Assert.That(exitCode, Is.EqualTo(0), "the run did not complete");
                Assert.That(File.Exists(Path.Combine(outputFolder, "allResults.txt")),
                    "the run stopped before EverythingRunnerEngine, so it never reached the wiring");

                Assert.That(CmdHandlersStillAttached(), Is.Empty,
                    "the command line left handlers attached to static engine and task events");

                // the shape the leak took: an engine started outside a task, so its NestedIds is null
                Assert.That(() => new NoOpEngine().Run(), Throws.Nothing);
            }
            finally
            {
                GlobalVariables.AnalyteType = analyteTypeBeforeTest;
                Directory.Delete(scratch, true);
            }
        }

        /// <summary>
        /// Whatever CMD still has attached to the static engine and task events, as
        /// "Event -&gt; HandlerMethod", read off the backing fields of the events it subscribes to.
        /// Empty is the only acceptable answer once Run has returned.
        /// </summary>
        private static List<string> CmdHandlersStillAttached()
        {
            var events = new (Type Owner, string Name)[]
            {
                (typeof(MetaMorpheusEngine), "WarnHandler"),
                (typeof(MetaMorpheusEngine), "OutProgressHandler"),
                (typeof(MetaMorpheusEngine), "StartingSingleEngineHander"),
                (typeof(MetaMorpheusEngine), "FinishedSingleEngineHandler"),
                (typeof(MetaMorpheusTask), "WarnHandler"),
                (typeof(MetaMorpheusTask), "LogHandler"),
                (typeof(MetaMorpheusTask), "StartingSingleTaskHander"),
                (typeof(MetaMorpheusTask), "FinishedSingleTaskHandler"),
                (typeof(MetaMorpheusTask), "FinishedWritingFileHandler")
            };

            var attached = new List<string>();

            foreach ((Type owner, string name) in events)
            {
                FieldInfo backingField = owner.GetField(name,
                    BindingFlags.Static | BindingFlags.NonPublic | BindingFlags.Public);
                Assert.That(backingField, Is.Not.Null,
                    owner.Name + "." + name + " is no longer a field-like event; update this test");

                Delegate[] subscribers = ((Delegate)backingField.GetValue(null))?.GetInvocationList()
                    ?? Array.Empty<Delegate>();

                attached.AddRange(subscribers
                    .Where(subscriber => subscriber.Method.DeclaringType == typeof(Program))
                    .Select(subscriber => owner.Name + "." + name + " -> " + subscriber.Method.Name));
            }

            return attached;
        }

        /// <summary>
        /// Raises the engine events and does nothing else. NestedIds is null, as it is for any engine
        /// that a task did not start.
        /// </summary>
        private class NoOpEngine : MetaMorpheusEngine
        {
            public NoOpEngine() : base(new CommonParameters(), new List<(string, CommonParameters)>(), null)
            {
            }

            protected override MetaMorpheusEngineResults RunSpecific() => new MetaMorpheusEngineResults(this);
        }

        #region --auditSdrf

        // A channel-level TMT SDRF: comment[label] names individual reporter channels, so the design is
        // recoverable. Two data files, three channels each, with a plex column so the report has a plex
        // source to name. Kept minimal on purpose -- mzLib owns the parsing and is tested there; what
        // these tests cover is the verb: option parsing, validation, exit codes, and the report actually
        // reaching the caller's writer.
        private static string WriteChannelLevelSdrf(string directory)
        {
            string path = Path.Combine(directory, "channel-level.sdrf.tsv");
            var lines = new List<string>
            {
                string.Join("\t", "source name", "comment[data file]", "comment[label]",
                    "characteristics[biological replicate batch]", "comment[modification parameters]"),
            };

            foreach (var (file, plex) in new[] { ("run1.raw", "1"), ("run2.raw", "2") })
            {
                foreach (string channel in new[] { "TMT126", "TMT127N", "TMT127C" })
                {
                    lines.Add(string.Join("\t", "sample " + channel, file, channel, plex,
                        "NT=TMT6plex;AC=UNIMOD:737;TA=K"));
                }
            }

            File.WriteAllLines(path, lines);
            return path;
        }

        [Test]
        public static void TestAuditSdrfReportsAChannelLevelDesign()
        {
            string sdrfPath = WriteChannelLevelSdrf(ScratchDataDirectory);
            var settings = new CommandLineSettings { AuditSdrf = sdrfPath };
            settings.ValidateCommandLineSettings();

            var written = new StringWriter();
            int exitCode = Program.AuditSdrf(settings, written);
            string report = written.ToString();

            Assert.That(exitCode, Is.EqualTo(0));
            Assert.That(report, Does.Contain("ChannelLevel"));
            Assert.That(report, Does.Contain("TMT126"));
            Assert.That(report, Does.Contain("TMT127N"));
            // The plex column was populated, so the report must say where the plex came from rather than
            // "none stated" -- that distinction is the whole reason PlexSource exists.
            Assert.That(report, Does.Not.Contain("none stated"));
            Assert.That(report, Does.Contain("facts:"));
        }

        // The silent failure the verb exists to catch: comment[label] names the KIT on every row, so the
        // file parses and validates cleanly and then yields one channel for a six-channel experiment.
        [Test]
        public static void TestAuditSdrfNamesAKitOnlyDesignAsSuch()
        {
            string path = Path.Combine(ScratchDataDirectory, "kit-only.sdrf.tsv");
            var lines = new List<string> { string.Join("\t", "source name", "comment[data file]", "comment[label]") };
            for (int i = 1; i <= 6; i++)
            {
                lines.Add(string.Join("\t", "sample " + i, "run" + i + ".raw", "TMT6plex"));
            }
            File.WriteAllLines(path, lines);

            var settings = new CommandLineSettings { AuditSdrf = path };
            settings.ValidateCommandLineSettings();

            var written = new StringWriter();
            int exitCode = Program.AuditSdrf(settings, written);

            Assert.That(exitCode, Is.EqualTo(0));
            Assert.That(written.ToString(), Does.Contain("KitOnly"));
        }

        // --auditData is the half that looks at disk. A file present and a file absent must both be
        // counted, or "0 found" cannot be told from "did not look".
        [Test]
        public static void TestAuditSdrfCountsDataFilesFoundAndMissing()
        {
            string sdrfPath = WriteChannelLevelSdrf(ScratchDataDirectory);
            string dataDirectory = Path.Combine(ScratchDataDirectory, "data");
            Directory.CreateDirectory(dataDirectory);
            File.WriteAllText(Path.Combine(dataDirectory, "run1.raw"), string.Empty);

            var settings = new CommandLineSettings { AuditSdrf = sdrfPath, AuditDataDirectory = dataDirectory };
            settings.ValidateCommandLineSettings();

            var written = new StringWriter();
            int exitCode = Program.AuditSdrf(settings, written);

            Assert.That(exitCode, Is.EqualTo(0));
            Assert.That(written.ToString(), Does.Contain("data files"));
            Assert.That(written.ToString(), Does.Contain("1 found, 1 missing"));
        }

        // The report is what was asked for, not MetaMorpheus talking about itself, so -v none must not
        // swallow it. A silent audit and a failed audit would look identical.
        [Test]
        public static void TestAuditSdrfWritesTheReportEvenAtVerbosityNone()
        {
            string sdrfPath = WriteChannelLevelSdrf(ScratchDataDirectory);
            var settings = new CommandLineSettings
            {
                AuditSdrf = sdrfPath,
                Verbosity = CommandLineSettings.VerbosityType.none
            };
            settings.ValidateCommandLineSettings();

            var written = new StringWriter();
            Assert.That(Program.AuditSdrf(settings, written), Is.EqualTo(0));
            Assert.That(written.ToString(), Does.Contain("SDRF quantification audit"));
        }

        // A file that is not an SDRF at all does NOT fail. The auditor's contract is to describe a
        // document rather than reject one, so a text file with no SDRF columns comes back as a report
        // saying it is not isobaric and that every fact is absent. That is the honest answer, and it is
        // also how a user learns they pointed at the wrong file -- so it is pinned rather than left to
        // look like a bug the next time someone reads it.
        [Test]
        public static void TestAuditSdrfDescribesAFileThatIsNotAnSdrf()
        {
            string path = Path.Combine(ScratchDataDirectory, "not-an-sdrf.tsv");
            File.WriteAllText(path, "this file has no SDRF header at all");

            var settings = new CommandLineSettings { AuditSdrf = path };
            settings.ValidateCommandLineSettings();

            var written = new StringWriter();
            int exitCode = Program.AuditSdrf(settings, written);
            string report = written.ToString();

            Assert.That(exitCode, Is.EqualTo(0));
            Assert.That(report, Does.Contain(path));
            Assert.That(report, Does.Contain("NotIsobaric"));
            Assert.That(report, Does.Contain("ABSENT"));
            Assert.That(report, Does.Not.Contain("ok  "));
        }

        // The exit-4 path, which needs a document that cannot be read AT ALL rather than one that is
        // merely empty of SDRF. Validation checks the file exists, so the only way to reach it is for the
        // file to go away in between -- which is exactly the real case the guard is for: a file on a
        // share, or one another process is rewriting. Deleting it after validation reproduces that
        // deterministically, without depending on file locking behaviour that varies by platform.
        [Test]
        public static void TestAuditSdrfReportsADocumentItCannotRead()
        {
            string path = Path.Combine(ScratchDataDirectory, "vanishes.sdrf.tsv");
            File.WriteAllText(path, "source name\tcomment[data file]\tcomment[label]");

            // Verbosity is set explicitly because the [Option] Default only applies when the parser
            // builds the object; an object initializer leaves it at the enum's default, which is none.
            // The failure message is verbosity-gated like every other error in Program.cs -- only the
            // report itself is unconditional, because that is the artifact rather than diagnostics.
            var settings = new CommandLineSettings
            {
                AuditSdrf = path,
                Verbosity = CommandLineSettings.VerbosityType.normal
            };
            settings.ValidateCommandLineSettings();
            File.Delete(path);

            var written = new StringWriter();
            int exitCode = Program.AuditSdrf(settings, written);

            Assert.That(exitCode, Is.EqualTo(4));
            Assert.That(written.ToString(), Does.Contain("could not be read"));
            Assert.That(written.ToString(), Does.Contain(path));
        }

        // Validation, not the auditor, must catch a path that does not exist -- so a typo comes back
        // before any setup happens, and as a settings error rather than a read failure.
        [Test]
        public static void TestAuditSdrfRejectsAMissingFileBeforeReadingAnything()
        {
            var settings = new CommandLineSettings
            {
                AuditSdrf = Path.Combine(ScratchDataDirectory, "no-such-file.sdrf.tsv")
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("was not found"));
        }

        [Test]
        public static void TestAuditSdrfRejectsAMissingDataFolder()
        {
            var settings = new CommandLineSettings
            {
                AuditSdrf = WriteChannelLevelSdrf(ScratchDataDirectory),
                AuditDataDirectory = Path.Combine(ScratchDataDirectory, "no-such-folder")
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("data folder"));
        }

        // Ignoring --auditData on its own would look exactly like honouring it, so it is refused.
        [Test]
        public static void TestAuditDataWithoutAuditSdrfIsRefused()
        {
            var settings = new CommandLineSettings { AuditDataDirectory = ScratchDataDirectory };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("--auditData is only meaningful with --auditSdrf"));
        }

        // -g and --test return from validation before any later rule runs, so these pin that the
        // refusal above is checked FIRST. Without that it held for the bare flag and not beside
        // either of them: --auditData <folder> -g -o F wrote six tomls and --auditData <folder>
        // --test -o F ran the vignette, both at exit 0 with the flag dropped and nothing said --
        // which is the failure the bare-flag refusal exists to prevent, reached through the flags
        // that were supposed to make it impossible. The accepting direction stays pinned by
        // TestAuditSdrfCountsDataFilesFoundAndMissing, which validates both flags together.
        [Test]
        public static void TestAuditDataWithoutAuditSdrfIsRefusedAlongsideGeneratingDefaultTomls()
        {
            var settings = new CommandLineSettings
            {
                AuditDataDirectory = ScratchDataDirectory,
                GenerateDefaultTomls = true,
                OutputFolder = ScratchDataDirectory
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("--auditData is only meaningful with --auditSdrf"));
        }

        [Test]
        public static void TestAuditDataWithoutAuditSdrfIsRefusedAlongsideTheMicroVignette()
        {
            var settings = new CommandLineSettings
            {
                AuditDataDirectory = ScratchDataDirectory,
                RunMicroVignette = true,
                OutputFolder = ScratchDataDirectory
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("--auditData is only meaningful with --auditSdrf"));
        }

        // The audit runs on its own. Without this, validation would demand a task, a database and a
        // spectra file for a command that reads one text file and prints a report.
        [Test]
        public static void TestAuditSdrfNeedsNoTaskDatabaseOrSpectra()
        {
            var settings = new CommandLineSettings { AuditSdrf = WriteChannelLevelSdrf(ScratchDataDirectory) };

            Assert.DoesNotThrow(() => settings.ValidateCommandLineSettings());
            Assert.That(settings.Tasks, Is.Empty);
            Assert.That(settings.Databases, Is.Empty);
            Assert.That(settings.Spectra, Is.Empty);
            Assert.That(settings.OutputFolder, Is.Null);
        }

        // The other direction, which is the one that used to be wrong: --auditSdrf alongside a run
        // took both flags, honoured the audit and threw the run away at exit 0 -- indistinguishable
        // from a successful search to anything checking the exit code. Refused, for the reason
        // --auditData alone is refused.
        [Test]
        public static void TestAuditSdrfIsRefusedAlongsideARun()
        {
            var settings = new CommandLineSettings
            {
                AuditSdrf = WriteChannelLevelSdrf(ScratchDataDirectory),
                _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") },
                _spectra = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\PrunedDbSpectra.mzml") },
                OutputFolder = ScratchDataDirectory
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("cannot be given with"));
            Assert.That(thrown.Message, Does.Contain("-t"));
            Assert.That(thrown.Message, Does.Contain("-d"));
            Assert.That(thrown.Message, Does.Contain("-s"));
        }

        // -g returns from validation before the audit is looked at, so this also pins that the refusal
        // is checked FIRST: without that, -g -o folder --auditSdrf <path that does not exist> wrote six
        // tomls, printed no report, never checked the path and exited 0.
        [Test]
        public static void TestAuditSdrfIsRefusedAlongsideGeneratingDefaultTomls()
        {
            var settings = new CommandLineSettings
            {
                AuditSdrf = Path.Combine(ScratchDataDirectory, "no-such-file.sdrf.tsv"),
                GenerateDefaultTomls = true,
                OutputFolder = ScratchDataDirectory
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("cannot be given with"));
            Assert.That(thrown.Message, Does.Contain("-g"));
        }

        // --test is a run like any other -- it just brings its own spectra file and database -- so the
        // audit must not quietly consume it and leave the output folder empty.
        [Test]
        public static void TestAuditSdrfIsRefusedAlongsideTheMicroVignette()
        {
            var settings = new CommandLineSettings
            {
                AuditSdrf = WriteChannelLevelSdrf(ScratchDataDirectory),
                RunMicroVignette = true,
                OutputFolder = ScratchDataDirectory
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("cannot be given with"));
            Assert.That(thrown.Message, Does.Contain("--test"));
        }

        // --acceptThermoLicence records an agreement, which is a change to settings.toml rather than
        // output on disk -- so honouring the audit instead left the licence unaccepted with nothing
        // said, and the next .raw run would prompt or fail.
        [Test]
        public static void TestAuditSdrfIsRefusedAlongsideAcceptingTheThermoLicence()
        {
            var settings = new CommandLineSettings
            {
                AuditSdrf = WriteChannelLevelSdrf(ScratchDataDirectory),
                AcceptThermoLicence = true
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("cannot be given with"));
            Assert.That(thrown.Message, Does.Contain("--acceptThermoLicence"));
        }

        // -o is deliberately still allowed. The audit writes nothing, so an output folder is unused
        // rather than discarded work, and refusing it would only break the habit of passing -o.
        [Test]
        public static void TestAuditSdrfIsStillAllowedWithAnOutputFolder()
        {
            var settings = new CommandLineSettings
            {
                AuditSdrf = WriteChannelLevelSdrf(ScratchDataDirectory),
                OutputFolder = ScratchDataDirectory
            };

            Assert.DoesNotThrow(() => settings.ValidateCommandLineSettings());
        }

        #endregion

        #region --sdrfDesign

        /// <summary>
        /// Writes a label-free SDRF and an empty spectra file for each row into a "data" folder, and
        /// returns (sdrf path, data folder). Rows are (file, genotype, treatment, biorep, fraction).
        /// </summary>
        private static (string Sdrf, string Data) WriteLabelFreeSdrf(params (string File, string Genotype, string Treatment, int Biorep, int Fraction)[] rows)
        {
            string data = Path.Combine(ScratchDataDirectory, "data");
            Directory.CreateDirectory(data);

            var lines = new List<string>
            {
                string.Join("\t", "source name", "characteristics[biological replicate]", "assay name", "comment[label]",
                    "comment[fraction identifier]", "comment[technical replicate]", "comment[data file]",
                    "factor value[genotype]", "factor value[treatment]")
            };
            foreach (var r in rows)
            {
                lines.Add(string.Join("\t", r.Genotype + " " + r.Treatment + " " + r.Biorep, r.Biorep, "run " + r.File,
                    "label free sample", r.Fraction, 1, r.File, r.Genotype, r.Treatment));
                File.WriteAllText(Path.Combine(data, r.File), string.Empty);
            }

            string sdrf = Path.Combine(ScratchDataDirectory, "design.sdrf.tsv");
            File.WriteAllLines(sdrf, lines);
            return (sdrf, data);
        }

        private static CommandLineSettings SdrfDesignSettings(string sdrf, string data, params string[] conditionColumns)
        {
            var settings = new CommandLineSettings
            {
                SdrfDesign = sdrf,
                _spectra = new[] { data },
                SdrfConditionColumns = conditionColumns
            };
            settings.ValidateCommandLineSettings();
            return settings;
        }

        /// <summary>
        /// The read-back test that closes "two writers of one format": the file mzLib writes is read by
        /// MetaMorpheus's own reader, against the files a run given the same -s would search, with no
        /// error -- and the pre-flight a run makes (ResolveExperimentalDesign, with normalization on so
        /// that an unreadable design would stop it) passes.
        /// </summary>
        [Test]
        public static void TestSdrfDesignIsReadBackByMetaMorpheusWithoutError()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(
                ("wt_dmso_1.raw", "WT", "DMSO", 1, 1), ("wt_dmso_2.raw", "WT", "DMSO", 2, 1),
                ("ko_dmso_1a.raw", "KO", "DMSO", 1, 1), ("ko_dmso_1b.raw", "KO", "DMSO", 1, 2),
                ("ko_dmso_2a.raw", "KO", "DMSO", 2, 1));
            var settings = SdrfDesignSettings(sdrf, data, "genotype", "treatment");

            var written = new StringWriter();
            int exitCode = Program.WriteDesignFromSdrf(settings, written);

            Assert.That(exitCode, Is.EqualTo(0), written.ToString());
            string designPath = Path.Combine(data, GlobalVariables.ExperimentalDesignFileName);
            Assert.That(File.Exists(designPath));

            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = ExperimentalDesign.ReadExperimentalDesign(designPath, searched, out var errors);

            Assert.That(errors, Is.Empty);
            Assert.That(readBack, Has.Count.EqualTo(5));
            var ko1b = readBack.Single(f => f.FilenameWithoutExtension == "ko_dmso_1b");
            Assert.That(ko1b.Condition, Is.EqualTo("KO_DMSO"), "bare column names expand to factor value[...], joined with '_'");
            Assert.That((ko1b.BiologicalReplicate, ko1b.Fraction, ko1b.TechnicalReplicate), Is.EqualTo((0, 1, 0)),
                "MetaMorpheus reads the 1-based file back to the 0-based model");

            Assert.That(Program.ResolveExperimentalDesign(data, searched, normalizationRequested: true, reportToConsole: false),
                Is.EqualTo(0));
        }

        /// <summary>
        /// Study-wide replicate numbering (control 1-2, treated 3-4) is kept as the SDRF gives it, and
        /// the gap is reported. A run reads the design, warns about the gap and quantifies, rather than
        /// refusing it as "biorep 1 is missing".
        /// </summary>
        [Test]
        public static void TestSdrfDesignKeepsStudyWideReplicatesAndSaysSo()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(
                ("c1.raw", "WT", "DMSO", 1, 1), ("c2.raw", "WT", "DMSO", 2, 1),
                ("t3.raw", "WT", "FA", 3, 1), ("t4.raw", "WT", "FA", 4, 1));
            var settings = SdrfDesignSettings(sdrf, data, "treatment");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Contain("Condition 'FA': biological replicates 3, 4, kept as the SDRF numbers them."));
            Assert.That(written.ToString(), Does.Not.Contain("renumbered"));

            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = ExperimentalDesign.ReadExperimentalDesign(
                Path.Combine(data, GlobalVariables.ExperimentalDesignFileName), searched, out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Where(f => f.Condition == "FA").Select(f => f.BiologicalReplicate), Is.EquivalentTo(new[] { 2, 3 }));

            var console = new List<string>();
            Assert.That(Program.ResolveExperimentalDesign(data, searched, normalizationRequested: true, reportToConsole: true, write: console.Add),
                Is.EqualTo(0));
            Assert.That(console, Has.Some.StartWith("Condition \"FA\": biological replicates 3, 4, quantified as numbered; biological replicates 1, 2 are not in the design."));
        }

        /// <summary>
        /// A design MetaMorpheus would reject is never written, because a run finding it would skip
        /// quantification with only a warning. Exit 5, every reason printed. The one such design is a
        /// duplicate: two files at one condition, biorep, fraction and techrep.
        /// </summary>
        [Test]
        public static void TestSdrfDesignRefusesADuplicateAndWritesNothing()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(
                ("a1.raw", "WT", "DMSO", 1, 1), ("a2.raw", "WT", "DMSO", 1, 1));
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();
            int exitCode = Program.WriteDesignFromSdrf(settings, written);

            Assert.That(exitCode, Is.EqualTo(5));
            Assert.That(written.ToString(), Does.Contain("biorep 1 fraction 1 techrep 1 is named by 2 files").And.Contain("No design file was written"));
            Assert.That(File.Exists(Path.Combine(data, GlobalVariables.ExperimentalDesignFileName)), Is.False);
        }

        /// <summary>
        /// A fraction gap is written as the SDRF numbers it, and the SDRF report and the run say so in the
        /// same words: mzLib notes "fractions 1, 3, kept as the SDRF numbers them", and the run's design check
        /// warns "fractions 1, 3, quantified as numbered".
        /// </summary>
        [Test]
        public static void TestSdrfDesignWritesAFractionGapAndBothSidesSaySo()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(
                ("a1.raw", "WT", "DMSO", 1, 1), ("a3.raw", "WT", "DMSO", 1, 3));
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Contain("Condition 'WT' biorep 1: fractions 1, 3, kept as the SDRF numbers them."));

            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = ExperimentalDesign.ReadExperimentalDesign(
                Path.Combine(data, GlobalVariables.ExperimentalDesignFileName), searched, out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => f.Fraction), Is.EquivalentTo(new[] { 0, 2 }));

            var console = new List<string>();
            Assert.That(Program.ResolveExperimentalDesign(data, searched, normalizationRequested: true, reportToConsole: true, write: console.Add),
                Is.EqualTo(0));
            Assert.That(console, Has.Some.StartWith("Condition \"WT\" biorep 1: fractions 1, 3, quantified as numbered; fraction 2 is not in the design."));
        }

        [Test]
        public static void TestSdrfDesignRefusesASpectraFileWithNoRow()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            File.WriteAllText(Path.Combine(data, "stray.raw"), string.Empty);
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5));
            Assert.That(written.ToString(), Does.Contain("Searched file 'stray.raw' has no SDRF row"));
        }

        /// <summary>Renames the empty spectra files a test SDRF helper wrote, so the search reads another name than the SDRF gives.</summary>
        private static void RenameSpectra(string data, params (string From, string To)[] renames)
        {
            foreach (var (from, to) in renames)
            {
                File.Move(Path.Combine(data, from), Path.Combine(data, to));
            }
        }

        /// <summary>
        /// QP-S35: --sdrfDesign joins the -s files to the SDRF's rows with mzLib's SdrfSearchScope before reading the
        /// design, so an SDRF naming the acquired X.raw is read for a search of X.mzML, or of the X-calib.mzML or
        /// X-averaged.mzML an earlier MetaMorpheus run wrote. Refused before ("has no SDRF row"). The design names the
        /// searched files, and MetaMorpheus reads it back for them. Nothing was set aside, so nothing more is printed.
        /// </summary>
        [TestCase(".mzML")]
        [TestCase("-calib.mzML")]
        [TestCase("-averaged.mzML")]
        [TestCase("-calib-averaged.mzML")]
        public static void TestSdrfDesignReadsAnSdrfNamingTheRawFileForASearchOfItsMzml(string searchedSuffix)
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1), ("b1.raw", "KO", "DMSO", 1, 1));
            RenameSpectra(data, ("a1.raw", "a1" + searchedSuffix), ("b1.raw", "b1" + searchedSuffix));
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = ExperimentalDesign.ReadExperimentalDesign(
                Path.Combine(data, GlobalVariables.ExperimentalDesignFileName), searched, out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => (f.FilenameWithoutExtension, f.Condition)),
                Is.EquivalentTo(new[] { ("a1" + Path.GetFileNameWithoutExtension(searchedSuffix), "WT"), ("b1" + Path.GetFileNameWithoutExtension(searchedSuffix), "KO") }));
            Assert.That(written.ToString(), Does.Not.Contain("SdrfSearchScope"), "with nothing set aside, the join prints nothing");
            Assert.That(Program.ResolveExperimentalDesign(data, searched, normalizationRequested: true, reportToConsole: false), Is.EqualTo(0));
        }

        /// <summary>
        /// What the join could not place is printed with the design report, SharedStem first: it means one search file
        /// whose rows name two different acquired files, which only the depositor can resolve. Only the lists that
        /// have entries are printed, and the report's line numbers are the SDRF file's own (mzLib #1583).
        /// </summary>
        [Test]
        public static void TestSdrfDesignPrintsWhatTheJoinSetAsideSharedStemFirst()
        {
            // a1 is listed twice, as a1.raw and as a1.mzML (PXD001587's pattern); z9.raw is not searched; stray has no row.
            var (sdrf, data) = WriteLabelFreeSdrf(
                ("a1.raw", "WT", "DMSO", 1, 1), ("z9.raw", "WT", "DMSO", 2, 1), ("a1.mzML", "WT", "DMSO", 1, 1));
            File.Delete(Path.Combine(data, "a1.raw"));
            File.Delete(Path.Combine(data, "z9.raw"));
            File.WriteAllText(Path.Combine(data, "stray.mzML"), string.Empty);
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5), written.ToString());
            var lines = written.ToString().Split(Environment.NewLine).ToList();
            int sharedStem = lines.FindIndex(l => l.Contains("SharedStem") && l.EndsWith("a1.mzML: a1.raw, a1.mzML"));
            int withoutRow = lines.FindIndex(l => l.Contains("SearchedWithoutRow") && l.EndsWith("stray.mzML"));
            int dropped = lines.FindIndex(l => l.Contains("DroppedDataFiles") && l.EndsWith("z9.raw"));
            int report = lines.FindIndex(l => l.StartsWith("Label-free design REFUSED"));
            Assert.That(sharedStem, Is.GreaterThanOrEqualTo(0), written.ToString());
            Assert.That(withoutRow, Is.GreaterThan(sharedStem), "SharedStem is printed first");
            Assert.That(dropped, Is.GreaterThan(sharedStem), "SharedStem is printed first");
            Assert.That(report, Is.GreaterThan(Math.Max(withoutRow, dropped)), "the join's lists come with, and before, the design report");
            Assert.That(written.ToString(), Does.Not.Contain("Ambiguous"), "an empty list is not printed");
            Assert.That(written.ToString(), Does.Contain("2 of 3 SDRF rows kept").And.Contain("(lines 2, 4)"),
                "the SDRF file's own lines (a1.raw on line 2, a1.mzML on line 4), not the kept rows' count");
            Assert.That(written.ToString(), Does.Not.Contain("On the command line"), "no refusal here names an option");
        }

        /// <summary>
        /// An SDRF with no comment[data file] cannot be joined (SdrfSearchScope throws), so it is read as given and
        /// refused by the design reader, which names the missing column, exactly as before the join was added.
        /// </summary>
        [Test]
        public static void TestSdrfDesignWithNoDataFileColumnIsRefusedByTheReaderAsBefore()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            File.WriteAllText(sdrf, File.ReadAllText(sdrf).Replace("comment[data file]", "comment[file uri]"));
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5), written.ToString());
            Assert.That(written.ToString(), Does.Contain("The SDRF has neither 'comment[searched data file]' nor 'comment[data file]'"));
        }

        /// <summary>
        /// An SDRF that lists each run twice, as X.raw and as X.mzML with the same sample, is refused for a search of
        /// either name: each spectra file finds both rows (SharedStem), so the reader sees one file named by two rows.
        /// Master read it, matching the searched name exactly. The refusal is kept, as the search-time InputSdrfPath
        /// join refuses it too, and the SharedStem line says how to fix it (pcruzparri's review of #2949). Label-free
        /// and TMT alike.
        /// </summary>
        [TestCase(false, ".mzML")]
        [TestCase(false, ".raw")]
        [TestCase(true, ".mzML")]
        public static void TestSdrfDesignRefusesAnSdrfListingARunUnderTwoNamesAndSaysHowToFixIt(bool tmt, string searched)
        {
            string other = searched == ".raw" ? ".mzML" : ".raw";
            var (sdrf, data) = tmt
                ? WriteTmt6Sdrf(("a1.raw", "p1"), ("a1.mzML", "p1"))
                : WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1), ("a1.mzML", "WT", "DMSO", 1, 1),
                    ("b1.raw", "KO", "DMSO", 1, 1), ("b1.mzML", "KO", "DMSO", 1, 1));
            foreach (string file in Directory.GetFiles(data, "*" + other))
            {
                File.Delete(file);
            }
            var settings = tmt
                ? TmtSdrfDesignSettings(sdrf, data, "TMT6", plexColumn: "comment[plex]")
                : SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5), written.ToString());
            Assert.That(written.ToString(), Does.Contain("SharedStem").And.Contain("such as X.raw and X.mzML, keep one row")
                .And.Contain("No design file was written"));
        }

        /// <summary>
        /// A search of part of an SDRF: the reader is told how many rows the join set aside (mzLib #1583), so its note says
        /// a gap in replicate numbers may be a sample whose file is not searched (pcruzparri's review of #2949). The design
        /// written is the same as master's.
        /// </summary>
        [Test]
        public static void TestSdrfDesignOfPartOfAnSdrfSaysAGapMayBeASampleNotSearched()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(
                ("r1.raw", "WT", "DMSO", 1, 1), ("r2.raw", "WT", "DMSO", 2, 1), ("r3.raw", "WT", "DMSO", 3, 1));
            File.Delete(Path.Combine(data, "r2.raw"));
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Contain("2 of 3 SDRF rows kept")
                .And.Contain("1 SDRF row(s) were set aside because the search does not read their files, so a missing number may be a sample whose file is not searched"));
        }

        /// <summary>
        /// When the SDRF names none of the -s files, no row is kept, and the design is refused with the join's own lists,
        /// which point at the -s files. The reader is not handed an empty document, whose "The SDRF has no rows" would
        /// point at the SDRF (pcruzparri's review of #2949). Label-free and TMT alike; exit 5, as before.
        /// </summary>
        [TestCase(false)]
        [TestCase(true)]
        public static void TestSdrfDesignOfFilesTheSdrfDoesNotNameIsRefusedNamingTheFiles(bool tmt)
        {
            var (sdrf, data) = tmt
                ? WriteTmt6Sdrf(("a1.raw", "p1"))
                : WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            File.Delete(Path.Combine(data, "a1.raw"));
            File.WriteAllText(Path.Combine(data, "other.raw"), string.Empty);
            var settings = tmt
                ? TmtSdrfDesignSettings(sdrf, data, "TMT6", plexColumn: "comment[plex]")
                : SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5), written.ToString());
            Assert.That(written.ToString(), Does.Contain("SearchedWithoutRow: other.raw")
                .And.Contain("No SDRF row names a searched file")
                .And.Contain("No design file was written")
                .And.Not.Contain("The SDRF has no rows"));
        }

        [Test]
        public static void TestSdrfDesignNeverOverwritesADesignFile()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            string designPath = Path.Combine(data, GlobalVariables.ExperimentalDesignFileName);
            File.WriteAllText(designPath, "the user's own");
            var settings = SdrfDesignSettings(sdrf, data, "genotype");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5));
            Assert.That(written.ToString(), Does.Contain("not overwritten"));
            Assert.That(File.ReadAllText(designPath), Is.EqualTo("the user's own"));
        }

        [Test]
        public static void TestSdrfDesignReportsAnSdrfItCannotRead()
        {
            string data = Path.Combine(ScratchDataDirectory, "data");
            Directory.CreateDirectory(data);
            File.WriteAllText(Path.Combine(data, "a1.raw"), string.Empty);
            string empty = Path.Combine(ScratchDataDirectory, "empty.sdrf.tsv");
            File.WriteAllText(empty, string.Empty);
            var settings = SdrfDesignSettings(empty, data);

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(4));
            Assert.That(written.ToString(), Does.Contain("could not be read"));
        }

        [Test]
        public static void TestSdrfDesignIsRefusedAlongsideARun()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            var settings = new CommandLineSettings
            {
                SdrfDesign = sdrf,
                _spectra = new[] { data },
                _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") },
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("--sdrfDesign writes a design file and runs nothing else, so it cannot be given with -t, -d."),
                "-s is not listed: it names the files the design is for, not a run");
        }

        [Test]
        public static void TestSdrfDesignNeedsSpectra()
        {
            var (sdrf, _) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            var settings = new CommandLineSettings { SdrfDesign = sdrf };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("--sdrfDesign needs -s"));
        }

        [Test]
        public static void TestSdrfDesignAndAuditSdrfAreRefusedTogether()
        {
            var (sdrf, _) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            var settings = new CommandLineSettings { SdrfDesign = sdrf, AuditSdrf = sdrf };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("--sdrfDesign"));
        }

        [Test]
        public static void TestSdrfConditionWithoutSdrfDesignIsRefused()
        {
            var settings = new CommandLineSettings { SdrfConditionColumns = new[] { "genotype" }, GenerateDefaultTomls = true, OutputFolder = ScratchDataDirectory };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Is.EqualTo("--sdrfCondition is only meaningful with --sdrfDesign, or in a run."));
        }

        [Test]
        public static void TestSdrfSingleConditionWithoutSdrfDesignIsRefused()
        {
            var settings = new CommandLineSettings { SdrfSingleCondition = "all", GenerateDefaultTomls = true, OutputFolder = ScratchDataDirectory };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Is.EqualTo("--sdrfSingleCondition is only meaningful with --sdrfDesign, or in a run."));
        }

        [Test]
        public static void TestSdrfUnknownFactorIsConditionWithoutSdrfDesignIsRefused()
        {
            var settings = new CommandLineSettings { SdrfUnknownFactorIsCondition = true, GenerateDefaultTomls = true, OutputFolder = ScratchDataDirectory };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Is.EqualTo("--sdrfUnknownFactorIsCondition is only meaningful with --sdrfDesign, or in a run."));
        }

        [Test]
        public static void TestSdrfConditionAndSdrfSingleConditionTogetherAreRefused()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            var settings = new CommandLineSettings
            {
                SdrfDesign = sdrf,
                _spectra = new[] { data },
                SdrfConditionColumns = new[] { "genotype" },
                SdrfSingleCondition = "all",
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.StartWith("--sdrfCondition and --sdrfSingleCondition were both given."));
        }

        /// <summary>
        /// In a run, an SDRF beside the spectra files makes the design (the automatic design), so the switches that say how
        /// it is grouped, and where its plex is written, are accepted there without --sdrfDesign or --sdrfTag. More than
        /// one plex source is still refused.
        /// </summary>
        [Test]
        public static void TestSdrfGroupingAndPlexSwitchesAreAcceptedInARun()
        {
            var (_, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            string task = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml");
            string database = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta");
            CommandLineSettings Run(Action<CommandLineSettings> set)
            {
                var settings = new CommandLineSettings { _spectra = new[] { data }, _tasks = new[] { task }, _databases = new[] { database }, OutputFolder = ScratchDataDirectory };
                set(settings);
                return settings;
            }

            Assert.DoesNotThrow(() => Run(s => s.SdrfConditionColumns = new[] { "genotype" }).ValidateCommandLineSettings());
            Assert.DoesNotThrow(() => Run(s => s.SdrfSingleCondition = "all").ValidateCommandLineSettings());
            Assert.DoesNotThrow(() => Run(s => s.SdrfUnknownFactorIsCondition = true).ValidateCommandLineSettings());
            Assert.DoesNotThrow(() => Run(s => s.SdrfPlexColumn = "comment[plex]").ValidateCommandLineSettings());

            var twoPlexSources = Assert.Throws<MetaMorpheusException>(() =>
                Run(s => { s.SdrfPlexColumn = "comment[plex]"; s.SdrfSinglePlex = "P1"; }).ValidateCommandLineSettings());
            Assert.That(twoPlexSources.Message, Does.StartWith("Give at most one of --sdrfPlexColumn, --sdrfPlexPattern and --sdrfSinglePlex"));
        }

        /// <summary>
        /// Writes a label-free SDRF with no factor value column, and an empty spectra file for each row, into a "data"
        /// folder. Rows are (file, organism part, biorep), one sample each.
        /// </summary>
        private static (string Sdrf, string Data) WriteSdrfWithoutFactorColumns(params (string File, string OrganismPart, int Biorep)[] rows)
        {
            string data = Path.Combine(ScratchDataDirectory, "data");
            Directory.CreateDirectory(data);

            var lines = new List<string>
            {
                string.Join("\t", "source name", "characteristics[organism]", "characteristics[organism part]",
                    "characteristics[biological replicate]", "assay name", "comment[label]", "comment[fraction identifier]",
                    "comment[technical replicate]", "comment[data file]")
            };
            foreach (var r in rows)
            {
                lines.Add(string.Join("\t", "mouse " + r.Biorep + " " + r.OrganismPart, "Mus musculus", r.OrganismPart, r.Biorep,
                    "run " + r.File, "label free sample", 1, 1, r.File));
                File.WriteAllText(Path.Combine(data, r.File), string.Empty);
            }

            string sdrf = Path.Combine(ScratchDataDirectory, "nofactor.sdrf.tsv");
            File.WriteAllLines(sdrf, lines);
            return (sdrf, data);
        }

        /// <summary>
        /// Ruled 2026-11-11 (QP-S42 c): with no --sdrfCondition, every factor value column makes the condition, in the
        /// SDRF's order, and the report says so. This SDRF (genotype and treatment) was refused before. MetaMorpheus
        /// reads the design back without error, and a normalizing run's design check passes.
        /// </summary>
        [Test]
        public static void TestSdrfDesignWithNoConditionNamedUsesEveryFactorColumn()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("wt_1.raw", "WT", "DMSO", 1, 1), ("ko_1.raw", "KO", "DMSO", 1, 1));
            var settings = SdrfDesignSettings(sdrf, data);

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Contain("every factor value column"));
            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = ExperimentalDesign.ReadExperimentalDesign(
                Path.Combine(data, GlobalVariables.ExperimentalDesignFileName), searched, out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => f.Condition), Is.EquivalentTo(new[] { "WT_DMSO", "KO_DMSO" }));
            Assert.That(Program.ResolveExperimentalDesign(data, searched, normalizationRequested: true, reportToConsole: false), Is.EqualTo(0));
        }

        /// <summary>
        /// Ruled 2026-11-11 (QP-S42 b): an SDRF with no factor value column is refused, never read as one group. The
        /// refusal names the characteristic that differs (organism part), and the report's option is given its switch.
        /// --sdrfSingleCondition states one group, and the design is then written and read back.
        /// </summary>
        [Test]
        public static void TestSdrfDesignWithNoFactorColumnIsRefusedUnlessOneConditionIsStated()
        {
            var (sdrf, data) = WriteSdrfWithoutFactorColumns(("liver.raw", "liver", 1), ("heart.raw", "heart", 2));
            string designPath = Path.Combine(data, GlobalVariables.ExperimentalDesignFileName);

            var refused = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(SdrfDesignSettings(sdrf, data), refused), Is.EqualTo(5), refused.ToString());
            Assert.That(refused.ToString(), Does.Contain("No condition")
                .And.Contain("'characteristics[organism part]' (liver, heart)")
                .And.Contain("On the command line, SingleCondition is --sdrfSingleCondition."));
            Assert.That(File.Exists(designPath), Is.False);

            var settings = new CommandLineSettings { SdrfDesign = sdrf, _spectra = new[] { data }, SdrfSingleCondition = "survey" };
            settings.ValidateCommandLineSettings();
            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Contain("one condition, 'survey', as stated"));
            var readBack = ExperimentalDesign.ReadExperimentalDesign(designPath, settings.Spectra.Select(Path.GetFullPath).ToList(), out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => (f.Condition, f.BiologicalReplicate)), Is.EquivalentTo(new[] { ("survey", 0), ("survey", 1) }));
        }

        /// <summary>
        /// Ruled 2026-11-11 (QP-S44): a file whose factor nobody stated is refused by name; with
        /// --sdrfUnknownFactorIsCondition such files are a condition of their own, and the design is written.
        /// </summary>
        [Test]
        public static void TestSdrfDesignUnknownFactorIsRefusedUnlessStatedAsItsOwnCondition()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("wt_1.raw", "WT", "DMSO", 1, 1), ("x_1.raw", "not available", "DMSO", 1, 1));

            var refused = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(SdrfDesignSettings(sdrf, data, "genotype"), refused), Is.EqualTo(5), refused.ToString());
            Assert.That(refused.ToString(), Does.Contain("'factor value[genotype]' is 'not available'")
                .And.Contain("On the command line, UnknownFactorIsOwnCondition is --sdrfUnknownFactorIsCondition."));

            var settings = new CommandLineSettings
            {
                SdrfDesign = sdrf,
                _spectra = new[] { data },
                SdrfConditionColumns = new[] { "genotype" },
                SdrfUnknownFactorIsCondition = true,
            };
            settings.ValidateCommandLineSettings();
            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            var readBack = ExperimentalDesign.ReadExperimentalDesign(
                Path.Combine(data, GlobalVariables.ExperimentalDesignFileName), settings.Spectra.Select(Path.GetFullPath).ToList(), out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => f.Condition), Is.EquivalentTo(new[] { "WT", "not available" }));
        }

        /// <summary>
        /// The same refusal through the real entry point and argument parser: a settings error, exit 2.
        /// </summary>
        [Test]
        [NonParallelizable]
        public static void TestSdrfConditionWithoutSdrfDesignExitsTwoThroughMain()
        {
            Assert.That(Program.Main(new[] { "--sdrfCondition", "genotype" }), Is.EqualTo(2));
        }

        [Test]
        public static void TestSdrfDesignRefusesAnSdrfThatIsNotThere()
        {
            var (_, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            string missing = Path.Combine(ScratchDataDirectory, "not-there.sdrf.tsv");
            var settings = new CommandLineSettings { SdrfDesign = missing, _spectra = new[] { data } };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Is.EqualTo("The SDRF file was not found: " + missing));
        }

        [Test]
        public static void TestSdrfDesignRefusesAFolderWithNoSpectra()
        {
            var (sdrf, _) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            string empty = Path.Combine(ScratchDataDirectory, "no-spectra");
            Directory.CreateDirectory(empty);
            File.WriteAllText(Path.Combine(empty, "notes.txt"), "not a spectra file");
            var settings = new CommandLineSettings { SdrfDesign = sdrf, _spectra = new[] { empty } };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.StartWith("No spectra files were found in: ").And.Contain("no-spectra"));
        }

        /// <summary>
        /// No --sdrfCondition and one factor value column: the condition comes from that column. Driven
        /// through Program.Main so that what the real parser hands over for an unset option (an empty
        /// sequence, not null) is what mzLib sees.
        /// </summary>
        [Test]
        [NonParallelizable]
        public static void TestSdrfDesignUsesTheOnlyFactorColumnByDefaultThroughMain()
        {
            string data = Path.Combine(ScratchDataDirectory, "data");
            Directory.CreateDirectory(data);
            string sdrf = Path.Combine(ScratchDataDirectory, "one-factor.sdrf.tsv");
            File.WriteAllLines(sdrf, new[]
            {
                "source name\tcharacteristics[biological replicate]\tassay name\tcomment[label]\tcomment[data file]\tfactor value[disease]",
                "s1\t1\trun a\tlabel free sample\ta.raw\tnormal",
                "s2\t1\trun b\tlabel free sample\tb.raw\tcancer",
            });
            File.WriteAllText(Path.Combine(data, "a.raw"), string.Empty);
            File.WriteAllText(Path.Combine(data, "b.raw"), string.Empty);

            Assert.That(Program.Main(new[] { "--sdrfDesign", sdrf, "-s", data }), Is.EqualTo(0));

            string designPath = Path.Combine(data, GlobalVariables.ExperimentalDesignFileName);
            var readBack = ExperimentalDesign.ReadExperimentalDesign(designPath,
                new[] { "a.raw", "b.raw" }.Select(f => Path.Combine(data, f)).ToList(), out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => (f.FilenameWithoutExtension, f.Condition)),
                Is.EquivalentTo(new[] { ("a", "normal"), ("b", "cancer") }));
        }

        /// <summary>
        /// The "factor value[" prefix is recognised in any case and written as the specification names
        /// it; it used to be wrapped a second time, into 'factor value[Factor Value[genotype]]'.
        /// </summary>
        [Test]
        public static void TestSdrfConditionPrefixIsMatchedInAnyCase()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1), ("b1.raw", "KO", "DMSO", 1, 1));
            var settings = SdrfDesignSettings(sdrf, data, "Factor Value[genotype]");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            var readBack = ExperimentalDesign.ReadExperimentalDesign(Path.Combine(data, GlobalVariables.ExperimentalDesignFileName),
                settings.Spectra.Select(Path.GetFullPath).ToList(), out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => f.Condition), Is.EquivalentTo(new[] { "WT", "KO" }));
        }

        /// <summary>
        /// -o cannot be honoured, since a run reads the design only from beside its first spectra file,
        /// so it is ignored -- but said, not silently.
        /// </summary>
        [Test]
        public static void TestSdrfDesignWarnsThatOutputFolderIsIgnored()
        {
            var (sdrf, data) = WriteLabelFreeSdrf(("a1.raw", "WT", "DMSO", 1, 1));
            string elsewhere = Path.Combine(ScratchDataDirectory, "elsewhere");
            var settings = SdrfDesignSettings(sdrf, data, "genotype");
            settings.OutputFolder = elsewhere;

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Contain("-o is ignored with --sdrfDesign"));
            Assert.That(File.Exists(Path.Combine(data, GlobalVariables.ExperimentalDesignFileName)));
            Assert.That(Directory.Exists(elsewhere), Is.False);
        }

        #endregion

        #region --sdrfDesign with --sdrfTag (isobaric)

        private static readonly string[] Tmt6Labels = { "TMT126", "TMT127", "TMT128", "TMT129", "TMT130", "TMT131" };

        /// <summary>
        /// Writes a TMT6 SDRF, one row per (file, channel), and an empty spectra file per file into a "data"
        /// folder. Each file is (name, plex); channel i of a file is sample "{plex}-{i}", treatment A for the
        /// first three channels and B for the rest, biological replicate (i % 3) + 1.
        /// </summary>
        private static (string Sdrf, string Data) WriteTmt6Sdrf(params (string File, string Plex)[] files) =>
            WriteIsobaricSdrf(Tmt6Labels, files);

        /// <summary>
        /// As <see cref="WriteTmt6Sdrf"/>, for any kit: one row per (file, label), the labels as the SDRF
        /// spells them. Channel i is treatment A in the first half of the labels and B in the second.
        /// </summary>
        private static (string Sdrf, string Data) WriteIsobaricSdrf(string[] labels, params (string File, string Plex)[] files)
        {
            string data = Path.Combine(ScratchDataDirectory, "data");
            Directory.CreateDirectory(data);

            var lines = new List<string>
            {
                string.Join("\t", "source name", "characteristics[biological replicate]", "assay name", "comment[label]",
                    "comment[fraction identifier]", "comment[technical replicate]", "comment[data file]", "comment[plex]",
                    "factor value[treatment]")
            };
            foreach (var (file, plex) in files)
            {
                for (int i = 0; i < labels.Length; i++)
                {
                    lines.Add(string.Join("\t", $"{plex}-{i}", (i % 3) + 1, "run " + file, labels[i], 1, 1, file, plex, i < labels.Length / 2 ? "A" : "B"));
                }
                File.WriteAllText(Path.Combine(data, file), string.Empty);
            }

            string sdrf = Path.Combine(ScratchDataDirectory, "tmt.sdrf.tsv");
            File.WriteAllLines(sdrf, lines);
            return (sdrf, data);
        }

        private static CommandLineSettings TmtSdrfDesignSettings(string sdrf, string data, string tag,
            string plexColumn = null, string plexPattern = null, string singlePlex = null)
        {
            var settings = new CommandLineSettings
            {
                SdrfDesign = sdrf,
                _spectra = new[] { data },
                SdrfConditionColumns = new[] { "treatment" },
                SdrfTag = tag,
                SdrfPlexColumn = plexColumn,
                SdrfPlexPattern = plexPattern,
                SdrfSinglePlex = singlePlex,
            };
            settings.ValidateCommandLineSettings();
            return settings;
        }

        /// <summary>
        /// The TmtDesign.txt mzLib writes is read by MetaMorpheus's own TMT reader with no error, every channel in
        /// place, and the pre-flight a run makes passes.
        /// </summary>
        [Test]
        public static void TestSdrfTmtDesignIsReadBackByMetaMorpheusWithoutError()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"), ("pool2_f1.raw", "pool2"));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT6", plexColumn: "comment[plex]");

            var written = new StringWriter();
            int exitCode = Program.WriteDesignFromSdrf(settings, written);

            Assert.That(exitCode, Is.EqualTo(0), written.ToString());
            string designPath = Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName);
            Assert.That(File.Exists(designPath));
            Assert.That(File.Exists(Path.Combine(data, GlobalVariables.ExperimentalDesignFileName)), Is.False, "a TMT run gets TmtDesign.txt only");

            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = TmtExperimentalDesign.Read(designPath, searched, out var errors);

            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => f.Plex), Is.EquivalentTo(new[] { "pool1", "pool2" }));
            var pool2 = readBack.Single(f => f.Plex == "pool2");
            Assert.That(pool2.Annotations, Has.Count.EqualTo(6));
            var channel130 = pool2.Annotations.Single(a => a.Tag == "130");
            Assert.That((channel130.SampleName, channel130.Condition, channel130.BiologicalReplicate), Is.EqualTo(("pool2-4", "B", 2)),
                "the sample, condition and replicate the SDRF gives, as written");

            Assert.That(Program.ResolveExperimentalDesign(data, searched, normalizationRequested: true, reportToConsole: false), Is.EqualTo(0));
        }

        /// <summary>
        /// QP-S35's measured case (PXReprise, PXD034564): the experiment.sdrf.tsv a Calibrate -> Search wrote names the
        /// acquired X.raw and, in comment[searched data file], the X-calib.mzML that search read. A new search of the
        /// .raw files was refused, because the reader keys on comment[searched data file] (MAP-12). SdrfSearchScope
        /// replaces the earlier search's column with this one's, so the design is read. And a TMT search of X-calib.mzML
        /// against an SDRF naming only X.raw is read too.
        /// </summary>
        [TestCase(true, ".raw")]
        [TestCase(false, "-calib.mzML")]
        public static void TestSdrfTmtDesignJoinsTheSearchedFilesToTheSdrf(bool earlierSearchWroteCalib, string searchedSuffix)
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"), ("pool2_f1.raw", "pool2"));
            if (earlierSearchWroteCalib)
            {
                const int dataFile = 6; // WriteIsobaricSdrf's comment[data file]
                File.WriteAllLines(sdrf, File.ReadAllLines(sdrf).Select((line, i) =>
                {
                    var cells = line.Split('\t').ToList();
                    cells.Insert(dataFile + 1, i == 0 ? "comment[searched data file]" : Path.GetFileNameWithoutExtension(cells[dataFile]) + "-calib.mzML");
                    return string.Join("\t", cells);
                }));
            }
            RenameSpectra(data, ("pool1_f1.raw", "pool1_f1" + searchedSuffix), ("pool2_f1.raw", "pool2_f1" + searchedSuffix));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT6", plexColumn: "comment[plex]");

            var written = new StringWriter();

            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = TmtExperimentalDesign.Read(Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName), searched, out var errors);
            Assert.That(errors, Is.Empty);
            Assert.That(readBack.Select(f => (Path.GetFileName(f.FullFilePathWithExtension), f.Plex)),
                Is.EquivalentTo(new[] { ("pool1_f1" + searchedSuffix, "pool1"), ("pool2_f1" + searchedSuffix, "pool2") }));
            Assert.That(readBack.All(f => f.Annotations.Count == 6));
        }

        /// <summary>The plex can come from the file name or be the one plex every file belongs to.</summary>
        [Test]
        public static void TestSdrfTmtDesignTakesThePlexFromAPatternOrASinglePlex()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool7_f1.raw", "ignored"));

            var byPattern = TmtSdrfDesignSettings(sdrf, data, "TMT6", plexPattern: @"^(?<plex>pool\d+)_");
            var byPatternOutput = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(byPattern, byPatternOutput), Is.EqualTo(0));
            string designPath = Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName);
            Assert.That(TmtExperimentalDesign.Read(designPath, byPattern.Spectra.Select(Path.GetFullPath).ToList(), out _).Single().Plex, Is.EqualTo("pool7"));
            File.Delete(designPath);

            var single = TmtSdrfDesignSettings(sdrf, data, "TMT6", singlePlex: "only");
            var singleOutput = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(single, singleOutput), Is.EqualTo(0));
            Assert.That(TmtExperimentalDesign.Read(designPath, single.Spectra.Select(Path.GetFullPath).ToList(), out _).Single().Plex, Is.EqualTo("only"));

            // A stated plex is the user's, so nothing says MetaMorpheus chose it.
            Assert.That(byPatternOutput.ToString() + singleOutput.ToString(), Does.Not.Contain("No plex source was named"));
        }

        /// <summary>A design MetaMorpheus would reject is refused, with the reason printed, and nothing is written.</summary>
        [Test]
        public static void TestSdrfTmtDesignWithAChannelTheKitDoesNotHaveIsRefused()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            File.WriteAllText(sdrf, File.ReadAllText(sdrf).Replace("TMT131", "TMT134N"));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT6", plexColumn: "comment[plex]");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5));
            Assert.That(written.ToString(), Does.Contain("refused").And.Contain("No design file was written."));
            Assert.That(File.Exists(Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName)), Is.False);
        }

        /// <summary>Ruled 2026-11-13: with --sdrfTag and no plex switch, the SDRF's comment[plex] column is read.</summary>
        [Test]
        public static void TestSdrfTmtDesignReadsCommentPlexWhenNoPlexSwitchIsGiven()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT6");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());

            string designPath = Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName);
            Assert.That(TmtExperimentalDesign.Read(designPath, settings.Spectra.Select(Path.GetFullPath).ToList(), out _).Single().Plex,
                Is.EqualTo("pool1"));
            // mzLib's report says the column was "declared"; the run says MetaMorpheus chose it.
            Assert.That(written.ToString(),
                Does.Contain("No plex source was named, so MetaMorpheus read the plex from the SDRF's comment[plex] column."));
        }

        /// <summary>No comment[plex] and no plex switch: refused when the SDRF is read, saying comment[plex] was looked for.</summary>
        [Test]
        public static void TestSdrfTmtDesignWithNoCommentPlexAndNoPlexSwitchIsRefused()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            File.WriteAllText(sdrf, File.ReadAllText(sdrf).Replace("comment[plex]", "comment[pool]"));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT6");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5));
            Assert.That(written.ToString(), Does.Contain("No plex source was declared")
                .And.Contain("The SDRF has no comment[plex] column, which MetaMorpheus reads for the plex when none is named.")
                .And.Contain("No design file was written."));
            Assert.That(File.Exists(Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName)), Is.False);
        }

        [TestCase(null, "TMT6", null, null, "--sdrfTag is only meaningful with --sdrfDesign.")]
        [TestCase("x", null, "comment[plex]", null, "--sdrfPlexColumn is only meaningful with --sdrfTag")]
        [TestCase("x", "TMT6", "comment[plex]", "one", "--sdrfPlexColumn and --sdrfSinglePlex were given")]
        [TestCase("x", "TMT99", "comment[plex]", null, "--sdrfTag 'TMT99' is not an isobaric kit MetaMorpheus knows")]
        public static void TestSdrfTagOptionsAreRefusedWhenTheyCannotWork(string sdrfDesign, string tag, string plexColumn, string singlePlex, string expected)
        {
            var settings = new CommandLineSettings
            {
                SdrfDesign = sdrfDesign,
                _spectra = new[] { ScratchDataDirectory },
                SdrfTag = tag,
                SdrfPlexColumn = plexColumn,
                SdrfSinglePlex = singlePlex,
            };

            var e = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(e.Message, Does.Contain(expected));
        }

        /// <summary>The kit can be named as the search names its multiplex modification.</summary>
        [Test]
        public static void TestSdrfTagAcceptsTheSearchsMultiplexModification()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT6-plex on K", plexColumn: "comment[plex]");

            Assert.That(Program.WriteDesignFromSdrf(settings, new StringWriter()), Is.EqualTo(0));
        }

        /// <summary>
        /// Every kit, not only TMT: the SDRF's labels (with a family prefix, as SDRF writes them) become the
        /// kit's channels, and MetaMorpheus reads the file back with every channel and no error. iTRAQ8's
        /// eighth channel is 121, not 120; DiLeu12's channels carry a letter.
        /// </summary>
        [TestCase("iTRAQ4", new[] { "iTRAQ114", "iTRAQ115", "iTRAQ116", "iTRAQ117" },
            new[] { "114", "115", "116", "117" })]
        [TestCase("iTRAQ8", new[] { "iTRAQ113", "iTRAQ114", "iTRAQ115", "iTRAQ116", "iTRAQ117", "iTRAQ118", "iTRAQ119", "iTRAQ121" },
            new[] { "113", "114", "115", "116", "117", "118", "119", "121" })]
        [TestCase("diLeu4", new[] { "DiLeu115", "DiLeu116", "DiLeu117", "DiLeu118" },
            new[] { "115", "116", "117", "118" })]
        [TestCase("diLeu12", new[] { "DiLeu115a", "DiLeu115b", "DiLeu116a", "DiLeu116b", "DiLeu116c", "DiLeu117a", "DiLeu117b", "DiLeu117c", "DiLeu118a", "DiLeu118b", "DiLeu118c", "DiLeu118d" },
            new[] { "115a", "115b", "116a", "116b", "116c", "117a", "117b", "117c", "118a", "118b", "118c", "118d" })]
        [TestCase("TMT18", new[] { "TMTpro126", "TMTpro127N", "TMTpro127C", "TMTpro128N", "TMTpro128C", "TMTpro129N", "TMTpro129C", "TMTpro130N", "TMTpro130C", "TMTpro131N", "TMTpro131C", "TMTpro132N", "TMTpro132C", "TMTpro133N", "TMTpro133C", "TMTpro134N", "TMTpro134C", "TMTpro135N" },
            new[] { "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N", "132C", "133N", "133C", "134N", "134C", "135N" })]
        public static void TestSdrfIsobaricDesignIsWrittenForEveryKit(string kit, string[] sdrfLabels, string[] channels)
        {
            var (sdrf, data) = WriteIsobaricSdrf(sdrfLabels, ("pool1_f1.raw", "pool1"), ("pool2_f1.raw", "pool2"));
            var settings = TmtSdrfDesignSettings(sdrf, data, kit, plexColumn: "comment[plex]");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Not.Contain("TMT18 multiplex label"), "the TMT16 note is for TMT16 only");

            var searched = settings.Spectra.Select(Path.GetFullPath).ToList();
            var readBack = TmtExperimentalDesign.Read(Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName), searched, out var errors);

            Assert.That(errors, Is.Empty);
            Assert.That(readBack, Has.Count.EqualTo(2));
            foreach (var file in readBack)
            {
                Assert.That(file.Annotations.Select(a => a.Tag), Is.EquivalentTo(channels), "every channel, as the kit spells it");
            }
            Assert.That(Program.ResolveExperimentalDesign(data, searched, normalizationRequested: true, reportToConsole: false), Is.EqualTo(0));
        }

        private static readonly string[] Tmt16Labels =
        {
            "TMTpro126", "TMTpro127N", "TMTpro127C", "TMTpro128N", "TMTpro128C", "TMTpro129N", "TMTpro129C", "TMTpro130N",
            "TMTpro130C", "TMTpro131N", "TMTpro131C", "TMTpro132N", "TMTpro132C", "TMTpro133N", "TMTpro133C", "TMTpro134N"
        };

        /// <summary>
        /// MetaMorpheus has no TMT16 label of its own: TMTpro 16-plex is searched with TMT18. --sdrfTag TMT16
        /// checks the SDRF against TMT16's sixteen channels, says how to search it, and writes a file whose
        /// channels are all TMT18 channels, so a TMT18 run reads it rather than rejecting it.
        /// </summary>
        [Test]
        public static void TestSdrfTmt16DesignIsOneATmt18RunReads()
        {
            var (sdrf, data) = WriteIsobaricSdrf(Tmt16Labels, ("pool1_f1.raw", "pool1"));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT16", plexColumn: "comment[plex]");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(0), written.ToString());
            Assert.That(written.ToString(), Does.Contain("TMT16 is searched in MetaMorpheus with its TMT18 multiplex label"));

            var readBack = TmtExperimentalDesign.Read(Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName),
                settings.Spectra.Select(Path.GetFullPath).ToList(), out var errors);
            Assert.That(errors, Is.Empty);
            var tags = readBack.Single().Annotations.Select(a => a.Tag).ToList();
            Assert.That(tags, Has.Count.EqualTo(16));
            Assert.That(tags, Is.SubsetOf(Omics.Modifications.IsobaricMassTag.GetReporterIonLabels(Omics.Modifications.IsobaricMassTagType.TMT18)),
                "every channel written is one the TMT18 search has");
        }

        /// <summary>TMT16 is checked as TMT16: a 134C row is TMT18's, not TMT16's, and is refused.</summary>
        [Test]
        public static void TestSdrfTmt16DesignRefusesATmt18OnlyChannel()
        {
            var labels = Tmt16Labels.Take(15).Append("TMTpro134C").ToArray();
            var (sdrf, data) = WriteIsobaricSdrf(labels, ("pool1_f1.raw", "pool1"));
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT16", plexColumn: "comment[plex]");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5), written.ToString());
            Assert.That(written.ToString(), Does.Contain("not a channel of TMT16"));
            Assert.That(File.Exists(Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName)), Is.False);
        }

        /// <summary>A design file of either kind already there is left alone, and nothing is written.</summary>
        [TestCase(true)]
        [TestCase(false)]
        public static void TestSdrfTmtDesignNeverOverwritesADesignFile(bool existingIsTmt)
        {
            string existingName = existingIsTmt ? GlobalVariables.TmtExperimentalDesignFileName : GlobalVariables.ExperimentalDesignFileName;
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            string existing = Path.Combine(data, existingName);
            File.WriteAllText(existing, "the user's own");
            var settings = TmtSdrfDesignSettings(sdrf, data, "TMT6", plexColumn: "comment[plex]");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(5));
            Assert.That(written.ToString(), Does.Contain("not overwritten"));
            Assert.That(File.ReadAllText(existing), Is.EqualTo("the user's own"));
            Assert.That(new[] { GlobalVariables.TmtExperimentalDesignFileName, GlobalVariables.ExperimentalDesignFileName }
                    .Where(name => File.Exists(Path.Combine(data, name))), Is.EquivalentTo(new[] { existingName }),
                "no design of the other kind was written beside it");
        }

        [Test]
        public static void TestSdrfTmtDesignReportsAnSdrfItCannotRead()
        {
            var (_, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            string empty = Path.Combine(ScratchDataDirectory, "empty.sdrf.tsv");
            File.WriteAllText(empty, string.Empty);
            var settings = TmtSdrfDesignSettings(empty, data, "TMT6", singlePlex: "only");

            var written = new StringWriter();
            Assert.That(Program.WriteDesignFromSdrf(settings, written), Is.EqualTo(4));
            Assert.That(written.ToString(), Does.Contain("could not be read"));
            Assert.That(File.Exists(Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName)), Is.False);
        }

        [Test]
        public static void TestSdrfTmtDesignIsRefusedAlongsideARun()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            var settings = new CommandLineSettings
            {
                SdrfDesign = sdrf,
                SdrfTag = "TMT6",
                SdrfPlexColumn = "comment[plex]",
                _spectra = new[] { data },
                _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());
            Assert.That(thrown.Message, Does.Contain("--sdrfDesign writes a design file and runs nothing else"));
        }

        /// <summary>
        /// Through the real entry point and parser: the options bind by their names, a design is written
        /// (exit 0), a refused one exits 5, and a plex option without --sdrfTag is a settings error (exit 2).
        /// </summary>
        [Test]
        [NonParallelizable]
        public static void TestSdrfTmtDesignExitCodesThroughMain()
        {
            var (sdrf, data) = WriteTmt6Sdrf(("pool1_f1.raw", "pool1"));
            string designPath = Path.Combine(data, GlobalVariables.TmtExperimentalDesignFileName);
            var args = new[] { "--sdrfDesign", sdrf, "-s", data, "--sdrfCondition", "treatment", "--sdrfTag", "TMT6", "--sdrfPlexColumn", "comment[plex]" };

            Assert.That(Program.Main(args), Is.EqualTo(0));
            Assert.That(TmtExperimentalDesign.Read(designPath, new List<string> { Path.Combine(data, "pool1_f1.raw") }, out var errors).Single().Plex,
                Is.EqualTo("pool1"));
            Assert.That(errors, Is.Empty);

            Assert.That(Program.Main(args), Is.EqualTo(5), "the design just written is not overwritten");

            Assert.That(Program.Main(new[] { "--sdrfSinglePlex", "only" }), Is.EqualTo(2));
        }

        #endregion

        #region --downloadPredictionWeights

        /// <summary>
        /// Without the flag this must do nothing: like the licence above it sits on the path of every command line
        /// invocation, and it must not reach the network or stop a run.
        /// </summary>
        [Test]
        public static void TestFetchPredictionWeightsIsANoOpWithoutTheFlag()
        {
            LocalModelWeights.FolderForTests = ScratchDataDirectory;
            var settings = new CommandLineSettings { DownloadPredictionWeights = false };
            var output = new StringWriter();

            bool nothingToRun = Program.FetchPredictionWeights(settings, output);

            Assert.That(nothingToRun, Is.False, "a run without the flag must not be stopped");
            Assert.That(output.ToString(), Is.Empty);
            Assert.That(Directory.GetFileSystemEntries(ScratchDataDirectory), Is.Empty);
        }

        /// <summary>
        /// Both setup flags at once, in either order, as when setting up a container: both steps are done. The licence
        /// step used to stop the program first, with exit code 0 and no weights.
        /// </summary>
        [TestCase("--acceptThermoLicence", "--downloadPredictionWeights")]
        [TestCase("--downloadPredictionWeights", "--acceptThermoLicence")]
        [NonParallelizable]
        public static void TestDownloadPredictionWeightsWithTheLicenceFlagDoesBothThroughMain(string first, string second)
        {
            string settingsPath = Path.Combine(GlobalVariables.DataDir, @"settings.toml");
            string settingsBackup = File.Exists(settingsPath) ? File.ReadAllText(settingsPath) : null;
            LocalModelWeights.FolderForTests = ScratchDataDirectory;
            LocalModelWeights.HandlerForTests = new LocalModelWeightsTests.StubHandler(System.Net.HttpStatusCode.OK, LocalModelWeightsTests.Publish(64));

            try
            {
                Assert.That(Program.Main(new[] { first, second }), Is.EqualTo(0));

                Assert.That(File.Exists(LocalModelWeights.FilePath), Is.True);
                Assert.That(Toml.ReadFile<GlobalSettings>(settingsPath).UserHasAgreedToThermoRawFileReaderLicence, Is.True);
            }
            finally
            {
                if (settingsBackup == null)
                    File.Delete(settingsPath);
                else
                    File.WriteAllText(settingsPath, settingsBackup);
            }
        }

        /// <summary>
        /// --test is a run, though its task, database and spectra are only filled in later, so neither setup flag may
        /// stop before it.
        /// </summary>
        [Test]
        public static void TestSetupFlagsContinueIntoTheTestRun()
        {
            GlobalVariables.GlobalSettings = new GlobalSettings { UserHasAgreedToThermoRawFileReaderLicence = true };
            LocalModelWeights.FolderForTests = ScratchDataDirectory;
            LocalModelWeights.HandlerForTests = new LocalModelWeightsTests.StubHandler(System.Net.HttpStatusCode.OK, LocalModelWeightsTests.Publish(64));
            var settings = new CommandLineSettings
            {
                DownloadPredictionWeights = true,
                AcceptThermoLicence = true,
                RunMicroVignette = true,
                OutputFolder = ScratchDataDirectory
            };
            settings.ValidateCommandLineSettings();

            Assert.That(Program.AgreeToThermoLicence(settings, ScratchDataDirectory, new StringWriter()), Is.False);
            Assert.That(Program.FetchPredictionWeights(settings, new StringWriter()), Is.False);
        }

        /// <summary>-g writes the default tomls and stops, so the download is refused rather than silently dropped.</summary>
        [Test]
        public static void TestDownloadPredictionWeightsCannotBeGivenWithGenerateDefaultTomls()
        {
            var settings = new CommandLineSettings
            {
                DownloadPredictionWeights = true,
                GenerateDefaultTomls = true,
                OutputFolder = ScratchDataDirectory
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());

            Assert.That(thrown.Message, Does.Contain("-g").And.Contain("--downloadPredictionWeights"));
        }

        /// <summary>
        /// Through the real entry point: the flag on its own fetches the weights and succeeds, and given again it
        /// finds them and asks Zenodo for nothing.
        /// </summary>
        [Test]
        [NonParallelizable]
        public static void TestDownloadPredictionWeightsFetchesOnceThroughMain()
        {
            LocalModelWeights.FolderForTests = ScratchDataDirectory;
            var zenodo = new LocalModelWeightsTests.StubHandler(System.Net.HttpStatusCode.OK, LocalModelWeightsTests.Publish(64));
            LocalModelWeights.HandlerForTests = zenodo;

            Assert.That(Program.Main(new[] { "--downloadPredictionWeights" }), Is.EqualTo(0));
            Assert.That(File.Exists(LocalModelWeights.FilePath), Is.True);

            Assert.That(Program.Main(new[] { "--downloadPredictionWeights" }), Is.EqualTo(0));
            Assert.That(zenodo.Requests, Is.EqualTo(1), "weights already here are not fetched again");
        }

        /// <summary>
        /// A download that fails is reported and stops with an error code, rather than ending the program on an
        /// unhandled exception.
        /// </summary>
        [Test]
        [NonParallelizable]
        public static void TestDownloadPredictionWeightsFailureIsAnErrorCodeNotACrash()
        {
            LocalModelWeights.FolderForTests = ScratchDataDirectory;
            LocalModelWeights.HandlerForTests = new LocalModelWeightsTests.StubHandler(System.Net.HttpStatusCode.Forbidden, Array.Empty<byte>());

            Assert.That(Program.Main(new[] { "--downloadPredictionWeights" }), Is.EqualTo(2));
        }

        /// <summary>Alongside a run the weights are fetched and the run goes on.</summary>
        [Test]
        public static void TestDownloadPredictionWeightsContinuesIntoARunWhenOneWasGiven()
        {
            LocalModelWeights.FolderForTests = ScratchDataDirectory;
            LocalModelWeights.HandlerForTests = new LocalModelWeightsTests.StubHandler(System.Net.HttpStatusCode.OK, LocalModelWeightsTests.Publish(64));
            var settings = new CommandLineSettings
            {
                DownloadPredictionWeights = true,
                Verbosity = CommandLineSettings.VerbosityType.none,
                _tasks = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\Task1-SearchTaskconfig.toml") },
                _databases = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta") },
                _spectra = new[] { Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\SpectralLibrarySearch\SmallCalibratible_Yeast.mzML") },
                OutputFolder = ScratchDataDirectory
            };
            settings.ValidateCommandLineSettings();
            var output = new StringWriter();

            Assert.That(Program.FetchPredictionWeights(settings, output), Is.False, "there is a run to continue into");
            Assert.That(File.Exists(LocalModelWeights.FilePath), Is.True);
            Assert.That(output.ToString(), Is.Empty, "verbosity none");
        }

        /// <summary>
        /// The flag is a setup step on its own, so the settings validation must not hold it to the requirements of a
        /// run - exactly as --acceptThermoLicence is not.
        /// </summary>
        [Test]
        public static void TestDownloadPredictionWeightsOnItsOwnIsNotHeldToARunsRequirements()
        {
            var settings = new CommandLineSettings { DownloadPredictionWeights = true };

            Assert.DoesNotThrow(() => settings.ValidateCommandLineSettings());
        }

        /// <summary>
        /// Given with a read-only audit it is work, and the audit says so rather than silently dropping it.
        /// </summary>
        [Test]
        public static void TestDownloadPredictionWeightsCannotBeGivenWithAnAudit()
        {
            var settings = new CommandLineSettings
            {
                DownloadPredictionWeights = true,
                AuditSdrf = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta")
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());

            Assert.That(thrown.Message, Does.Contain("--downloadPredictionWeights"));
        }

        /// <summary>The same for --sdrfDesign, which also runs on its own.</summary>
        [Test]
        public static void TestDownloadPredictionWeightsCannotBeGivenWithAnSdrfDesign()
        {
            var settings = new CommandLineSettings
            {
                DownloadPredictionWeights = true,
                SdrfDesign = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\gapdh.fasta")
            };

            var thrown = Assert.Throws<MetaMorpheusException>(() => settings.ValidateCommandLineSettings());

            Assert.That(thrown.Message, Does.Contain("--downloadPredictionWeights"));
        }

        #endregion
    }
}
