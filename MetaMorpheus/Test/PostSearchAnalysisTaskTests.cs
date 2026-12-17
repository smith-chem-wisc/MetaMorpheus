using Easy.Common.Extensions;
using Chemistry;
using EngineLayer;
using EngineLayer.FdrAnalysis;
using EngineLayer.SpectrumMatch;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics.BioPolymer;
using Omics.Digestion;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Reflection;
using EngineLayer.DatabaseLoading;
using TaskLayer;
using UsefulProteomicsDatabases;

namespace Test
{
    /// <summary>
    /// Uses test cases found in EverythingRunnerEngineTestCase.cs
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public static class PostSearchAnalysisTaskTests
    {
        public static Array GetTestCases() => Enum.GetValues(typeof(EverythingRunnerEngineTestCases));

        [Test]
        public static void AllResultsAndResultsTxtContainsCorrectValues_QValue_BottomUp()
        {
            //First test that AllResults and Results display correct numbers of peptides and psms with the q-value notch filter (the default) on
            EverythingRunnerEngineTestCase.TryGetTestCase(EverythingRunnerEngineTestCases.BottomUpQValue, out var testCase);
            string outputFolder = testCase.OutputDirectory;
            string allResultsFile = Path.Combine(outputFolder, "allResults.txt");
            string[] allResults = File.ReadAllLines(allResultsFile);

            // The new PEP calculation method improves things, so all these numbers are increasing as of (7/17/24)
            // The two files hold the same spectra, so the whole search and each file count the same peptides: both use each
            // peptide's best-scoring match, the one PEP trains on.

            Assert.That(allResults[10], Is.EqualTo("All target PSMs with q-value notch <= 0.01: 428"));
            Assert.That(allResults[11], Is.EqualTo("All target peptides with q-value notch <= 0.01: 174"));
            Assert.That(allResults[12], Is.EqualTo("All target protein groups with q-value notch <= 0.01 (1% FDR): 165"));
            Assert.That(allResults[13], Is.EqualTo("All Precursors: 1070"));
            Assert.That(allResults[14], Is.EqualTo("All MS2 Scans: 294"));
            Assert.That(allResults[16], Is.EqualTo("TaGe_SA_A549_3_snip - Target PSMs with q-value notch <= 0.01: 214"));
            Assert.That(allResults[17], Is.EqualTo("TaGe_SA_A549_3_snip - Target peptides with q-value notch <= 0.01: 174"));
            Assert.That(allResults[18], Is.EqualTo("TaGe_SA_A549_3_snip - Target protein groups with q-value notch <= 0.01: 165"));
            Assert.That(allResults[19], Is.EqualTo("TaGe_SA_A549_3_snip - Precursors: 535"));
            Assert.That(allResults[20], Is.EqualTo("TaGe_SA_A549_3_snip - MS2 Scans: 147"));
            Assert.That(allResults[22], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target PSMs with q-value notch <= 0.01: 214"));
            Assert.That(allResults[23], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target peptides with q-value notch <= 0.01: 174"));
            Assert.That(allResults[24], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target protein groups with q-value notch <= 0.01: 165"));
            Assert.That(allResults[25], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Precursors: 535"));
            Assert.That(allResults[26], Is.EqualTo("TaGe_SA_A549_3_snip_2 - MS2 Scans: 147"));

            string resultsFile = Path.Combine(outputFolder, @"postSearchAnalysisTaskTestOutput\results.txt");
            string[] results = File.ReadAllLines(resultsFile);

            Assert.That(results[5], Is.EqualTo("All target PSMs with q-value notch <= 0.01: 428"));
            Assert.That(results[6], Is.EqualTo("All target peptides with q-value notch <= 0.01: 174"));
            Assert.That(results[7], Is.EqualTo("All target protein groups with q-value notch <= 0.01 (1% FDR): 165"));
            Assert.That(results[8], Is.EqualTo("All Precursors: 1070"));
            Assert.That(results[9], Is.EqualTo("All MS2 Scans: 294"));

            Assert.That(results[11], Is.EqualTo("TaGe_SA_A549_3_snip - Target PSMs with q-value notch <= 0.01: 214"));
            Assert.That(results[12], Is.EqualTo("TaGe_SA_A549_3_snip - Target peptides with q-value notch <= 0.01: 174"));
            Assert.That(results[13], Is.EqualTo("TaGe_SA_A549_3_snip - Target protein groups with q-value notch <= 0.01: 165"));
            Assert.That(results[14], Is.EqualTo("TaGe_SA_A549_3_snip - Precursors: 535"));
            Assert.That(results[15], Is.EqualTo("TaGe_SA_A549_3_snip - MS2 Scans: 147"));

            Assert.That(results[17], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target PSMs with q-value notch <= 0.01: 214"));
            Assert.That(results[18], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target peptides with q-value notch <= 0.01: 174"));
            Assert.That(results[19], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target protein groups with q-value notch <= 0.01: 165"));
            Assert.That(results[20], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Precursors: 535"));
            Assert.That(results[21], Is.EqualTo("TaGe_SA_A549_3_snip_2 - MS2 Scans: 147"));


            // Search TaGe_SA_A549_3_snip_2 by itself. The results from this should be identical to the file specific results above
            // TaGe_SA_A549_3_snip_2 is searched twice. First with two files being searched simultaneously, then with TaGe_SA_A549_3_snip_2 by itself
            // This allows us to compare the file specific results produced by in the two file search to the output
            // produced by searching the file by itself. The number of PSMs and Peptides observed should be the same
            // for both single-file and multi-file searches.
            // The number of protein groups will be different, because protein inference is performed once, using every peptide
            // identified across all files.
            int TaGe_SA_A549_3_snip_2ExpectedPsms = 214;
            int TaGe_SA_A549_3_snip_2ExpectedPeptides = 174;

            EverythingRunnerEngineTestCase.TryGetTestCase(EverythingRunnerEngineTestCases.BottomUpQValueSingle, out var testCaseSingle);
            outputFolder = testCaseSingle.OutputDirectory;

            resultsFile = Path.Combine(outputFolder, @"postSearchAnalysisTaskTestOutput\results.txt");
            string[] singleFileResults = File.ReadAllLines(resultsFile);
            Assert.That(singleFileResults[5], Is.EqualTo("All target PSMs with q-value notch <= 0.01: " + TaGe_SA_A549_3_snip_2ExpectedPsms));
            Assert.That(singleFileResults[6], Is.EqualTo("All target peptides with q-value notch <= 0.01: " + TaGe_SA_A549_3_snip_2ExpectedPeptides));
            Assert.That(singleFileResults[7], Is.EqualTo("All target protein groups with q-value notch <= 0.01 (1% FDR): 165"));
        }

        [Test]
        public static void AllResultsAndResultsTxtContainsCorrectValues_PepQValue_BottomUp()
        {
            //First test that AllResults and Results display correct numbers of peptides and psms with pep q-value filter on
            // Note: PEP Q-value filtering typically yields fewer PSMs, peptides, and protein groups than Q-value filtering
            // (e.g., 144 protein groups here vs. 165 with Q-value filtering) because PEP is a more stringent per-PSM
            // confidence metric that considers additional features beyond just target-decoy competition.
            // The whole search counts the same peptides as each of its two identical files (151): both use each peptide's
            // best-scoring match, the one PEP trains on.
            EverythingRunnerEngineTestCase.TryGetTestCase(EverythingRunnerEngineTestCases.BottomUpPepQValue, out var testCase);
            string outputFolder = testCase.OutputDirectory;
            var allResultsFile = Path.Combine(outputFolder, "allResults.txt");
            var allResults = File.ReadAllLines(allResultsFile);

            // Task2-SearchTaskconfig.toml is an old GUI PEP task (no IdentificationFilter): it is read as the PEP q-value filter.
            Assert.That(allResults[10], Is.EqualTo("All target PSMs with pep q-value <= 0.01: 374"));
            Assert.That(allResults[11], Is.EqualTo("All target peptides with pep q-value <= 0.01: 151"));
            Assert.That(allResults[12], Is.EqualTo("All target protein groups with pep q-value <= 0.01 (1% FDR): 144"));
            Assert.That(allResults[13], Is.EqualTo("All Precursors: 1070"));
            Assert.That(allResults[14], Is.EqualTo("All MS2 Scans: 294"));

            Assert.That(allResults[16], Is.EqualTo("TaGe_SA_A549_3_snip - Target PSMs with pep q-value <= 0.01: 187"));
            Assert.That(allResults[17], Is.EqualTo("TaGe_SA_A549_3_snip - Target peptides with pep q-value <= 0.01: 151"));
            Assert.That(allResults[18], Is.EqualTo("TaGe_SA_A549_3_snip - Target protein groups with pep q-value <= 0.01: 144"));
            Assert.That(allResults[19], Is.EqualTo("TaGe_SA_A549_3_snip - Precursors: 535"));
            Assert.That(allResults[20], Is.EqualTo("TaGe_SA_A549_3_snip - MS2 Scans: 147"));

            Assert.That(allResults[22], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target PSMs with pep q-value <= 0.01: 187"));
            Assert.That(allResults[23], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target peptides with pep q-value <= 0.01: 151"));
            Assert.That(allResults[24], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target protein groups with pep q-value <= 0.01: 144"));
            Assert.That(allResults[25], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Precursors: 535"));
            Assert.That(allResults[26], Is.EqualTo("TaGe_SA_A549_3_snip_2 - MS2 Scans: 147"));


            var resultsFile = Path.Combine(outputFolder, @"postSearchAnalysisTaskTestOutput\results.txt");
            var results = File.ReadAllLines(resultsFile);

            Assert.That(results[5], Is.EqualTo("All target PSMs with pep q-value <= 0.01: 374"));
            Assert.That(results[6], Is.EqualTo("All target peptides with pep q-value <= 0.01: 151"));
            Assert.That(results[7], Is.EqualTo("All target protein groups with pep q-value <= 0.01 (1% FDR): 144"));
            Assert.That(results[8], Is.EqualTo("All Precursors: 1070"));
            Assert.That(results[9], Is.EqualTo("All MS2 Scans: 294"));

            Assert.That(results[11], Is.EqualTo("TaGe_SA_A549_3_snip - Target PSMs with pep q-value <= 0.01: 187"));
            Assert.That(results[12], Is.EqualTo("TaGe_SA_A549_3_snip - Target peptides with pep q-value <= 0.01: 151"));
            Assert.That(results[13], Is.EqualTo("TaGe_SA_A549_3_snip - Target protein groups with pep q-value <= 0.01: 144"));
            Assert.That(results[14], Is.EqualTo("TaGe_SA_A549_3_snip - Precursors: 535"));
            Assert.That(results[15], Is.EqualTo("TaGe_SA_A549_3_snip - MS2 Scans: 147"));

            Assert.That(results[17], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target PSMs with pep q-value <= 0.01: 187"));
            Assert.That(results[18], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target peptides with pep q-value <= 0.01: 151"));
            Assert.That(results[19], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Target protein groups with pep q-value <= 0.01: 144"));
            Assert.That(results[20], Is.EqualTo("TaGe_SA_A549_3_snip_2 - Precursors: 535"));
            Assert.That(results[21], Is.EqualTo("TaGe_SA_A549_3_snip_2 - MS2 Scans: 147"));
        }

        [Test]
        public static void AllResultsAndResultsTxtWorksForTimsTof()
        {
            //First test that AllResults and Results display correct numbers of peptides and psms with q-value filter on
            EverythingRunnerEngineTestCase.TryGetTestCase(EverythingRunnerEngineTestCases.timsTOFRawFileMixed, out var testCase);
            string outputFolder = testCase.OutputDirectory;
            string allResultsFile = Path.Combine(outputFolder, "allResults.txt");
            string[] allResults = File.ReadAllLines(allResultsFile);

            // The database used for the timsTof file is tiny, only 14 proteins. As a results, we don't get any confident results at the peptide level
            // This is fine for the purposes of this test
            Assert.That(allResults[10], Is.EqualTo("All target PSMs with q-value notch <= 0.01: 143"));
            Assert.That(allResults[16], Is.EqualTo("snippet - Target PSMs with q-value notch <= 0.01: 120"));
            Assert.That(allResults[22], Is.EqualTo("TaGe_SA_A549_3_snip - Target PSMs with q-value notch <= 0.01: 187"));

            string resultsFile = Path.Combine(outputFolder, @"postSearchAnalysisTaskTestOutput\results.txt");
            string[] results = File.ReadAllLines(resultsFile);

            Assert.That(results[5], Is.EqualTo("All target PSMs with q-value notch <= 0.01: 143"));
            Assert.That(results[11], Is.EqualTo("snippet - Target PSMs with q-value notch <= 0.01: 120"));
            Assert.That(results[17], Is.EqualTo("TaGe_SA_A549_3_snip - Target PSMs with q-value notch <= 0.01: 187"));

            string allPsmsFile = Path.Combine(outputFolder, "postSearchAnalysisTaskTestOutput", "AllPSMs.psmtsv");
            string[] allPsms = File.ReadAllLines(allPsmsFile);
            Assert.That(allPsms[0].Split('\t').Any(header => header.Equals("1/K0")));
            int indexOfFirstRawPSM = allPsms.IndexOf(allPsms.First(l => l.StartsWith("TaGe_SA_A549_3")));
            int indexOfFirstTOFPSM = allPsms.IndexOf(allPsms.First(l => l.StartsWith("snippet")));
            int indexOf1overK0Column = allPsms[0].Split('\t').ToList().IndexOf("1/K0");
            Assert.That(allPsms[indexOfFirstRawPSM].Split('\t')[indexOf1overK0Column], Is.EqualTo("N/A"));
            Assert.That(double.Parse(allPsms[indexOfFirstTOFPSM].Split('\t')[indexOf1overK0Column]), Is.EqualTo(1).Within(2)); // Don't actually care about the value, just want to ensure it's a double

            string rawPsmsFile = Path.Combine(outputFolder, "postSearchAnalysisTaskTestOutput", "Individual File Results", "TaGe_SA_A549_3_snip_PSMs.psmtsv");
            string[] rawPsms = File.ReadAllLines(rawPsmsFile);
            Assert.That(!rawPsms[0].Split('\t').Any(header => header.Equals("1/K0"))); // Assert that 1/k0 column doesn't get written unless it's needed
        }

        [Test]
        public static void PepAnalysisEngineHasReproducibleOutput()
        {
            EverythingRunnerEngineTestCase.TryGetTestCase(EverythingRunnerEngineTestCases.BottomUpPepQValue, out var testCase);
            string outputFolderPepQ = testCase.OutputDirectory;
            var resultsFilePepQ = Path.Combine(outputFolderPepQ, @"postSearchAnalysisTaskTestOutput\results.txt");
            string[] resultsPepQ = File.ReadAllLines(resultsFilePepQ);

            //First test that AllResults and Results display correct numbers of peptides and psms with q-value filter on
            EverythingRunnerEngineTestCase.TryGetTestCase(EverythingRunnerEngineTestCases.BottomUpQValue, out testCase);
            string outputFolderQ = testCase.OutputDirectory;
            string resultsFileQ = Path.Combine(outputFolderQ, @"postSearchAnalysisTaskTestOutput\results.txt");
            string[] resultsQ = File.ReadAllLines(resultsFileQ);

            // The Q-Value test case and the PEP-Q value test case represent the same data ran twice
            // These assert staments compare the outputs of the PepAnalysisEngine for each test case
            // They should be identical!!! If they aren't, then PEP is not reproducible for some reason
            int startIndexQ = resultsQ.IndexOf("Engine type: FdrAnalysisEngine");
            int startIndexPep = resultsPepQ.IndexOf("Engine type: FdrAnalysisEngine");

            // Both results.txt files now carry the same lines above the engines, so the engine blocks start at the same index.
            Assert.That(startIndexQ, Is.GreaterThan(0));
            Assert.That(startIndexPep, Is.EqualTo(startIndexQ));
            int offset = 0;

            int starsFound = 0;
            for (int i = startIndexQ; i < int.MaxValue; i++)
            {
                var qLine = resultsQ[i];
                var pepLine = resultsPepQ[i + offset];

                if (qLine.StartsWith("Time to run"))
                    continue;

                // Each counts by its own identification filter, which is what the two cases differ in
                if (qLine.StartsWith("PSMs with "))
                    continue;

                if (qLine.StartsWith("*****"))
                {
                    starsFound++;
                    if (starsFound == 2)
                    {
                        break; // We've reached the end of the PepAnalysisEngine output
                    }
                }

                Assert.That(pepLine, Is.EqualTo(qLine), "Outputs of PepAnalysisEngine differ between Q-Value and PEP Q-Value test cases");
            }
        }

        /// <summary>
        /// Ensures that there is the proper ratio of summary and individual lines in the result.txt file and that peptides and proteoforms are distinct
        /// </summary>
        [Test]
        [TestCaseSource(nameof(GetTestCases))]
        public static void AllResultTxtContainsCorrectNumberOfResultLines(EverythingRunnerEngineTestCases testCaseIdentifier)
        {
            var testCase = EverythingRunnerEngineTestCase.GetTestCase(testCaseIdentifier);

            int expectedIndividualFileLines = testCase.DataFileList.Count == 1 || !testCase.WriteIndividualResults
                ? 0 : testCase.DataFileList.Count;
            int expectedSummaryLines = 1;
            var allResultTxtLines = File.ReadAllLines(Path.Combine(testCase.OutputDirectory, @"allResults.txt"));

            var summaryPsmLines = allResultTxtLines.Where(p => p.Contains("All target PSMs")).ToArray();
            var individualPsmLines = allResultTxtLines.Where(p => p.Contains("Target PSMs")
                                                                  && !p.Contains("All")).ToArray();
            Assert.That(summaryPsmLines.Length, Is.EqualTo(expectedSummaryLines));
            Assert.That(individualPsmLines.Length, Is.EqualTo(expectedIndividualFileLines));

            if (testCase.IsTopDown)
            {
                var summaryProteoformLines =
                    allResultTxtLines.Where(p => p.Contains("All target proteoforms")).ToArray();
                var individualProteoformLines = allResultTxtLines.Where(p => p.Contains("Target proteoforms")
                                                                             && !p.Contains("All")).ToArray();
                Assert.That(summaryProteoformLines.Length, Is.EqualTo(expectedSummaryLines));
                Assert.That(individualProteoformLines.Length, Is.EqualTo(expectedIndividualFileLines));
            }
            else
            {
                var summaryPeptideLines = allResultTxtLines.Where(p => p.Contains("All target peptides")).ToArray();
                var individualPeptideLines = allResultTxtLines.Where(p => p.Contains("Target peptides")
                                                                          && !p.Contains("All")).ToArray();
                Assert.That(summaryPeptideLines.Length, Is.EqualTo(expectedSummaryLines));
                Assert.That(individualPeptideLines.Length, Is.EqualTo(expectedIndividualFileLines));
            }

            var summaryProteinLines = allResultTxtLines.Where(p => p.Contains("All target protein groups")).ToArray();
            var individualProteinLines = allResultTxtLines.Where(p => p.Contains("Target protein groups")
                                                                      && !p.Contains("All")).ToArray();
            Assert.That(summaryProteinLines.Length, Is.EqualTo(expectedSummaryLines));
            Assert.That(individualProteinLines.Length, Is.EqualTo(expectedIndividualFileLines));
        }

        /// <summary>
        /// Ensures that the files written out with each search are correct according to the search parameters and data type
        /// </summary>
        [Test]
        [TestCaseSource(nameof(GetTestCases))]
        public static void CorrectFilesAreWrittenWithCorrectName(EverythingRunnerEngineTestCases testCaseIdentifier)
        {
            var testCase = EverythingRunnerEngineTestCase.GetTestCase(testCaseIdentifier);
            var psmFiles = Directory.GetFiles(testCase.OutputDirectory, "*PSMs.psmtsv", SearchOption.AllDirectories);
            var pepXmlFiles = Directory.GetFiles(testCase.OutputDirectory, "*.pep.xml", SearchOption.AllDirectories);
            var percolatorFiles = Directory.GetFiles(testCase.OutputDirectory, "*Percolator.tab", SearchOption.AllDirectories);
            var proteinGroupFiles = Directory.GetFiles(testCase.OutputDirectory, "*ProteinGroups.tsv", SearchOption.AllDirectories);
            var peptideFiles = Directory.GetFiles(testCase.OutputDirectory, "*Peptides.psmtsv", SearchOption.AllDirectories);
            var proteoformFiles = Directory.GetFiles(testCase.OutputDirectory, "*Proteoforms.psmtsv", SearchOption.AllDirectories);
            var mzidFiles = Directory.GetFiles(testCase.OutputDirectory, "*.mzid", SearchOption.AllDirectories);

            int spectraFileCount = testCase.DataFileList.Count;
            var expectedResultFileCount = testCase.WriteIndividualResults && testCase.DataFileList.Count > 1
                ? testCase.DataFileList.Count + 1 : 1;

            Assert.That(psmFiles.Length, Is.EqualTo(expectedResultFileCount));
            Assert.That(proteinGroupFiles.Length, Is.EqualTo(expectedResultFileCount));
            if (testCase.IsTopDown)
            {
                Assert.That(proteoformFiles.Length, Is.EqualTo(expectedResultFileCount));
                Assert.That(peptideFiles.Length, Is.EqualTo(0));
            }
            else
            {
                Assert.That(peptideFiles.Length, Is.EqualTo(expectedResultFileCount));
                Assert.That(proteoformFiles.Length, Is.EqualTo(0));
            }

            if (testCase.WritePepXml)
            {
                Assert.That(pepXmlFiles.Length, Is.EqualTo(spectraFileCount));
            }
            else
            {
                Assert.That(pepXmlFiles.Length, Is.EqualTo(0));
            }

            if (testCase.WriteIndividualResults)
            {
                Assert.That(percolatorFiles.Length, Is.EqualTo(expectedResultFileCount));
            }
            else
            {
                Assert.That(percolatorFiles.Length, Is.EqualTo(1));
            }

            if (testCase.WriteMzId)
            {
                Assert.That(mzidFiles.Length, Is.EqualTo(spectraFileCount));
            }
            else
            {
                Assert.That(mzidFiles.Length, Is.EqualTo(0));
            }
        }

        [Test]
        public static void WriteDigestionCountsByProtein_WritesCorrectFile()
        {
            // Arrange
            var task = new PostSearchAnalysisTask();
            var outputDirectory = Path.Combine(TestContext.CurrentContext.WorkDirectory, "DigestionCountTest");
            if (Directory.Exists(outputDirectory))
                Directory.Delete(outputDirectory, true);
            Directory.CreateDirectory(outputDirectory);
            var parameters = new PostSearchAnalysisParameters
            {
                SearchParameters = new(),
                OutputFolder = outputDirectory,
                SearchTaskId = "TestTask",
            };

            task.GetType().GetProperty("Parameters").SetValue(task, parameters);
            var digestionCountDictionary = new Dictionary<(string Accession, string BaseSeqeunce), int>
            {
                { ("Protein1", "SEQUENCE1"), 5 },
                { ("Protein2", "SEQUENCE2"), 10 }
            };
            task.GetType().GetProperty("DigestionCountDictionary", BindingFlags.NonPublic | BindingFlags.Instance).SetValue(task, digestionCountDictionary);

            // Act
            var method = task.GetType().GetMethod("WriteDigestionCountByProtein", BindingFlags.NonPublic | BindingFlags.Instance);
            method!.Invoke(task, null);

            // Assert
            var expectedFilePath = Path.Combine(parameters.OutputFolder, "DigestionCountsByProteins.tsv");
            Assert.That(File.Exists(expectedFilePath), Is.True);

            var lines = File.ReadAllLines(expectedFilePath);
            Assert.That(lines.Length, Is.EqualTo(3));
            Assert.That(lines[0], Is.EqualTo("Protein Accession\tPrimary Sequence\tDigestion Products"));
            Assert.That(lines[1], Is.EqualTo("Protein1\tSEQUENCE1\t5"));
            Assert.That(lines[2], Is.EqualTo("Protein2\tSEQUENCE2\t10"));

            // Cleanup
            Directory.Delete(parameters.OutputFolder, true);
        }

        [Test]
        public static void WriteDigestionCountsHistogram_WritesCorrectFile()
        {
            // Arrange
            var task = new PostSearchAnalysisTask() { CommonParameters = new() };
            var outputDirectory = Path.Combine(TestContext.CurrentContext.WorkDirectory, "DigestionHistogramTest");
            if (Directory.Exists(outputDirectory))
                Directory.Delete(outputDirectory, true);
            Directory.CreateDirectory(outputDirectory);
            var parameters = new PostSearchAnalysisParameters
            {
                SearchParameters = new(),
                OutputFolder = outputDirectory,
                SearchTaskId = "TestTask"
            };
            task.GetType().GetProperty("Parameters").SetValue(task, parameters);
            var digestionCountDictionary = new Dictionary<(string Accession, string BaseSeqeunce), int>
            {
                { ("Protein1", "SEQUENCE1"), 5 },
                { ("Protein2", "SEQUENCE2"), 10 },
                { ("Protein3", "SEQUENCE3"), 5 }
            };
            task.GetType().GetProperty("DigestionCountDictionary", BindingFlags.NonPublic | BindingFlags.Instance).SetValue(task, digestionCountDictionary);

            // Act
            var method = task.GetType().GetMethod("WriteDigestionCountHistogram", BindingFlags.NonPublic | BindingFlags.Instance);
            method.Invoke(task, null);

            // Assert
            var expectedFilePath = Path.Combine(parameters.OutputFolder, "DigestionCountHistogram.tsv");
            Assert.That(File.Exists(expectedFilePath), Is.True);
            var lines = File.ReadAllLines(expectedFilePath);
            Assert.That(lines.Length, Is.EqualTo(3));
            Assert.That(lines[0], Is.EqualTo("Digestion Products\tCount of Proteins"));
            Assert.That(lines[1], Is.EqualTo("5\t2"));
            Assert.That(lines[2], Is.EqualTo("10\t1"));

            // Cleanup
            Directory.Delete(outputDirectory, true);
        }

        public record DigestionCountTestCase(string DbPath, int MaxIsoforms, bool UseVariableMods, string Name)
        {
            public override string ToString()
            {
                return Name;
            }
        };

        public static IEnumerable<DigestionCountTestCase> GetDigestionCountTestCases()
        {
            // single protein, single peptide
            yield return new DigestionCountTestCase("DatabaseTests//ProteaseModTest.fasta", 1, false, "SingleProteinSinglePeptide_NoMods");
            yield return new DigestionCountTestCase("DatabaseTests//ProteaseModTest.fasta", 1, true, "SingleProteinSinglePeptide_WithMods");
            yield return new DigestionCountTestCase("DatabaseTests//ProteaseModTest.fasta", 128, false, "SingleProteinSinglePeptide_ManyIsoforms_NoMods");
            yield return new DigestionCountTestCase("DatabaseTests//ProteaseModTest.fasta", 128, true, "SingleProteinSinglePeptide_ManyIsoforms_WithMods");

            // single protein, two peptide
            yield return new DigestionCountTestCase("indexEngineTestFasta.fasta", 1, false, "SingleProteinTwoPeptide_NoMods");
            yield return new DigestionCountTestCase("indexEngineTestFasta.fasta", 1, true, "SingleProteinTwoPeptide_WithMods");
            yield return new DigestionCountTestCase("indexEngineTestFasta.fasta", 128, false, "SingleProteinTwoPeptide_ManyIsoforms_NoMods");
            yield return new DigestionCountTestCase("indexEngineTestFasta.fasta", 128, true, "SingleProteinTwoPeptide_ManyIsoforms_WithMods");

            // single protein, many peptides
            yield return new DigestionCountTestCase("DatabaseTests//Q9UHB6.FASTA", 1, false, "SingleProteinManyPeptides_NoMods");
            yield return new DigestionCountTestCase("DatabaseTests//Q9UHB6.FASTA", 1, true, "SingleProteinManyPeptides_WithMods");
            yield return new DigestionCountTestCase("DatabaseTests//Q9UHB6.FASTA", 128, false, "SingleProteinManyPeptides_ManyIsoforms_NoMods");
            yield return new DigestionCountTestCase("DatabaseTests//Q9UHB6.FASTA", 128, true, "SingleProteinManyPeptides_ManyIsoforms_WithMods");

            // many proteins, even more peptides
            yield return new DigestionCountTestCase("TestData//DbForPrunedDb.fasta", 1, false, "ManyProteinsManyPeptides_NoMods");
            yield return new DigestionCountTestCase("TestData//DbForPrunedDb.fasta", 1, true, "ManyProteinsManyPeptides_WithMods");
            yield return new DigestionCountTestCase("TestData//DbForPrunedDb.fasta", 1024, false, "ManyProteinsManyPeptides_ManyIsoforms_NoMods");
            yield return new DigestionCountTestCase("TestData//DbForPrunedDb.fasta", 1024, true, "ManyProteinsManyPeptides_ManyIsoforms_WithMods");
        }

        [Test]
        [TestCaseSource(nameof(GetDigestionCountTestCases))]
        public static void WriteDigestionCountFiles_IsCorrectFromSearchTask(DigestionCountTestCase testCase)
        {
            // Arrange
            string outDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory, "DigestionCountTest");
            if (Directory.Exists(outDirectory)) 
                Directory.Delete(outDirectory, true);

            var variableMods = testCase.UseVariableMods
                ? new List<(string, string)>
                {
                    ("Common Variable", "Oxidation on M"), ("Common Biological", "Acetylation on A"),
                    ("Common Biological", "Acetylation on G"), ("Common Biological", "Acetylation on K"),
                    ("Common Biological", "Acetylation on M"), ("Common Biological", "Acetylation on P"),
                    ("Common Biological", "Acetylation on S"), ("Common Biological", "Acetylation on T"),
                    ("Common Biological", "Acetylation on X"), ("Common Biological", "Carboxylation on D"),
                    ("Common Biological", "Carboxylation on E"), ("Common Biological", "Carboxylation on K"),
                    ("Common Biological", "Crotonylation on K"), ("Common Biological", "Dimethylation on K"),
                    ("Common Biological", "Dimethylation on R"), ("Common Biological", "Formylation on K"),
                    ("Common Biological", "HexNAc on Nxs"), ("Common Biological", "HexNAc on Nxt"),
                    ("Common Biological", "HexNAc on S"), ("Common Biological", "HexNAc on T"),
                    ("Common Biological", "Hydroxylation on K"), ("Common Biological", "Hydroxylation on N"),
                    ("Common Biological", "Hydroxylation on P"), ("Common Biological", "Methylation on K"),
                    ("Common Biological", "Methylation on Q"), ("Common Biological", "Methylation on R"),
                    ("Common Biological", "Phosphorylation on S"), ("Common Biological", "Phosphorylation on T"),
                    ("Common Biological", "Phosphorylation on Y"), ("Common Biological", "Sulfonation on Y"),
                    ("Common Biological", "Trimethylation on K")
                }
                : [];

            string searchTaskId = "test";
            DigestionParams digestionParams = new DigestionParams(maxModificationIsoforms: testCase.MaxIsoforms, maxMissedCleavages: 0, minPeptideLength: 3);
            var db = new List<DbForTask>() { new DbForTask(Path.Combine(TestContext.CurrentContext.TestDirectory, testCase.DbPath), false) };
            var files = new List<string>() { Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "sliced_b6.mzML"), Path.Combine(TestContext.CurrentContext.TestDirectory, "DatabaseTests", "Q9UHB6_Chym_snip.mzML") };
            var tasks = new List<(string, MetaMorpheusTask)>{ (searchTaskId, new SearchTask
            {
                CommonParameters = new CommonParameters(digestionParams: digestionParams, listOfModsVariable: variableMods),
                SearchParameters = new SearchParameters
                {
                    DoParsimony = true,
                    SearchType = SearchType.Classic,
                    SearchTarget = true,
                    DecoyType = DecoyType.None,
                    WriteDigestionProductCountFile = true
                },
            })};

            // convert string modifications to Modification
            object[] parameters = new object[] { "taskId", null, null, null };
            var modConversionMethod = typeof(MetaMorpheusTask).GetMethod("LoadModifications", BindingFlags.NonPublic | BindingFlags.Instance);
            modConversionMethod!.Invoke(tasks.First().Item2, parameters);
            List<Modification> variableModifications = (List<Modification>)parameters[1];

            // Act
            var runner = new EverythingRunnerEngine(tasks, files, db, outDirectory);
            runner.Run();

            // Pull Results from files and calculate from digestion
            var proteins = ProteinDbLoader.LoadProteinFasta(Path.Combine(TestContext.CurrentContext.TestDirectory, testCase.DbPath), true, DecoyType.None, false, out var errors);
            var digestionResults = proteins.SelectMany(p => p.Digest(digestionParams, [], variableModifications))
                .GroupBy(p => (p.Parent.Accession, p.BaseSequence))
                .ToDictionary(p => p.Key, p => p.ToArray());
            var digestionHistResults = digestionResults.GroupBy(p => p.Value.Length)
                .ToDictionary(p => p.Key, p => p.Count());
            var byProteinLines = File.ReadAllLines(Path.Combine(outDirectory, searchTaskId, "DigestionCountsByProteins.tsv"));
            var histogramLines = File.ReadAllLines(Path.Combine(outDirectory, searchTaskId, "DigestionCountHistogram.tsv"));

            // Assert
            Assert.That(byProteinLines.Length, Is.EqualTo(digestionResults.Count + 1));
            for (int i = 1; i < byProteinLines.Length; i++)
            {
                var split = byProteinLines[i].Split('\t');
                Assert.That(split.Length, Is.EqualTo(3));

                var writtenAccession = split[0];
                var writtenSequence = split[1];
                var writtenCount = int.Parse(split[2]);

                Assert.That(writtenCount, Is.EqualTo(digestionResults[(writtenAccession, writtenSequence)].Length));
            }

            Assert.That(histogramLines.Length, Is.EqualTo(digestionHistResults.Count + 1));
            for (int i = 1; i < histogramLines.Length; i++)
            {
                var split = histogramLines[i].Split('\t');
                Assert.That(split.Length, Is.EqualTo(2));

                var writtenDigestionCount = int.Parse(split[0]);
                var writtenProteinCount = int.Parse(split[1]);

                Assert.That(writtenProteinCount, Is.EqualTo(digestionHistResults[writtenDigestionCount]));
            }

            // Cleanup
            Directory.Delete(outDirectory, true);
        }
        [Test]
        public static void WriteDigestionCountFiles_DoesNotIncludeDecoys_WhenNotIntended()
        {
            // Arrange
            var task = new PostSearchAnalysisTask();
            var outputDirectory = Path.Combine(TestContext.CurrentContext.WorkDirectory, "DigestionCountTest");
            if (Directory.Exists(outputDirectory))
                Directory.Delete(outputDirectory, true);
            Directory.CreateDirectory(outputDirectory);
            var parameters = new PostSearchAnalysisParameters
            {
                OutputFolder = outputDirectory,
                SearchTaskId = "TestTask",
                SearchParameters = new SearchParameters
                {
                    WriteDecoys = false
                }
            };

            task.GetType().GetProperty("Parameters").SetValue(task, parameters);
            var digestionCountDictionary = new Dictionary<(string Accession, string BaseSeqeunce), int>
            {
                { ("DECOY_Protein1", "SEQUENCE1"), 5 },
                { ("Protein2", "SEQUENCE2"), 10 }
            };
            task.GetType().GetProperty("DigestionCountDictionary", BindingFlags.NonPublic | BindingFlags.Instance).SetValue(task, digestionCountDictionary);

            // Act
            var method = task.GetType().GetMethod("WriteDigestionCountByProtein", BindingFlags.NonPublic | BindingFlags.Instance);
            method!.Invoke(task, null);

            // Assert
            var expectedFilePath = Path.Combine(parameters.OutputFolder, "DigestionCountsByProteins.tsv");
            Assert.That(File.Exists(expectedFilePath), Is.True);

            var lines = File.ReadAllLines(expectedFilePath);
            Assert.That(lines.Length, Is.EqualTo(2));
            Assert.That(lines[0], Is.EqualTo("Protein Accession\tPrimary Sequence\tDigestion Products"));
            Assert.That(lines[1], Is.EqualTo("Protein2\tSEQUENCE2\t10"));

            // Cleanup
            Directory.Delete(parameters.OutputFolder, true);
        }

        [Test]
        public static void WriteDigestionCountFiles_IncludesDecoys_WhenIntended()
        {
            // Arrange
            var task = new PostSearchAnalysisTask();
            var outputDirectory = Path.Combine(TestContext.CurrentContext.WorkDirectory, "DigestionCountTest");
            if (Directory.Exists(outputDirectory))
                Directory.Delete(outputDirectory, true);
            Directory.CreateDirectory(outputDirectory);
            var parameters = new PostSearchAnalysisParameters
            {
                OutputFolder = outputDirectory,
                SearchTaskId = "TestTask",
                SearchParameters = new SearchParameters
                {
                    WriteDecoys = true
                }
            };

            task.GetType().GetProperty("Parameters").SetValue(task, parameters);
            var digestionCountDictionary = new Dictionary<(string Accession, string BaseSeqeunce), int>
            {
                { ("DECOY_Protein1", "SEQUENCE1"), 5 },
                { ("Protein2", "SEQUENCE2"), 10 }
            };
            task.GetType().GetProperty("DigestionCountDictionary", BindingFlags.NonPublic | BindingFlags.Instance).SetValue(task, digestionCountDictionary);

            // Act
            var method = task.GetType().GetMethod("WriteDigestionCountByProtein", BindingFlags.NonPublic | BindingFlags.Instance);
            method!.Invoke(task, null);

            // Assert
            var expectedFilePath = Path.Combine(parameters.OutputFolder, "DigestionCountsByProteins.tsv");
            Assert.That(File.Exists(expectedFilePath), Is.True);

            var lines = File.ReadAllLines(expectedFilePath);
            Assert.That(lines.Length, Is.EqualTo(3));
            Assert.That(lines[0], Is.EqualTo("Protein Accession\tPrimary Sequence\tDigestion Products"));
            Assert.That(lines[1], Is.EqualTo("DECOY_Protein1\tSEQUENCE1\t5"));
            Assert.That(lines[2], Is.EqualTo("Protein2\tSEQUENCE2\t10"));

            // Cleanup
            Directory.Delete(parameters.OutputFolder, true);
        }

        /// <summary>
        /// A resolved sequence does not imply a resolved mass. Two best matches whose modifications
        /// share an IdWithMotif but not a mass stringify to one FullSequence, so the PSM looks
        /// unambiguous to every check FilteredPsms.Filter makes, while its mass stays null.
        /// </summary>
        [Test]
        public static void ModMassCollisionLeavesMassUnresolvedButPassesTheQuantFilter()
        {
            CommonParameters commonParameters = new();
            var (light, heavy) = TwoPeptidesSharingAFullSequence();

            Assert.That(heavy.FullSequence, Is.EqualTo(light.FullSequence));
            Assert.That(heavy.MonoisotopicMass, Is.Not.EqualTo(light.MonoisotopicMass).Within(1e-9));

            SpectralMatch psm = new PeptideSpectralMatch(light, 0, 10, 0,
                NullMassTestScan("fake.mzML", commonParameters, 1), commonParameters, new List<MatchedFragmentIon>());
            psm.AddOrReplace(heavy, 10, 0, reportAllAmbiguity: true, new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();
            psm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);

            Assert.That(psm.BaseSequence, Is.Not.Null.And.Not.Empty);
            Assert.That(psm.FullSequence, Is.Not.Null.And.Not.Empty);
            Assert.That(psm.BioPolymerWithSetModsMonoisotopicMass, Is.Null);

            var survivors = FilteredPsms.Filter(new List<SpectralMatch> { psm }, commonParameters,
                includeDecoys: false, includeContaminants: true, includeAmbiguous: false,
                includeAmbiguousMods: false, includeHighQValuePsms: false);

            Assert.That(survivors.Count(), Is.EqualTo(1));
        }

        /// <summary>
        /// Residue.ResidueMonoisotopicMass is double.NaN for B, X and Z. NaN fails the tolerance
        /// comparison in PsmTsvWriter.Resolve, so even a single unambiguous match resolves to a null mass.
        /// </summary>
        [Test]
        public static void AmbiguousResidueLeavesMassUnresolved()
        {
            CommonParameters commonParameters = new();
            var protein = new Protein("PEPTXDEK", "ACC_X");
            var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);
            var peptide = (PeptideWithSetModifications)protein
                .Digest(digestionParams, new List<Modification>(), new List<Modification>()).First();

            Assert.That(double.IsNaN(peptide.MonoisotopicMass), Is.True);

            SpectralMatch psm = new PeptideSpectralMatch(peptide, 0, 10, 0,
                NullMassTestScan("fake.mzML", commonParameters, 1), commonParameters, new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();

            Assert.That(psm.BestMatchingBioPolymersWithSetMods.Count(), Is.EqualTo(1));
            Assert.That(psm.FullSequence, Is.Not.Null.And.Not.Empty);
            Assert.That(psm.BioPolymerWithSetModsMonoisotopicMass, Is.Null);
        }

        /// <summary>
        /// RemovePsmsWithoutResolvedMass is public API and was previously reachable only through
        /// QuantificationAnalysis by reflection. Both halves of its contract are asserted here: the
        /// null-mass PSM goes, the resolved one stays, and the return value is the number dropped.
        /// </summary>
        [Test]
        public static void RemovePsmsWithoutResolvedMass_DropsOnlyTheMasslessOnes()
        {
            CommonParameters commonParameters = new();

            var protein = new Protein("PEPTIDEKPEPTIDER", "ACC_DIRECT");
            var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);
            var resolved = (PeptideWithSetModifications)protein
                .Digest(digestionParams, new List<Modification>(), new List<Modification>())
                .First(p => p.BaseSequence == "PEPTIDER");

            SpectralMatch withMass = new PeptideSpectralMatch(resolved, 0, 10, 0,
                NullMassTestScan("fake.mzML", commonParameters, 1), commonParameters, new List<MatchedFragmentIon>());
            withMass.ResolveAllAmbiguities();
            withMass.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);

            var (light, heavy) = TwoPeptidesSharingAFullSequence();
            SpectralMatch withoutMass = new PeptideSpectralMatch(light, 0, 10, 1,
                NullMassTestScan("fake.mzML", commonParameters, 2), commonParameters, new List<MatchedFragmentIon>());
            withoutMass.AddOrReplace(heavy, 10, 0, reportAllAmbiguity: true, new List<MatchedFragmentIon>());
            withoutMass.ResolveAllAmbiguities();
            withoutMass.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);

            Assert.That(withMass.BioPolymerWithSetModsMonoisotopicMass, Is.Not.Null);
            Assert.That(withoutMass.BioPolymerWithSetModsMonoisotopicMass, Is.Null);

            var filtered = FilteredPsms.Filter(new List<SpectralMatch> { withMass, withoutMass }, commonParameters,
                includeDecoys: false, includeContaminants: true, includeAmbiguous: false,
                includeAmbiguousMods: false, includeHighQValuePsms: false);
            Assert.That(filtered.Count(), Is.EqualTo(2), "both PSMs must survive sequence filtering, or this proves nothing");

            int dropped = filtered.RemovePsmsWithoutResolvedMass();

            Assert.Multiple(() =>
            {
                Assert.That(dropped, Is.EqualTo(1));
                Assert.That(filtered.Count(), Is.EqualTo(1));
                Assert.That(filtered.Single(), Is.SameAs(withMass), "the PSM that has a mass must be the one kept");
            });
        }

        /// <summary>
        /// The other half of the guard's stated behaviour: a run where every mass resolves drops
        /// nothing and emits no warning. Every other new test feeds at least one null-mass PSM, so an
        /// inverted guard, or one returning a nonzero count when it removed nothing, would pass them all.
        /// </summary>
        [Test]
        public static void RemovePsmsWithoutResolvedMass_KeepsEverythingWhenAllMassesResolve()
        {
            CommonParameters commonParameters = new();

            var protein = new Protein("PEPTIDEKPEPTIDER", "ACC_ALLGOOD");
            var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);
            var peptides = protein.Digest(digestionParams, new List<Modification>(), new List<Modification>())
                .Cast<PeptideWithSetModifications>().ToList();

            var psms = new List<SpectralMatch>();
            int scan = 1;
            foreach (var peptide in peptides)
            {
                SpectralMatch psm = new PeptideSpectralMatch(peptide, 0, 10, scan - 1,
                    NullMassTestScan("fake.mzML", commonParameters, scan++), commonParameters, new List<MatchedFragmentIon>());
                psm.ResolveAllAmbiguities();
                psm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);
                Assert.That(psm.BioPolymerWithSetModsMonoisotopicMass, Is.Not.Null);
                psms.Add(psm);
            }

            var filtered = FilteredPsms.Filter(psms, commonParameters,
                includeDecoys: false, includeContaminants: true, includeAmbiguous: false,
                includeAmbiguousMods: false, includeHighQValuePsms: false);
            int before = filtered.Count();

            int dropped = filtered.RemovePsmsWithoutResolvedMass();

            Assert.Multiple(() =>
            {
                Assert.That(dropped, Is.Zero, "nothing should be dropped when every mass resolved");
                Assert.That(filtered.Count(), Is.EqualTo(before));
            });
        }

        /// <summary>
        /// One PSM without a resolvable mass used to throw out of QuantificationAnalysis, which
        /// EngineCrashed turns into a Quantification_crash.txt and a null FlashLfqResults -- losing
        /// quantification for the whole run. It should cost only the offending PSM, plus a warning.
        /// </summary>
        [Test]
        public static void QuantificationSkipsPsmsWithUnresolvedMass()
        {
            CommonParameters commonParameters = new();
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "NullMassQuant");
            if (Directory.Exists(outputFolder))
            {
                Directory.Delete(outputFolder, true);
            }
            Directory.CreateDirectory(outputFolder);

            string mzmlPath = Path.Combine(outputFolder, "fake.mzML");
            var protein = new Protein("PEPTIDEKPEPTIDERPEPTIDEK", "ACC_QUANT");
            var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);
            var digestionProducts = protein.Digest(digestionParams, new List<Modification>(), new List<Modification>())
                .Cast<PeptideWithSetModifications>().ToList();

            SpectralMatch quantifiablePsm = new PeptideSpectralMatch(
                digestionProducts.First(p => p.BaseSequence == "PEPTIDER"), 0, 10, 0,
                NullMassTestScan(mzmlPath, commonParameters, 1), commonParameters, new List<MatchedFragmentIon>());
            quantifiablePsm.ResolveAllAmbiguities();
            quantifiablePsm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);
            quantifiablePsm.PeptideFdrInfo = new FdrInfo { QValue = 0, QValueNotch = 0, PEP = 0, PEP_QValue = 0 }; // passes at the peptide level too: FlashLFQ reports only peptides that do

            var (light, heavy) = TwoPeptidesSharingAFullSequence();
            SpectralMatch masslessPsm = new PeptideSpectralMatch(light, 0, 10, 1,
                NullMassTestScan(mzmlPath, commonParameters, 2), commonParameters, new List<MatchedFragmentIon>());
            masslessPsm.AddOrReplace(heavy, 10, 0, reportAllAmbiguity: true, new List<MatchedFragmentIon>());
            masslessPsm.ResolveAllAmbiguities();
            masslessPsm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);

            Assert.That(quantifiablePsm.BioPolymerWithSetModsMonoisotopicMass, Is.Not.Null);
            Assert.That(masslessPsm.BioPolymerWithSetModsMonoisotopicMass, Is.Null);

            // The MS1 signal has to correspond to the surviving identification, or FlashLFQ finds
            // nothing and every intensity comes back zero -- which would let this test pass while
            // proving only that an Identification was constructed.
            WriteMs1FixtureFor(mzmlPath, "PEPTIDER");

            List<string> warnings = new();
            void Handler(object sender, StringEventArgs e) => warnings.Add(e.S);
            MetaMorpheusTask.WarnHandler += Handler;

            try
            {
                PostSearchAnalysisParameters parameters = new()
                {
                    SearchParameters = new SearchParameters
                    {
                        DoLabelFreeQuantification = true,
                        DoMultiplexQuantification = false,
                        MatchBetweenRuns = false,
                        Normalize = false,
                    },
                    OutputFolder = outputFolder,
                    IndividualResultsOutputFolder = outputFolder,
                    SearchTaskId = "TestTask",
                    AllSpectralMatches = new List<SpectralMatch> { quantifiablePsm, masslessPsm },
                    CurrentRawFileList = new List<string> { mzmlPath },
                    MyFileManager = new MyFileManager(true),
                    FixedModifications = new List<Modification>(),
                    VariableModifications = new List<Modification>(),
                    ListOfDigestionParams = new HashSet<IDigestionParams> { digestionParams },
                    DatabaseFilenameList = new List<DbForTask>(),
                    FileSettingsList = new FileSpecificParameters[] { null },
                };

                PostSearchAnalysisTask task = new()
                {
                    Parameters = parameters,
                    CommonParameters = commonParameters,
                    FileSpecificParameters = new List<(string, CommonParameters)> { (mzmlPath, commonParameters) },
                };

                typeof(PostSearchAnalysisTask)
                    .GetMethod("QuantificationAnalysis", BindingFlags.NonPublic | BindingFlags.Instance)!
                    .Invoke(task, null);

                Assert.That(File.Exists(Path.Combine(outputFolder, "Quantification_crash.txt")), Is.False);
                // The count, not just the tail of the message: exactly one PSM lacked a mass, and a
                // method that dropped the wrong number would still match on the sentence alone.
                Assert.That(warnings.Any(w => w.Contains("1 PSM(s) were excluded from quantification")), Is.True);
                Assert.That(parameters.FlashLfqResults, Is.Not.Null);
                Assert.That(parameters.FlashLfqResults.PeptideModifiedSequences.Count, Is.EqualTo(1));

                // ...and that the survivor was actually quantified, rather than merely counted. Without
                // a matching MS1 peak this is zero while every other assertion above still passes.
                var survivor = parameters.FlashLfqResults.PeptideModifiedSequences.Single().Value;
                var quantFile = parameters.FlashLfqResults.SpectraFiles.Single();
                Assert.That(survivor.GetIntensity(quantFile), Is.GreaterThan(0),
                    "the surviving PSM must be quantified, not just present in the results");
            }
            finally
            {
                MetaMorpheusTask.WarnHandler -= Handler;
                Directory.Delete(outputFolder, true);
            }
        }

        /// <summary>
        /// DigestionAgentNameTests pins what the extension method returns, but nothing there observes the
        /// Identification that FlashLFQ actually receives -- so every one of those tests still passes if
        /// the digestionAgentName argument is dropped at this call site. That failure is silent rather
        /// than loud: FlashLfqEngine reads a null name as "agent unknown" rather than as a conflict, so
        /// the match-between-runs restriction switches itself off and quantification still completes.
        ///
        /// The search here is deliberately non-specific, so the assertion also fails if the call site is
        /// changed to read DigestionAgent directly -- every identification would then report "singleN",
        /// which is the collapse the extension method exists to prevent, expressed at the point where it
        /// reaches FlashLFQ.
        /// </summary>
        [Test]
        public static void QuantificationTellsFlashLfqWhichEnzymeDigestedEachIdentification()
        {
            // The name reaches FlashLFQ from the file's search settings -- SpectralMatch copies
            // CommonParameters.DigestionParams -- not from the peptide's own digestion, so the enzyme
            // has to be configured here to be the one under test.
            var digestionParams = new DigestionParams(protease: "Glu-C", maxMissedCleavages: 25,
                minPeptideLength: 1, searchModeType: CleavageSpecificity.None,
                fragmentationTerminus: FragmentationTerminus.N);
            CommonParameters commonParameters = new(digestionParams: digestionParams);
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "DigestionAgentQuant");
            if (Directory.Exists(outputFolder))
            {
                Directory.Delete(outputFolder, true);
            }
            Directory.CreateDirectory(outputFolder);

            string mzmlPath = Path.Combine(outputFolder, "fake.mzML");
            var protein = new Protein("PEPTIDEKPEPTIDERPEPTIDEK", "ACC_AGENT");

            // A fully non-specific search: singleN does the digesting, while SpecificProtease keeps the
            // enzyme that actually prepared the sample -- which is the one that bounds what the file can
            // contain, and therefore the one FlashLFQ has to compare.
            Assert.That(digestionParams.DigestionAgent.Name, Is.EqualTo("singleN"),
                "premise: the enzyme is not what digests here, so reading DigestionAgent would lose it");

            var peptide = protein.Digest(digestionParams, new List<Modification>(), new List<Modification>())
                .Cast<PeptideWithSetModifications>().First(p => p.BaseSequence == "PEPTIDEK");

            SpectralMatch psm = new PeptideSpectralMatch(peptide, 0, 10, 0,
                NullMassTestScan(mzmlPath, commonParameters, 1), commonParameters, new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();
            psm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);
            psm.PeptideFdrInfo = new FdrInfo { QValue = 0, QValueNotch = 0, PEP = 0, PEP_QValue = 0 }; // passes at the peptide level too: FlashLFQ reports only peptides that do

            // Without a matching MS1 peak FlashLFQ builds no ChromatographicPeak at all, and the
            // assertions below would pass over an empty sequence.
            WriteMs1FixtureFor(mzmlPath, "PEPTIDEK");

            try
            {
                PostSearchAnalysisParameters parameters = new()
                {
                    SearchParameters = new SearchParameters
                    {
                        DoLabelFreeQuantification = true,
                        DoMultiplexQuantification = false,
                        MatchBetweenRuns = false,
                        Normalize = false,
                    },
                    OutputFolder = outputFolder,
                    IndividualResultsOutputFolder = outputFolder,
                    SearchTaskId = "TestTask",
                    AllSpectralMatches = new List<SpectralMatch> { psm },
                    CurrentRawFileList = new List<string> { mzmlPath },
                    MyFileManager = new MyFileManager(true),
                    FixedModifications = new List<Modification>(),
                    VariableModifications = new List<Modification>(),
                    ListOfDigestionParams = new HashSet<IDigestionParams> { digestionParams },
                    DatabaseFilenameList = new List<DbForTask>(),
                    FileSettingsList = new FileSpecificParameters[] { null },
                };

                PostSearchAnalysisTask task = new()
                {
                    Parameters = parameters,
                    CommonParameters = commonParameters,
                    FileSpecificParameters = new List<(string, CommonParameters)> { (mzmlPath, commonParameters) },
                };

                typeof(PostSearchAnalysisTask)
                    .GetMethod("QuantificationAnalysis", BindingFlags.NonPublic | BindingFlags.Instance)!
                    .Invoke(task, null);

                Assert.That(parameters.FlashLfqResults, Is.Not.Null);

                var agentNames = parameters.FlashLfqResults.Peaks.Values
                    .SelectMany(peaks => peaks)
                    .SelectMany(peak => peak.Identifications)
                    .Select(id => id.DigestionAgentName)
                    .ToList();

                Assert.That(agentNames, Is.Not.Empty,
                    "no identification reached FlashLFQ, so the name assertion below would be vacuous");
                Assert.That(agentNames.Distinct(), Is.EquivalentTo(new[] { "Glu-C" }),
                    "FlashLFQ compares this name to decide whether match-between-runs may transfer a peptide "
                    + "into another file: null disables the restriction, and \"singleN\" makes every protease "
                    + "look alike, which is the same thing one step later");
            }
            finally
            {
                Directory.Delete(outputFolder, true);
            }
        }

        /// <summary>
        /// The SILAC path rebuilds the quantification list after the first guard has already run:
        /// SetSilacFilteredPsms replaces it wholesale with clones synthesised from labeled base
        /// sequences, so a PSM whose mass resolved before the block can be replaced by one whose mass
        /// does not. The label residue here has no defined mass -- the same NaN route as B, X and Z --
        /// which is the state PostSearchAnalysisTask sees whenever the label residues were never added
        /// to Residue's process-wide table, since it is SearchTask, not this task, that adds them.
        /// Without the second guard that clone reaches BioPolymerWithSetModsMonoisotopicMass.Value and
        /// takes quantification for the whole run down with it.
        /// </summary>
        [Test]
        public static void SilacQuantificationSkipsLabeledPsmsWithUnresolvedMass()
        {
            // 'X' is one of GlobalVariables.InvalidAminoAcids, so SilacConversions.UpdateAminoAcidLabel
            // never assigns it and nothing in the suite registers a mass for it. The label residue is
            // therefore massless no matter what other tests have added to Residue's static table, which
            // keeps this test independent of run order.
            const char masslessLabelResidue = 'X';
            Assert.That(double.IsNaN(Proteomics.AminoAcidPolymer.Residue.ResidueMonoisotopicMass[masslessLabelResidue]), Is.True,
                "the label residue must have no defined mass, or the labeled clone would resolve and this test would prove nothing");

            CommonParameters commonParameters = new();
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "SilacNullMassQuant");
            if (Directory.Exists(outputFolder))
            {
                Directory.Delete(outputFolder, true);
            }
            Directory.CreateDirectory(outputFolder);

            string mzmlPath = Path.Combine(outputFolder, "fake.mzML");
            var protein = new Protein("PEPTIDEKPEPTIDER", "ACC_SILAC");

            // GeneratehUnlabeledProteinsForSilac is what puts the light form into the SILAC list
            // alongside the labeled clone, so the run has something left to quantify once the clone is
            // dropped -- which is the behaviour under test, not merely that nothing threw.
            var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1,
                generateUnlabeledProteinsForSilac: true);
            var digestionProducts = protein.Digest(digestionParams, new List<Modification>(), new List<Modification>())
                .Cast<PeptideWithSetModifications>().ToList();

            // PEPTIDEK carries the labeled residue, so it gets a labeled clone. PEPTIDER does not, so
            // SILAC leaves it as the light form only: one PSM must be dropped, not both.
            SpectralMatch lysinePsm = ResolvedPsm(digestionProducts.First(p => p.BaseSequence == "PEPTIDEK"),
                mzmlPath, commonParameters, 1);
            SpectralMatch argininePsm = ResolvedPsm(digestionProducts.First(p => p.BaseSequence == "PEPTIDER"),
                mzmlPath, commonParameters, 2);

            // Both masses resolve, so the guard ahead of the SILAC block has nothing to do and only the
            // second guard can account for what this test observes.
            Assert.That(lysinePsm.BioPolymerWithSetModsMonoisotopicMass, Is.Not.Null);
            Assert.That(argininePsm.BioPolymerWithSetModsMonoisotopicMass, Is.Not.Null);

            WriteMs1FixtureFor(mzmlPath, "PEPTIDEK", "PEPTIDER");

            List<string> warnings = new();
            void Handler(object sender, StringEventArgs e) => warnings.Add(e.S);
            MetaMorpheusTask.WarnHandler += Handler;

            try
            {
                PostSearchAnalysisParameters parameters = new()
                {
                    SearchParameters = new SearchParameters
                    {
                        DoLabelFreeQuantification = true,
                        DoMultiplexQuantification = false,
                        MatchBetweenRuns = false,
                        Normalize = false,
                        SilacLabels = new List<SilacLabel>
                        {
                            new SilacLabel('K', masslessLabelResidue, "C{13}6", 6.020129)
                        },
                    },
                    OutputFolder = outputFolder,
                    IndividualResultsOutputFolder = outputFolder,
                    SearchTaskId = "TestTask",
                    AllSpectralMatches = new List<SpectralMatch> { lysinePsm, argininePsm },
                    CurrentRawFileList = new List<string> { mzmlPath },
                    MyFileManager = new MyFileManager(true),
                    FixedModifications = new List<Modification>(),
                    VariableModifications = new List<Modification>(),
                    ListOfDigestionParams = new HashSet<IDigestionParams> { digestionParams },
                    DatabaseFilenameList = new List<DbForTask>(),
                    FileSettingsList = new FileSpecificParameters[] { null },
                };

                PostSearchAnalysisTask task = new()
                {
                    Parameters = parameters,
                    CommonParameters = commonParameters,
                    FileSpecificParameters = new List<(string, CommonParameters)> { (mzmlPath, commonParameters) },
                };

                typeof(PostSearchAnalysisTask)
                    .GetMethod("QuantificationAnalysis", BindingFlags.NonPublic | BindingFlags.Instance)!
                    .Invoke(task, null);

                Assert.Multiple(() =>
                {
                    Assert.That(File.Exists(Path.Combine(outputFolder, "Quantification_crash.txt")), Is.False,
                        "the labeled clone must not take the whole quantification down with it");

                    // The SILAC message, and the count in it: exactly one clone lacked a mass.
                    Assert.That(warnings.Any(w => w.Contains("1 SILAC PSM(s) were excluded from quantification")), Is.True);

                    // ...and not the message from the guard ahead of the SILAC block, which had nothing
                    // to drop. Asserting on the shared tail alone would let either guard satisfy this.
                    Assert.That(warnings.Any(w => w.Contains("PSM(s) were excluded") && !w.Contains("SILAC")), Is.False,
                        "the first guard saw two resolved masses and must not have dropped anything");

                    Assert.That(parameters.FlashLfqResults, Is.Not.Null);
                });

                // The labeled sequence is gone and both light forms are still quantified: dropping one
                // clone cost that clone, not the run.
                var quantifiedSequences = parameters.FlashLfqResults.PeptideModifiedSequences.Keys.ToList();
                Assert.Multiple(() =>
                {
                    Assert.That(quantifiedSequences, Does.Not.Contain("PEPTIDE" + masslessLabelResidue));
                    Assert.That(quantifiedSequences, Does.Contain("PEPTIDEK"));
                    Assert.That(quantifiedSequences, Does.Contain("PEPTIDER"));
                });

                // Present in the results is not the same as measured. Without a matching MS1 envelope
                // every intensity is zero while every assertion above still passes.
                foreach (string sequence in new[] { "PEPTIDEK", "PEPTIDER" })
                {
                    var peptide = parameters.FlashLfqResults.PeptideModifiedSequences[sequence];
                    Assert.That(parameters.FlashLfqResults.SpectraFiles.Any(f => peptide.GetIntensity(f) > 0), Is.True,
                        sequence + " survived the guard but was never quantified");
                }
            }
            finally
            {
                MetaMorpheusTask.WarnHandler -= Handler;
                Directory.Delete(outputFolder, true);
            }
        }

        /// <summary>
        /// A PSM on a single unambiguous peptide, resolved and given passing FDR values, so it reaches
        /// quantification with a mass.
        /// </summary>
        private static SpectralMatch ResolvedPsm(PeptideWithSetModifications peptide, string mzmlPath,
            CommonParameters commonParameters, int scanNumber)
        {
            SpectralMatch psm = new PeptideSpectralMatch(peptide, 0, 10, scanNumber - 1,
                NullMassTestScan(mzmlPath, commonParameters, scanNumber), commonParameters, new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();
            psm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);
            return psm;
        }

        /// <summary>
        /// The individual-file PSM and peptide tables re-run FDR on each file's spectral matches, on
        /// purpose: they show what that file would give searched alone. That pass must not leave its
        /// per-file q-values on the shared spectral matches, because the stages after it (per-file
        /// mzID and pepXML, the per-file protein groups, the pruned database, the spectral library,
        /// the variant tables) read FdrInfo and must see the whole-search FDR. So every output written
        /// after the individual tables must be the same whether or not WriteIndividualFiles is on.
        ///
        /// The two spectra files are copies of each other, and QvalueThresholdOverride selects the
        /// (D+1)/T q-value: per file it is (D+1)/T, over both files (2D+1)/2T, so the per-file and
        /// whole-search q-values of the same spectrum really differ and an overwrite is visible.
        /// </summary>
        [Test]
        public static void IndividualFileResultsDoNotChangeTheWholeSearchFdr()
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "IndividualFileResultsKeepWholeSearchFdr");
            if (Directory.Exists(root))
                Directory.Delete(root, true);

            string individual = RunTwoFileSearch(Path.Combine(root, "individual"), writeIndividualFiles: true);
            string noIndividual = RunTwoFileSearch(Path.Combine(root, "noIndividual"), writeIndividualFiles: false);
            string individualFolder = Path.Combine(individual, "Individual File Results");

            // mzID is written per file in both runs, after the individual tables, from psm.FdrInfo.
            foreach (string rawFile in new[] { "TaGe_SA_A549_3_snip", "TaGe_SA_A549_3_snip_2" })
            {
                string withTables = File.ReadAllText(Path.Combine(individualFolder, rawFile + ".mzID"));
                string withoutTables = File.ReadAllText(Path.Combine(noIndividual, "Individual File Results", rawFile + ".mzID"));
                Assert.That(withTables, Is.EqualTo(withoutTables),
                    $"{rawFile}.mzID must carry the whole-search FDR whether or not the individual tables were written");
            }

            // Both pruned databases (with all mods, and proteinPruned) are chosen from confident PSMs.
            foreach (string pruned in new[] { "TaGe_SA_A549_3_snippruned.xml", "TaGe_SA_A549_3_snipproteinPruned.xml" })
            {
                Assert.That(File.ReadAllText(Path.Combine(individual, pruned)), Is.EqualTo(File.ReadAllText(Path.Combine(noIndividual, pruned))),
                    $"{pruned} must be chosen with the whole-search FDR");
            }

            // The individual tables themselves keep their own, per-file q-values.
            var wholeSearchQ = QValuesByScan(Path.Combine(individual, "AllPSMs.psmtsv"));
            var perFileQ = QValuesByScan(Path.Combine(individualFolder, "TaGe_SA_A549_3_snip_PSMs.psmtsv"));
            Assert.That(perFileQ.Keys.Count(wholeSearchQ.ContainsKey), Is.GreaterThan(0));
            Assert.That(perFileQ.Count(kv => wholeSearchQ.TryGetValue(kv.Key, out double q) && q != kv.Value), Is.GreaterThan(0),
                "the individual PSM table must report per-file q-values, not the whole-search ones");

            Directory.Delete(root, true);
        }

        private static string RunTwoFileSearch(string outputFolder, bool writeIndividualFiles)
        {
            string testDirectory = TestContext.CurrentContext.TestDirectory;
            var task = Nett.Toml.ReadFile<SearchTask>(Path.Combine(testDirectory, @"TestData\Task1-SearchTaskconfig.toml"), MetaMorpheusTask.tomlConfig);
            task.CommonParameters.QValueCutoffForPepCalculation = 0.01;
            task.SearchParameters.WriteIndividualFiles = writeIndividualFiles;
            task.SearchParameters.WriteMzId = true;
            task.SearchParameters.WritePrunedDatabase = true;
            var spectraFiles = new List<string>
            {
                Path.Combine(testDirectory, @"TestData\TaGe_SA_A549_3_snip.mzML"),
                Path.Combine(testDirectory, @"TestData\TaGe_SA_A549_3_snip_2.mzML")
            };
            var databases = new List<DbForTask> { new DbForTask(Path.Combine(testDirectory, @"TestData\TaGe_SA_A549_3_snip.fasta"), false) };

            var qValueOverride = typeof(EngineLayer.FdrAnalysis.FdrAnalysisEngine).GetProperty("QvalueThresholdOverride");
            lock (EverythingRunnerEngineTestCase.myLock)
            {
                try
                {
                    qValueOverride.SetValue(null, true);
                    new EverythingRunnerEngine(new List<(string, MetaMorpheusTask)> { ("search", task) }, spectraFiles, databases, outputFolder).Run();
                }
                finally
                {
                    qValueOverride.SetValue(null, false);
                }
            }
            return Path.Combine(outputFolder, "search");
        }

        private static Dictionary<(string File, string Scan), double> QValuesByScan(string psmtsv)
        {
            string[] lines = File.ReadAllLines(psmtsv);
            var header = lines[0].Split('\t').ToList();
            int file = header.IndexOf("File Name"), scan = header.IndexOf("Scan Number"), qValue = header.IndexOf("QValue");
            Assert.That(new[] { file, scan, qValue }, Has.None.EqualTo(-1), $"unexpected header in {psmtsv}");
            return lines.Skip(1)
                .Select(line => line.Split('\t'))
                .GroupBy(cells => (cells[file], cells[scan]))
                .ToDictionary(g => g.Key, g => double.Parse(g.First()[qValue], System.Globalization.CultureInfo.InvariantCulture));
        }

        /// <summary>
        /// The variant tables re-run FDR on the variant matches alone, on purpose: VariantPSMs.psmtsv and
        /// VariantPeptides.psmtsv report the variant subset's own q-values. That pass must not leave them on the
        /// shared spectral matches either. With AddTruncations the search runs the truncation search on those matches, whose
        /// parent filter reads their FdrInfo (PEP q-value, else notch q-value, at most 0.10). When one of the variant
        /// matches has a PEP above 0, the variant pass recomputes the PEP q-values, and a subset of N variant targets
        /// with no decoys gets (0 + 1) / N. So with fewer than ten variant peptides every one of them failed that
        /// filter, however confident it was in the whole search.
        ///
        /// Six peptides the TaGe_SA_A549_3_snip search identifies are made variant peptides (see
        /// <see cref="WriteDatabaseWithVariantPeptides"/>); LLEGEESR is the one with a PEP above 0. The whole-search
        /// FDR state of every match is recorded when WriteVariantResults starts (its status message) and compared
        /// with the matches SearchTask hands on.
        /// </summary>
        [Test]
        public static void VariantResultsDoNotChangeTheWholeSearchFdr()
        {
            string testDirectory = TestContext.CurrentContext.TestDirectory;
            string root = Path.Combine(testDirectory, "VariantResultsKeepWholeSearchFdr");
            if (Directory.Exists(root))
                Directory.Delete(root, true);
            Directory.CreateDirectory(root);

            string[] variantPeptides = { "EAEYEESVAK", "EWYQETHEK", "YEDQELTGK", "EHTAYYIK", "ALYEAGER", "LLEGEESR" };
            string database = WriteDatabaseWithVariantPeptides(Path.Combine(testDirectory, @"TestData\TaGe_SA_A549_3_snip.fasta"),
                variantPeptides, Path.Combine(root, "TaGe_SA_A549_3_snip_variants.xml"));

            var task = Nett.Toml.ReadFile<SearchTask>(Path.Combine(testDirectory, @"TestData\Task1-SearchTaskconfig.toml"), MetaMorpheusTask.tomlConfig);
            task.CommonParameters.QValueCutoffForPepCalculation = 0.01;
            double parentThreshold = SearchTask.TruncationParentQValueThreshold;

            Dictionary<SpectralMatch, string> wholeSearchFdr = null;
            List<SpectralMatch> handedOnMatches = null;
            List<string> parentsInWholeSearch = null;
            EventHandler<StringEventArgs> recordWholeSearchFdr = (sender, e) =>
            {
                if (e.S == "Writing variant peptide results..." && sender is PostSearchAnalysisTask postSearch)
                {
                    var matches = postSearch.Parameters.AllSpectralMatches.Where(m => m != null).ToList();
                    wholeSearchFdr = matches.ToDictionary(m => m, FdrState);
                    handedOnMatches = matches; // the objects the truncation search reads once post-search returns
                    parentsInWholeSearch = VariantParents(matches, parentThreshold);
                }
            };

            string output = Path.Combine(root, "search");
            Directory.CreateDirectory(output);
            var qValueOverride = typeof(FdrAnalysisEngine).GetProperty("QvalueThresholdOverride");
            lock (EverythingRunnerEngineTestCase.myLock)
            {
                MetaMorpheusTask.OutLabelStatusHandler += recordWholeSearchFdr;
                try
                {
                    qValueOverride.SetValue(null, true);
                    task.RunTask(output, new List<DbForTask> { new DbForTask(database, false) },
                        new List<string> { Path.Combine(testDirectory, @"TestData\TaGe_SA_A549_3_snip.mzML") }, "search");
                }
                finally
                {
                    qValueOverride.SetValue(null, false);
                    MetaMorpheusTask.OutLabelStatusHandler -= recordWholeSearchFdr;
                }
            }

            Assert.That(wholeSearchFdr, Is.Not.Null, "WriteVariantResults did not run");

            // Fewer than ten variant peptides, all of them parents by the whole search's FDR, and one with a PEP above 0.
            var targetVariantPeptides = handedOnMatches.Where(m => !m.IsDecoy && IsVariant(m)).Select(m => m.BaseSequence).Distinct().ToList();
            Assert.That(targetVariantPeptides, Is.SupersetOf(variantPeptides));
            Assert.That(targetVariantPeptides, Has.Count.LessThan(10));
            Assert.That(parentsInWholeSearch.Select(p => p.Split(' ')[0]).Distinct(), Is.SupersetOf(variantPeptides));
            Assert.That(handedOnMatches.Where(IsVariant).Any(m => m.FdrInfo.PEP > 0), Is.True,
                "no variant match has a PEP above 0, so the variant pass would leave the PEP q-values alone");

            Assert.Multiple(() =>
            {
                // Every value FdrAnalysisEngine writes is the whole search's again once Run() returns.
                var changed = handedOnMatches.Where(m => FdrState(m) != wholeSearchFdr[m])
                    .Select(m => $"{m.FullSequence} scan {m.ScanNumber}: {wholeSearchFdr[m]} became {FdrState(m)}").ToList();
                Assert.That(changed, Is.Empty, "the variant tables' FDR outlived them");

                // So the truncation search keeps the variant proteoforms the whole search found as parents.
                Assert.That(VariantParents(handedOnMatches, parentThreshold), Is.EqualTo(parentsInWholeSearch),
                    "variant matches handed to the truncation search must pass its parent filter as they did in the whole search");
            });

            // The variant table itself keeps the variant subset's own q-values.
            var wholeSearchQ = QValuesByScan(Path.Combine(output, "AllPSMs.psmtsv"));
            var variantTableQ = QValuesByScan(Path.Combine(output, "VariantPSMs.psmtsv"));
            Assert.That(variantTableQ.Count(kv => wholeSearchQ.TryGetValue(kv.Key, out double q) && q != kv.Value), Is.GreaterThan(0),
                "VariantPSMs.psmtsv must report the variant subset's q-values, not the whole-search ones");

            Directory.Delete(root, true);
        }

        /// <summary>
        /// Writes the FASTA's proteins to an XML database in which each of <paramref name="peptides"/> is a variant
        /// peptide: its protein's canonical sequence carries a W (an A in place of a W) at the peptide's third residue,
        /// and a homozygous sequence variant puts the observed residue back. Each peptide must occur once in the FASTA.
        /// </summary>
        private static string WriteDatabaseWithVariantPeptides(string fasta, string[] peptides, string xml)
        {
            const string homozygous = @"1\t50000000\t.\tA\tG\t.\tPASS\tANN=G||||||||||||||||\tGT:AD:DP\t1/1:30,30:30";
            List<Protein> proteins = ProteinDbLoader.LoadProteinFasta(fasta, true, DecoyType.None, false, out _);
            foreach (string peptide in peptides)
            {
                var holders = proteins.Where(p => p.BaseSequence.Contains(peptide)).ToList();
                Assert.That(holders, Has.Count.EqualTo(1), $"{peptide} must be in one protein");
                Protein protein = holders[0];
                int start = protein.BaseSequence.IndexOf(peptide, StringComparison.Ordinal);
                Assert.That(protein.BaseSequence.IndexOf(peptide, start + 1, StringComparison.Ordinal), Is.EqualTo(-1), $"{peptide} must occur once");

                int site = start + 3; // one-based position of the peptide's third residue
                string observed = protein.BaseSequence[site - 1].ToString();
                string canonical = observed == "W" ? "A" : "W";
                proteins[proteins.IndexOf(protein)] = new Protein(protein.BaseSequence.Remove(site - 1, 1).Insert(site - 1, canonical),
                    protein.Accession, protein.Organism, protein.GeneNames.ToList(), name: protein.Name, fullName: protein.FullName,
                    sequenceVariations: new List<SequenceVariation> { new SequenceVariation(site, site, canonical, observed, homozygous, null) });
            }
            ProteinDbWriter.WriteXmlDatabase(new Dictionary<string, HashSet<Tuple<int, Modification>>>(), proteins, xml);
            return xml;
        }

        private static bool IsVariant(SpectralMatch match) => match.BestMatchingBioPolymersWithSetMods
            .Any(h => h.SpecificBioPolymer is PeptideWithSetModifications peptide && peptide.IsVariantPeptide());

        /// <summary>The variant matches the truncation search's parent filter keeps, as "full sequence scan".</summary>
        private static List<string> VariantParents(IEnumerable<SpectralMatch> matches, double threshold) => matches
            .Where(m => IsVariant(m) && SearchTask.PassesTruncationParentFilter(m, threshold))
            .Select(m => $"{m.FullSequence} {m.ScanNumber}").OrderBy(s => s, StringComparer.Ordinal).ToList();

        /// <summary>Every FDR value FdrAnalysisEngine writes onto a match, as text ("R" keeps each double exact).</summary>
        private static string FdrState(SpectralMatch match)
        {
            static string Of(FdrInfo f) => f == null ? "none" : FormattableString.Invariant(
                $"q {f.QValue:R}, notch q {f.QValueNotch:R}, PEP {f.PEP:R}, PEP q {f.PEP_QValue:R}, estimated PEP {(f.EstimatedPep.HasValue ? f.EstimatedPep.Value.ToString("R", System.Globalization.CultureInfo.InvariantCulture) : "none")}, T {f.CumulativeTarget:R}, D {f.CumulativeDecoy:R}, notch T {f.CumulativeTargetNotch:R}, notch D {f.CumulativeDecoyNotch:R}");
            string hypotheses = string.Join("; ", match.BestMatchingBioPolymersWithSetMods.Select(h => FormattableString.Invariant(
                $"{h.QValueNotch:R} {h.CumulativeTargetNotch:R} {h.CumulativeDecoyNotch:R} {h.PeptideQValueNotch:R} {h.PeptideCumulativeTargetNotch:R} {h.PeptideCumulativeDecoyNotch:R}")));
            return $"PSM [{Of(match.PsmFdrInfo)}] peptide [{Of(match.PeptideFdrInfo)}] PSM count {match.PsmCount} hypotheses [{hypotheses}]";
        }

        /// <summary>
        /// WriteContaminants reaches AllProteinGroups.tsv and MetaMorpheus's own PSM and peptide tables,
        /// but the FlashLFQ-authored ones are written by mzLib from FlashLfqResults, which has no
        /// contaminant concept -- so before this filter a user who unticked the box got a peptide
        /// quantification table listing peptides whose proteins were absent from the protein table of
        /// the same run. Both directions are asserted: a filter that dropped everything, or nothing,
        /// would pass one of them.
        /// </summary>
        [Test]
        public static void ContaminantRowsLeaveTheQuantifiedTablesOnlyWhenContaminantsAreNotWritten()
        {
            var written = RunQuantificationAndWriteTables("ContamWritten", writeContaminants: true);
            var withheld = RunQuantificationAndWriteTables("ContamWithheld", writeContaminants: false);

            Assert.That(written.Peptides, Does.Contain(TargetSequence));
            Assert.That(written.Peptides, Does.Contain(ContaminantSequence));
            Assert.That(written.Peaks, Does.Contain(ContaminantSequence));

            Assert.That(withheld.Peptides, Does.Contain(TargetSequence));
            Assert.That(withheld.Peptides, Does.Not.Contain(ContaminantSequence));
            Assert.That(withheld.Peaks, Does.Not.Contain(ContaminantSequence));
        }

        /// <summary>
        /// Feed wide, write narrow -- the pattern the decoy argument one line above
        /// peptideSequencesForQuantification already establishes, now applied to contaminants.
        ///
        /// This is the assertion that distinguishes filtering at the writers from the one-line
        /// alternative of narrowing peptideSequencesForQuantification. That list becomes
        /// FlashLfqEngine.PeptideModifiedSequencesToQuantify, which mzLib consults INSIDE
        /// quantification -- in its peak filtering, and in the MBR choice between two peaks sharing an
        /// apex, where set membership decides which survives. Under that alternative the contaminant is never quantified at all and its
        /// intensity here would be zero; under this one the engine quantifies it exactly as before and
        /// only the writer withholds the row. So the greater-than-zero assertion is what goes red if
        /// this is ever "simplified" into the narrowing version, and the equality is the claim that
        /// the target's number did not move.
        /// </summary>
        [Test]
        public static void ContaminantsAreStillQuantifiedWhenTheyAreNotWritten()
        {
            var written = RunQuantificationAndWriteTables("ContamIntensityWritten", writeContaminants: true);
            var withheld = RunQuantificationAndWriteTables("ContamIntensityWithheld", writeContaminants: false);

            Assert.That(withheld.ContaminantIntensityInEngine, Is.GreaterThan(0),
                "the engine must still see and quantify the contaminant; only the writer withholds it");
            Assert.That(withheld.ContaminantIntensityInEngine, Is.EqualTo(written.ContaminantIntensityInEngine),
                "withholding the row must not change what the engine computed for it either");

            Assert.That(written.TargetIntensity, Is.GreaterThan(0),
                "precondition: the target must actually be quantified, or the equality below is two zeroes");
            Assert.That(withheld.TargetIntensity, Is.EqualTo(written.TargetIntensity),
                "filtering at the writers must not move a target intensity");
        }

        /// <summary>
        /// A peak carrying a contaminant identification AND a target identification (co-elution) is
        /// still a target row, so it must be written. Only peaks whose every identification is a
        /// withheld sequence are dropped.
        /// </summary>
        [Test]
        public static void PeakSharedWithATargetIdentificationIsKeptWhenContaminantsAreNotWritten()
        {
            var withheld = RunQuantificationAndWriteTables("ContamCoeluting", writeContaminants: false,
                beforeWrite: results =>
                {
                    var peaks = results.Peaks.Values.Single();
                    var contaminantPeak = peaks.Single(p => p.Identifications.Any(id => id.ModifiedSequence == ContaminantSequence));
                    var targetIdentification = peaks.SelectMany(p => p.Identifications).First(id => id.ModifiedSequence == TargetSequence);
                    contaminantPeak.Identifications.Add(targetIdentification);
                });

            string coelutingPeakRow = withheld.Peaks.Split('\n')
                .SingleOrDefault(row => row.Contains(ContaminantSequence));
            Assert.That(coelutingPeakRow, Is.Not.Null, "a peak that also carries a target identification must keep its row");
            Assert.That(coelutingPeakRow, Does.Contain(TargetSequence));
            Assert.That(withheld.Peptides, Does.Not.Contain(ContaminantSequence),
                "the contaminant's own peptide row is still withheld");
        }

        /// <summary>
        /// The per-file protein FDR (each file's protein table, its count in results.txt and its mzID) ranks a file's groups
        /// under a trained PEP by each peptide's PEP q-value from the whole search, which only the peptide's best-scoring
        /// match in the whole search carries. Read off the file's own best match, a peptide whose best match was in another
        /// file had FdrInfo's unset 2, and its group ranked behind a decoy group found only in this file (review of #2983).
        /// </summary>
        [Test]
        public static void PerFileProteinFdrReadsEachPeptidesPepQValueFromTheWholeSearch()
        {
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "PerFileProteinFdrPeptidePepQValue");
            if (Directory.Exists(outputFolder))
            {
                Directory.Delete(outputFolder, true);
            }
            Directory.CreateDirectory(outputFolder);

            try
            {
                var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);
                var commonParameters = new CommonParameters(digestionParams: digestionParams); // the PEP q-value filter, bottom-up's default
                string fileA = Path.Combine(outputFolder, "a.mzML");
                string fileB = Path.Combine(outputFolder, "b.mzML");

                // As the search's FDR leaves them, PEP trained: every match passes the PSM-level cut, and only each
                // peptide's best-scoring match carries its peptide-level values.
                SpectralMatch Match(Protein protein, string file, int scanNumber, double score, FdrInfo peptideFdr)
                {
                    var peptide = (PeptideWithSetModifications)protein.Digest(digestionParams, new List<Modification>(), new List<Modification>()).First();
                    SpectralMatch psm = new PeptideSpectralMatch(peptide, 0, score, scanNumber - 1,
                        NullMassTestScan(file, commonParameters, scanNumber), commonParameters, new List<MatchedFragmentIon>());
                    psm.ResolveAllAmbiguities();
                    psm.SetFdrValues(1, 0, 0, 1, 0, 0, 0.001, 0.001);
                    psm.PsmFdrInfo.PepTrained = true;
                    psm.PeptideFdrInfo = peptideFdr;
                    return psm;
                }

                // X's peptide scores best in a.mzML; its repeat is in b.mzML. The decoy is found only in b.mzML.
                var target = new Protein("ACDEFK", "X");
                var decoy = new Protein("NQSTVK", "DECOY_Z", isDecoy: true);
                var best = Match(target, fileA, 1, 50, new FdrInfo { QValue = 0, QValueNotch = 0, PEP_QValue = 0.001, PepTrained = true });
                var repeat = Match(target, fileB, 2, 20, new FdrInfo());
                var decoyMatch = Match(decoy, fileB, 3, 30, new FdrInfo { QValue = 0, QValueNotch = 0, PEP_QValue = 0.005, PepTrained = true });

                PostSearchAnalysisParameters parameters = new()
                {
                    SearchParameters = new SearchParameters
                    {
                        DoParsimony = true,
                        DoLabelFreeQuantification = false,
                        DoMultiplexQuantification = false,
                        WriteIndividualFiles = true,
                        WriteMzId = false,
                        WritePepXml = false,
                    },
                    OutputFolder = outputFolder,
                    IndividualResultsOutputFolder = outputFolder,
                    SearchTaskId = "TestTask",
                    AllSpectralMatches = new List<SpectralMatch> { best, repeat, decoyMatch },
                    CurrentRawFileList = new List<string> { fileA, fileB },
                    MyFileManager = new MyFileManager(true),
                    FixedModifications = new List<Modification>(),
                    VariableModifications = new List<Modification>(),
                    ListOfDigestionParams = new HashSet<IDigestionParams> { digestionParams },
                    DatabaseFilenameList = new List<DbForTask>(),
                    FileSettingsList = new FileSpecificParameters[] { null, null },
                };
                PostSearchAnalysisTask task = new()
                {
                    Parameters = parameters,
                    CommonParameters = commonParameters,
                    FileSpecificParameters = new List<(string, CommonParameters)> { (fileA, commonParameters), (fileB, commonParameters) },
                };

                InvokePrivate(task, "ConstructResultsDictionary");
                InvokePrivate(task, "ProteinAnalysis");
                InvokePrivate(task, "WriteProteinResults");

                var results = (Dictionary<(string, string), string>)typeof(PostSearchAnalysisTask)
                    .GetProperty("ResultsDictionary", BindingFlags.NonPublic | BindingFlags.Instance)!.GetValue(task);
                string proteins = $"{GlobalVariables.AnalyteType.GetBioPolymerLabel()}s";
                Assert.That(results[("a", proteins)], Does.EndWith(": 1"));
                Assert.That(results[("b", proteins)], Does.EndWith(": 1"),
                    "in b.mzML X ranks by its peptide's whole-search PEP q-value, 0.001, ahead of the decoy's 0.005");
            }
            finally
            {
                if (Directory.Exists(outputFolder))
                {
                    Directory.Delete(outputFolder, true);
                }
            }
        }

        /// <summary>
        /// #3004. A match ambiguous between two isobaric peptides of two proteins has no full sequence when the
        /// peptide-level FDR picks each peptide's best-scoring match, so another match represents its peptide. Parsimony
        /// keeps one of the proteins and resolves the match, which then scores best among its peptide's matches: it is the
        /// peptide's row in AllPeptides.psmtsv and the match protein FDR reads. It must carry peptide-level values.
        /// A semi- or non-specific search is left as its engine scored it: that engine computed FDR for each FDR category.
        /// </summary>
        [TestCase(SearchType.Classic)]
        [TestCase(SearchType.NonSpecific)]
        public static void AMatchParsimonyResolvesGetsItsPeptidesQValues(SearchType searchType)
        {
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "ParsimonyResolvedPeptideQValues" + searchType);
            if (Directory.Exists(outputFolder))
            {
                Directory.Delete(outputFolder, true);
            }
            Directory.CreateDirectory(outputFolder);

            try
            {
                var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);
                var commonParameters = new CommonParameters(digestionParams: digestionParams);
                string file = Path.Combine(outputFolder, "a.mzML");
                var fileSpecificParameters = new List<(string, CommonParameters)> { (file, commonParameters) };

                // LN and VQ have the same mass, so LNLYELK and VQLYELK explain one spectrum equally well. ACDEFGR makes
                // KEPT the parsimonious protein, so parsimony drops DROPPED from the ambiguous match. GGLNR and GGVQR, whose
                // proteins nothing else supports, stay ambiguous; their match outscores the other, so it is the one that
                // carries the values of the matches with no full sequence, as in a real search.
                var kept = new Protein("LNLYELKACDEFGR", "KEPT");
                var dropped = new Protein("VQLYELK", "DROPPED");
                var unresolved1 = new Protein("GGLNR", "UNRESOLVED1");
                var unresolved2 = new Protein("GGVQR", "UNRESOLVED2");
                PeptideWithSetModifications Peptide(Protein protein, string sequence) => (PeptideWithSetModifications)protein
                    .Digest(digestionParams, new List<Modification>(), new List<Modification>())
                    .First(p => p.BaseSequence == sequence);
                SpectralMatch Match(PeptideWithSetModifications peptide, int scanNumber, double score) =>
                    new PeptideSpectralMatch(peptide, 0, score, scanNumber - 1,
                        NullMassTestScan(file, commonParameters, scanNumber), commonParameters, new List<MatchedFragmentIon>());

                SpectralMatch ambiguous = Match(Peptide(kept, "LNLYELK"), 1, 20);
                ambiguous.AddOrReplace(Peptide(dropped, "VQLYELK"), 20, 0, reportAllAmbiguity: true, new List<MatchedFragmentIon>());
                SpectralMatch repeat = Match(Peptide(kept, "LNLYELK"), 2, 10);
                SpectralMatch other = Match(Peptide(kept, "ACDEFGR"), 3, 15);
                SpectralMatch stillAmbiguous = Match(Peptide(unresolved1, "GGLNR"), 4, 30);
                stillAmbiguous.AddOrReplace(Peptide(unresolved2, "GGVQR"), 30, 0, reportAllAmbiguity: true, new List<MatchedFragmentIon>());
                var allMatches = new List<SpectralMatch> { ambiguous, repeat, other, stillAmbiguous };
                allMatches.ForEach(p => p.ResolveAllAmbiguities());

                new FdrAnalysisEngine(allMatches, 1, commonParameters, fileSpecificParameters, new List<string>(), doPEP: false).Run();
                Assert.That(ambiguous.FullSequence, Is.Null, "the case: the match is ambiguous when FDR runs");
                Assert.That(ambiguous.PeptideFdrInfo.QValue, Is.EqualTo(2), "the case: the match carries no peptide-level values");
                Assert.That(repeat.PeptideFdrInfo.QValue, Is.LessThan(2), "the case: LNLYELK's values sit on its unambiguous match");

                PostSearchAnalysisTask task = new()
                {
                    Parameters = new PostSearchAnalysisParameters
                    {
                        SearchParameters = new SearchParameters
                        {
                            SearchType = searchType,
                            DoParsimony = true,
                            DoLabelFreeQuantification = false,
                            DoMultiplexQuantification = false,
                        },
                        OutputFolder = outputFolder,
                        SearchTaskId = "TestTask",
                        AllSpectralMatches = allMatches,
                        CurrentRawFileList = new List<string> { file },
                        MyFileManager = new MyFileManager(true),
                        FixedModifications = new List<Modification>(),
                        VariableModifications = new List<Modification>(),
                        ListOfDigestionParams = new HashSet<IDigestionParams> { digestionParams },
                        DatabaseFilenameList = new List<DbForTask>(),
                        FileSettingsList = new FileSpecificParameters[] { null },
                    },
                    CommonParameters = commonParameters,
                    FileSpecificParameters = fileSpecificParameters,
                };
                List<double[]> QValues() => allMatches.Select(p => new[] { p.PsmFdrInfo.QValue, p.PsmFdrInfo.QValueNotch,
                    p.PeptideFdrInfo.QValue, p.PeptideFdrInfo.QValueNotch }).ToList();
                List<double[]> qValuesBeforeParsimony = QValues();
                InvokePrivate(task, "ConstructResultsDictionary");
                InvokePrivate(task, "ProteinAnalysis");

                Assert.That(ambiguous.FullSequence, Is.EqualTo("LNLYELK"), "the case: parsimony resolved the match");
                Assert.That(stillAmbiguous.FullSequence, Is.Null, "the case: parsimony left the other match ambiguous");
                if (searchType == SearchType.NonSpecific)
                {
                    Assert.That(QValues(), Is.EqualTo(qValuesBeforeParsimony), "a non-specific search keeps its engine's q-values");
                    return;
                }
                SpectralMatch row = allMatches.CollapseToPeptides(filterAtPeptideLevel: true).Single(p => p.FullSequence == "LNLYELK");
                Assert.That(row, Is.SameAs(ambiguous), "the resolved match is LNLYELK's best-scoring match");
                Assert.That(row.PeptideFdrInfo.QValue, Is.LessThan(2), "LNLYELK's row carries its peptide-level q-value");
                Assert.That(row.PeptideFdrInfo.QValueNotch, Is.LessThan(2), "and its peptide-level q-value notch");
            }
            finally
            {
                if (Directory.Exists(outputFolder))
                {
                    Directory.Delete(outputFolder, true);
                }
            }
        }

        private const string TargetSequence = "PEPTIDEK";
        private const string ContaminantSequence = "ACDEFGHIK";

        /// <summary>
        /// Drives QuantificationAnalysis and then WriteFlashLFQResults over one target protein and one
        /// contaminant protein, and returns what the two FlashLFQ tables say plus the target's intensity
        /// as the engine computed it. beforeWrite, when given, sees the results between the engine and
        /// the writers.
        /// </summary>
        private static (string Peptides, string Peaks, double TargetIntensity, double ContaminantIntensityInEngine)
            RunQuantificationAndWriteTables(string folderName, bool writeContaminants,
                Action<FlashLFQ.FlashLfqResults> beforeWrite = null)
        {
            CommonParameters commonParameters = new();
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, folderName);
            if (Directory.Exists(outputFolder))
            {
                Directory.Delete(outputFolder, true);
            }
            Directory.CreateDirectory(outputFolder);

            try
            {
                string mzmlPath = Path.Combine(outputFolder, "fake.mzML");
                var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);

                var target = new Protein(TargetSequence, "TARGET_ACC");
                var contaminant = new Protein(ContaminantSequence, "CONTAM_ACC", isContaminant: true);

                SpectralMatch targetPsm = ContaminantTestPsm(target, digestionParams, commonParameters, mzmlPath, 1);
                SpectralMatch contaminantPsm = ContaminantTestPsm(contaminant, digestionParams, commonParameters, mzmlPath, 2);

                // The flag is what the filter reads; if it ever stops being set, the assertions in the
                // tests above would pass while measuring nothing.
                Assert.That(contaminantPsm.IsContaminant, Is.True, "precondition: the contaminant PSM is flagged");
                Assert.That(targetPsm.IsContaminant, Is.False, "precondition: the target PSM is not");

                WriteMs1FixtureFor(mzmlPath, TargetSequence, ContaminantSequence);

                PostSearchAnalysisParameters parameters = new()
                {
                    SearchParameters = new SearchParameters
                    {
                        DoLabelFreeQuantification = true,
                        DoMultiplexQuantification = false,
                        MatchBetweenRuns = false,
                        Normalize = false,
                        WriteContaminants = writeContaminants,
                        WriteIndividualFiles = false,
                    },
                    OutputFolder = outputFolder,
                    IndividualResultsOutputFolder = outputFolder,
                    SearchTaskId = "TestTask",
                    AllSpectralMatches = new List<SpectralMatch> { targetPsm, contaminantPsm },
                    CurrentRawFileList = new List<string> { mzmlPath },
                    MyFileManager = new MyFileManager(true),
                    FixedModifications = new List<Modification>(),
                    VariableModifications = new List<Modification>(),
                    ListOfDigestionParams = new HashSet<IDigestionParams> { digestionParams },
                    DatabaseFilenameList = new List<DbForTask>(),
                    FileSettingsList = new FileSpecificParameters[] { null },
                };

                PostSearchAnalysisTask task = new()
                {
                    Parameters = parameters,
                    CommonParameters = commonParameters,
                    FileSpecificParameters = new List<(string, CommonParameters)> { (mzmlPath, commonParameters) },
                };

                InvokePrivate(task, "QuantificationAnalysis");

                // Read the target's intensity BEFORE the writers run, so it is what the engine produced
                // rather than what survived the filter.
                var quantFile = parameters.FlashLfqResults.SpectraFiles.Single();
                double targetIntensity = parameters.FlashLfqResults.PeptideModifiedSequences[TargetSequence]
                    .GetIntensity(quantFile);
                double contaminantIntensityInEngine =
                    parameters.FlashLfqResults.PeptideModifiedSequences.TryGetValue(ContaminantSequence, out var contaminantPeptide)
                        ? contaminantPeptide.GetIntensity(quantFile)
                        : 0;

                beforeWrite?.Invoke(parameters.FlashLfqResults);

                InvokePrivate(task, "WriteFlashLFQResults");

                string peptidesPath = Path.Combine(outputFolder, "AllQuantified" + GlobalVariables.AnalyteType + "s.tsv");
                string peaksPath = Path.Combine(outputFolder, "AllQuantifiedPeaks.tsv");
                Assert.That(File.Exists(peptidesPath), Is.True, peptidesPath + " was not written");
                Assert.That(File.Exists(peaksPath), Is.True, peaksPath + " was not written");

                return (File.ReadAllText(peptidesPath), File.ReadAllText(peaksPath), targetIntensity,
                    contaminantIntensityInEngine);
            }
            finally
            {
                if (Directory.Exists(outputFolder))
                {
                    Directory.Delete(outputFolder, true);
                }
            }
        }

        /// <summary>
        /// A resolved, passing PSM on the whole of a one-peptide protein, carrying PEPTIDE-level FDR
        /// info as well as PSM-level. The peptide-level half matters here and nowhere else in this
        /// fixture: peptideSequencesForQuantification is built with filterAtPeptideLevel, so without
        /// PeptideFdrInfo the filter yields nothing, FlashLFQ reads the empty list as "no restriction"
        /// (FlashLfqEngine's peptideSequencesToQuantify.IsNotNullOrEmpty() check) and quantifies every
        /// identification. A fixture missing it measures that fallback instead of the filter, and the
        /// contaminant would then be quantified whatever the call site said.
        /// </summary>
        private static SpectralMatch ContaminantTestPsm(Protein protein, DigestionParams digestionParams,
            CommonParameters commonParameters, string mzmlPath, int scanNumber)
        {
            var digestionProduct = protein.Digest(digestionParams, new List<Modification>(), new List<Modification>())
                .Cast<PeptideWithSetModifications>()
                .First(p => p.BaseSequence == protein.BaseSequence);

            SpectralMatch psm = ResolvedPsm(digestionProduct, mzmlPath, commonParameters, scanNumber);
            psm.PeptideFdrInfo = new EngineLayer.FdrAnalysis.FdrInfo
            {
                CumulativeTarget = 1,
                CumulativeDecoy = 0,
                QValue = 0,
                CumulativeTargetNotch = 1,
                CumulativeDecoyNotch = 0,
                QValueNotch = 0,
                PEP = 0,
                PEP_QValue = 0
            };
            return psm;
        }

        private static void InvokePrivate(PostSearchAnalysisTask task, string methodName) =>
            typeof(PostSearchAnalysisTask)
                .GetMethod(methodName, BindingFlags.NonPublic | BindingFlags.Instance)!
                .Invoke(task, null);

        /// <summary>
        /// Writes an mzML whose MS1 scans carry the real isotopic envelope of each named peptide at
        /// charge 2. A single monoisotopic peak is not enough -- FlashLFQ accepts a feature only when it
        /// can build an envelope -- and the envelopes are derived from the sequences rather than
        /// hardcoded, so the fixture cannot drift away from the identifications the tests build. Three
        /// scans span the identifications' retention time (10.0) so the peak has a shape to integrate
        /// across rather than a single point.
        /// </summary>
        private static void WriteMs1FixtureFor(string mzmlPath, params string[] baseSequences)
        {
            var envelopes = baseSequences
                .Select(sequence =>
                {
                    ChemicalFormula formula = new Proteomics.AminoAcidPolymer.Peptide(sequence).GetChemicalFormula();
                    return IsotopicDistribution.GetDistribution(formula, 0.125, 1e-8);
                })
                .ToList();

            var scans = new[] { 9.8, 10.0, 10.2 }
                .Select((rt, i) =>
                {
                    double scale = i == 1 ? 1e6 : 5e5;
                    var peaks = envelopes
                        .SelectMany(e => e.Masses.Select(m => m.ToMz(2)).Zip(e.Intensities, (mz, intensity) => (mz, intensity: intensity * scale)))
                        .OrderBy(peak => peak.mz)
                        .ToList();
                    double[] mzs = peaks.Select(peak => peak.mz).ToArray();
                    double[] intensities = peaks.Select(peak => peak.intensity).ToArray();
                    return new MsDataScan(
                        new MzSpectrum(mzs, intensities, false),
                        i + 1, 1, true, Polarity.Positive, rt, new MzRange(0, 2000), "f",
                        MZAnalyzerType.Orbitrap, intensities.Sum(), 1.0, null, "scan=" + (i + 1));
                })
                .ToArray();

            var dataFile = new GenericMsDataFile(scans, new SourceFile(null, null, null, null, null));
            Readers.MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(dataFile, mzmlPath, false);
        }

        private static Ms2ScanWithSpecificMass NullMassTestScan(string filePath, CommonParameters commonParameters, int scanNumber)
        {
            MsDataScan scan = new(
                new MzSpectrum(new[] { 100.0, 200.0 }, new[] { 1.0, 1.0 }, false),
                oneBasedScanNumber: scanNumber, msnOrder: 2, isCentroid: true,
                polarity: Polarity.Positive, retentionTime: 10.0,
                scanWindowRange: new MzRange(0, 2000), scanFilter: "f",
                mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: 2,
                injectionTime: 1.0, noiseData: null, nativeId: $"scan={scanNumber}",
                selectedIonMz: 500.0, selectedIonChargeStateGuess: 2,
                selectedIonIntensity: 1, isolationMZ: 500.0, isolationWidth: 2,
                dissociationType: DissociationType.HCD, oneBasedPrecursorScanNumber: null,
                selectedIonMonoisotopicGuessMz: 500.0);

            return new Ms2ScanWithSpecificMass(scan, 500.0, 2, filePath, commonParameters);
        }

        /// <summary>
        /// Two peptides differing only in the mass of a modification whose ModificationType and
        /// IdWithMotif are identical. FullSequence is built from those two strings alone.
        /// </summary>
        private static (PeptideWithSetModifications Light, PeptideWithSetModifications Heavy) TwoPeptidesSharingAFullSequence()
        {
            ModificationMotif.TryGetMotif("P", out var motif);
            Modification lightMod = new(_originalId: "Collide", _modificationType: "TestType",
                _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 10.0);
            Modification heavyMod = new(_originalId: "Collide", _modificationType: "TestType",
                _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 20.0);

            var protein = new Protein("PEPTIDEK", "ACC_COLLIDE");
            var digestionParams = new DigestionParams(protease: "trypsin", minPeptideLength: 1);
            var unmodified = (PeptideWithSetModifications)protein
                .Digest(digestionParams, new List<Modification>(), new List<Modification>()).First();

            PeptideWithSetModifications WithMod(Modification mod) => new(protein, digestionParams,
                unmodified.OneBasedStartResidue, unmodified.OneBasedEndResidue,
                unmodified.CleavageSpecificityForFdrCategory, unmodified.PeptideDescription,
                unmodified.MissedCleavages, new Dictionary<int, Modification> { { 2, mod } },
                unmodified.NumFixedMods);

            return (WithMod(lightMod), WithMod(heavyMod));
        }

    }
}