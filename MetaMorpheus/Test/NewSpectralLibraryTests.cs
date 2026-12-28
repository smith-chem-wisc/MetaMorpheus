using Chemistry;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using MassSpectrometry;
using MzLibUtil;
using Nett;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.SpectralMatch.MslSpectralLibrary;
using Omics.SpectrumMatch;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers.SpectralLibrary;
using Transcriptomics.Digestion;
using UsefulProteomicsDatabases;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Text;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// A search's new spectral library as .msp, .msl or both, with experimental times or Biognosys iRT
    /// (PostSearchAnalysisTaskNewLibrary.cs). Offline: Chronologer runs locally, and most tests replace it with a table of iRT
    /// values. Each raw file's scan times are a straight line of the peptides' iRT. NonParallelizable: the tests listen to the
    /// static WarnHandler, and one sets the process-wide AnalyteType.
    /// </summary>
    [TestFixture]
    [NonParallelizable]
    [ExcludeFromCodeCoverage]
    public class NewSpectralLibraryTests
    {
        private const int Charge = 2;
        private const string FileA = @"C:\data\runA.raw";
        private const string FileB = @"C:\data\runB.raw";
        /// <summary>Identified only in a file with too few peptides to calibrate.</summary>
        private const string OnlyInTheShortFile = "SHQRTFILEPEPTIDEK";
        private const string ShortFile = @"C:\data\short.raw";
        /// <summary>Identified in both files in the void at the start of the run.</summary>
        private const string InTheVoid = "VQIDFLEMAGHK";

        private static readonly (string Sequence, double Irt)[] Kit =
        {
            ("LGGNEQVTR", -24.92), ("GAGSSEPVTGLDAK", 0.00), ("VEATFGVDESNAK", 12.39), ("YILAGVENSK", 19.79),
            ("TPVISGGPYEYR", 28.71), ("TPVITGAPYEYR", 33.38), ("DGLDAASYYAPVR", 42.26), ("ADVTPADFSEWSK", 54.62),
            ("GTFIIDPGGVIR", 70.52), ("GTFIIDPAAVIR", 87.23), ("LFLQFGAQGSPFLK", 100.00),
        };

        private static readonly CommonParameters SearchedWith = new(
            digestionParams: new DigestionParams(protease: "trypsin"),
            dissociationType: DissociationType.HCD,
            productMassTolerance: new PpmTolerance(20),
            precursorMassTolerance: new PpmTolerance(5));

        private static readonly List<(string Sequence, double Irt)> Peptides = SearchPeptides(150);

        private string _folder;
        private readonly List<string> _warnings = new();
        private void CaptureWarning(object sender, StringEventArgs e) => _warnings.Add(e.S);

        [SetUp]
        public void SetUp()
        {
            _folder = Path.Combine(TestContext.CurrentContext.TestDirectory, "NewSpectralLibrary");
            if (Directory.Exists(_folder))
                Directory.Delete(_folder, true);
            Directory.CreateDirectory(_folder);
            _warnings.Clear();
            GlobalVariables.AnalyteType = AnalyteType.Peptide; // another fixture may have left RNA mode on
            MetaMorpheusTask.WarnHandler += CaptureWarning;
        }

        [TearDown]
        public void TearDown()
        {
            MetaMorpheusTask.WarnHandler -= CaptureWarning;
            GlobalVariables.AnalyteType = AnalyteType.Peptide;
            Directory.Delete(_folder, true);
        }

        [Test]
        public void ByDefault_ItIsAnMspOfScanTimes()
        {
            var task = Task(new SearchParameters(), TwoFiles());

            task.SpectralLibraryGeneration();

            string library = Directory.GetFiles(_folder).Single();
            Assert.That(Path.GetExtension(library), Is.EqualTo(".msp"));
            // File A's spectra are the better ones, so its scan times are the library's
            string[] comments = File.ReadAllLines(library).Where(l => l.StartsWith("Comment: ")).ToArray();
            Assert.That(comments, Has.Length.EqualTo(Peptides.Count + 1));
            Assert.That(comments[0], Does.EndWith(" RT=" + MinutesInA(Peptides[0].Irt).ToString(System.Globalization.CultureInfo.InvariantCulture)));
            Assert.That(_warnings, Is.Empty);
        }

        [TestCase(SpectralLibraryFormat.Msp, SpectralLibraryRetentionTime.Experimental)]
        [TestCase(SpectralLibraryFormat.Msl, SpectralLibraryRetentionTime.Experimental)]
        [TestCase(SpectralLibraryFormat.MspAndMsl, SpectralLibraryRetentionTime.Experimental)]
        [TestCase(SpectralLibraryFormat.Msp, SpectralLibraryRetentionTime.BiognosysIrt)]
        [TestCase(SpectralLibraryFormat.Msl, SpectralLibraryRetentionTime.BiognosysIrt)]
        [TestCase(SpectralLibraryFormat.MspAndMsl, SpectralLibraryRetentionTime.BiognosysIrt)]
        public void EachFormat_HoldsTheTimesAskedFor_AndSaysWhichTheyAre(SpectralLibraryFormat format, SpectralLibraryRetentionTime time)
        {
            bool irt = time == SpectralLibraryRetentionTime.BiognosysIrt;
            var task = Task(new SearchParameters { SpectralLibraryFormat = format, SpectralLibraryRetentionTime = time }, TwoFiles());

            task.SpectralLibraryGeneration();

            var expected = format switch
            {
                SpectralLibraryFormat.Msp => new[] { ".msp" },
                SpectralLibraryFormat.Msl => new[] { ".msl" },
                _ => new[] { ".msl", ".msp" }
            };
            Assert.That(Directory.GetFiles(_folder).Select(Path.GetExtension), Is.EquivalentTo(expected), "and no partial file is left");
            foreach (string path in Directory.GetFiles(_folder))
            {
                // mzLib reads the .msp's key (iRT= or RT=) and the .msl's flag into RtIsCalibrated: true for minutes
                using var library = Path.GetExtension(path) == ".msl" ? MslLibrary.Load(path) : MslConverter.FromMspFile(path);
                var entries = library.GetAllEntries().ToDictionary(e => e.FullSequence);
                Assert.That(entries, Has.Count.EqualTo(Peptides.Count + 1), path);
                foreach (var (sequence, peptideIrt) in Peptides)
                {
                    Assert.That(entries[sequence].RetentionTime, Is.EqualTo(irt ? peptideIrt : MinutesInA(peptideIrt)).Within(irt ? 2 : 1e-3), $"{path}: {sequence}");
                    Assert.That(entries[sequence].RtIsCalibrated, Is.EqualTo(!irt), $"{path}: {sequence}");
                }
                Assert.That(entries[InTheVoid].RetentionTime, irt ? Is.NaN : Is.EqualTo(1.0).Within(1e-3), "no iRT can be trusted for it");

                if (Path.GetExtension(path) != ".msl")
                    continue;
                Assert.That(entries.Values.Select(e => e.Source), Is.All.EqualTo(MslFormat.SourceType.Empirical));
                Assert.That(entries.Values.Select(e => e.DissociationType), Is.All.EqualTo(DissociationType.CID), "file A's own setting");
                Assert.That(entries[Peptides[5].Sequence].RtStatus,
                    Is.EqualTo(irt ? MslFormat.RetentionTimeStatus.ObservedOnce : MslFormat.RetentionTimeStatus.None));
                Assert.That(entries.Values.Select(e => e.ProteinAccession), Is.All.EqualTo("accession"));
                Assert.That(entries.Values.Any(e => e.IsDecoy), Is.False);
            }
            if (format == SpectralLibraryFormat.MspAndMsl)
                Assert.That(Directory.GetFiles(_folder).Select(Path.GetFileNameWithoutExtension).Distinct().Count(), Is.EqualTo(1), "a pair, by name");
            string summary = task.Parameters.SearchTaskResults.ToString();
            Assert.That(summary, Does.Contain($"Spectral library written as {string.Join(" and ", expected.Reverse())}: {Peptides.Count + 1} spectra."));
            Assert.That(summary, Does.Contain(irt ? "Biognosys iRT; 2 of 2 files calibrated; 150 spectra have a time and 1 have none" : "experimental, in minutes"));
            Assert.That(summary.Contains("The .msl holds no decoys, so a DIA library search refuses it."), Is.EqualTo(format != SpectralLibraryFormat.Msp));
            Assert.That(_warnings, Is.Empty);
        }

        /// <summary>
        /// The library holds measured targets only, and decoys beside measured spectra do not give a DIA search an honest FDR,
        /// so that search refuses it, with iRT too. results.txt says so before anyone tries.
        /// </summary>
        [Test]
        public void TheDiaLibrarySearch_RefusesTheLibrary_AsTheResultsSay()
        {
            var task = Task(new SearchParameters
            {
                SpectralLibraryFormat = SpectralLibraryFormat.Msl,
                SpectralLibraryRetentionTime = SpectralLibraryRetentionTime.BiognosysIrt
            }, TwoFiles());
            task.SpectralLibraryGeneration();
            string library = Directory.GetFiles(_folder, "*.msl").Single();
            string output = Directory.CreateDirectory(Path.Combine(_folder, "dia")).FullName;
            string spectra = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData", "SmallCalibratible_Yeast.mzML");

            var refusal = Assert.Throws<MetaMorpheusException>(() => new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters())
                .RunTask(output, new List<DbForTask> { new(library, false) }, new List<string> { spectra }, "Task1"));

            Assert.That(refusal.Message, Does.Contain($"{Path.GetFileName(library)} holds no decoys"));
            Assert.That(task.Parameters.SearchTaskResults.ToString(), Does.Contain("The .msl holds no decoys, so a DIA library search refuses it."));
        }

        /// <summary>RNA matches are often negatively charged, which an .msl cannot hold: the search writes the .msp and says why.</summary>
        [TestCase(SpectralLibraryFormat.Msl)]
        [TestCase(SpectralLibraryFormat.MspAndMsl)]
        public void AnRnaSearch_WritesTheMspAlone_AndSaysWhy(SpectralLibraryFormat format)
        {
            GlobalVariables.AnalyteType = AnalyteType.Oligo;
            string data = Path.Combine(TestContext.CurrentContext.TestDirectory, "Transcriptomics", "TestData");
            var task = new SearchTask
            {
                // As SearchTaskWithRna searches this file
                CommonParameters = new CommonParameters(dissociationType: DissociationType.CID, deconvolutionMaxAssumedChargeState: -20,
                    deconvolutionIntensityRatio: 3, deconvolutionMassTolerance: new PpmTolerance(20), precursorMassTolerance: new PpmTolerance(10),
                    productMassTolerance: new PpmTolerance(5), scoreCutoff: 5, totalPartitions: 1, maxThreadsToUsePerFile: 1,
                    doPrecursorDeconvolution: true, useProvidedPrecursorInfo: false, digestionParams: new RnaDigestionParams()),
                SearchParameters = new RnaSearchParameters
                {
                    DecoyType = DecoyType.Reverse, MassDiffAcceptorType = MassDiffAcceptorType.Custom, CustomMdac = "Custom interval [-5,5]",
                    WriteSpectralLibrary = true, SpectralLibraryFormat = format
                }
            };
            string output = Directory.CreateDirectory(Path.Combine(_folder, "rna")).FullName;

            task.RunTask(output, new List<DbForTask> { new(Path.Combine(data, "6mer.fasta"), false) },
                new List<string> { Path.Combine(data, "GUACUG_NegativeMode_Sliced.mzML") }, "Task1");

            string library = Directory.GetFiles(output, "SpectralLibrary*").Single(); // and no SpectralLibraryGeneration_crash.txt
            Assert.That(Path.GetExtension(library), Is.EqualTo(".msp"));
            Assert.That(File.ReadLines(library).First(), Does.Match(@"^Name: .+/-\d+$"), "a negative charge, as the test needs");
            Assert.That(_warnings, Has.One.Contains("An .msl library cannot hold negative charges"));
            Assert.That(File.ReadAllText(Path.Combine(output, "results.txt")), Does.Contain("Spectral library written as .msp:"));
        }

        /// <summary>
        /// The real Chronologer, run locally: the scale it gives is the Biognosys kit's. Every peptide elutes where it predicts,
        /// so the kit's times in the library are its predictions, which must be near the published ones. Prosit 2025's scale puts
        /// the kit 14 to 40 iRT higher. mzLib gives this model at most 3.5 iRT of error on the kit.
        /// </summary>
        [Test]
        public void WithTheRealPredictor_TheBiognosysKitIsAtItsPublishedIrt()
        {
            Dictionary<string, double> predicted;
            using (var chronologer = RetentionTimePredictorFactory.Create(PredictorType.ChronologerPtmIrt))
                predicted = chronologer.PredictRetentionTimeEquivalents(Peptides.Concat(Kit).Select(p => new Sequence(p.Sequence)).ToList())
                    .ToDictionary(r => r.Peptide.FullSequence, r => r.PredictedValue.Value);
            var psms = new List<SpectralMatch>();
            foreach (var (sequence, irt) in predicted)
            {
                psms.Add(Psm(sequence, FileA, 40 + 0.5 * irt, score: 60));
                psms.Add(Psm(sequence, FileB, 50 + 0.7 * irt, score: 50));
            }
            var task = Task(new SearchParameters
            {
                SpectralLibraryFormat = SpectralLibraryFormat.Msl,
                SpectralLibraryRetentionTime = SpectralLibraryRetentionTime.BiognosysIrt
            }, psms);
            task.BiognosysIrtPredictor = null;

            task.SpectralLibraryGeneration();

            using var library = MslLibrary.Load(Directory.GetFiles(_folder, "*.msl").Single());
            var entries = library.GetAllEntries().ToDictionary(e => e.FullSequence);
            Assert.Multiple(() =>
            {
                foreach (var (sequence, irt) in Kit)
                    Assert.That(entries[sequence].RetentionTime, Is.EqualTo(irt).Within(5), sequence);
            });
        }

        [Test]
        public void AFileThatCannotBeCalibrated_GivesNoTimes_AndIsNamed()
        {
            var psms = TwoFiles();
            psms.Add(Psm(OnlyInTheShortFile, ShortFile, 30, score: 60));
            var task = Task(new SearchParameters { SpectralLibraryRetentionTime = SpectralLibraryRetentionTime.BiognosysIrt }, psms);

            task.SpectralLibraryGeneration();

            string[] lines = File.ReadAllLines(Directory.GetFiles(_folder, "*.msp").Single());
            string comment = lines[Array.IndexOf(lines, $"Name: {OnlyInTheShortFile}/{Charge}") + 2];
            Assert.That(comment, Does.StartWith("Comment: Parent=").And.Not.Contain("RT="), "neither minutes nor a guess");
            Assert.That(_warnings.Single(), Does.Contain("2 of 3 files calibrated (not: short, too few anchors)"));
            Assert.That(task.Parameters.SearchTaskResults.ToString(), Does.Contain("2 of 3 files calibrated (not: short, too few anchors)"));
        }

        [Test]
        public void ANonPeptideSearch_HasNoBiognosysIrt_AndSaysSo()
        {
            var task = Task(new SearchParameters { SpectralLibraryRetentionTime = SpectralLibraryRetentionTime.BiognosysIrt }, TwoFiles());
            GlobalVariables.AnalyteType = AnalyteType.Oligo;

            task.SpectralLibraryGeneration();

            string[] lines = File.ReadAllLines(Directory.GetFiles(_folder, "*.msp").Single());
            Assert.That(lines.Count(l => l.StartsWith("Name: ")), Is.EqualTo(Peptides.Count + 1));
            Assert.That(lines.Any(l => l.Contains("RT=")), Is.False);
            Assert.That(_warnings.Single(), Does.Contain("written without retention times"));
        }

        [Test]
        public void ATaskFile_KeepsTheChoices_AndAnOlderOneMeansWhatItDid()
        {
            var task = new SearchTask
            {
                SearchParameters = new SearchParameters
                {
                    SpectralLibraryFormat = SpectralLibraryFormat.MspAndMsl,
                    SpectralLibraryRetentionTime = SpectralLibraryRetentionTime.BiognosysIrt
                }
            };
            string path = Path.Combine(_folder, "task.toml");
            Toml.WriteFile(task, path, MetaMorpheusTask.tomlConfig);
            var read = Toml.ReadFile<SearchTask>(path, MetaMorpheusTask.tomlConfig).SearchParameters;
            Assert.That((read.SpectralLibraryFormat, read.SpectralLibraryRetentionTime),
                Is.EqualTo((SpectralLibraryFormat.MspAndMsl, SpectralLibraryRetentionTime.BiognosysIrt)));

            File.WriteAllLines(path, File.ReadAllLines(path).Where(l => !l.StartsWith("SpectralLibrary")).ToArray());
            read = Toml.ReadFile<SearchTask>(path, MetaMorpheusTask.tomlConfig).SearchParameters;
            Assert.That((read.SpectralLibraryFormat, read.SpectralLibraryRetentionTime),
                Is.EqualTo((SpectralLibraryFormat.Msp, SpectralLibraryRetentionTime.Experimental)));
        }

        private static double MinutesInA(double irt) => 10 + 0.5 * (irt + 10);

        /// <summary>Two raw files that identify every peptide, file A with the higher score, and one peptide in the void.</summary>
        private static List<SpectralMatch> TwoFiles()
        {
            var psms = new List<SpectralMatch>();
            foreach (var (sequence, irt) in Peptides)
            {
                psms.Add(Psm(sequence, FileA, MinutesInA(irt), score: 60));
                psms.Add(Psm(sequence, FileB, 12 + 0.55 * (irt + 10), score: 50));
            }
            psms.Add(Psm(InTheVoid, FileA, 1.0, score: 60));
            psms.Add(Psm(InTheVoid, FileB, 1.0, score: 50));
            return psms;
        }

        private PostSearchAnalysisTask Task(SearchParameters parameters, List<SpectralMatch> psms)
        {
            parameters.WriteSpectralLibrary = true;
            var irt = Peptides.ToDictionary(p => p.Sequence, p => p.Irt);
            var task = new PostSearchAnalysisTask
            {
                CommonParameters = SearchedWith,
                FileSpecificParameters = new List<(string, CommonParameters)> { (FileA, new CommonParameters(dissociationType: DissociationType.CID)) },
                BiognosysIrtPredictor = sequences => sequences.Select(s => irt.GetValueOrDefault(s, double.NaN)).ToArray()
            };
            task.Parameters = new PostSearchAnalysisParameters
            {
                SearchParameters = parameters,
                AllSpectralMatches = psms,
                DatabaseFilenameList = new List<DbForTask> { new("proteins.fasta", false) },
                OutputFolder = _folder,
                SearchTaskId = "test",
                SearchTaskResults = new MyTaskResults(task)
            };
            return task;
        }

        private sealed record Sequence(string FullSequence) : IRetentionPredictable
        {
            public string BaseSequence => FullSequence;
            public double MonoisotopicMass => 0;
            public string FullSequenceWithMassShifts => FullSequence;
        }

        /// <summary>A confident, resolved PSM of <paramref name="sequence"/> at <paramref name="minutes"/> in <paramref name="file"/>, with five fragments.</summary>
        private static SpectralMatch Psm(string sequence, string file, double minutes, double score)
        {
            var peptide = new Protein(sequence, "accession")
                .Digest(SearchedWith.DigestionParams, new List<Omics.Modifications.Modification>(), new List<Omics.Modifications.Modification>())
                .First(p => p.BaseSequence == sequence);
            var matched = Fragments(peptide, 5);
            var scan = new MsDataScan(
                massSpectrum: new MzSpectrum(matched.Select(m => m.Mz).ToArray(), matched.Select(_ => 100.0).ToArray(), false),
                oneBasedScanNumber: 1, msnOrder: 2, isCentroid: true, polarity: Polarity.Positive,
                retentionTime: minutes, scanWindowRange: new MzRange(50, 2000), scanFilter: "FTMS + p NSI",
                mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: 1000, injectionTime: null,
                noiseData: null, nativeId: "scan=1");
            var psm = new PeptideSpectralMatch(peptide, 0, score, 0,
                new Ms2ScanWithSpecificMass(scan, peptide.MonoisotopicMass.ToMz(Charge), Charge, file, SearchedWith),
                SearchedWith, matched);
            psm.ResolveAllAmbiguities();
            psm.SetFdrValues(1, 0, 0, 1, 0, 0, 0, 0);
            return psm;
        }

        private static List<MatchedFragmentIon> Fragments(Omics.IBioPolymerWithSetMods peptide, int count)
        {
            var products = new List<Product>();
            peptide.Fragment(DissociationType.HCD, FragmentationTerminus.Both, products);
            return products.Take(count).Select(p => new MatchedFragmentIon(p, p.ToMz(1), 100, 1)).ToList();
        }

        /// <summary>
        /// <paramref name="count"/> distinct tryptic peptides of 8-18 residues (no K, R or P inside, no C), with iRT
        /// spread evenly from -10 to 120: enough to calibrate a file (100 anchors) in every third of it.
        /// </summary>
        private static List<(string, double)> SearchPeptides(int count)
        {
            const string residues = "ADEFGHILMNQSTVWY";
            var peptides = new List<(string, double)>();
            var seen = new HashSet<string>();
            uint x = 12345;
            while (peptides.Count < count)
            {
                var sequence = new StringBuilder();
                for (int i = 0; i < 7 + peptides.Count % 11; i++)
                {
                    x = x * 1664525 + 1013904223;
                    sequence.Append(residues[(int)(x >> 24) % residues.Length]);
                }
                sequence.Append('K');
                if (seen.Add(sequence.ToString()))
                    peptides.Add((sequence.ToString(), -10 + 130.0 * peptides.Count / (count - 1)));
            }
            return peptides;
        }
    }
}
