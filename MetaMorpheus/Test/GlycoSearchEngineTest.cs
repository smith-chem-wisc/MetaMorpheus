using Chemistry;
using Easy.Common.Extensions;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using EngineLayer.GlycoSearch;
using MassSpectrometry;
using MzLibUtil;
using Nett;
using NUnit.Framework;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Reflection;
using TaskLayer;

namespace Test
{
    [TestFixture]
    public class GlycoSearchEngineTest
    {
        /// <summary>
        /// The localization cache replaces LocalizationGraph.TryGetLeft and the first element of LocalizationGraph.GetDiff with
        /// allocation-free versions; they must agree on every small multiset of glycan ids, including repeats and N-glycan ids.
        /// </summary>
        [Test]
        public static void LocalizationCacheSetOperationsMatchLocalizationGraph()
        {
            var tryGetLeft = typeof(LocalizationGraph).GetMethod("TryGetLeft", BindingFlags.NonPublic | BindingFlags.Static);
            var random = new System.Random(914);
            for (int trial = 0; trial < 20000; trial++)
            {
                int[] whole = Enumerable.Range(0, random.Next(0, 5)).Select(_ => random.Next(-3, 4)).ToArray();
                int[] part = Enumerable.Range(0, random.Next(0, 5)).Select(_ => random.Next(-3, 4)).ToArray();

                bool expectedContains = (bool)tryGetLeft.Invoke(null, new object[] { whole, part });
                Assert.That(GlycanBoxLocalizationCache.IsGlycanCoveredBy(part, whole), Is.EqualTo(expectedContains), $"whole [{string.Join(",", whole)}] part [{string.Join(",", part)}]");

                if (expectedContains)
                {
                    int[] diff = LocalizationGraph.GetDiff(part, whole);
                    int first = GlycanBoxLocalizationCache.AddedGlycan(part, whole, out bool anyAdded);
                    Assert.That(anyAdded, Is.EqualTo(diff.Length > 0));
                    if (anyAdded)
                    {
                        Assert.That(first, Is.EqualTo(diff[0]), $"pre [{string.Join(",", part)}] current [{string.Join(",", whole)}]");
                    }
                }
            }
        }

        /// <summary>
        /// DescendingScoreSorter.SelectTop must keep exactly the ids, in exactly the order, that the engine's former selection did: a stable
        /// descending sort by byte score, skipping ids below the cutoff, stopping at the first id scoring below the topN-th.
        /// </summary>
        [Test]
        public static void SelectTopMatchesStableSortSelection()
        {
            var random = new System.Random(20260914);
            var sorter = new EngineLayer.Util.DescendingScoreSorter();
            var actual = new List<int> { -1 }; // must be cleared by the method
            int[] topNs = { -1, 0, 1, 2, 5, 50, 1000 };

            for (int trial = 0; trial < 2000; trial++)
            {
                int peptideCount = random.Next(1, 400);
                byte[] scores = new byte[peptideCount];
                // Few distinct scores forces ties; the full byte range exercises 0 and 255.
                int maxScore = trial % 3 == 0 ? 256 : random.Next(1, 12);
                for (int i = 0; i < peptideCount; i++)
                {
                    scores[i] = (byte)random.Next(0, maxScore);
                }
                var candidateIds = Enumerable.Range(0, peptideCount).OrderBy(_ => random.Next()).Take(random.Next(0, peptideCount + 1)).ToList();
                int cutoff = random.Next(0, 5);
                int topN = topNs[trial % topNs.Length];

                var expected = new List<int>();
                int scoreAtTopN = 0;
                int kept = 0;
                foreach (int id in candidateIds.OrderByDescending(p => scores[p]))
                {
                    if (scores[id] < cutoff)
                    {
                        continue;
                    }
                    kept++;
                    if (kept == topN)
                    {
                        scoreAtTopN = scores[id];
                    }
                    if (scores[id] < scoreAtTopN)
                    {
                        break;
                    }
                    expected.Add(id);
                }

                sorter.SelectTop(candidateIds, new EngineLayer.Util.ScanScoringTable(scores), cutoff, topN, actual);

                Assert.That(actual, Is.EqualTo(expected), $"trial {trial}, topN {topN}, cutoff {cutoff}");
            }
        }

        /// <summary>
        /// Registers a glycan database that ships in GlycoTestData with the global path list that
        /// GlycoSearchEngine resolves against.
        /// <para>
        /// GlycoSearchEngine looks a database up as
        /// <c>GlobalVariables.NGlycanDatabasePaths.First(p =&gt; Path.GetFileName(p) == name)</c>, so whatever
        /// is registered here has to be a path that actually resolves. Start-up only registers the contents
        /// of Glycan_Mods, which does not include the GlycoTestData databases, so a bare file name added
        /// here becomes the only match for those and is then resolved relative to the working directory.
        /// That fails, and because GlobalVariables is static and never reset between fixtures it fails in
        /// whichever later test needs the database, not in the test that registered it.
        /// </para>
        /// </summary>
        private static void RegisterGlycoTestDataGlycanDatabase(List<string> glycanDatabasePaths, string fileName)
        {
            if (glycanDatabasePaths.Any(p => Path.GetFileName(p) == fileName))
            {
                return;
            }

            glycanDatabasePaths.Add(Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", fileName));
        }

        [Test]
        public void CreateGsm_WithWideProductTolerance_ScanInfo_p_IsCappedToOne() 
        {
            // Use a very wide product mass tolerance to force p > 1 so ScanInfo_p is capped at 1.
            var commonParameters = new CommonParameters(productMassTolerance: new AbsoluteTolerance(1_000_000), dissociationType: DissociationType.HCD, trimMsMsPeaks: false);

            // ensure glycan DB paths used by GlycoSearchEngine ctor are registered (filenames must match ctor arguments)
            string oglycanPath = "OGlycan.gdb";
            string nglycanPath = "NGlycan_ForNoSearch.gdb";
            RegisterGlycoTestDataGlycanDatabase(GlobalVariables.OGlycanDatabasePaths, oglycanPath);
            RegisterGlycoTestDataGlycanDatabase(GlobalVariables.NGlycanDatabasePaths, nglycanPath);

            // Load the test MGF file and get MS2 scans
            string spectraFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "2019_09_16_StcEmix_35trig_EThcD25_rep1_9906.mgf");
            var myFileManager = new MyFileManager(true);
            var msDataFile = myFileManager.LoadFile(spectraFile,commonParameters);
            var ms2ScanWithSpecificMass = MetaMorpheusTask.GetMs2Scans(msDataFile, spectraFile, commonParameters).ToArray();
            Assert.That(ms2ScanWithSpecificMass.Length, Is.GreaterThan(0), "No MS2 scans found in test MGF.");

            // Create a peptide instance to satisfy CreateGsm inputs.
            var protein = new Protein("AATVGSLAGQPLQER", "accession");
            var peptides = protein.Digest(new DigestionParams(minPeptideLength: 1), new List<Modification>(), new List<Modification>()).ToList();
            var peptide = peptides.First();
            var peptideIndex = new List<PeptideWithSetModifications> { peptide };
            var globalGsms = new List<GlycoSpectralMatch>[ms2ScanWithSpecificMass.Length];

            // Create a GlycoSearchEngine instance using the wide product mass tolerance.
            var engine = new GlycoSearchEngine(globalGsms, ms2ScanWithSpecificMass, peptideIndex, null, null, 0, commonParameters, null, oglycanPath, nglycanPath, glycoSearchType: GlycoSearchType.OGlycanSearch, 30, 3, false, null);

            // Create minimal inputs for CreateGsm.
            var route = new Route();
            route.AddPos(2, 2, true);
            var oxoniumIonIntensities = new double[Glycan.AllOxoniumIons.Length];
            var localizationGraphs = new List<LocalizationGraph>();

            // Access the private CreateGsm method via reflection.
            var createGsmMethod = typeof(GlycoSearchEngine).GetMethod("CreateGsm", BindingFlags.NonPublic | BindingFlags.Instance);
            Assert.That(createGsmMethod, Is.Not.Null, "Unable to find private CreateGsm method via reflection.");

            // Compute expected p and verify it exceeds 1 so capping behavior is exercised.
            var scan = ms2ScanWithSpecificMass.First();
            double spectrumSize = scan.TheScan.MassSpectrum.Size;
            double rangeWidth = scan.TheScan.MassSpectrum.Range.Width;
            double tolWidth = commonParameters.ProductMassTolerance.GetRange(1000).Width;
            double pEstimate = rangeWidth > 0 ? spectrumSize * tolWidth / rangeWidth : double.PositiveInfinity;
            // the last two are the precursor mass searched and its notch: the observed mass, no offset
            var result = (GlycoSpectralMatch)createGsmMethod.Invoke(engine, new object[] { ms2ScanWithSpecificMass.First(), 0, 0, peptide, route, oxoniumIonIntensities, localizationGraphs, scan.PrecursorMass, 0 });

            // Compute expected p and verify it exceeds 1 so capping behavior is exercised.
            Assert.That(pEstimate, Is.GreaterThan(1d), "Test must drive p > 1 to validate the cap.");
            Assert.That(result.ScanInfo_p, Is.EqualTo(1), "P value should be capped at 1 when product mass tolerance is very wide.");
        }

        /// <summary>
        /// Builds a minimal centroided MS2 scan carrying a specific activation in its header.
        /// </summary>
        private static Ms2ScanWithSpecificMass MakeChildScan(int oneBasedScanNumber, DissociationType? dissociationType, CommonParameters commonParameters)
        {
            var mzLibScan = new MsDataScan(new MzSpectrum(new double[] { 1 }, new double[] { 1 }, false), oneBasedScanNumber, 2, true,
                Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap, double.NaN, null, null, "scan=" + oneBasedScanNumber,
                double.NaN, null, null, double.NaN, null, dissociationType, 1, null);

            return new Ms2ScanWithSpecificMass(mzLibScan, 1, 1, null, commonParameters);
        }

        /// <summary>
        /// Creates a GlycoSearchEngine with no scans, only so that private instance members can be exercised.
        /// Uses OGlycan.gdb, which GlobalVariables already registers from Glycan_Mods at start-up, so this
        /// helper does not mutate the static glycan database path lists.
        /// </summary>
        private static GlycoSearchEngine MakeEngineForLocalizationScanSelection(CommonParameters commonParameters)
        {
            return new GlycoSearchEngine(new List<GlycoSpectralMatch>[0], new Ms2ScanWithSpecificMass[0],
                new List<PeptideWithSetModifications>(), null, null, 0, commonParameters, null, "OGlycan.gdb", null,
                glycoSearchType: GlycoSearchType.OGlycanSearch, 30, 3, false, null);
        }

        /// <summary>
        /// An N-glycan search places a single N-glycan on the peptide, so the box mass cap must drop every N-glycan heavier than it,
        /// as the O- and N+O searches drop heavier boxes.
        /// </summary>
        [Test]
        public static void NGlycanSearchDropsNGlycansHeavierThanMaximumGlycanBoxMass()
        {
            var commonParameters = new CommonParameters(dissociationType: DissociationType.HCD, trimMsMsPeaks: false);
            var nGlycansProperty = typeof(GlycoSearchEngine).GetProperty("NGlycans", BindingFlags.NonPublic | BindingFlags.Instance);
            Assert.That(nGlycansProperty, Is.Not.Null, "Unable to find private NGlycans property via reflection.");

            Glycan[] MakeEngineNGlycans(double maxGlycanBoxMass) => (Glycan[])nGlycansProperty.GetValue(new GlycoSearchEngine(
                new List<GlycoSpectralMatch>[0], new Ms2ScanWithSpecificMass[0], new List<PeptideWithSetModifications>(), null, null, 0,
                commonParameters, null, null, "NGlycan.gdb", GlycoSearchType.NGlycanSearch, 30, 3, false, null, maxGlycanBoxMass));

            Glycan[] uncapped = MakeEngineNGlycans(double.MaxValue);
            Assert.That(uncapped.Length, Is.GreaterThan(1));

            double cap = (double)uncapped[uncapped.Length / 2].Mass / 1E5;
            Glycan[] capped = MakeEngineNGlycans(cap);
            Assert.That(capped, Is.EqualTo(uncapped.Where(p => (double)p.Mass / 1E5 <= cap).ToArray()));
            Assert.That(capped.Length, Is.LessThan(uncapped.Length));

            // A cap that leaves nothing is refused by name, as CheckedGlycanBoxes refuses it for O and N+O,
            // rather than searching nothing and reporting nothing.
            var ex = Assert.Throws<MetaMorpheusException>(() => MakeEngineNGlycans(0));
            Assert.That(ex.Message, Does.Contain("NGlycan.gdb").And.Contain("maximum glycan box mass of 0 Da"));
        }

        private static Ms2ScanWithSpecificMass InvokeGetLocalizationScan(GlycoSearchEngine engine, Ms2ScanWithSpecificMass parentScan)
        {
            var method = typeof(GlycoSearchEngine).GetMethod("GetLocalizationScan", BindingFlags.NonPublic | BindingFlags.Instance);
            Assert.That(method, Is.Not.Null, "Unable to find private GetLocalizationScan method via reflection.");
            return (Ms2ScanWithSpecificMass)method.Invoke(engine, new object[] { parentScan });
        }

        /// <summary>
        /// On a multi-activation acquisition (for example HCD-ETciD-CID) the electron-based child is not
        /// necessarily the lowest-numbered one. Localization is scored with c/zDot ions, so the child must be
        /// chosen by its activation rather than by scan order.
        /// </summary>
        [Test]
        public static void GetLocalizationScan_PrefersElectronBasedChild_NotTheFirstChild()
        {
            var commonParameters = new CommonParameters(dissociationType: DissociationType.HCD,
                ms2childScanDissociationType: DissociationType.EThcD, trimMsMsPeaks: false);
            var engine = MakeEngineForLocalizationScanSelection(commonParameters);

            var collisionChild = MakeChildScan(2, DissociationType.CID, commonParameters);
            var electronChild = MakeChildScan(3, DissociationType.EThcD, commonParameters);

            var parentScan = MakeChildScan(1, DissociationType.HCD, commonParameters);
            parentScan.ChildScans = new List<Ms2ScanWithSpecificMass> { collisionChild, electronChild };

            var localizationScan = InvokeGetLocalizationScan(engine, parentScan);

            Assert.That(localizationScan.OneBasedScanNumber, Is.EqualTo(electronChild.OneBasedScanNumber),
                "The EThcD child should be selected for localization even though the CID child comes first.");
        }

        /// <summary>
        /// The single-child acquisitions this code was written for must behave exactly as before.
        /// </summary>
        [Test]
        public static void GetLocalizationScan_SingleElectronBasedChild_IsUnchanged()
        {
            var commonParameters = new CommonParameters(dissociationType: DissociationType.HCD,
                ms2childScanDissociationType: DissociationType.EThcD, trimMsMsPeaks: false);
            var engine = MakeEngineForLocalizationScanSelection(commonParameters);

            var electronChild = MakeChildScan(2, DissociationType.EThcD, commonParameters);

            var parentScan = MakeChildScan(1, DissociationType.HCD, commonParameters);
            parentScan.ChildScans = new List<Ms2ScanWithSpecificMass> { electronChild };

            var localizationScan = InvokeGetLocalizationScan(engine, parentScan);

            Assert.That(localizationScan.OneBasedScanNumber, Is.EqualTo(electronChild.OneBasedScanNumber));
        }

        /// <summary>
        /// When no child scan header reports a usable activation there is nothing better to go on, so the
        /// historical first-child behavior is kept rather than dropping localization entirely.
        /// </summary>
        [Test]
        public static void GetLocalizationScan_NoResolvableChildActivation_FallsBackToFirstChild()
        {
            var commonParameters = new CommonParameters(dissociationType: DissociationType.HCD,
                ms2childScanDissociationType: DissociationType.EThcD, trimMsMsPeaks: false);
            var engine = MakeEngineForLocalizationScanSelection(commonParameters);

            var unknownChild = MakeChildScan(2, null, commonParameters);
            var autodetectChild = MakeChildScan(3, DissociationType.Autodetect, commonParameters);

            var parentScan = MakeChildScan(1, DissociationType.HCD, commonParameters);
            parentScan.ChildScans = new List<Ms2ScanWithSpecificMass> { unknownChild, autodetectChild };

            var localizationScan = InvokeGetLocalizationScan(engine, parentScan);

            Assert.That(localizationScan.OneBasedScanNumber, Is.EqualTo(unknownChild.OneBasedScanNumber),
                "With no resolvable child activation the first child should still be used.");
        }

        [Test]
        public static void TestLowResToleranceConstruction_Default()
        {
            var commonParameters = new CommonParameters();
            Assert.That(commonParameters.ProductMassTolerance_LowRes, Is.Not.Null, "Low-Res tolerance should be initialized by default.");

            // Default product tolerance is a AbsoluteTolerance of 0.35 Da; verify type and numeric width equivalence
            Assert.That(commonParameters.ProductMassTolerance_LowRes, Is.TypeOf<AbsoluteTolerance>());
            Assert.That(commonParameters.ProductMassTolerance_LowRes.GetRange(1000).Width, Is.EqualTo(new AbsoluteTolerance(0.35).GetRange(1000).Width));
        }

        [Test]
        public static void TestLowResToleranceConstruction_Default2_Omit() 
        {
            // In this toml setting, we omit the productMassTolerance_LowRes. The test confirms that the lowResTolerance should follow the productMassTolerance because of legacy compatible.
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "TESTGlycoData");
            Directory.CreateDirectory(outputFolder);

            try
            {
                // Read TOML with low-res tolerance omitted, relying on fallback to productMassTolerance for low-res.
                var inputTask = MetaMorpheusTask.ReadTaskTomlWithLowResFallback<GlycoSearchTask>(
                    Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "GlycoSearchTaskconfigOGlycoTest_OmitNewLowResTolerance.toml"));

                // Confirm read-in behavior (tracking expected when low-res omitted)
                Assert.That(inputTask.CommonParameters.ProductMassTolerance, Is.TypeOf<PpmTolerance>());
                Assert.That(inputTask.CommonParameters.ProductMassTolerance.Value, Is.EqualTo(40).Within(1e-9));
                Assert.That(inputTask.CommonParameters.ProductMassTolerance_LowRes, Is.TypeOf<PpmTolerance>());
                Assert.That(inputTask.CommonParameters.ProductMassTolerance_LowRes.Value, Is.EqualTo(40).Within(1e-9));

                DbForTask db = new(Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "P16150.fasta"), false);
                string spectraFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "2019_09_16_StcEmix_35trig_EThcD25_rep1_9906.mgf");

                new EverythingRunnerEngine(
                    new List<(string, MetaMorpheusTask)> { ("Task", inputTask) },
                    new List<string> { spectraFile },
                    new List<DbForTask> { db },
                    outputFolder).Run();

                // Confirm written TOML exists
                string writtenTaskToml = Path.Combine(outputFolder, "Task Settings", "Taskconfig.toml");
                Assert.That(File.Exists(writtenTaskToml), Is.True, "Expected task config TOML was not written.");

                // Confirm written TOML preserves tracked values
                var writtenTask = Toml.ReadFile<GlycoSearchTask>(writtenTaskToml, MetaMorpheusTask.tomlConfig);
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance, Is.TypeOf<PpmTolerance>());
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance.Value, Is.EqualTo(40).Within(1e-9));
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance_LowRes, Is.TypeOf<PpmTolerance>());
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance_LowRes.Value, Is.EqualTo(40).Within(1e-9));
            }
            finally
            {
                if (Directory.Exists(outputFolder))
                {
                    Directory.Delete(outputFolder, true);
                }
            }
        }

        [Test]
        public static void TestLowResToleranceConstruction_Default3_AddNewTolerance()
        {
            // New TOML with explicit ProductMassTolerance_LowRes = 0.35 Da — helper should not override it
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "TESTGlycoData");
            Directory.CreateDirectory(outputFolder);

            try
            {
                var inputTask = MetaMorpheusTask.ReadTaskTomlWithLowResFallback<GlycoSearchTask>(
                    Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "GlycoSearchTaskconfigOGlycoTest_LowResToleranceAdded.toml"));

                // Confirm read-in behavior: explicit low-res tolerance is preserved (not overridden by product tolerance)
                Assert.That(inputTask.CommonParameters.ProductMassTolerance, Is.TypeOf<PpmTolerance>());
                Assert.That(inputTask.CommonParameters.ProductMassTolerance.Value, Is.EqualTo(40).Within(1e-9));
                Assert.That(inputTask.CommonParameters.ProductMassTolerance_LowRes, Is.TypeOf<AbsoluteTolerance>());
                Assert.That(inputTask.CommonParameters.ProductMassTolerance_LowRes.Value, Is.EqualTo(0.35));

                DbForTask db = new(Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "P16150.fasta"), false);
                string spectraFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "2019_09_16_StcEmix_35trig_EThcD25_rep1_9906.mgf");

                new EverythingRunnerEngine(
                    new List<(string, MetaMorpheusTask)> { ("Task", inputTask) },
                    new List<string> { spectraFile },
                    new List<DbForTask> { db },
                    outputFolder).Run();

                // Confirm written TOML exists
                string writtenTaskToml = Path.Combine(outputFolder, "Task Settings", "Taskconfig.toml");
                Assert.That(File.Exists(writtenTaskToml), Is.True, "Expected task config TOML was not written.");

                // Confirm written TOML updated low-Res values
                var writtenTask = Toml.ReadFile<GlycoSearchTask>(writtenTaskToml, MetaMorpheusTask.tomlConfig);
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance, Is.TypeOf<PpmTolerance>());
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance.Value, Is.EqualTo(40).Within(1e-9));
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance_LowRes, Is.TypeOf<AbsoluteTolerance>());
                Assert.That(writtenTask.CommonParameters.ProductMassTolerance_LowRes.Value, Is.EqualTo(0.35));
            }
            finally
            {
                if (Directory.Exists(outputFolder))
                {
                    Directory.Delete(outputFolder, true);
                }
            }
        }

        [Test]
        public static void TestLowResTolerance_Da() 
        {
            // Purpose:
            // - Validate that fragment matching use `ChildScanMassTolerance` for child scans (isChildScan flag).
            // - Confirm initial tolerances are set as expected: product, child, precursor.
            // - For matched fragment ions, verify the observed m/z (converted to mass) is within the correct tolerance.

            // --- initialize tolerances for test
            var lowResTolerance = new AbsoluteTolerance(0.5);
            var highResTolerance = new PpmTolerance(20);
            // Create CommonParameters with explicit tolerances
            var commonParameters = new CommonParameters(
                productMassTolerance: highResTolerance,
                productMassTolerance_LowRes: lowResTolerance,
                dissociationType: DissociationType.ETD,
                trimMsMsPeaks: false);
            Assert.That(commonParameters.ProductMassTolerance_LowRes.GetRange(1000).Width, Is.EqualTo(lowResTolerance.GetRange(1000).Width));
            Assert.That(commonParameters.ProductMassTolerance.GetRange(1000).Width, Is.EqualTo(highResTolerance.GetRange(1000).Width));

            // Sanity-check the parameter values were set
            string spectraFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "2019_09_16_StcEmix_35trig_EThcD25_rep1_4565.mgf");
            var file = new MyFileManager(true).LoadFile(spectraFile, commonParameters);
            var scan = MetaMorpheusTask.GetMs2Scans(file, spectraFile, commonParameters).First();

            // Load a single MS2 scan from test data
            var peptide = new PeptideWithSetModifications("TTGSLEPSSGASGPQVSSVK");
            var glycoPeptide = new PeptideWithSetModifications("T[O-linked glycosylation:H1N1 on T]T[O-linked glycosylation:H1N1 on T]GSLEPSS[O-linked glycosylation:N1 on S]GASGPQVSSVK", GlobalVariables.AllModsKnownDictionary);
            var fragmentsForEachGlycoPeptide = GlycoPeptides.OGlyGetTheoreticalFragments(commonParameters.DissociationType, null, peptide, glycoPeptide);

            // Match fragments treating the scan as a child scan (isChildScan = true).
            // Expect matches to satisfy child scan tolerance (potentially wider).
            var childMatchedIons = MetaMorpheusEngine.MatchFragmentIons(scan, fragmentsForEachGlycoPeptide, commonParameters, isLowRes: true);
            Assert.That(childMatchedIons.Count, Is.GreaterThan(0));
            foreach (var ion in childMatchedIons)
            {
                double matchedMass = ion.Mz.ToMass(ion.Charge);
                double theoreticalMass = ion.NeutralTheoreticalProduct.NeutralMass;
                // Verify matched ion is within child-scan tolerance
                Assert.That(commonParameters.ProductMassTolerance_LowRes.Within(matchedMass, theoreticalMass));
                Assert.That(lowResTolerance.Within(matchedMass, theoreticalMass));
            }

            var childMatchedIonsHighRes = MetaMorpheusEngine.MatchFragmentIons(scan, fragmentsForEachGlycoPeptide, commonParameters, isLowRes: false);
            Assert.That(childMatchedIonsHighRes.Count, Is.GreaterThan(0));
            foreach (var ion in childMatchedIonsHighRes) 
            {
                double matchedMass = ion.Mz.ToMass(ion.Charge);
                double theoreticalMass = ion.NeutralTheoreticalProduct.NeutralMass;
                // Verify matched ion is within high-res tolerance
                Assert.That(commonParameters.ProductMassTolerance.Within(matchedMass, theoreticalMass));
                Assert.That(highResTolerance.Within(matchedMass, theoreticalMass));
            }
            // With a wider tolerance, we expect to match the same or more ions than with a narrower tolerance.
            Assert.That(childMatchedIons.Count >= childMatchedIonsHighRes.Count);
        }

        [Test]
        public static void TestLowResTolerance_ppm()
        {
            // Purpose:
            // - Validate that fragment matching use `ChildScanMassTolerance` for child scans (isChildScan flag).
            // - Confirm initial tolerances are set as expected: product, child, precursor.
            // - For matched fragment ions, verify the observed m/z (converted to mass) is within the correct tolerance.

            // --- initialize tolerances for test
            var lowResTolerance = new PpmTolerance(200);
            var highResTolerance = new PpmTolerance(20);

            // Create CommonParameters with explicit tolerances
            var commonParameters = new CommonParameters(
                productMassTolerance: highResTolerance,
                productMassTolerance_LowRes: lowResTolerance,
                dissociationType: DissociationType.ETD,
                trimMsMsPeaks: false);
            Assert.That(commonParameters.ProductMassTolerance_LowRes.GetRange(1000).Width, Is.EqualTo(lowResTolerance.GetRange(1000).Width));

            // Sanity-check the parameter values were set
            string spectraFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", "2019_09_16_StcEmix_35trig_EThcD25_rep1_4565.mgf");
            var file = new MyFileManager(true).LoadFile(spectraFile, commonParameters);
            var scan = MetaMorpheusTask.GetMs2Scans(file, spectraFile, commonParameters).First();

            // Load a single MS2 scan from test data
            var peptide = new PeptideWithSetModifications("TTGSLEPSSGASGPQVSSVK");
            var glycoPeptide = new PeptideWithSetModifications("T[O-linked glycosylation:H1N1 on T]T[O-linked glycosylation:H1N1 on T]GSLEPSS[O-linked glycosylation:N1 on S]GASGPQVSSVK", GlobalVariables.AllModsKnownDictionary);
            var fragmentsForEachGlycoPeptide = GlycoPeptides.OGlyGetTheoreticalFragments(commonParameters.DissociationType, null, peptide, glycoPeptide);

            // Match fragments treating the scan as a child scan (isChildScan = true).
            // Expect matches to satisfy child scan tolerance (potentially wider).
            var childMatchedIons = MetaMorpheusEngine.MatchFragmentIons(scan, fragmentsForEachGlycoPeptide, commonParameters, isLowRes: true);
            Assert.That(childMatchedIons.Count, Is.GreaterThan(0));
            foreach (var ion in childMatchedIons)
            {
                double matchedMass = ion.Mz.ToMass(ion.Charge);
                double theoreticalMass = ion.NeutralTheoreticalProduct.NeutralMass;
                // Verify matched ion is within child-scan tolerance
                Assert.That(commonParameters.ProductMassTolerance_LowRes.Within(matchedMass, theoreticalMass));
                Assert.That(lowResTolerance.Within(matchedMass, theoreticalMass));
            }

            // Match fragments with narrow tolerance, and the expected matches should be satisfied high-res tolerance.
            var childMatchedIonsHighRes = MetaMorpheusEngine.MatchFragmentIons(scan, fragmentsForEachGlycoPeptide, commonParameters, isLowRes: false);
            Assert.That(childMatchedIonsHighRes.Count, Is.GreaterThan(0));
            foreach (var ion in childMatchedIonsHighRes)
            {
                double matchedMass = ion.Mz.ToMass(ion.Charge);
                double theoreticalMass = ion.NeutralTheoreticalProduct.NeutralMass;
                // Verify matched ion is within child-scan tolerance
                Assert.That(commonParameters.ProductMassTolerance.Within(matchedMass, theoreticalMass));
                Assert.That(highResTolerance.Within(matchedMass, theoreticalMass));
            }

            // With a wider tolerance, we expect to match the same or more ions than with a narrower tolerance.
            Assert.That(childMatchedIons.Count >= childMatchedIonsHighRes.Count);
        }


        [Test]
        public static void LowRes_CalibrateAndSearch() 
        {
            // This test verifies that calibration-updated precursor/product tolerances are propagated to the subsequent GlycoSearch via the calibration-generated file-specific TOML, and confirms the GlycoSearch task config TOML is written with expected settings.
            string outputRoot = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestCalibThenGlyco");
            Directory.CreateDirectory(outputRoot);

            try 
            {
                // GlycoSearchEngine expects these DB names to exist in global path lists.
                string oglycanPath = "OGlycan.gdb";
                string nglycanPath = "NGlycan_ForNoSearch.gdb";
                RegisterGlycoTestDataGlycanDatabase(GlobalVariables.OGlycanDatabasePaths, oglycanPath);
                RegisterGlycoTestDataGlycanDatabase(GlobalVariables.NGlycanDatabasePaths, nglycanPath);

                // Use a calibratable mzML for calibration.
                string rawFile = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData", "SmallCalibratible_Yeast.mzML");
                string database = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData", "smalldb.fasta");

                Tolerance originalPrecursorTolerance = new PpmTolerance(5);
                Tolerance originalProductTolerance = new PpmTolerance(20);

                // 1) Calibration task
                var calibrationTask = new CalibrationTask();
                calibrationTask.CommonParameters = new CommonParameters(
                    precursorMassTolerance: originalPrecursorTolerance,
                    productMassTolerance: originalProductTolerance);

                // 2) Glyco task (will consume calibrated file-specific toml generated by calibration)
                var glycoTask = new GlycoSearchTask();
                glycoTask.CommonParameters = new CommonParameters(
                    precursorMassTolerance: originalPrecursorTolerance,
                    productMassTolerance: originalProductTolerance);

                var runner = new EverythingRunnerEngine(
                    new List<(string, MetaMorpheusTask)>
                    {
                ("Calibration", calibrationTask),
                ("Glyco", glycoTask)
                    },
                    new List<string> { rawFile },
                    new List<DbForTask> { new DbForTask(database, false) },
                    outputRoot);

                runner.Run();

                // Calibration writes calibrated mzML and a file-specific toml next to it.
                string calibratedTomlPath = Path.Combine(outputRoot, "Calibration", "SmallCalibratible_Yeast-calib.toml");
                Assert.That(File.Exists(calibratedTomlPath), Is.True, "Calibration file-specific toml was not written.");

                // Parse calibrated tolerances from the calibration-generated file-specific toml.
                TomlTable calibratedTable = Toml.ReadFile(calibratedTomlPath, MetaMorpheusTask.tomlConfig);
                var calibratedFileSpecific = new FileSpecificParameters(calibratedTable);
                Assert.That(calibratedFileSpecific.PrecursorMassTolerance, Is.Not.Null);
                Assert.That(calibratedFileSpecific.ProductMassTolerance, Is.Not.Null);

                // Verify Glyco task consumed file-specific params from the calibrated file.
                Assert.That(glycoTask.FileSpecificParameters, Is.Not.Null);
                Assert.That(glycoTask.FileSpecificParameters.Count, Is.EqualTo(1));

                CommonParameters glycoFileSpecificParams = glycoTask.FileSpecificParameters[0].Parameters;
                Assert.That(glycoFileSpecificParams.PrecursorMassTolerance.GetType(), Is.EqualTo(calibratedFileSpecific.PrecursorMassTolerance.GetType()));
                Assert.That(glycoFileSpecificParams.ProductMassTolerance.GetType(), Is.EqualTo(calibratedFileSpecific.ProductMassTolerance.GetType()));
                Assert.That(glycoFileSpecificParams.PrecursorMassTolerance.Value, Is.EqualTo(calibratedFileSpecific.PrecursorMassTolerance.Value).Within(1e-9));
                Assert.That(glycoFileSpecificParams.ProductMassTolerance.Value, Is.EqualTo(calibratedFileSpecific.ProductMassTolerance.Value).Within(1e-9));

                // Low-res tolerance remains independent (default 0.35 Da unless explicitly set).
                Assert.That(glycoFileSpecificParams.ProductMassTolerance_LowRes, Is.TypeOf<AbsoluteTolerance>());
                Assert.That(glycoFileSpecificParams.ProductMassTolerance_LowRes.Value, Is.EqualTo(0.35).Within(1e-9));

                // Confirm Glyco task TOML is written.
                string glycoTaskTomlPath = Path.Combine(outputRoot, "Task Settings", "Glycoconfig.toml");
                Assert.That(File.Exists(glycoTaskTomlPath), Is.True, "Glyco task config toml was not written.");
            }
            finally
            {
                if (Directory.Exists(outputRoot))
                {
                    Directory.Delete(outputRoot, true);
                }
            }

        }

        [Test]
        public static void IsCommentOrBlank_ExcelQuotedHashLine_IsTreatedAsComment()
        {
            // When a file containing '#'-prefixed comment lines is saved through Microsoft Excel,
            // Excel may prepend a double-quote so the line looks like  "# MY COMMENT  instead of
            // # MY COMMENT.  GlycanDatabase.IsCommentOrBlank must recognise both forms.

            var method = typeof(GlycanDatabase).GetMethod(
                "IsCommentOrBlank",
                BindingFlags.NonPublic | BindingFlags.Static);

            Assert.That(method, Is.Not.Null, "IsCommentOrBlank method not found via reflection.");

            // Helper to invoke the private method
            bool Invoke(string line) => (bool)method.Invoke(null, new object[] { line });

            // Standard comment lines — must remain comments
            Assert.That(Invoke("# plain comment"),         Is.True,  "Plain '#' line should be a comment.");
            Assert.That(Invoke("  # indented comment"),    Is.True,  "Indented '#' line should be a comment.");

            // Excel-wrapped comment lines — the fix under test
            Assert.That(Invoke("\"# Excel-wrapped comment"),   Is.True, "Excel-quoted '#' line should be a comment.");
            Assert.That(Invoke("  \"# indented Excel-quoted"), Is.True, "Indented Excel-quoted '#' line should be a comment.");

            // Blank / whitespace lines — must still be treated as blank
            Assert.That(Invoke(""),    Is.True, "Empty string should be blank.");
            Assert.That(Invoke("   "), Is.True, "Whitespace-only string should be blank.");

            // Data lines — must NOT be treated as comments
            Assert.That(Invoke("HexNAc(2)Hex(5)"), Is.False, "Data line should not be a comment.");
            Assert.That(Invoke("Name\tA\t176.03"),  Is.False, "Header line should not be a comment.");
        }

    }
}
