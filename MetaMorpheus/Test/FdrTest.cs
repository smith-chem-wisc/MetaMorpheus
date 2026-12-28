using Chemistry;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using Chromatography.RetentionTimePrediction.SSRCalc;
using EngineLayer;
using EngineLayer.ClassicSearch;
using EngineLayer.FdrAnalysis;
using EngineLayer.SpectrumMatch;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics;
using Omics.BioPolymer;
using Omics.Digestion;
using Omics.Fragmentation;
using Omics.Modifications;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using TaskLayer;
using UsefulProteomicsDatabases;

namespace Test
{
    [TestFixture]
    public static class FdrTest
    {
        /// <summary>
        /// QValueNotch_IsSet_OnlyOnUnambiguousPSMs_BeforeDisambiguation_Inverted forces the process-wide
        /// FdrAnalysisEngine.QvalueThresholdOverride on and turns it off on its last line, which a failing assertion
        /// skips. See SearchEngineTests.ResetQvalueThresholdOverride for what a leak does.
        /// </summary>
        [TearDown]
        public static void ResetQvalueThresholdOverride()
        {
            typeof(FdrAnalysisEngine).GetProperty("QvalueThresholdOverride").SetValue(null, false);
        }

        [Test]
        public static void TestSeeModsThatShiftMobility()
        {
            Modification ac = new Modification(_originalId: "Acetylation");
            Modification am = new Modification(_originalId: "Ammonia loss");
            List<Modification> real = new List<Modification> { ac, am };

            Assert.That(PepAnalysisEngine.ContainsModificationsThatShiftMobility(real));
            Assert.That(PepAnalysisEngine.CountModificationsThatShiftMobility(real), Is.EqualTo(2));

            Modification fac = new Modification(_originalId: "fake Acetylation");
            Modification fam = new Modification(_originalId: "fake Ammonia loss");
            List<Modification> fake = new List<Modification> { fac, fam };

            Assert.That(!PepAnalysisEngine.ContainsModificationsThatShiftMobility(fake));
            Assert.That(PepAnalysisEngine.CountModificationsThatShiftMobility(fake), Is.EqualTo(0));

            Assert.That(PepAnalysisEngine.ContainsModificationsThatShiftMobility(real.Concat(fake)));
            Assert.That(PepAnalysisEngine.CountModificationsThatShiftMobility(real.Concat(fake)), Is.EqualTo(2));
        }

        [Test]
        public static void FdrTestMethod()
        {
            MassDiffAcceptor searchModes = new DotMassDiffAcceptor(null, new List<double> { 0, 1.0029 }, new PpmTolerance(5));
            List<string> nestedIds = new List<string>();

            Protein p = new Protein("MNKNNKNNNKNNNNK", null);
            CommonParameters commonParameters = new CommonParameters();

            var digested = p.Digest(commonParameters.DigestionParams, new List<Modification>(), new List<Modification>()).ToList();

            var pep1 = digested[0];
            var pep2 = digested[1];
            var pep3 = digested[2];
            var pep4 = digested[3];

            TestDataFile t = new TestDataFile(new List<IBioPolymerWithSetMods> { pep1, pep2, pep3 });

            MsDataScan mzLibScan1 = t.GetOneBasedScan(2);
            Ms2ScanWithSpecificMass scan1 = new Ms2ScanWithSpecificMass(mzLibScan1, pep1.MonoisotopicMass.ToMz(1), 1, null, new CommonParameters());
            SpectralMatch psm1 = new PeptideSpectralMatch(pep1, 0, 3, 0, scan1, commonParameters, new List<MatchedFragmentIon>());

            MsDataScan mzLibScan2 = t.GetOneBasedScan(4);
            Ms2ScanWithSpecificMass scan2 = new Ms2ScanWithSpecificMass(mzLibScan2, pep2.MonoisotopicMass.ToMz(1), 1, null, new CommonParameters());
            SpectralMatch psm2 = new PeptideSpectralMatch(pep2, 1, 2, 1, scan2, commonParameters, new List<MatchedFragmentIon>());

            MsDataScan mzLibScan3 = t.GetOneBasedScan(6);
            Ms2ScanWithSpecificMass scan3 = new Ms2ScanWithSpecificMass(mzLibScan3, pep3.MonoisotopicMass.ToMz(1), 1, null, new CommonParameters());
            SpectralMatch psm3 = new PeptideSpectralMatch(pep3, 0, 1, 2, scan3, commonParameters, new List<MatchedFragmentIon>());

            psm3.AddOrReplace(pep4, 1, 1, true, new List<MatchedFragmentIon>());

            var newPsms = new List<SpectralMatch> { psm1, psm2, psm3 };
            foreach (SpectralMatch psm in newPsms)
            {
                psm.ResolveAllAmbiguities();
            }

            List<(string fileName, CommonParameters fileSpecificParameters)> fsp = new List<(string fileName, CommonParameters fileSpecificParameters)> { ("filename", new CommonParameters()) };

            FdrAnalysisEngine fdr = new FdrAnalysisEngine(newPsms, searchModes.NumNotches, new CommonParameters(), fsp, nestedIds);

            fdr.Run();

            // Notch ambiguous should not have values set until resolved. 
            var notchAmbiguous = newPsms[2];
            Assert.That(notchAmbiguous.FdrInfo.CumulativeTargetNotch, Is.EqualTo(0));
            Assert.That(notchAmbiguous.FdrInfo.CumulativeDecoyNotch, Is.EqualTo(0));
            Assert.That(notchAmbiguous.FdrInfo.QValueNotch, Is.EqualTo(2));
            notchAmbiguous.ResolveAllAmbiguities();

            Assert.That(searchModes.NumNotches, Is.EqualTo(2));
            Assert.That(newPsms[0].FdrInfo.CumulativeDecoyNotch, Is.EqualTo(0));
            Assert.That(newPsms[0].FdrInfo.CumulativeTargetNotch, Is.EqualTo(1));
            Assert.That(newPsms[1].FdrInfo.CumulativeDecoyNotch, Is.EqualTo(0));
            Assert.That(newPsms[1].FdrInfo.CumulativeTargetNotch, Is.EqualTo(1));
            Assert.That(newPsms[2].FdrInfo.CumulativeDecoyNotch, Is.EqualTo(0));
            Assert.That(newPsms[2].FdrInfo.CumulativeTargetNotch, Is.EqualTo(1.5));

            Assert.That(newPsms[0].FdrInfo.CumulativeDecoy, Is.EqualTo(0));
            Assert.That(newPsms[0].FdrInfo.CumulativeTarget, Is.EqualTo(1));
            Assert.That(newPsms[1].FdrInfo.CumulativeDecoy, Is.EqualTo(0));
            Assert.That(newPsms[1].FdrInfo.CumulativeTarget, Is.EqualTo(2));
            Assert.That(newPsms[2].FdrInfo.CumulativeDecoy, Is.EqualTo(0));
            Assert.That(newPsms[2].FdrInfo.CumulativeTarget, Is.EqualTo(3));
        }

        [Test]
        public static void FdrAnalysisEngineFileSpecificParametersNotNull()
        {
            MassDiffAcceptor searchModes = new DotMassDiffAcceptor(null, new List<double> { 0, 1.0029 }, new PpmTolerance(5));
            List<string> nestedIds = new List<string>();

            Protein p = new Protein("MNKNNKNNNKNNNNK", null);
            CommonParameters commonParameters = new CommonParameters();

            var digested = p.Digest(commonParameters.DigestionParams, new List<Modification>(), new List<Modification>()).ToList();

            var pep1 = digested[0];
            var pep2 = digested[1];
            var pep3 = digested[2];
            var pep4 = digested[3];

            TestDataFile t = new TestDataFile(new List<IBioPolymerWithSetMods> { pep1, pep2, pep3 });

            MsDataScan mzLibScan1 = t.GetOneBasedScan(2);
            Ms2ScanWithSpecificMass scan1 = new Ms2ScanWithSpecificMass(mzLibScan1, pep1.MonoisotopicMass.ToMz(1), 1, null, new CommonParameters());
            SpectralMatch psm1 = new PeptideSpectralMatch(pep1, 0, 3, 0, scan1, commonParameters, new List<MatchedFragmentIon>());

            MsDataScan mzLibScan2 = t.GetOneBasedScan(4);
            Ms2ScanWithSpecificMass scan2 = new Ms2ScanWithSpecificMass(mzLibScan2, pep2.MonoisotopicMass.ToMz(1), 1, null, new CommonParameters());
            SpectralMatch psm2 = new PeptideSpectralMatch(pep2, 1, 2, 1, scan2, commonParameters, new List<MatchedFragmentIon>());

            MsDataScan mzLibScan3 = t.GetOneBasedScan(6);
            Ms2ScanWithSpecificMass scan3 = new Ms2ScanWithSpecificMass(mzLibScan3, pep3.MonoisotopicMass.ToMz(1), 1, null, new CommonParameters());
            SpectralMatch psm3 = new PeptideSpectralMatch(pep3, 0, 1, 2, scan3, commonParameters, new List<MatchedFragmentIon>());

            psm3.AddOrReplace(pep4, 1, 1, true, new List<MatchedFragmentIon>());

            var newPsms = new List<SpectralMatch> { psm1, psm2, psm3 };
            foreach (SpectralMatch psm in newPsms)
            {
                psm.ResolveAllAmbiguities();
            }

            Assert.Throws<ArgumentNullException>(() => new FdrAnalysisEngine(newPsms, searchModes.NumNotches, new CommonParameters(), null, nestedIds));
        }


        [Test]
        public static void TestComputePEPValue()
        {
            var variableModifications = new List<Modification>();
            var fixedModifications = new List<Modification>();
            var origDataFile = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML");
            MyFileManager myFileManager = new MyFileManager(true);
            CommonParameters CommonParameters = new CommonParameters(digestionParams: new DigestionParams());
            SearchParameters SearchParameters = new SearchParameters();
            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>();
            fsp.Add(("TaGe_SA_HeLa_04_subset_longestSeq.mzML", CommonParameters));

            var myMsDataFile = myFileManager.LoadFile(origDataFile, CommonParameters);
            var searchModes = new SinglePpmAroundZeroSearchMode(5);
            List<Protein> proteinList = ProteinDbLoader.LoadProteinFasta(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\hela_snip_for_unitTest.fasta"), true, DecoyType.Reverse, false, out var dbErrors, ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotGeneNameRegex,
                    ProteinDbLoader.UniprotOrganismRegex, -1);
            var listOfSortedms2Scans = MetaMorpheusTask.GetMs2Scans(myMsDataFile, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML", CommonParameters).OrderBy(b => b.PrecursorMass).ToArray();
            SpectralMatch[] allPsmsArray = new PeptideSpectralMatch[listOfSortedms2Scans.Length];
            new ClassicSearchEngine(allPsmsArray, listOfSortedms2Scans, variableModifications, fixedModifications, null, null, null,
                proteinList, searchModes, CommonParameters, fsp, null, new List<string>(), SearchParameters.WriteSpectralLibrary).Run();
            FdrAnalysisResults fdrResultsClassicDelta = (FdrAnalysisResults)(new FdrAnalysisEngine(allPsmsArray.Where(p => p != null).ToList(), 1,
                CommonParameters, fsp, new List<string>()).Run());

            var nonNullPsms = allPsmsArray.Where(p => p != null).ToList();

            var maxScore = nonNullPsms.Select(n => n.Score).Max();
            SpectralMatch maxScorePsm = nonNullPsms.Where(n => n.Score == maxScore).First();

            Dictionary<string, int> sequenceToPsmCount = new Dictionary<string, int>();


            List<string> sequences = new List<string>();
            foreach (SpectralMatch psm in nonNullPsms)
            {
                var ss = psm.BestMatchingBioPolymersWithSetMods.Select(b => b.SpecificBioPolymer.FullSequence).ToList();
                sequences.Add(String.Join("|", ss));
            }

            var s = sequences.GroupBy(i => i);

            foreach (var grp in s)
            {
                sequenceToPsmCount.Add(grp.Key, grp.Count());
            }

            Dictionary<string, Dictionary<int, Tuple<double, double>>> fileSpecificRetTimeHI_behavior = new Dictionary<string, Dictionary<int, Tuple<double, double>>>();
            Dictionary<string, Dictionary<int, Tuple<double, double>>> fileSpecificRetTemHI_behaviorModifiedPeptides = new Dictionary<string, Dictionary<int, Tuple<double, double>>>();

            //average hydrophobicity, standard deviation hydrophobicity
            Tuple<double, double> at = new Tuple<double, double>(33.0, 1.0);

            Dictionary<int, Tuple<double, double>> HI_Time_avg_dev = new Dictionary<int, Tuple<double, double>>
            {
                { 154, at }
            };

            fileSpecificRetTimeHI_behavior.Add("TaGe_SA_HeLa_04_subset_longestSeq.mzML", HI_Time_avg_dev);

            int chargeStateMode = 4;
            var bestMatch = maxScorePsm.BestMatchingBioPolymersWithSetMods.First();
            Dictionary<string, float> massError = new Dictionary<string, float>
            {
                { Path.GetFileName(maxScorePsm.FullFilePath), 0 }
            };

            // Set values within PEP_Analysis through reflection
            PepAnalysisEngine pepEngine = new PepAnalysisEngine(nonNullPsms, "standard", fsp, Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\"));
            var pepEngineProperties = pepEngine.GetType().GetProperties();
            foreach (var p in pepEngineProperties)
            {
                switch (p.Name)
                {
                    case "FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified":
                        p.SetValue(pepEngine, fileSpecificRetTimeHI_behavior);
                        break;
                    case "FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified":
                        p.SetValue(pepEngine, fileSpecificRetTimeHI_behavior);
                        break;
                    case "ChargeStateMode":
                        p.SetValue(pepEngine, chargeStateMode);
                        break;
                    case "FileSpecificMedianFragmentMassErrors":
                        p.SetValue(pepEngine, massError);
                        break;
                    default:
                        break;
                }
            }

            var maxPsmData = pepEngine.CreateOnePsmDataEntry("standard", maxScorePsm, bestMatch, !bestMatch.IsDecoy);
            Assert.That(maxScorePsm.BestMatchingBioPolymersWithSetMods.Count() - 1, Is.EqualTo(maxPsmData.Ambiguity));
            double normalizationFactor = (double)bestMatch.SpecificBioPolymer.BaseSequence.Length;
            float maxPsmDeltaScore = (float)Math.Round(maxScorePsm.DeltaScore / normalizationFactor * 10.0, 0);
            Assert.That(maxPsmDeltaScore, Is.EqualTo(maxPsmData.DeltaScore).Within(0.05));
            float maxPsmIntensity = Math.Min(50, (float)Math.Round((maxScorePsm.Score - (int)maxScorePsm.Score) / normalizationFactor * 100.0, 0));
            Assert.That(maxPsmIntensity, Is.EqualTo(maxPsmData.Intensity).Within(0.05));
            Assert.That(maxPsmData.HydrophobicityZScore, Is.EqualTo(52.0).Within(0.05));
            // A retention time the predictor COULD produce must be marked available.
            Assert.That(maxPsmData.HasHydrophobicity, Is.EqualTo(1));

            // And a peptidoform the predictor cannot represent must be marked UNavailable, rather than being
            // scored as though its predicted hydrophobicity were zero. Zero is a real and extreme value on this
            // scale, so the old `?? 0` turned "could not predict" into the maximum z-score, which the model reads
            // as strong evidence against the candidate. See PsmData.HasHydrophobicity.
            var unpredictableEngine = new PepAnalysisEngine(nonNullPsms, "standard", fsp,
                Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\"), new NeverPredictsRetentionTime());
            foreach (var p in unpredictableEngine.GetType().GetProperties())
            {
                switch (p.Name)
                {
                    case "FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified":
                        p.SetValue(unpredictableEngine, fileSpecificRetTimeHI_behavior);
                        break;
                    case "FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified":
                        p.SetValue(unpredictableEngine, fileSpecificRetTemHI_behaviorModifiedPeptides);
                        break;
                    case "ChargeStateMode":
                        p.SetValue(unpredictableEngine, chargeStateMode);
                        break;
                    case "FileSpecificMedianFragmentMassErrors":
                        p.SetValue(unpredictableEngine, massError);
                        break;
                    default:
                        break;
                }
            }
            var unpredictableData = unpredictableEngine.CreateOnePsmDataEntry("standard", maxScorePsm, bestMatch, !bestMatch.IsDecoy);
            Assert.That(unpredictableData.HasHydrophobicity, Is.EqualTo(0));

            // A bin whose reference is NaN makes the z-score NaN. It saturates like a missing value, so it must be
            // flagged like one, not marked available.
            var nanReference = new Dictionary<string, Dictionary<int, Tuple<double, double>>>
            {
                { "TaGe_SA_HeLa_04_subset_longestSeq.mzML", new Dictionary<int, Tuple<double, double>> { { 154, new Tuple<double, double>(double.NaN, 1.0) } } }
            };
            pepEngine.GetType().GetProperty("FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified").SetValue(pepEngine, nanReference);
            pepEngine.GetType().GetProperty("FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified").SetValue(pepEngine, nanReference);
            PsmData lcNanZScore = pepEngine.CreateOnePsmDataEntry("standard", maxScorePsm, bestMatch, !bestMatch.IsDecoy);
            Assert.That(lcNanZScore.HasHydrophobicity, Is.EqualTo(0));
            Assert.That(lcNanZScore.HydrophobicityZScore, Is.EqualTo(100));
            pepEngine.GetType().GetProperty("FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified").SetValue(pepEngine, fileSpecificRetTimeHI_behavior);
            pepEngine.GetType().GetProperty("FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified").SetValue(pepEngine, fileSpecificRetTimeHI_behavior);
            Assert.That(maxScorePsm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer).First().MissedCleavages, Is.EqualTo(maxPsmData.MissedCleavagesCount));
            Assert.That(maxScorePsm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer).First().AllModsOneIsNterminus.Values.Count(), Is.EqualTo(maxPsmData.ModsCount));
            Assert.That(maxScorePsm.Notch ?? 0, Is.EqualTo(maxPsmData.Notch));
            Assert.That(-Math.Abs(chargeStateMode - maxScorePsm.ScanPrecursorCharge), Is.EqualTo(maxPsmData.PrecursorChargeDiffToMode));
            Assert.That((float)0, Is.EqualTo(maxPsmData.IsVariantPeptide));

            List<SpectralMatch> psmCopyForCZETest = nonNullPsms.ToList();
            List<SpectralMatch> psmCopyForPEPFailure = nonNullPsms.ToList();
            List<SpectralMatch> psmCopyForNoOutputFolder = nonNullPsms.ToList();

            int hypothesesBeforePep = nonNullPsms.Sum(p => p.BestMatchingBioPolymersWithSetMods.Count());
            pepEngine.ComputePEPValuesForAllPSMs();
            // PEP scores; by default it does not prune ambiguous hypotheses
            Assert.That(nonNullPsms.Sum(p => p.BestMatchingBioPolymersWithSetMods.Count()), Is.EqualTo(hypothesesBeforePep));

            int trueCount = 0;

            foreach (var item in allPsmsArray.Where(p => p != null))
            {
                var b = item.FdrInfo.PEP;
                if (b >= 0.5)
                {
                    trueCount++;
                }
            }

            List<SpectralMatch> moreNonNullPSMs = new List<SpectralMatch>();

            for (int i = 0; i < 3; i++)
            {
                foreach (SpectralMatch psm in nonNullPsms)
                {
                    moreNonNullPSMs.Add(psm);
                }
            }


            pepEngine = new PepAnalysisEngine(moreNonNullPSMs, "standard", fsp, Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\"));
            string metrics = pepEngine.ComputePEPValuesForAllPSMs();
            Assert.That(32 >= trueCount);

            //Test Variant Peptide as Input is identified as such as part of PEP calculation input much of the next several lines simply necessry to create a psm.

            var anMzSpectrum = new MzSpectrum(new double[] { 1, 1 }, new double[] { 2, 2 }, true);
            Ms2ScanWithSpecificMass scan = new Ms2ScanWithSpecificMass(new MsDataScan(anMzSpectrum, 1, 1, true, Polarity.Negative, 2, null, "", MZAnalyzerType.Orbitrap, 2, null, null, null), 1, 1, "path", new CommonParameters());
            Protein variantProtein = new Protein("MPEPPPTIDE", "protein3", sequenceVariations: new List<SequenceVariation> { new SequenceVariation(4, 6, "PPP", "P", @"1\t50000000\t.\tA\tG\t.\tPASS\tANN=G||||||||||||||||\tGT:AD:DP\t1/1:30,30:30", null) });
            IBioPolymerWithSetMods varPep = variantProtein.GetVariantBioPolymers().SelectMany(p => p.Digest(CommonParameters.DigestionParams, null, null)).FirstOrDefault();

            Product prod = new Product(ProductType.b, FragmentationTerminus.N, 1, 1, 1, 0);
            List<MatchedFragmentIon> mfi = new List<MatchedFragmentIon> { new MatchedFragmentIon(prod, 1, 1.0, 1) };

            SpectralMatch variantPSM = new PeptideSpectralMatch(varPep, 0, maxScorePsm.Score, maxScorePsm.ScanIndex, scan, new CommonParameters(), mfi);

            sequenceToPsmCount = new Dictionary<string, int>();
            sequences = new List<string>();
            nonNullPsms.Add(variantPSM);
            foreach (SpectralMatch psm in nonNullPsms)
            {
                var ss = psm.BestMatchingBioPolymersWithSetMods.Select(b => b.SpecificBioPolymer.FullSequence).ToList();
                sequences.Add(String.Join("|", ss));
            }

            s = sequences.GroupBy(i => i);

            foreach (var grp in s)
            {
                sequenceToPsmCount.Add(grp.Key, grp.Count());
            }
            var variantMatch = variantPSM.BestMatchingBioPolymersWithSetMods.First();

            massError.Add(Path.GetFileName(variantPSM.FullFilePath), 0);

            // edit the FileSpecificMedianFragmentMassErrors property of PEP_Analysis_Cross_Validation to include the mass error for the variant peptide file
            pepEngineProperties = pepEngine.GetType().GetProperties();
            foreach (var p in pepEngineProperties)
            {
                switch (p.Name)
                {
                    case "FileSpecificMedianFragmentMassErrors":
                        p.SetValue(pepEngine, massError);
                        break;
                    default:
                        break;
                }
            }


            PsmData variantPsmData = pepEngine.CreateOnePsmDataEntry("standard", variantPSM, variantMatch, !maxScorePsm.IsDecoy);

            Assert.That(variantPsmData.IsVariantPeptide, Is.EqualTo((float)1));

            //TEST CZE
            fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>();
            var cp = new CommonParameters(separationType: "CZE");

            fsp.Add((origDataFile, cp));


            trueCount = 0;

            foreach (var item in psmCopyForCZETest.Where(p => p != null))
            {
                var b = item.FdrInfo.PEP;
                if (b >= 0.5)
                {
                    trueCount++;
                }
            }

            List<SpectralMatch> moreNonNullPSMsCZE = new List<SpectralMatch>();

            for (int i = 0; i < 3; i++)
            {
                foreach (SpectralMatch psm in psmCopyForCZETest)
                {
                    moreNonNullPSMsCZE.Add(psm);
                }
            }

            pepEngine = new PepAnalysisEngine(moreNonNullPSMsCZE, "standard", fsp, Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\"));
            metrics = pepEngine.ComputePEPValuesForAllPSMs();
            Assert.That(32 >= trueCount);

            // CZE: HasHydrophobicity means what it means for LC. It is 1 only when the mobility z-score was actually
            // computed, and 0 when this file and retention-time bin have no reference distribution, so that the
            // z-score is just the saturated maximum standing in for a missing value.
            var czeReference = pepEngine.GetType().GetProperty("FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE");
            czeReference.SetValue(pepEngine, new Dictionary<string, Dictionary<int, Tuple<double, double>>>
            {
                { Path.GetFileName(maxScorePsm.FullFilePath), new Dictionary<int, Tuple<double, double>> { { (int)(2 * Math.Round(maxScorePsm.ScanRetentionTime / 2d, 0)), at } } }
            });
            Assert.That(pepEngine.CreateOnePsmDataEntry("standard", maxScorePsm, bestMatch, !bestMatch.IsDecoy).HasHydrophobicity, Is.EqualTo(1));

            // Missing bin: the file has a reference distribution, but not for this PSM's retention-time bin. This
            // is the state ComputeMobilityValues builds when no confident target landed in that bin.
            int otherBin = (int)(2 * Math.Round(maxScorePsm.ScanRetentionTime / 2d, 0)) + 2;
            czeReference.SetValue(pepEngine, new Dictionary<string, Dictionary<int, Tuple<double, double>>>
            {
                { Path.GetFileName(maxScorePsm.FullFilePath), new Dictionary<int, Tuple<double, double>> { { otherBin, at } } }
            });
            PsmData czeWithoutBin = pepEngine.CreateOnePsmDataEntry("standard", maxScorePsm, bestMatch, !bestMatch.IsDecoy);
            Assert.That(czeWithoutBin.HasHydrophobicity, Is.EqualTo(0));
            Assert.That(czeWithoutBin.HydrophobicityZScore, Is.EqualTo(100));

            // NaN reference in the PSM's bin: the z-score is NaN and saturates, so the flag must be 0, as for LC.
            czeReference.SetValue(pepEngine, new Dictionary<string, Dictionary<int, Tuple<double, double>>>
            {
                { Path.GetFileName(maxScorePsm.FullFilePath), new Dictionary<int, Tuple<double, double>> { { (int)(2 * Math.Round(maxScorePsm.ScanRetentionTime / 2d, 0)), new Tuple<double, double>(double.NaN, 1.0) } } }
            });
            PsmData czeNanZScore = pepEngine.CreateOnePsmDataEntry("standard", maxScorePsm, bestMatch, !bestMatch.IsDecoy);
            Assert.That(czeNanZScore.HasHydrophobicity, Is.EqualTo(0));
            Assert.That(czeNanZScore.HydrophobicityZScore, Is.EqualTo(100));

            // Missing file: no reference distribution for this file at all.
            czeReference.SetValue(pepEngine, new Dictionary<string, Dictionary<int, Tuple<double, double>>>());
            PsmData czeWithoutReference = pepEngine.CreateOnePsmDataEntry("standard", maxScorePsm, bestMatch, !bestMatch.IsDecoy);
            Assert.That(czeWithoutReference.HasHydrophobicity, Is.EqualTo(0));
            Assert.That(czeWithoutReference.HydrophobicityZScore, Is.EqualTo(100));

            //TEST PEP calculation failure
            psmCopyForPEPFailure.RemoveAll(x => x.IsDecoy);
            pepEngine = new PepAnalysisEngine(psmCopyForPEPFailure, "standard", fsp, Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\"));
            string result = pepEngine.ComputePEPValuesForAllPSMs();
            // The message goes on to give the training counts behind the failure
            Assert.That(result, Does.StartWith("Posterior error probability analysis failed. This can occur for small data sets when some sample groups are missing positive or negative training examples."));

            //Run PEP with no output folder;
            //There is no assertion here. We simply want to show that PEP calculation does not fail with null folder.
            string outputFolder = null;
            pepEngine = new PepAnalysisEngine(psmCopyForNoOutputFolder, "standard", fsp, outputFolder);
            string nullOutputFolderResults = pepEngine.ComputePEPValuesForAllPSMs();
        }

        /// <summary>
        /// A full PEP run, then disambiguation by PEP, as glyco, crosslink and nonspecific searches run them. PEP records
        /// a PEP on every hypothesis and removes none. Disambiguation must not change any match's PEP (it never drops a
        /// match's best hypothesis), and its results must report the count of hypotheses it removed.
        /// </summary>
        [Test]
        public static void DisambiguationByPep_RemovesHypothesesButChangesNoPep()
        {
            List<SpectralMatch> Search(out List<(string fileName, CommonParameters fileSpecificParameters)> fsp)
            {
                var commonParameters = new CommonParameters(digestionParams: new DigestionParams());
                fsp = new List<(string fileName, CommonParameters fileSpecificParameters)> { ("TaGe_SA_HeLa_04_subset_longestSeq.mzML", commonParameters) };
                var dataFile = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML");
                var msDataFile = new MyFileManager(true).LoadFile(dataFile, commonParameters);
                List<Protein> proteins = ProteinDbLoader.LoadProteinFasta(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\hela_snip_for_unitTest.fasta"), true, DecoyType.Reverse, false, out _,
                    ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotGeneNameRegex, ProteinDbLoader.UniprotOrganismRegex, -1);
                var scans = MetaMorpheusTask.GetMs2Scans(msDataFile, dataFile, commonParameters).OrderBy(b => b.PrecursorMass).ToArray();
                SpectralMatch[] psmArray = new PeptideSpectralMatch[scans.Length];
                new ClassicSearchEngine(psmArray, scans, new List<Modification>(), new List<Modification>(), null, null, null,
                    proteins, new SinglePpmAroundZeroSearchMode(5), commonParameters, fsp, null, new List<string>(), false).Run();
                var psms = psmArray.Where(p => p != null).ToList();
                // Make some matches ambiguous: a decoy peptide as a second hypothesis at the same score.
                var decoyPeptides = psms.Where(p => p.IsDecoy).Select(p => p.BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer).ToList();
                foreach (var (psm, decoy) in psms.Where(p => !p.IsDecoy).Zip(decoyPeptides).Take(30))
                {
                    psm.AddOrReplace(decoy, psm.Score, 0, true, psm.BestMatchingBioPolymersWithSetMods.First().MatchedIons);
                    psm.ResolveAllAmbiguities();
                }
                new FdrAnalysisEngine(psms, 1, commonParameters, fsp, new List<string>()).Run();
                return psms;
            }
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\");

            var keptPsms = Search(out var fsp);
            int hypothesesBefore = keptPsms.Sum(p => p.BestMatchingBioPolymersWithSetMods.Count());
            new PepAnalysisEngine(keptPsms, "standard", fsp, outputFolder).ComputePEPValuesForAllPSMs();

            // PEP removes nothing, and each match's PEP is its best hypothesis's
            Assert.That(keptPsms.Sum(p => p.BestMatchingBioPolymersWithSetMods.Count()), Is.EqualTo(hypothesesBefore));
            Assert.That(keptPsms.SelectMany(p => p.BestMatchingBioPolymersWithSetMods).All(h => h.PEP.HasValue));
            Assert.That(keptPsms.Select(p => p.BestMatchingBioPolymersWithSetMods.Min(h => h.PEP!.Value)),
                Is.EqualTo(keptPsms.Select(p => p.PsmFdrInfo.PEP)));

            var prunedPsms = Search(out fsp);
            new PepAnalysisEngine(prunedPsms, "standard", fsp, outputFolder).ComputePEPValuesForAllPSMs();
            var results = (DisambiguationEngineResults)new DisambiguationEngine(prunedPsms, fsp.First().fileSpecificParameters, fsp, new List<string>(),
                AbsolutePepGapRule.PepEngineRule).Run();
            int removed = hypothesesBefore - prunedPsms.Sum(p => p.BestMatchingBioPolymersWithSetMods.Count());

            Assert.That(removed, Is.GreaterThan(0), "the fixture must have hypotheses to remove");
            Assert.That(results.RemovedByPEP, Is.EqualTo(removed));
            Assert.That(results.ToString(), Does.Contain($"removed by PEP: {removed}"));
            Assert.That(prunedPsms.Select(p => p.PsmFdrInfo.PEP), Is.EqualTo(keptPsms.Select(p => p.PsmFdrInfo.PEP)));
        }

        /// <summary>
        /// With no PEP rule, the engine removes nothing by PEP and its results carry no PEP line, so a search that does
        /// not ask for it writes what it wrote before.
        /// </summary>
        [Test]
        public static void DisambiguationEngine_WithoutPepRule_RemovesNothingByPep()
        {
            var (psm, hypotheses) = PsmWithFourSameNotchHypotheses(0, 0.2, 0.01, 0.3);
            var results = (DisambiguationEngineResults)new DisambiguationEngine(new List<SpectralMatch> { psm }, new CommonParameters(),
                new List<(string, CommonParameters)>(), new List<string>()).Run();

            Assert.That(results.RemovedByPEP, Is.Null);
            Assert.That(results.ToString(), Does.Not.Contain("by PEP"));
            Assert.That(psm.BestMatchingBioPolymersWithSetMods, Is.EquivalentTo(hypotheses));
        }

        /// <summary>
        /// Removes exactly the hypotheses the rule names, when more than one goes from one match. The PEP engine's own
        /// removal indexed an unchanging copy of the hypotheses as if it shrank, so with two removals it removed the
        /// wrong one and still counted two.
        /// </summary>
        [Test]
        public static void DisambiguationByPep_RemovesEveryHypothesisTheRuleNames()
        {
            var (psm, hypotheses) = PsmWithFourSameNotchHypotheses(0, 0.2, 0.01, 0.3);
            var results = (DisambiguationEngineResults)new DisambiguationEngine(new List<SpectralMatch> { psm }, new CommonParameters(),
                new List<(string, CommonParameters)>(), new List<string>(), AbsolutePepGapRule.PepEngineRule).Run();

            Assert.That(results.RemovedByPEP, Is.EqualTo(2));
            Assert.That(psm.BestMatchingBioPolymersWithSetMods, Is.EquivalentTo(new[] { hypotheses[0], hypotheses[2] }));
        }

        /// <summary>
        /// A match whose hypotheses do not all carry a PEP was not scored by PEP, and is left alone.
        /// </summary>
        [Test]
        public static void DisambiguationByPep_SkipsAMatchWithoutPeps()
        {
            var (psm, hypotheses) = PsmWithFourSameNotchHypotheses(0, 0.2, 0.01, 0.3);
            hypotheses[3].PEP = null;
            var results = (DisambiguationEngineResults)new DisambiguationEngine(new List<SpectralMatch> { psm }, new CommonParameters(),
                new List<(string, CommonParameters)>(), new List<string>(), AbsolutePepGapRule.PepEngineRule).Run();

            Assert.That(results.RemovedByPEP, Is.EqualTo(0));
            Assert.That(psm.BestMatchingBioPolymersWithSetMods.Count(), Is.EqualTo(4));
        }

        [Test]
        public static void AbsolutePepGapRule_RemovesOnlyHypothesesMoreThanTheGapAboveTheBest()
        {
            var (_, hypotheses) = PsmWithFourSameNotchHypotheses(0.1, 0.14, 0.16, 0.4);
            var removed = new AbsolutePepGapRule(0.05).HypothesesToRemove(hypotheses).ToList();

            // the best is never removed
            Assert.That(removed, Is.EquivalentTo(new[] { hypotheses[2], hypotheses[3] }));
        }

        /// <summary>
        /// One match with four equal-score hypotheses at the same notch (four peptides of one protein), each given the
        /// PEP at its position, as the PEP engine would record them. Same notch, so disambiguation by notch q-value
        /// does not touch them.
        /// </summary>
        private static (SpectralMatch Psm, List<SpectralMatchHypothesis> Hypotheses) PsmWithFourSameNotchHypotheses(params double[] peps)
        {
            Ms2ScanWithSpecificMass scan = new Ms2ScanWithSpecificMass(
                new MsDataScan(
                    new MzSpectrum(new double[] { }, new double[] { }, false),
                    2, 1, true, Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap, double.NaN, null, null, "scan=1", double.NaN, null, null, double.NaN, null, DissociationType.AnyActivationType, 1, null),
                100, 1, null, new CommonParameters(), null);

            var protein = new Protein("PEPTIDEK", "ACCESSION", "ORGANISM");
            var peptides = Enumerable.Range(2, 4).Select(end => new PeptideWithSetModifications(protein, new DigestionParams(), 1, end,
                CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0)).ToList();

            SpectralMatch psm = new PeptideSpectralMatch(peptides[0], 0, 1, 1, scan, new CommonParameters(), new List<MatchedFragmentIon>());
            foreach (var peptide in peptides.Skip(1))
            {
                psm.AddOrReplace(peptide, 1, 0, true, new List<MatchedFragmentIon>());
            }
            psm.SetFdrValues(1, 0, 0, 1, 0, 0, 1, 0);
            psm.PeptideFdrInfo = new FdrInfo();

            var hypotheses = psm.BestMatchingBioPolymersWithSetMods.ToList();
            for (int i = 0; i < hypotheses.Count; i++)
            {
                hypotheses[i].PEP = peps[i];
            }
            return (psm, hypotheses);
        }

        [Test]
        public static void TestComputePEPValueTopDown()
        {
            //just making sure that topdown data goes through the pep calculator without crashing.
            CommonParameters CommonParameters = new CommonParameters(
                digestionParams: new DigestionParams(protease: "top-down"),
                scoreCutoff: 1,
                assumeOrphanPeaksAreZ1Fragments: false);

            var variableModifications = new List<Modification>();
            var fixedModifications = new List<Modification>();
            List<Protein> proteinList = ProteinDbLoader.LoadProteinFasta(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\HeLaFakeTopDown.fasta"), true, DecoyType.Reverse, false, out var dbErrors,
                ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotGeneNameRegex,
                    ProteinDbLoader.UniprotOrganismRegex, -1);

            var origDataFile = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML");

            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>();
            fsp.Add(("TaGe_SA_HeLa_04_subset_longestSeq.mzML", CommonParameters));

            MyFileManager myFileManager = new MyFileManager(true);
            var myMsDataFile = myFileManager.LoadFile(origDataFile, CommonParameters);

            var searchMode = new SinglePpmAroundZeroSearchMode(5);

            var listOfSortedms2Scans = MetaMorpheusTask.GetMs2Scans(myMsDataFile, origDataFile, new CommonParameters()).OrderBy(b => b.PrecursorMass).ToArray();

            SpectralMatch[] allPsmsArray = new PeptideSpectralMatch[listOfSortedms2Scans.Length];

            bool writeSpectralLibrary = false;
            new ClassicSearchEngine(allPsmsArray, listOfSortedms2Scans, variableModifications, fixedModifications, null, null, null,
                proteinList, searchMode, CommonParameters, fsp, null, new List<string>(), writeSpectralLibrary).Run();
            var nonNullPsms = allPsmsArray.Where(p => p != null).ToList();
            List<SpectralMatch> moreNonNullPSMs = new List<SpectralMatch>();

            int reps = 10;
            for (int i = 0; i < reps; i++)
            {
                foreach (SpectralMatch psm in nonNullPsms)
                {
                    moreNonNullPSMs.Add(psm);
                }
            }

            FdrAnalysisResults fdrResultsClassicDelta = (FdrAnalysisResults)(new FdrAnalysisEngine(moreNonNullPSMs.Where(p => p != null).OrderByDescending(f => f.Score).ToList(), 1, CommonParameters, fsp, new List<string>(), analysisType: "PSM", outputFolder: Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\")).Run());

            var maxScore = nonNullPsms.Select(n => n.Score).Max();
            SpectralMatch maxScorePsm = nonNullPsms.Where(n => n.Score == maxScore).First();
            Dictionary<string, int> sequenceToPsmCount = new Dictionary<string, int>();
            List<string> sequences = new List<string>();
            foreach (SpectralMatch psm in nonNullPsms)
            {
                var ss = psm.BestMatchingBioPolymersWithSetMods.Select(b => b.SpecificBioPolymer.FullSequence).ToList();
                sequences.Add(String.Join(" | ", ss));
            }
            var s = sequences.GroupBy(i => i);

            foreach (var grp in s)
            {
                sequenceToPsmCount.Add(grp.Key, grp.Count());
            }

            Dictionary<string, Dictionary<int, Tuple<double, double>>> fileSpecificRetTimeHI_behavior = new Dictionary<string, Dictionary<int, Tuple<double, double>>>();
            Dictionary<string, Dictionary<int, Tuple<double, double>>> fileSpecificRetTemHI_behaviorModifiedPeptides = new Dictionary<string, Dictionary<int, Tuple<double, double>>>();

            int chargeStateMode = 4;
            var bestMatch = maxScorePsm.BestMatchingBioPolymersWithSetMods.First();

            Dictionary<string, float> massError = new Dictionary<string, float>
            {
                { Path.GetFileName(maxScorePsm.FullFilePath), 0 }
            };

            // Set values within PEP_Analysis through reflection
            PepAnalysisEngine pepEngine = new PepAnalysisEngine(nonNullPsms, "top-down", fsp, Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\"));
            var pepEngineProperties = pepEngine.GetType().GetProperties();
            foreach (var p in pepEngineProperties)
            {
                switch (p.Name)
                {
                    case "ChargeStateMode":
                        p.SetValue(pepEngine, chargeStateMode);
                        break;
                    case "FileSpecificMedianFragmentMassErrors":
                        p.SetValue(pepEngine, massError);
                        break;
                    default:
                        break;
                }
            }

            var maxPsmData = pepEngine.CreateOnePsmDataEntry("top-down", maxScorePsm, bestMatch, !bestMatch.SpecificBioPolymer.Parent.IsDecoy);
            Assert.That(maxScorePsm.BestMatchingBioPolymersWithSetMods.Count() - 1, Is.EqualTo(maxPsmData.Ambiguity));
            double normalizationFactor = 1;
            float maxPsmDeltaScore = (float)Math.Round(maxScorePsm.DeltaScore / normalizationFactor * 10.0, 0);
            Assert.That(maxPsmDeltaScore, Is.EqualTo(maxPsmData.DeltaScore).Within(0.05));
            float maxPsmIntensity = (float)Math.Min(50, Math.Round((maxScorePsm.Score - (int)maxScorePsm.Score) / normalizationFactor * 100.0, 0));
            Assert.That(maxPsmIntensity, Is.EqualTo(maxPsmData.Intensity).Within(0.05));
            Assert.That(maxPsmData.HydrophobicityZScore, Is.EqualTo(float.NaN));
            Assert.That(maxScorePsm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer).First().MissedCleavages, Is.EqualTo(maxPsmData.MissedCleavagesCount));
            Assert.That(maxScorePsm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer).First().AllModsOneIsNterminus.Values.Count(), Is.EqualTo(maxPsmData.ModsCount));
            Assert.That(maxScorePsm.Notch ?? 0, Is.EqualTo(maxPsmData.Notch));
            Assert.That(-Math.Abs(chargeStateMode - maxScorePsm.ScanPrecursorCharge), Is.EqualTo(maxPsmData.PrecursorChargeDiffToMode));
            Assert.That((float)0, Is.EqualTo(maxPsmData.IsVariantPeptide));
        }

        [Test]
        public static void AssignPep_TakesTheBestPredictionAndRemovesNothing()
        {
            Ms2ScanWithSpecificMass scan = new Ms2ScanWithSpecificMass(
                new MsDataScan(
                    new MzSpectrum(new double[] { }, new double[] { }, false),
                    2, 1, true, Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap, double.NaN, null, null, "scan=1", double.NaN, null, null, double.NaN, null, DissociationType.AnyActivationType, 1, null),
                100, 1, null, new CommonParameters(), null);

            PeptideWithSetModifications pwsm = new PeptideWithSetModifications(new Protein("PEPTIDE", "ACCESSION", "ORGANISM"), new DigestionParams(), 1, 2, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            SpectralMatch psm = new PeptideSpectralMatch(pwsm, 0, 1, 1, scan, new CommonParameters(), new List<MatchedFragmentIon>());
            psm.AddOrReplace(pwsm, 1, 1, true, new List<MatchedFragmentIon>());
            psm.AddOrReplace(pwsm, 1, 2, true, new List<MatchedFragmentIon>());
            psm.SetFdrValues(1, 0, 0, 1, 0, 0, 1, 0);
            psm.PeptideFdrInfo = new FdrInfo();

            // the third hypothesis sits well below the best
            List<double> pepValuePredictions = new List<double> { 1.0d, 0.99d, 0.9d };
            PepAnalysisEngine.AssignPep(psm, pepValuePredictions);

            Assert.That(psm.BestMatchingBioPolymersWithSetMods.Count(), Is.EqualTo(3));
            // PEP comes from the best hypothesis
            Assert.That(psm.PsmFdrInfo.PEP, Is.EqualTo(0).Within(1e-12));
            Assert.That(psm.PeptideFdrInfo.PEP, Is.EqualTo(0).Within(1e-12));
        }

        [Test]
        public static void TestPEP_standardDeviationsToChange()
        {
            double globalStDev = 1;
            Dictionary<int, Tuple<double, double>> stDevsToChange = new Dictionary<int, Tuple<double, double>>();
            Dictionary<int, Tuple<double, double>> averagesCommaStandardDeviations = new Dictionary<int, Tuple<double, double>>();

            averagesCommaStandardDeviations.Add(0, new Tuple<double, double>(1.0d, Double.NaN));//will get removed because NaN
            averagesCommaStandardDeviations.Add(1, new Tuple<double, double>(1.0d, 0.01d));//will get removed becuase 0.01 is too small
            averagesCommaStandardDeviations.Add(2, new Tuple<double, double>(1.0d, 1.1d));//will NOT get removed becuase its perfectly fine
            averagesCommaStandardDeviations.Add(3, new Tuple<double, double>(1.0d, 10.0d));//will  get removed becuase its too big

            PepAnalysisEngine.GetStDevsToChange(stDevsToChange, averagesCommaStandardDeviations, globalStDev);
            Assert.That(stDevsToChange.ContainsKey(0));
            Assert.That(stDevsToChange.ContainsKey(1));
            Assert.That(stDevsToChange.ContainsKey(3));
            Assert.That(stDevsToChange.Keys.Count, Is.EqualTo(3));

            PepAnalysisEngine.UpdateOutOfRangeStDevsWithGlobalAverage(stDevsToChange, averagesCommaStandardDeviations);

            Assert.That(averagesCommaStandardDeviations[0].Item2, Is.EqualTo(1.0d));
            Assert.That(averagesCommaStandardDeviations[1].Item2, Is.EqualTo(1.0d));
            Assert.That(1.1d, Is.EqualTo(averagesCommaStandardDeviations[2].Item2).Within(0.01));
            Assert.That(averagesCommaStandardDeviations[3].Item2, Is.EqualTo(1.0d));
        }

        [Test]
        public static void ReplaceBadStdevOne()
        {
            //adding a new scan that creates a psm at an isolated retention time. This will ultimately cause PEP to replace its retention time standard deviation "Z-score" with the global average.
            var variableModifications = new List<Modification>();
            var fixedModifications = new List<Modification>();
            var origDataFile = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML");
            MyFileManager myFileManager = new MyFileManager(true);
            CommonParameters CommonParameters = new CommonParameters(digestionParams: new DigestionParams(), separationType: "HPLC");

            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>();
            fsp.Add((origDataFile, CommonParameters));

            var myMsDataFile = myFileManager.LoadFile(origDataFile, CommonParameters);
            var searchModes = new SinglePpmAroundZeroSearchMode(5);
            List<Protein> proteinList = ProteinDbLoader.LoadProteinFasta(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\hela_snip_for_unitTest.fasta"), true, DecoyType.Reverse, false, out var dbErrors,
                ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotGeneNameRegex,
                    ProteinDbLoader.UniprotOrganismRegex, -1);
            var listOfSortedms2Scans = MetaMorpheusTask.GetMs2Scans(myMsDataFile, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML", CommonParameters).OrderBy(b => b.PrecursorMass).ToArray();

            Ms2ScanWithSpecificMass topMs2Scan = listOfSortedms2Scans[395];
            int newOneBasedScanNumber = 1000;
            MzRange range = new MzRange(topMs2Scan.TheScan.MassSpectrum.XArray.Min(), topMs2Scan.TheScan.MassSpectrum.XArray.Max());
            MzSpectrum mzs = new MzSpectrum(topMs2Scan.TheScan.MassSpectrum.XArray, topMs2Scan.TheScan.MassSpectrum.YArray, true);
            double newRetentionTime = topMs2Scan.TheScan.RetentionTime - 25;
            MsDataScan msd = new MsDataScan(mzs, newOneBasedScanNumber, 2, topMs2Scan.TheScan.IsCentroid, Polarity.Positive, newRetentionTime, range, "", MZAnalyzerType.Orbitrap, topMs2Scan.TheScan.TotalIonCurrent, topMs2Scan.TheScan.InjectionTime, topMs2Scan.TheScan.NoiseData, "", topMs2Scan.TheScan.SelectedIonMZ, topMs2Scan.TheScan.SelectedIonChargeStateGuess, topMs2Scan.TheScan.SelectedIonIntensity, topMs2Scan.TheScan.IsolationMz, topMs2Scan.TheScan.IsolationWidth, DissociationType.HCD, topMs2Scan.TheScan.OneBasedPrecursorScanNumber, topMs2Scan.TheScan.SelectedIonMonoisotopicGuessMz);
            Ms2ScanWithSpecificMass mwsm = new Ms2ScanWithSpecificMass(msd, topMs2Scan.PrecursorMonoisotopicPeakMz, topMs2Scan.PrecursorCharge, topMs2Scan.FullFilePath, new CommonParameters(), topMs2Scan.ExperimentalFragments);

            Ms2ScanWithSpecificMass[] extendedArray = new Ms2ScanWithSpecificMass[listOfSortedms2Scans.Length + 1];
            for (int i = 0; i < listOfSortedms2Scans.Length; i++)
            {
                extendedArray[i] = listOfSortedms2Scans[i];
            }
            extendedArray[listOfSortedms2Scans.Length] = mwsm;

            extendedArray = extendedArray.OrderBy(b => b.PrecursorMass).ToArray();

            SpectralMatch[] allPsmsArray = new PeptideSpectralMatch[extendedArray.Length];
            bool writeSpectralLibrary = false;
            new ClassicSearchEngine(allPsmsArray, extendedArray, variableModifications, fixedModifications, null, null, null,
                proteinList, searchModes, CommonParameters, fsp, null, new List<string>(), writeSpectralLibrary).Run();

            List<SpectralMatch> nonNullPsms = allPsmsArray.Where(p => p != null).ToList();
            nonNullPsms = nonNullPsms.OrderByDescending(p => p.Score).ToList();
            List<SpectralMatch> psmBloated = new List<SpectralMatch>();
            psmBloated.AddRange(nonNullPsms);
            int arrayMax = nonNullPsms.Count;
            psmBloated.AddRange(nonNullPsms.GetRange(2, arrayMax - 2));
            psmBloated.AddRange(nonNullPsms.GetRange(2, arrayMax - 2));

            FdrAnalysisResults fdrResultsClassicDelta = (FdrAnalysisResults)(new FdrAnalysisEngine(psmBloated.Where(p => p != null).ToList(), 1, CommonParameters, fsp, new List<string>(), outputFolder: Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\")).Run());
        }

        [Test]
        public static void ReplaceBadStdevTwo()
        {
            //here we are adding a really hydrophobic psm at the same time as a regular peptide so that there is a big difference in their computed hydrophobicities. The stdev of these hydrophobicities is out of whach the the collective and so it needs to get replaced by the global average

            var variableModifications = new List<Modification>();
            var fixedModifications = new List<Modification>();
            var origDataFile = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML");
            MyFileManager myFileManager = new MyFileManager(true);
            CommonParameters CommonParameters = new CommonParameters(digestionParams: new DigestionParams());
            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>();
            fsp.Add((origDataFile, CommonParameters));

            var myMsDataFile = myFileManager.LoadFile(origDataFile, CommonParameters);
            var searchModes = new SinglePpmAroundZeroSearchMode(5);
            List<Protein> proteinList = ProteinDbLoader.LoadProteinFasta(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\hela_snip_for_unitTest.fasta"), true, DecoyType.Reverse, false, out var dbErrors,
                ProteinDbLoader.UniprotAccessionRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotFullNameRegex, ProteinDbLoader.UniprotGeneNameRegex,
                    ProteinDbLoader.UniprotOrganismRegex, -1);
            var listOfSortedms2Scans = MetaMorpheusTask.GetMs2Scans(myMsDataFile, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML", CommonParameters).OrderBy(b => b.PrecursorMass).ToArray();

            //adding a new scan that creates a psm at an isolated retention time. This will ultimately cause PEP to replace its retention time standard deviation "Z-score" with the global average.
            Ms2ScanWithSpecificMass topMs2Scan = listOfSortedms2Scans[395];
            int newOneBasedScanNumber = 1000;
            MzRange range = new MzRange(topMs2Scan.TheScan.MassSpectrum.XArray.Min(), topMs2Scan.TheScan.MassSpectrum.XArray.Max());
            MzSpectrum mzs = new MzSpectrum(topMs2Scan.TheScan.MassSpectrum.XArray, topMs2Scan.TheScan.MassSpectrum.YArray, true);
            double newRetentionTime = topMs2Scan.TheScan.RetentionTime - 25;
            MsDataScan msd = new MsDataScan(mzs, newOneBasedScanNumber, 2, topMs2Scan.TheScan.IsCentroid, Polarity.Positive, newRetentionTime, range, "", MZAnalyzerType.Orbitrap, topMs2Scan.TheScan.TotalIonCurrent, topMs2Scan.TheScan.InjectionTime, topMs2Scan.TheScan.NoiseData, "", topMs2Scan.TheScan.SelectedIonMZ, topMs2Scan.TheScan.SelectedIonChargeStateGuess, topMs2Scan.TheScan.SelectedIonIntensity, topMs2Scan.TheScan.IsolationMz, topMs2Scan.TheScan.IsolationWidth, DissociationType.HCD, topMs2Scan.TheScan.OneBasedPrecursorScanNumber, topMs2Scan.TheScan.SelectedIonMonoisotopicGuessMz);
            Ms2ScanWithSpecificMass mwsm = new Ms2ScanWithSpecificMass(msd, topMs2Scan.PrecursorMonoisotopicPeakMz, topMs2Scan.PrecursorCharge, topMs2Scan.FullFilePath, new CommonParameters(), topMs2Scan.ExperimentalFragments);

            Ms2ScanWithSpecificMass[] extendedArray = new Ms2ScanWithSpecificMass[listOfSortedms2Scans.Length + 1];
            for (int i = 0; i < listOfSortedms2Scans.Length; i++)
            {
                extendedArray[i] = listOfSortedms2Scans[i];
            }
            extendedArray[listOfSortedms2Scans.Length] = mwsm;

            extendedArray = extendedArray.OrderBy(b => b.PrecursorMass).ToArray();

            SpectralMatch[] allPsmsArray = new PeptideSpectralMatch[extendedArray.Length];
            bool writeSpectralLibrary = false;
            new ClassicSearchEngine(allPsmsArray, extendedArray, variableModifications, fixedModifications, null, null, null,
                proteinList, searchModes, CommonParameters, fsp, null, new List<string>(), writeSpectralLibrary).Run();

            List<SpectralMatch> nonNullPsms = allPsmsArray.Where(p => p != null).ToList();
            nonNullPsms = nonNullPsms.OrderByDescending(p => p.Score).ToList();
            List<SpectralMatch> psmBloated = new List<SpectralMatch>();
            psmBloated.AddRange(nonNullPsms);
            int arrayMax = nonNullPsms.Count;
            psmBloated.AddRange(nonNullPsms.GetRange(2, arrayMax - 2));
            psmBloated.AddRange(nonNullPsms.GetRange(2, arrayMax - 2));
            SpectralMatch pp = psmBloated.OrderBy(p => p.ScanRetentionTime).First();

            PeptideWithSetModifications newPwsmTwo = new PeptideWithSetModifications(new Protein("WAGVLPWFPWAAVVWGFWF", "ACCESSION", "ORGANISM"), new DigestionParams(), 1, 2, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            SpectralMatch newPsmTwo = new PeptideSpectralMatch(newPwsmTwo, pp.BestMatchingBioPolymersWithSetMods.First().Notch, pp.Score, pp.ScanIndex, mwsm, new CommonParameters(), pp.MatchedFragmentIons);

            psmBloated.Add(newPsmTwo);

            FdrAnalysisResults fdrResultsClassicDelta = (FdrAnalysisResults)(new FdrAnalysisEngine(psmBloated.Where(p => p != null).ToList(), 1, CommonParameters, fsp, new List<string>(), outputFolder: Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\")).Run());
        }

        [Test]
        public static void TestRemoveThisAmbiguousePeptide()
        {
            Ms2ScanWithSpecificMass scanB = new Ms2ScanWithSpecificMass(
                new MsDataScan(
                    new MzSpectrum(new double[] { }, new double[] { }, false),
                    2, 1, true, Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap, double.NaN, null, null, "scan=1", double.NaN, null, null, double.NaN, null, DissociationType.AnyActivationType, 1, null),
                100, 1, null, new CommonParameters(), null);

            SpectralMatch psm1 = new PeptideSpectralMatch(new PeptideWithSetModifications(new Protein("PEPTIDE", "ACCESSION", "ORGANISM"), new DigestionParams(), 1, 2, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0), 0, 10, 1, scanB, new CommonParameters(), new List<MatchedFragmentIon>());

            PeptideWithSetModifications pwsm = new PeptideWithSetModifications(new Protein("PEPTIDE", "ACCESSION", "ORGANISM"), new DigestionParams(), 1, 2, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            psm1.AddOrReplace(pwsm, 10, 1, true, new List<MatchedFragmentIon>());

            Assert.That(psm1.BestMatchingBioPolymersWithSetMods.Count(), Is.EqualTo(2));

            psm1.RemoveThisAmbiguousPeptide(psm1.BestMatchingBioPolymersWithSetMods.ElementAt(1));

            Assert.That(psm1.BestMatchingBioPolymersWithSetMods.Count(), Is.EqualTo(1));
        }

        [Test]
        public static void TestPEPValuesReduceAmbiguity()
        {
            //TODO
            //This is hard becuase you have to have a big enough file to create a model, enough peptides with the same exact score for the same scan, and enough differences in those ambiguous peptides that one or more get deleted after pepvalue comutation.
        }

        [Test]
        public static void TestPEPValueWorksWithStoredTrainedModel()
        {
            //TODO
            //This is hard becuase you have to have a big enough file to creat a model, enough peptides with the same exact score for the same scan, and enough differences in those ambiguous peptides that one or more get deleted after pepvalue comutation.
        }

        [Test]
        public static void TestPsmData()
        {
            string searchType = "standard";
            string[] trainingInfoStandard = PsmData.trainingInfos[searchType];
            string[] expectedTrainingInfoStandard = new[]
            {
                "TotalMatchingFragmentCount", "Intensity", "PrecursorChargeDiffToMode", "DeltaScore", "Notch",
                "ModsCount", "AbsoluteAverageFragmentMassErrorFromMedian", "MissedCleavagesCount", "Ambiguity",
                "LongestFragmentIonSeries", "ComplementaryIonCount", "HydrophobicityZScore", "IsVariantPeptide",
                "IsDeadEnd", "IsLoop", "SpectralAngle", "HasSpectralAngle", "HasHydrophobicity",
                "PrecursorDeconvolutionScore"
            };
            Assert.That(trainingInfoStandard, Is.EqualTo(expectedTrainingInfoStandard));

            searchType = "top-down";
            string[] trainingInfoTopDown = PsmData.trainingInfos[searchType];
            string[] expectedTrainingInfoTopDown = new[]
            {
                "TotalMatchingFragmentCount", "Intensity", "PrecursorChargeDiffToMode", "DeltaScore", "Notch",
                "ModsCount", "AbsoluteAverageFragmentMassErrorFromMedian", "Ambiguity", "LongestFragmentIonSeries",
                "ComplementaryIonCount", "SpectralAngle", "HasSpectralAngle", "PeaksInPrecursorEnvelope",
                "ChimeraCount", "MostAbundantPrecursorPeakIntensity", "PrecursorFractionalIntensity", "InternalIonCount"
            };
            Assert.That(trainingInfoTopDown, Is.EqualTo(expectedTrainingInfoTopDown));

            List<string> positiveAttributes = new List<string>
            {
                "TotalMatchingFragmentCount", "Intensity", "PrecursorChargeDiffToMode", "DeltaScore",
                "LongestFragmentIonSeries", "ComplementaryIonCount", "AlphaIntensity", "BetaIntensity",
                "LongestFragmentIonSeries_Alpha", "LongestFragmentIonSeries_Beta", "PeaksInPrecursorEnvelope",
                "MostAbundantPrecursorPeakIntensity", "PrecursorFractionalIntensity", "InternalIonCount",
                "PrecursorDeconvolutionScore"
            };
            List<string> negativeAttributes = new List<string>
            {
                "Notch", "ModsCount", "AbsoluteAverageFragmentMassErrorFromMedian", "MissedCleavagesCount", "Ambiguity",
                "HydrophobicityZScore", "IsVariantPeptide", "IsDeadEnd", "IsLoop", "IsInter", "IsIntra", "ChimeraCount"
            };

            foreach (string attribute in positiveAttributes)
            {
                Assert.That(PsmData.assumedAttributeDirection[attribute], Is.EqualTo(1));
            }
            foreach (string attribute in negativeAttributes)
            {
                Assert.That(PsmData.assumedAttributeDirection[attribute], Is.EqualTo(-1));
            }

            PsmData pd = new PsmData
            {
                TotalMatchingFragmentCount = 0,
                Intensity = 1,
                PrecursorChargeDiffToMode = 2,
                DeltaScore = 3,
                Notch = 4,
                ModsCount = 5,
                AbsoluteAverageFragmentMassErrorFromMedian = 6,
                MissedCleavagesCount = 7,
                Ambiguity = 8,
                LongestFragmentIonSeries = 9,
                ComplementaryIonCount = 10,
                HydrophobicityZScore = 11,
                IsVariantPeptide = 12,
                AlphaIntensity = 13,
                BetaIntensity = 14,
                LongestFragmentIonSeries_Alpha = 15,
                LongestFragmentIonSeries_Beta = 16,
                IsDeadEnd = 17,
                IsLoop = 18,
                IsInter = 19,
                IsIntra = 20,
                Label = false,
                SpectralAngle = 21,
                HasSpectralAngle = 22,
                PeaksInPrecursorEnvelope = 23,
                ChimeraCount = 24,
                MostAbundantPrecursorPeakIntensity = 25,
                PrecursorFractionalIntensity = 26,
                InternalIonCount = 27,
                PrecursorDeconvolutionScore = 28,
                HasHydrophobicity = 29,
            };

            string standardToString = "\t0\t1\t2\t3\t4\t5\t6\t7\t8\t9\t10\t11\t12\t17\t18\t21\t22\t29\t28";
            Assert.That(pd.ToString("standard"), Is.EqualTo(standardToString));

            string topDownToString = "\t0\t1\t2\t3\t4\t5\t6\t8\t9\t10\t21\t22\t23\t24\t25\t26\t27";
            Assert.That(pd.ToString("top-down"), Is.EqualTo(topDownToString));
        }

        [Test]
        public static void QValueNotch_IsSet_OnlyOnUnambiguousPSMs_BeforeDisambiguation_Traditional()
        {
            // Create a list of dummy PSMs: one unambiguous, one ambiguous
            var unambiguous = GptmdFilterTests.DummySpectralMatch(5, 1);

            var ambiguous = GptmdFilterTests.DummySpectralMatch();
            // Add two hypotheses with different notches
            var hyp1 = ambiguous.BestMatchingBioPolymersWithSetMods.First();
            var hyp2 = new SpectralMatchHypothesis(2, hyp1.SpecificBioPolymer, hyp1.MatchedIons, hyp1.Score);
            ambiguous.AddOrReplace(hyp2.SpecificBioPolymer, hyp2.Score, 2, true, hyp2.MatchedIons);

            var psms = new List<SpectralMatch> { unambiguous, ambiguous };

            // Run FDR analysis
            FdrAnalysisEngine.CalculateQValue(psms, peptideLevelCalculation: false);

            // Assert QValueNotch is set for unambiguous, not for ambiguous
            Assert.That(unambiguous.FdrInfo.QValueNotch, Is.LessThanOrEqualTo(1.0));
            Assert.That(ambiguous.FdrInfo.QValueNotch, Is.GreaterThanOrEqualTo(1.0));

            Assert.That(unambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch == null), Is.True, "QValueNotch should not be set for notch unambiguous hypothesis");
            Assert.That(ambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch != null), Is.True, "QValueNotch should be set for notch ambiguous hypothesis");



            // Run FDR analysis - Peptide level
            FdrAnalysisEngine.CalculateQValue(psms, peptideLevelCalculation: true);

            // Assert QValueNotch is set for unambiguous, not for ambiguous
            Assert.That(unambiguous.PeptideFdrInfo.QValueNotch, Is.LessThanOrEqualTo(1.0));
            Assert.That(ambiguous.PeptideFdrInfo.QValueNotch, Is.GreaterThanOrEqualTo(1.0));

            Assert.That(unambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch == null), Is.True, "QValueNotch should not be set for notch unambiguous hypothesis");
            Assert.That(ambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch != null), Is.True, "QValueNotch should be set for notch ambiguous hypothesis");
        }

        [Test]
        [NonParallelizable]
        public static void QValueNotch_IsSet_OnlyOnUnambiguousPSMs_BeforeDisambiguation_Inverted()
        {
            // Create a list of dummy PSMs: one unambiguous, one ambiguous
            var unambiguous = GptmdFilterTests.DummySpectralMatch(5, 1);

            var ambiguous = GptmdFilterTests.DummySpectralMatch();
            // Add two hypotheses with different notches
            var hyp1 = ambiguous.BestMatchingBioPolymersWithSetMods.First();
            var hyp2 = new SpectralMatchHypothesis(2, hyp1.SpecificBioPolymer, hyp1.MatchedIons, hyp1.Score);
            ambiguous.AddOrReplace(hyp2.SpecificBioPolymer, hyp2.Score, 2, true, hyp2.MatchedIons);

            var psms = new List<SpectralMatch> { unambiguous, ambiguous };

            var property = typeof(FdrAnalysisEngine).GetProperty("QvalueThresholdOverride")!;
            property.SetValue(null, true);

            // Run FDR analysis
            FdrAnalysisEngine.CalculateQValue(psms, peptideLevelCalculation: false);

            // Assert QValueNotch is set for unambiguous, not for ambiguous
            Assert.That(unambiguous.FdrInfo.QValueNotch, Is.LessThanOrEqualTo(1.0));
            Assert.That(ambiguous.FdrInfo.QValueNotch, Is.GreaterThanOrEqualTo(1.0));

            Assert.That(unambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch == null), Is.True, "QValueNotch should not be set for notch unambiguous hypothesis");
            Assert.That(ambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch != null), Is.True, "QValueNotch should be set for notch ambiguous hypothesis");



            // Run FDR analysis - Peptide level
            FdrAnalysisEngine.CalculateQValue(psms, peptideLevelCalculation: true);

            // Assert QValueNotch is set for unambiguous, not for ambiguous
            Assert.That(unambiguous.PeptideFdrInfo.QValueNotch, Is.LessThanOrEqualTo(1.0));
            Assert.That(ambiguous.PeptideFdrInfo.QValueNotch, Is.GreaterThanOrEqualTo(1.0));

            Assert.That(unambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch == null), Is.True, "QValueNotch should not be set for notch unambiguous hypothesis");
            Assert.That(ambiguous.BestMatchingBioPolymersWithSetMods.All(p => p.QValueNotch != null), Is.True, "QValueNotch should be set for notch ambiguous hypothesis");

            property.SetValue(null, false);
        }

        [Test]
        public static void FdrAnalysisEngine_GetRequestedRTPredictorName_ReadsTheFirstFileAndToleratesNone()
        {
            var first = ("a.mzML", new CommonParameters(rtPredictorName: RTPredictorNames.SSRCalc));
            var second = ("b.mzML", new CommonParameters(rtPredictorName: RTPredictorNames.Chronologer));

            Assert.That(FdrAnalysisEngine.GetRequestedRTPredictorName([first, second]), Is.EqualTo(RTPredictorNames.SSRCalc));
            Assert.That(FdrAnalysisEngine.GetRequestedRTPredictorName([("a.mzML", null), second]), Is.Null);
            Assert.That(FdrAnalysisEngine.GetRequestedRTPredictorName([]), Is.Null);
        }

        [Test]
        public static void FdrAnalysisEngine_GetRTPredictor_UnknownName_ReturnsNull()
        {
            // GetRTPredictor's switch falls through to `_ => null` when RTPredictorName
            // is none of the recognized names. Reflection avoids the heavy
            // Compute_PEPValue fixture this private static would otherwise need.
            var method = typeof(FdrAnalysisEngine).GetMethod("GetRTPredictor",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            Assert.That(method, Is.Not.Null, "GetRTPredictor not found via reflection — signature changed?");

            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>
            {
                ("dummy.mzML", new CommonParameters(rtPredictorName: "NotARealPredictor"))
            };

            var result = method.Invoke(null, new object[] { "standard", fsp });
            Assert.That(result, Is.Null);
        }

        [Test]
        //[Explicit("Constructs Koina-backed Prosit predictors. Excluded from normal CI; run with: dotnet test --filter Category=Koina")]
        //[Category("Koina")]
        [TestCase(RTPredictorNames.Prosit2019iRT, typeof(Prosit2019iRT))]
        [TestCase(RTPredictorNames.Prosit2020iRTTMT, typeof(Prosit2020iRTTMT))]
        public static void FdrAnalysisEngine_GetRTPredictor_ReturnsExpectedPrositPredictor(
            string rtPredictorName, Type expectedType)
        {
            // Covers the two Prosit arms of GetRTPredictor's switch. Reflection mirrors
            // the UnknownName test above and avoids the heavy Compute_PEPValue fixture
            // this private static would otherwise need.
            var method = typeof(FdrAnalysisEngine).GetMethod("GetRTPredictor",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            Assert.That(method, Is.Not.Null, "GetRTPredictor not found via reflection — signature changed?");

            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>
            {
                ("dummy.mzML", new CommonParameters(rtPredictorName: rtPredictorName))
            };

            var result = method.Invoke(null, new object[] { "standard", fsp });
            Assert.That(result, Is.Not.Null);
            Assert.That(result, Is.InstanceOf(expectedType));
        }

        [Test]
        [TestCase(RTPredictorNames.Chronologer, typeof(ChronologerRetentionTimePredictor))]
        [TestCase(RTPredictorNames.ChronologerPtm, typeof(ChronologerRetentionTimePredictor))]
        [TestCase(RTPredictorNames.SSRCalc, typeof(SSRCalc3RetentionTimePredictor))]
        public static void FdrAnalysisEngine_GetRTPredictor_ReturnsExpectedLocalPredictor(
            string rtPredictorName, Type expectedType)
        {
            // Local (non-network) predictors only — kept separate from the Prosit/Koina test below
            // so this coverage can never be excluded by that test's Explicit/Category("Koina") gate.
            var method = typeof(FdrAnalysisEngine).GetMethod("GetRTPredictor",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            Assert.That(method, Is.Not.Null, "GetRTPredictor not found via reflection — signature changed?");

            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>
              {
                  ("dummy.mzML", new CommonParameters(rtPredictorName: rtPredictorName))
              };

            var result = method.Invoke(null, new object[] { "standard", fsp });
            Assert.That(result, Is.Not.Null);
            Assert.That(result, Is.InstanceOf(expectedType));
        }

        [Test]
        public static void FdrAnalysisEngine_GetRTPredictor_ChronologerPtm_EncodesWhatThePublishedWeightsDrop()
        {
            // ChronologerPtm is mzLib's fine-tuned, modification-aware Chronologer. MetaMorpheus builds Chronologer with
            // RemoveIncompatibleElements, so the published weights do not refuse a deamidated peptide: they drop the
            // modification and predict the unmodified one. The fine-tuned weights encode it.
            var method = typeof(FdrAnalysisEngine).GetMethod("GetRTPredictor",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            IRetentionTimePredictor For(string name) => (IRetentionTimePredictor)method.Invoke(null, new object[] { "standard",
                new List<(string fileName, CommonParameters fileSpecificParameters)> { ("dummy.mzML", new CommonParameters(rtPredictorName: name)) } });
            var published = For(RTPredictorNames.Chronologer);
            var ptm = For(RTPredictorNames.ChronologerPtm);
            Assert.That(ptm, Is.Not.Null);

            var unmodified = new PeptideWithSetModifications("PEPTIDENK", GlobalVariables.AllModsKnownDictionary);
            var deamidated = new PeptideWithSetModifications("PEPTIDEN[Common Artifact:Deamidation on N]K", GlobalVariables.AllModsKnownDictionary);

            Assert.That(published.GetFormattedSequence(deamidated, out _), Is.EqualTo(published.GetFormattedSequence(unmodified, out _)),
                "the published weights drop the deamidation");
            Assert.That(ptm.GetFormattedSequence(deamidated, out _), Is.Not.EqualTo(ptm.GetFormattedSequence(unmodified, out _)),
                "the fine-tuned weights encode it");
            Assert.That(ptm.PredictRetentionTimeEquivalent(deamidated, out _), Is.Not.Null);
        }

        [Test]
        [NonParallelizable] // reads the process-wide Chronologer statics that other tests override
        public static void FdrAnalysisEngine_GetRTPredictor_Chronologer_IsThePublishedModelOnATmtLabelledSearchToo()
        {
            // ChronologerPtm is opt-in: a search that names Chronologer gets the published model, whatever its labels
            var method = typeof(FdrAnalysisEngine).GetMethod("GetRTPredictor",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            var tmt = new CommonParameters(rtPredictorName: RTPredictorNames.Chronologer,
                listOfModsFixed: new List<(string, string)> { ("Multiplex Label", "TMT10 on K") });

            var predictor = method.Invoke(null, new object[] { "standard",
                new List<(string fileName, CommonParameters fileSpecificParameters)> { ("dummy.mzML", tmt) } });

            Assert.That(predictor, Is.SameAs(FdrAnalysisEngine.GetChronologer()));
            Assert.That(predictor, Is.Not.SameAs(FdrAnalysisEngine.GetChronologerPtm()));
        }

        [Test]
        [NonParallelizable] // mutates the process-wide Chronologer statics
        public static void FdrAnalysisEngine_GetRTPredictor_ChronologerPtm_NativeLibrariesMissing_ReturnsNull_DoesNotThrow()
        {
            // The fine-tuned weights run on TorchSharp too, so they share the published model's fallback: a search
            // without the native libraries loses the RT feature's accuracy, never the search.
            var method = typeof(FdrAnalysisEngine).GetMethod("GetRTPredictor",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            var overrideField = ChronologerFactoryOverrideField();
            var warnedField = AlreadyWarnedAboutChronologerField();
            var originalOverride = overrideField.GetValue(null);
            var originalWarned = warnedField.GetValue(null);
            try
            {
                warnedField.SetValue(null, false);
                overrideField.SetValue(null, (Func<ChronologerRetentionTimePredictor>)(() =>
                    throw new TypeInitializationException("TorchSharp.torch", new DllNotFoundException("Unable to load DLL 'LibTorchSharp'"))));
                var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>
                {
                    ("dummy.mzML", new CommonParameters(rtPredictorName: RTPredictorNames.ChronologerPtm))
                };

                object result = "not called";
                Assert.DoesNotThrow(() => result = method.Invoke(null, new object[] { "standard", fsp }));
                Assert.That(result, Is.Null);
                Assert.That(warnedField.GetValue(null), Is.True, "the fallback warned");
            }
            finally
            {
                overrideField.SetValue(null, originalOverride);
                warnedField.SetValue(null, originalWarned);
            }
        }

        private static IEnumerable<TestCaseData> GetChronologerFailureCases()
        {
            var dll = new DllNotFoundException("Unable to load DLL 'LibTorchSharp'");
            // Explicit case names: NUnit's auto-generated names (from Exception.ToString()) collide and
            // silently drop a case, so name each one. The argument is the exception the Chronologer factory throws.
            yield return new TestCaseData(dll)
                .SetName("GetChronologer_ReturnsNull_BareDllNotFoundException");
            yield return new TestCaseData(new TypeInitializationException("TorchSharp.torch", dll))
                .SetName("GetChronologer_ReturnsNull_WrappedInTypeInitializationException"); // the real TorchSharp shape
            yield return new TestCaseData(new Exception("Other exception"))
                .SetName("GetChronologer_ReturnsNull_OtherException");                       // any other construction failure
        }

        // GetChronologer's fallback hangs off two internal statics: the factory-override seam and an
        // "already warned" latch. These helpers reach both via reflection so the tests can drive and reset them.
        private static System.Reflection.FieldInfo ChronologerFactoryOverrideField() =>
            typeof(FdrAnalysisEngine).GetField("_chronologerFactoryOverride",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);

        private static System.Reflection.FieldInfo AlreadyWarnedAboutChronologerField() =>
            typeof(FdrAnalysisEngine).GetField("_alreadyWarnedAboutChronologer",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);

        [Test]
        [NonParallelizable] // mutates the process-wide Chronologer statics
        [TestCaseSource(nameof(GetChronologerFailureCases))]
        public static void GetChronologer_NativeLibrariesMissing_ReturnsNull_DoesNotThrow(Exception thrownException)
        {
            // Inject a throwing factory via the internal _chronologerFactoryOverride seam so we can exercise
            // the missing-native-library fallback without the TorchSharp natives present. Clear the
            // "already warned" latch so each case actually takes the warning path, and restore both statics
            // afterwards so the fault doesn't leak into other tests.
            var overrideField = ChronologerFactoryOverrideField();
            var warnedField = AlreadyWarnedAboutChronologerField();
            Assert.That(overrideField, Is.Not.Null, "_chronologerFactoryOverride not found via reflection — signature changed?");
            Assert.That(warnedField, Is.Not.Null, "_alreadyWarnedAboutChronologer not found via reflection — signature changed?");

            var originalOverride = overrideField.GetValue(null);
            var originalWarned = warnedField.GetValue(null);
            try
            {
                warnedField.SetValue(null, false);
                overrideField.SetValue(null,
                    (Func<ChronologerRetentionTimePredictor>)(() => throw thrownException));

                IRetentionTimePredictor result = null;
                Assert.DoesNotThrow(() => result = FdrAnalysisEngine.GetChronologer());
                Assert.That(result, Is.Null);
            }
            finally
            {
                overrideField.SetValue(null, originalOverride);   // don't leak the throwing factory into other tests
                warnedField.SetValue(null, originalWarned);
            }
        }

        [Test]
        [NonParallelizable] // subscribes to the static WarnHandler and mutates the Chronologer statics
        public static void GetChronologer_NativeLibrariesMissing_WarnsOnlyOncePerProcess()
        {
            // GetRTPredictor is called once per protease group, so without the _alreadyWarnedAboutChronologer
            // latch a multi-protease search would emit the identical warning repeatedly. Verify the warning
            // surfaces exactly once no matter how many times GetChronologer is invoked.
            var overrideField = ChronologerFactoryOverrideField();
            var warnedField = AlreadyWarnedAboutChronologerField();
            Assert.That(overrideField, Is.Not.Null, "_chronologerFactoryOverride not found via reflection — signature changed?");
            Assert.That(warnedField, Is.Not.Null, "_alreadyWarnedAboutChronologer not found via reflection — signature changed?");

            var originalOverride = overrideField.GetValue(null);
            var originalWarned = warnedField.GetValue(null);

            int chronologerWarnings = 0;
            EventHandler<StringEventArgs> handler = (sender, e) =>
            {
                if (e.S != null && e.S.Contains("Chronologer"))
                    chronologerWarnings++;
            };
            MetaMorpheusEngine.WarnHandler += handler;
            try
            {
                warnedField.SetValue(null, false);
                overrideField.SetValue(null,
                    (Func<ChronologerRetentionTimePredictor>)(
                        () => throw new DllNotFoundException("Unable to load DLL 'LibTorchSharp'")));

                for (int i = 0; i < 3; i++)
                {
                    Assert.That(FdrAnalysisEngine.GetChronologer(), Is.Null);
                }

                Assert.That(chronologerWarnings, Is.EqualTo(1),
                    "The Chronologer fallback warning should be emitted only once per process.");
            }
            finally
            {
                MetaMorpheusEngine.WarnHandler -= handler;
                overrideField.SetValue(null, originalOverride);
                warnedField.SetValue(null, originalWarned);
            }
        }

        [Test]
        [TestCase("GlycoSearch")]
        [TestCase("SearchTask")]
        public static void SearchTask_DefaultRTPredictor_ResolvedToChronologer(string searchType)
        {
            //  This test ensures that the default RT model is still Chronologer.
            var method = typeof(FdrAnalysisEngine).GetMethod("GetRTPredictor",
            System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            Assert.That(method, Is.Not.Null, "GetRTPredictor not found via reflection — signature changed?");
            MetaMorpheusTask task;
            switch(searchType) // The default setting both works for GlycoSearch and SearchTask
            {
                case "GlycoSearch":
                    task = new GlycoSearchTask();
                    break;
                case "SearchTask":
                    task = new SearchTask();
                    break;
                default: Assert.Fail($"Unrecognized searchType: {searchType}"); return;
            }
            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)>
            {
                ("dummy.mzML", task.CommonParameters)
            };
            var result = method.Invoke(null, new object[] { "standard", fsp });
            Assert.That(result, Is.Not.Null);
            Assert.That(result, Is.InstanceOf<ChronologerRetentionTimePredictor>());
        }

        [Test]
        public static void SetAllFileSpecificCommonParams_PreservesRTPredictorName()
        {
            var commonParams = new CommonParameters(rtPredictorName: RTPredictorNames.SSRCalc);
            var fileSpecificParams = new FileSpecificParameters(); // simulates a companion <basename>.toml existing

            var result = MetaMorpheusTask.SetAllFileSpecificCommonParams(commonParams, fileSpecificParams, null);

            Assert.That(result.RTPredictorName, Is.EqualTo(RTPredictorNames.SSRCalc));
        }
    }
}
