using Chromatography;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using EngineLayer;
using EngineLayer.FdrAnalysis;
using NUnit.Framework;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using Test.ParallelSearchTask.Analysis;
using Test.ParallelSearchTask.Utility;

namespace Test
{
    /// <summary>
    /// PEP's retention-time z-score from a per-file calibration with steepness covariates
    /// (<see cref="PepRetentionTimeCalibration"/>). The calibration's own tests use synthetic confident matches in one file,
    /// two minutes apart, as the parallel search's calibration tests do (<see cref="RetentionTimeCollectorTests"/>), and a stub
    /// predictor whose values the file's times follow once each peptidoform's covariate is accounted for, so a calibration
    /// that uses the covariates fits the file more tightly than one that does not. The engine's tests use the HeLa subset
    /// search PEP's other tests use.
    /// </summary>
    [TestFixture]
    public static class PepRetentionTimeCalibrationTests
    {
        /// <summary>How far each peptidoform's value is off the file's times by its covariate: the coefficient to recover.</summary>
        private const double Coefficient = 3;

        private static List<SpectralMatch> _psms;

        /// <summary>200 confident target matches, one per synthetic peptide, from 5 to about 400 minutes.</summary>
        [OneTimeSetUp]
        public static void Synthesize()
        {
            var commonParameters = ParallelSearchTestContextFactory.CreateCommonParameters();
            _psms = RetentionTimeCollectorTests.SyntheticPeptides(200, seed: 13)
                .Select((sequence, i) => ParallelSearchTestContextFactory.CreateSpectralMatch(commonParameters, isDecoy: false, score: 100,
                    psmQValue: 0.001, peptideQValue: 0.001, scanNumber: i + 1, baseSequence: sequence, retentionTime: 5 + 2 * i))
                .ToList();
        }

        /// <summary>The confident unambiguous target matches, the best-scoring one per peptidoform: the calibration's anchors.</summary>
        private static List<SpectralMatch> Anchors(IEnumerable<SpectralMatch> psms) => psms
            .Where(p => !p.IsDecoy && p.FdrInfo.QValue <= 0.01 && p.FullSequence != null)
            .GroupBy(p => p.FullSequence)
            .Select(g => g.MaxBy(p => p.Score))
            .ToList();

        private static PeptideWithSetModifications PeptideOf(SpectralMatch psm) =>
            (PeptideWithSetModifications)psm.BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer;

        /// <summary>A fixed number in [0, 1) for each full sequence and salt.</summary>
        private static double Uniform(string fullSequence, int salt) =>
            (fullSequence.Aggregate(17 + salt, (h, c) => unchecked(h * 31 + c)) & 0x7fffffff) % 1000 / 1000.0;

        private static double Covariate(string fullSequence) => Uniform(fullSequence, 1);

        /// <summary>
        /// The stub's value for each anchor: twice its time plus ten, less its covariate times <see cref="Coefficient"/>, plus
        /// noise of +-0.5. Its file then follows the value plus the covariate's shift, up to the noise.
        /// </summary>
        private static Dictionary<string, double> Values(IEnumerable<SpectralMatch> anchors) => anchors.ToDictionary(
            p => p.FullSequence,
            p => 2 * p.ScanRetentionTime + 10 - Coefficient * Covariate(p.FullSequence) + Uniform(p.FullSequence, 2) - 0.5);

        private static Dictionary<string, IReadOnlyList<double>> CovariatesOf(IEnumerable<SpectralMatch> anchors) =>
            anchors.ToDictionary(p => p.FullSequence, p => (IReadOnlyList<double>)new[] { Covariate(p.FullSequence) });

        private sealed class StubPredictor : IRetentionTimePredictor
        {
            private readonly IReadOnlyDictionary<string, double> _values;
            internal StubPredictor(IReadOnlyDictionary<string, double> values) => _values = values;

            public string PredictorName => "Stub";
            public SeparationType SeparationType => SeparationType.HPLC;

            public double? PredictRetentionTimeEquivalent(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason)
            {
                failureReason = null;
                return _values.TryGetValue(peptide.FullSequence, out double v) ? v : null;
            }

            public IReadOnlyList<(double? PredictedValue, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)>
                PredictRetentionTimeEquivalents(IEnumerable<IRetentionPredictable> peptides, int maxThreads = 1) =>
                peptides.Select(p => (PredictRetentionTimeEquivalent(p, out var r), p, r)).ToList();

            public string GetFormattedSequence(IRetentionPredictable peptide, out RetentionTimeFailureReason? failureReason)
            {
                failureReason = null;
                return peptide.FullSequence;
            }

            public void Dispose() { }
        }

        /// <summary>The median z-score of each anchor's match judged as another anchor's peptidoform: a wrong hypothesis.</summary>
        private static double MedianWrongZ(PepRetentionTimeCalibration calibration, List<SpectralMatch> anchors)
        {
            var z = new List<double>();
            for (int i = 0; i < anchors.Count; i++)
            {
                var wrong = PeptideOf(anchors[(i + anchors.Count / 2) % anchors.Count]);
                Assert.That(calibration.TryGetZScore(anchors[i], wrong, out double value), Is.True);
                z.Add(value);
            }
            z.Sort();
            return z[z.Count / 2];
        }

        [Test]
        public static void TheCovariatesAFileFollowsSeparateAWrongHypothesisFurther()
        {
            var anchors = Anchors(_psms);
            Assert.That(anchors.Count, Is.EqualTo(200));
            var predictor = new StubPredictor(Values(anchors));

            var withCovariates = PepRetentionTimeCalibration.Fit(_psms, predictor, CovariatesOf(anchors));
            var plain = PepRetentionTimeCalibration.Fit(_psms, predictor, new Dictionary<string, IReadOnlyList<double>>());

            Assert.That(withCovariates.FilesWithCovariates, Is.EqualTo(1));
            Assert.That(plain.FilesWithCovariates, Is.Zero);
            Assert.That(plain.FilesCalibrated, Is.EqualTo(1));
            // The covariate fit leaves only the noise (robust SD about 0.37); the plain one the covariate's shift too (about
            // 0.9), so the same wrong hypothesis lies about 2.5 times as many SDs away
            Assert.That(MedianWrongZ(withCovariates, anchors), Is.GreaterThan(1.5 * MedianWrongZ(plain, anchors)));
        }

        [Test]
        public static void APeptidoformWithoutCovariatesIsJudgedByThePlainCalibration()
        {
            var anchors = Anchors(_psms);
            var predictor = new StubPredictor(Values(anchors));
            // Covariates for half the peptidoforms: the other half's class is switched off, say
            var half = CovariatesOf(anchors).Where(kv => Uniform(kv.Key, 3) < 0.5).ToDictionary(kv => kv.Key, kv => kv.Value);
            Assert.That(half.Count, Is.InRange(10, anchors.Count - 10), "both halves are populated");

            var partial = PepRetentionTimeCalibration.Fit(_psms, predictor, half);
            var plain = PepRetentionTimeCalibration.Fit(_psms, predictor, new Dictionary<string, IReadOnlyList<double>>());

            foreach (var psm in anchors)
            {
                Assert.That(partial.TryGetZScore(psm, PeptideOf(psm), out double z), Is.True);
                Assert.That(plain.TryGetZScore(psm, PeptideOf(psm), out double zPlain), Is.True);
                if (!half.ContainsKey(psm.FullSequence))
                {
                    Assert.That(z, Is.EqualTo(zPlain), psm.FullSequence + " has no covariates, so its file's plain calibration judges it");
                }
            }
            Assert.That(anchors.Where(p => half.ContainsKey(p.FullSequence)).Count(p =>
            {
                partial.TryGetZScore(p, PeptideOf(p), out double z);
                plain.TryGetZScore(p, PeptideOf(p), out double zPlain);
                return z != zPlain;
            }), Is.GreaterThan(0), "a peptidoform with covariates is judged by the covariate calibration");
        }

        [Test]
        public static void AFileWithTooFewConfidentMatchesHasNoZScore()
        {
            var anchors = Anchors(_psms).Take(10).ToList();
            var calibration = PepRetentionTimeCalibration.Fit(anchors, new StubPredictor(Values(anchors)), CovariatesOf(anchors));

            Assert.That(calibration.FileCount, Is.EqualTo(1));
            Assert.That(calibration.FilesCalibrated, Is.Zero);
            Assert.That(calibration.TryGetZScore(anchors[0], PeptideOf(anchors[0]), out _), Is.False, "PEP falls back to its binned z-score");
        }

        [Test]
        public static void APeptidoformThePredictorCannotPlaceHasNoZScore()
        {
            var anchors = Anchors(_psms);
            var values = Values(anchors);
            var calibration = PepRetentionTimeCalibration.Fit(_psms, new StubPredictor(values), CovariatesOf(anchors));
            var unpredicted = anchors[0];
            values.Remove(unpredicted.FullSequence);

            Assert.That(calibration.TryGetZScore(unpredicted, PeptideOf(unpredicted), out _), Is.False);
        }

        [Test]
        public static void PepTakesItsRetentionTimeZScoresFromTheCalibrationWhenGivenASteepnessModel()
        {
            var (psms, fsp) = PrewarmedRetentionTimePredictorTest.SearchForPep("HPLC");
            using var predictor = ChronologerRetentionTimePredictor.CreatePtm();
            using var steepness = PeptideSteepnessPredictor.CreatePtm();

            var engine = new PepAnalysisEngine(psms, "standard", fsp, PrewarmedRetentionTimePredictorTest.PepOutputFolder(), predictor, steepness);
            string log = engine.ComputePEPValuesForAllPSMs();

            Assert.That(log, Does.Contain("Retention times calibrated per file with steepness covariates in 1 of 1 files"));
            Assert.That(engine.TrainingFailed, Is.False);
        }

        [Test]
        public static void WithoutASteepnessModelPepCalibratesNothing()
        {
            var (psms, fsp) = PrewarmedRetentionTimePredictorTest.SearchForPep("HPLC");

            string log = new PepAnalysisEngine(psms, "standard", fsp, PrewarmedRetentionTimePredictorTest.PepOutputFolder())
                .ComputePEPValuesForAllPSMs();

            Assert.That(log, Does.Not.Contain("steepness covariates"));
        }

        [Test]
        [NonParallelizable] // mutates the process-wide Chronologer statics
        public static void ChronologerPtmSearchesCalibrateWithTheSteepnessModelAndOthersDoNot()
        {
            string Metrics(string rtPredictorName, IEnumerable<(string, string)> fixedModifications = null)
            {
                var (psms, fsp) = PrewarmedRetentionTimePredictorTest.SearchForPep("HPLC");
                var parameters = new CommonParameters(digestionParams: new DigestionParams(), rtPredictorName: rtPredictorName,
                    listOfModsFixed: fixedModifications);
                fsp = fsp.Select(f => (f.fileName, parameters)).ToList();
                var results = new FdrAnalysisResults(new FdrAnalysisEngine(psms, 1, parameters, fsp, new List<string>()), "PSM");
                FdrAnalysisEngine.Compute_PEPValue(results, psms, fsp, PrewarmedRetentionTimePredictorTest.PepOutputFolder());
                return results.BinarySearchTreeMetrics;
            }

            Assert.That(Metrics(RTPredictorNames.ChronologerPtm), Does.Contain("steepness covariates in 1 of 1 files"));
            Assert.That(Metrics(RTPredictorNames.Chronologer), Does.Not.Contain("steepness covariates"));
            Assert.That(Metrics(RTPredictorNames.Chronologer, new List<(string, string)> { ("Multiplex Label", "TMT10 on K") }),
                Does.Not.Contain("steepness covariates"), "a TMT-labelled search that names Chronologer keeps the published model");
        }

        [Test]
        [NonParallelizable] // mutates the process-wide Chronologer statics
        public static void ASteepnessModelThatCannotLoadLeavesPepAsItWas()
        {
            var overrideField = typeof(FdrAnalysisEngine).GetField("_steepnessFactoryOverride",
                System.Reflection.BindingFlags.Static | System.Reflection.BindingFlags.NonPublic);
            var original = overrideField.GetValue(null);
            try
            {
                overrideField.SetValue(null, (Func<PeptideSteepnessPredictor>)(() =>
                    throw new TypeInitializationException("TorchSharp.torch", new DllNotFoundException("Unable to load DLL 'LibTorchSharp'"))));
                Assert.That(FdrAnalysisEngine.GetPeptideSteepness(), Is.Null);

                var (psms, fsp) = PrewarmedRetentionTimePredictorTest.SearchForPep("HPLC");
                var parameters = new CommonParameters(digestionParams: new DigestionParams(), rtPredictorName: RTPredictorNames.ChronologerPtm);
                fsp = fsp.Select(f => (f.fileName, parameters)).ToList();
                var results = new FdrAnalysisResults(new FdrAnalysisEngine(psms, 1, parameters, fsp, new List<string>()), "PSM");

                Assert.That(FdrAnalysisEngine.Compute_PEPValue(results, psms, fsp, PrewarmedRetentionTimePredictorTest.PepOutputFolder()), Is.True);
                Assert.That(results.BinarySearchTreeMetrics, Does.Not.Contain("steepness covariates"));
            }
            finally
            {
                overrideField.SetValue(null, original);
            }
        }
    }
}
