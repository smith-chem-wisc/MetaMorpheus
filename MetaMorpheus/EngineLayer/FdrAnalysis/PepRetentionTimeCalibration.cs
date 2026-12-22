#nullable enable
using Chromatography.RetentionTimeCalibration;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using MathNet.Numerics.Statistics;
using MzLibUtil;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

namespace EngineLayer.FdrAnalysis
{
    /// <summary>
    /// PEP's retention-time z-score from a calibration of each file: mzLib's <see cref="IrtCalibration"/> of the predictor's
    /// values onto the file's observed times, with each peptidoform's steepness covariates
    /// (<see cref="PeptideSteepnessPredictor"/>) where its class has them.
    /// </summary>
    /// <remarks>
    /// <para>
    /// A predictor trained on long gradients misses a steeper one by an amount that grows with the peptide's sensitivity to
    /// steepness. A covariate calibration fits that per file (<see cref="IrtCalibration.FitWithCovariates"/>, with drift
    /// along the run), so a match is judged against where it should elute in this file, not where the predictor's training
    /// gradients put it. A peptidoform without covariates (its modification class is switched off, or the model refuses it)
    /// is judged against the file's plain calibration (<see cref="IrtCalibration.Fit"/>), as it would be without the model.
    /// </para>
    /// <para>
    /// Anchors are the file's confident unambiguous target matches, one per peptidoform (its best-scoring match), as for the
    /// parallel search's retention-time errors. A match's z-score is its residual over the robust SD of its calibration's
    /// anchor residuals, unmodified and modified peptidoforms apart, as PEP's binned z-score keeps them apart. A file that
    /// cannot be calibrated has no z-scores here, and PEP falls back to its binned z-score there.
    /// </para>
    /// </remarks>
    internal sealed class PepRetentionTimeCalibration
    {
        /// <summary>Anchors a peptidoform group needs for a residual SD of its own; fewer, and it takes the file's.</summary>
        internal const int MinimumGroupAnchors = 20;

        /// <summary>A calibration, and the robust SD of its anchors' residuals for unmodified and modified peptidoforms.</summary>
        private sealed record Scaled(IrtCalibrationModel Model, double UnmodifiedSd, double ModifiedSd)
        {
            internal double SdFor(bool unmodified) => unmodified ? UnmodifiedSd : ModifiedSd;
        }

        /// <summary>One file's calibrations: with covariates (null when none could be fitted) and plain.</summary>
        private sealed record FileCalibration(Scaled? WithCovariates, Scaled Plain);

        private readonly IRetentionTimePredictor _predictor;
        private readonly IReadOnlyDictionary<string, IReadOnlyList<double>> _covariates;
        private readonly Dictionary<string, FileCalibration> _byFile;

        private PepRetentionTimeCalibration(IRetentionTimePredictor predictor, IReadOnlyDictionary<string, IReadOnlyList<double>> covariates,
            Dictionary<string, FileCalibration> byFile, int fileCount)
        {
            _predictor = predictor;
            _covariates = covariates;
            _byFile = byFile;
            FileCount = fileCount;
        }

        /// <summary>Files with confident matches, calibrated or not.</summary>
        internal int FileCount { get; }

        /// <summary>Files calibrated with covariates.</summary>
        internal int FilesWithCovariates => _byFile.Values.Count(f => f.WithCovariates != null);

        /// <summary>Files calibrated plainly only, or with covariates as well.</summary>
        internal int FilesCalibrated => _byFile.Count;

        /// <summary>Peptidoforms with covariates.</summary>
        internal int PeptidoformsWithCovariates => _covariates.Count;

        /// <summary>
        /// Each peptidoform's covariates, keyed on full sequence, for those the model gives them; a peptidoform it refuses or
        /// whose class is switched off is left out. Calls the model in batches, holding it for each call: it is not
        /// thread-safe, and one instance serves the process. A batch that throws leaves its peptidoforms out.
        /// </summary>
        internal static Dictionary<string, IReadOnlyList<double>> PredictCovariates(PeptideSteepnessPredictor steepness,
            IEnumerable<IRetentionPredictable> peptides, out int failedChunkCount)
        {
            ArgumentNullException.ThrowIfNull(steepness);
            Dictionary<string, IRetentionPredictable> representatives = new();
            foreach (IRetentionPredictable peptide in peptides ?? Enumerable.Empty<IRetentionPredictable>())
            {
                if (!string.IsNullOrEmpty(peptide?.FullSequence))
                {
                    representatives.TryAdd(peptide.FullSequence, peptide);
                }
            }

            Dictionary<string, IReadOnlyList<double>> covariates = new(representatives.Count);
            failedChunkCount = 0;
            // In batches as the retention-time predictor is warmed, so the encode phase stays bounded
            foreach (IRetentionPredictable[] chunk in representatives.Values.Chunk(PrewarmedRetentionTimePredictor.WarmChunkSize))
            {
                IReadOnlyList<(IReadOnlyList<double>? Covariates, IRetentionPredictable Peptide, RetentionTimeFailureReason? FailureReason)> batch;
                try
                {
                    lock (steepness)
                    {
                        batch = steepness.PredictCovariates(chunk);
                    }
                }
                catch (Exception)
                {
                    failedChunkCount++;
                    continue;
                }
                foreach (var (values, peptide, _) in batch)
                {
                    if (values != null && values.All(double.IsFinite) && !string.IsNullOrEmpty(peptide?.FullSequence))
                    {
                        covariates[peptide.FullSequence] = values;
                    }
                }
            }
            return covariates;
        }

        /// <summary>
        /// Calibrates each file of <paramref name="psms"/> on its confident unambiguous targets (q-value at most
        /// <paramref name="qValueThreshold"/>), one per peptidoform: plainly, and with covariates on those that have them.
        /// </summary>
        /// <param name="covariates">Covariates by full sequence (<see cref="PredictCovariates"/>).</param>
        internal static PepRetentionTimeCalibration Fit(IEnumerable<SpectralMatch> psms, IRetentionTimePredictor predictor,
            IReadOnlyDictionary<string, IReadOnlyList<double>> covariates, double qValueThreshold = 0.01)
        {
            ArgumentNullException.ThrowIfNull(predictor);
            ArgumentNullException.ThrowIfNull(covariates);
            var anchorsByFile = (psms ?? Enumerable.Empty<SpectralMatch>())
                .Where(p => !p.IsDecoy && p.FdrInfo?.QValue <= qValueThreshold && p.FullSequence != null && p.FullFilePath != null
                            && double.IsFinite(p.ScanRetentionTime))
                .GroupBy(p => (File: Path.GetFileName(p.FullFilePath), p.FullSequence))
                .Select(g => g.MaxBy(p => p.Score)!)
                .GroupBy(p => Path.GetFileName(p.FullFilePath))
                .ToList();

            Dictionary<string, FileCalibration> byFile = new();
            foreach (var file in anchorsByFile)
            {
                var anchors = new List<(RtMinutes Rt, Irt Predicted, IReadOnlyList<double>? Covariates, bool Unmodified)>();
                foreach (SpectralMatch psm in file)
                {
                    if (psm.BestMatchingBioPolymersWithSetMods.FirstOrDefault()?.SpecificBioPolymer is not PeptideWithSetModifications peptide)
                    {
                        continue;
                    }
                    double? predicted = predictor.PredictRetentionTimeEquivalent(peptide, out _);
                    if (predicted is not double value || !double.IsFinite(value))
                    {
                        continue;
                    }
                    covariates.TryGetValue(peptide.FullSequence, out IReadOnlyList<double>? c);
                    anchors.Add((new RtMinutes(psm.ScanRetentionTime), new Irt(value), c, IsUnmodified(peptide)));
                }

                Scaled? plain = TryScale(() => IrtCalibration.Fit(anchors.Select(a => (a.Rt, a.Predicted)).ToList()),
                    anchors.Select(a => (a.Rt, a.Predicted, (IReadOnlyList<double>?)null, a.Unmodified)));
                if (plain == null)
                {
                    continue;
                }
                var withCovariates = anchors.Where(a => a.Covariates != null).ToList();
                Scaled? covariate = withCovariates.Count == 0
                    ? null
                    : TryScale(() => IrtCalibration.FitWithCovariates(withCovariates.Select(a => (a.Rt, a.Predicted, a.Covariates!)).ToList(), drift: true),
                        withCovariates);
                byFile[file.Key] = new FileCalibration(covariate, plain);
            }
            return new PepRetentionTimeCalibration(predictor, covariates, byFile, anchorsByFile.Count);
        }

        /// <summary>
        /// This match's retention-time z-score: its distance from where its file's calibration expects it, over the
        /// calibration's residual SD for its group. False when its file was not calibrated or the predictor has no value
        /// for it; PEP then falls back to its binned z-score.
        /// </summary>
        internal bool TryGetZScore(SpectralMatch psm, PeptideWithSetModifications peptide, out double zScore)
        {
            zScore = double.NaN;
            if (psm?.FullFilePath == null || peptide == null
                || !_byFile.TryGetValue(Path.GetFileName(psm.FullFilePath), out FileCalibration? file))
            {
                return false;
            }
            double? predicted = _predictor.PredictRetentionTimeEquivalent(peptide, out _);
            if (predicted is not double value || !double.IsFinite(value) || !double.IsFinite(psm.ScanRetentionTime))
            {
                return false;
            }
            var rt = new RtMinutes(psm.ScanRetentionTime);
            bool unmodified = IsUnmodified(peptide);
            zScore = file.WithCovariates != null && _covariates.TryGetValue(peptide.FullSequence, out IReadOnlyList<double>? c)
                ? Math.Abs(Residual(file.WithCovariates.Model, rt, new Irt(value), c)) / file.WithCovariates.SdFor(unmodified)
                : Math.Abs(Residual(file.Plain.Model, rt, new Irt(value), null)) / file.Plain.SdFor(unmodified);
            return double.IsFinite(zScore);
        }

        /// <summary>The observed time on the predictor's scale, less where the calibration expects this analyte.</summary>
        private static double Residual(IrtCalibrationModel model, RtMinutes rt, Irt predicted, IReadOnlyList<double>? covariates) =>
            model.ToIrt(rt).Value - (covariates == null ? predicted.Value : model.Expected(predicted, covariates, rt).Value);

        /// <summary>
        /// Fits, then measures the anchors' residuals about the fit: 1.4826 times their median absolute value, per group,
        /// the file's for a group of fewer than <see cref="MinimumGroupAnchors"/>. Null when the fit is refused, as a file
        /// with too few anchors is.
        /// </summary>
        private static Scaled? TryScale(Func<IrtCalibrationModel> fit,
            IEnumerable<(RtMinutes Rt, Irt Predicted, IReadOnlyList<double>? Covariates, bool Unmodified)> anchors)
        {
            IrtCalibrationModel model;
            try
            {
                model = fit();
            }
            catch (ArgumentException)
            {
                return null;
            }
            var residuals = anchors.Select(a => (Residual: Math.Abs(Residual(model, a.Rt, a.Predicted, a.Covariates)), a.Unmodified))
                .Where(r => double.IsFinite(r.Residual)).ToList();
            double all = RobustSd(residuals.Select(r => r.Residual));
            double Group(bool unmodified)
            {
                var group = residuals.Where(r => r.Unmodified == unmodified).Select(r => r.Residual).ToList();
                return group.Count >= MinimumGroupAnchors ? RobustSd(group) : all;
            }
            double unmodifiedSd = Group(true), modifiedSd = Group(false);
            return unmodifiedSd > 0 && modifiedSd > 0 ? new Scaled(model, unmodifiedSd, modifiedSd) : null;
        }

        /// <summary>1.4826 times the median absolute residual: a normal distribution's SD, robust to wrong anchors.</summary>
        private static double RobustSd(IEnumerable<double> absoluteResiduals) => 1.4826 * absoluteResiduals.Median();

        /// <summary>As PEP tells unmodified from modified peptidoforms.</summary>
        private static bool IsUnmodified(PeptideWithSetModifications peptide) => peptide.BaseSequence.Equals(peptide.FullSequence);
    }
}
