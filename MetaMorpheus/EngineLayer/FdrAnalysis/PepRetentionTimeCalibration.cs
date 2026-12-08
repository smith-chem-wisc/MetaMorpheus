#nullable enable
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;

namespace EngineLayer.FdrAnalysis
{
    /// <summary>
    /// PEP's retention-time z-score from a calibration of each file, with each peptidoform's steepness covariates where its
    /// class has them. Not yet implemented: nothing is calibrated.
    /// </summary>
    internal sealed class PepRetentionTimeCalibration
    {
        private PepRetentionTimeCalibration(int fileCount) => FileCount = fileCount;

        /// <summary>Files with confident matches, calibrated or not.</summary>
        internal int FileCount { get; }

        /// <summary>Files calibrated with covariates.</summary>
        internal int FilesWithCovariates => 0;

        /// <summary>Files calibrated plainly only, or with covariates as well.</summary>
        internal int FilesCalibrated => 0;

        /// <summary>Peptidoforms with covariates.</summary>
        internal int PeptidoformsWithCovariates => 0;

        internal static Dictionary<string, IReadOnlyList<double>> PredictCovariates(ChronologerSteepnessPredictor steepness,
            IEnumerable<IRetentionPredictable> peptides, out int failedChunkCount)
        {
            failedChunkCount = 0;
            return new Dictionary<string, IReadOnlyList<double>>();
        }

        internal static PepRetentionTimeCalibration Fit(IEnumerable<SpectralMatch> psms, IRetentionTimePredictor predictor,
            IReadOnlyDictionary<string, IReadOnlyList<double>> covariates, double qValueThreshold = 0.01) =>
            new PepRetentionTimeCalibration(1);

        internal bool TryGetZScore(SpectralMatch psm, PeptideWithSetModifications peptide, out double zScore)
        {
            zScore = double.NaN;
            return false;
        }
    }
}
