using EngineLayer.FdrAnalysis;
using System;
using System.Collections.Generic;
using System.Linq;

namespace EngineLayer
{
    /// <summary>
    /// The PEP and peptide-level PEP q-value of every peptide in a set of matches, which protein FDR ranks groups by, and
    /// each one's peptide-level estimated PEP, which is only reported.
    /// Building it sorts and groups all of the matches, so it is built once, when first asked for, and kept: the per-file
    /// protein tables each read the whole search's values, and building them again for every file made the cost of those
    /// tables grow with files times matches. The matches' FDR values must not change while one of these is in use.
    /// </summary>
    public sealed class PeptideFdrValues
    {
        private readonly Lazy<Dictionary<(object, string, string), (double Pep, double PepQValue, double? EstimatedPep)>> _asStored;
        private readonly Lazy<Dictionary<(object, string, string), (double Pep, double PepQValue, double? EstimatedPep)>> _withSiteAmbiguousPepQValues;

        public PeptideFdrValues(IEnumerable<SpectralMatch> psms)
        {
            _asStored = new(() => ReadStoredValues(psms));
            _withSiteAmbiguousPepQValues = new(() => AddSiteAmbiguousPepQValues(_asStored.Value, psms));
        }

        /// <param name="siteAmbiguousPepQValues">
        /// True to give each peptide ambiguous only in where its modifications sit a PEP q-value of its own (see
        /// <see cref="AddSiteAmbiguousPepQValues"/>), which only a ranking by PEP q-value reads.
        /// </param>
        internal IReadOnlyDictionary<(object, string, string), (double Pep, double PepQValue, double? EstimatedPep)> Get(bool siteAmbiguousPepQValues) =>
            siteAmbiguousPepQValues ? _withSiteAmbiguousPepQValues.Value : _asStored.Value;

        /// <summary>
        /// Keyed as the peptide-level passes key a peptide, per digestion agent: its full sequence, or its site-free identity
        /// when it is ambiguous only in where its modifications sit
        /// (<see cref="FdrAnalysisEngine.CalculateLocalizationAmbiguousPeptideQValues"/>). A match ambiguous in its sequence
        /// has neither, and keeps its own PEP.
        /// </summary>
        internal static (object, string, string) PeptideKey(SpectralMatch p) => (p.DigestionParams.DigestionAgent, p.FullSequence,
            p.FullSequence == null && p.IsLocalizationAmbiguous ? p.GetSiteFreeIdentity() : null);

        /// <summary>
        /// A peptide's PEP is its best-scoring match's, the match PEP trains on, as at every peptide-level step; the lowest
        /// PEP of its repeats would be a PSM-level number. Its peptide-level PEP q-value and estimated PEP sit on the same match.
        /// </summary>
        private static Dictionary<(object, string, string), (double Pep, double PepQValue, double? EstimatedPep)> ReadStoredValues(IEnumerable<SpectralMatch> psms) =>
            psms.Where(p => p.FullSequence != null || p.IsLocalizationAmbiguous)
                .OrderByDescending(p => p)
                .GroupBy(PeptideKey)
                .ToDictionary(g => g.Key, g => (g.First().FdrInfo.PEP, g.First().PeptideFdrInfo?.PEP_QValue ?? 2, g.First().PeptideFdrInfo?.EstimatedPep));

        /// <summary>
        /// The stored values, except a site-ambiguous peptide's PEP q-value: the search's peptide-level FDR keys peptides by
        /// full sequence, so it collapses every site-ambiguous match into one peptide and gives a PEP q-value to its
        /// best-scoring match alone. Each site-free identity gets its own here, as quantification computes it, and the stored
        /// values, which the result files are written from, are put back.
        /// </summary>
        private static Dictionary<(object, string, string), (double Pep, double PepQValue, double? EstimatedPep)> AddSiteAmbiguousPepQValues(
            Dictionary<(object, string, string), (double Pep, double PepQValue, double? EstimatedPep)> stored, IEnumerable<SpectralMatch> psms)
        {
            if (!stored.Keys.Any(key => key.Item3 != null))
            {
                return stored;
            }

            var values = new Dictionary<(object, string, string), (double Pep, double PepQValue, double? EstimatedPep)>(stored);
            using (FdrInfoSnapshot.Take(psms))
            {
                foreach (var peptide in FdrAnalysisEngine.CalculateLocalizationAmbiguousPeptideQValues(psms))
                {
                    var key = PeptideKey(peptide);
                    values[key] = (stored[key].Pep, peptide.PeptideFdrInfo.PEP_QValue, stored[key].EstimatedPep);
                }
            }
            return values;
        }
    }
}
