#nullable enable
using System.Collections.Generic;
using System.Linq;
using MassSpectrometry;

namespace EngineLayer.DiaLibrarySearch;

/// <summary>
/// Precursor q-values across runs searched together (PLAN D4, "precursor, global"): each precursor's best score over the
/// runs, then target-decoy competition with the rule each run's own q-values use. The final list needs both this and the
/// run's q-value at the threshold. A precursor is its full sequence and charge, so runs searched against different libraries
/// compete together.
/// </summary>
public static class DiaPrecursorFdr
{
    /// <summary>The global q-value of every target precursor seen in any run.</summary>
    public static Dictionary<(string FullSequence, int Charge), double> GlobalQValues(IEnumerable<IReadOnlyList<DiaPrecursorMatch>> runs)
    {
        var best = new BestScores();
        foreach (var run in runs)
            best.Add(run);
        return best.GlobalQValues();
    }

    /// <summary>
    /// Each precursor's best score so far, added a run at a time, so a many-run search need not hold every run's matches.
    /// </summary>
    public sealed class BestScores
    {
        private readonly Dictionary<(string FullSequence, int Charge, bool IsDecoy), double> _best = [];

        public void Add(IEnumerable<DiaPrecursorMatch> run)
        {
            foreach (var match in run)
                if (!_best.TryGetValue((match.FullSequence, match.Charge, match.IsDecoy), out double seen) || match.Score > seen)
                    _best[(match.FullSequence, match.Charge, match.IsDecoy)] = match.Score;
        }

        /// <summary>The global q-value of every target precursor added.</summary>
        public Dictionary<(string FullSequence, int Charge), double> GlobalQValues()
        {
            var targets = _best.Where(p => !p.Key.IsDecoy).ToList();
            var decoyScores = _best.Where(p => p.Key.IsDecoy).Select(p => p.Value).ToList();
            double[] q = DeconvolutionQValueCalculator.AssignQValues(targets.Select(p => p.Value).ToList(), decoyScores);
            // As in each run (DiaLibrarySearchEngine): with no decoy scored, (D+1)/T gives every target 1/T, not mzLib's 0
            if (decoyScores.Count == 0 && targets.Count > 0)
                System.Array.Fill(q, 1.0 / targets.Count);
            return targets.Select((p, i) => (p.Key, Q: q[i])).ToDictionary(t => (t.Key.FullSequence, t.Key.Charge), t => t.Q);
        }

        /// <summary>
        /// The global q-value of every decoy precursor added: mzLib's
        /// <see cref="StatisticalModels.TargetDecoyQValues"/> at its rank among every best score, as each peptide's is
        /// (<see cref="DiaPeptideFdr.Assign(IReadOnlyList{DiaPrecursorMatch})"/>). The targets keep <see cref="GlobalQValues"/>.
        /// </summary>
        public Dictionary<(string FullSequence, int Charge), double> GlobalDecoyQValues()
        {
            var scored = _best.Where(p => double.IsFinite(p.Value)).ToList();
            double[] q = StatisticalModels.TargetDecoyQValues.Compute(scored.Select(p => p.Value).ToArray(), scored.Select(p => p.Key.IsDecoy).ToArray());
            return scored.Select((p, i) => (p.Key, Q: q[i])).Where(t => t.Key.IsDecoy).ToDictionary(t => (t.Key.FullSequence, t.Key.Charge), t => t.Q);
        }
    }
}
