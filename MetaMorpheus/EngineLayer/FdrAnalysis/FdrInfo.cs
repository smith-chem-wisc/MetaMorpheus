namespace EngineLayer.FdrAnalysis
{
    public class FdrInfo
    {
        public double CumulativeTarget { get; set; }
        public double CumulativeDecoy { get; set; }
        public double CumulativeTargetNotch { get; set; }
        public double CumulativeDecoyNotch { get; set; }
        public double QValue { get; set; }
        public double QValueNotch { get; set; }
        /// <summary>
        /// The classifier's value: 1 minus the probability it gives the best hypothesis, a fixed sigmoid of its raw score.
        /// Every ranking, q-value and rule reads this one. The model is fitted to the rows it trained on, not to the matches
        /// it scores, so this is not reported as the PEP when <see cref="EstimatedPep"/> exists.
        /// </summary>
        public double PEP { get; set; }
        public double PEP_QValue { get; set; }

        /// <summary>
        /// True when <see cref="PEP_QValue"/> at this level comes from a PEP model trained for this match's digestion
        /// agent (and cleavage-specificity category). Set by <see cref="FdrAnalysisEngine"/> in each pass that trains or
        /// declines to train PEP; a pass that only reuses PEPs leaves it alone. False when PEP was not trained (too few
        /// matches, or not asked for) or its training failed: a PEP q-value may then still have been computed, but only
        /// from untrained PEPs, and the PEP q-value filter judges the match by its q-value notch instead.
        /// </summary>
        public bool PepTrained { get; set; }

        /// <summary>
        /// The posterior error probability read off the target-decoy distribution of <see cref="PEP"/> in the same
        /// population the PEP q-value was computed on (this level's matches, for this digestion agent). It is what the PEP
        /// column reports. It never decreases as <see cref="PEP"/> increases within that population, so nothing ranked by
        /// <see cref="PEP"/> would order differently. Null when it was not estimated (PEP not trained, or no decoys).
        /// </summary>
        public double? EstimatedPep { get; set; }

        /// <summary>
        /// Creates a new FdrInfo object where Q-Values and PEP_Qvalues are set to 2 by default
        /// This is done to avoid situations where q-values aren't calcualted for a given peptides, but it is still
        /// reported in the final results. 
        /// </summary>
        public FdrInfo()
        {
            QValue = 2;
            PEP_QValue = 2;
            QValueNotch = 2;
        }

        /// <summary>
        /// A new FdrInfo holding the same values. Writing to the copy leaves this one unchanged. Every property is a
        /// number or a bool, so a member-wise copy is a full copy, and a property added later is copied without a change here.
        /// </summary>
        public FdrInfo Clone() => (FdrInfo)MemberwiseClone();
    }
}