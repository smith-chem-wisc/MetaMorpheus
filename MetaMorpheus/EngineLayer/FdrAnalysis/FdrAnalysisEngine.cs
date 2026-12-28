using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using Chromatography.RetentionTimePrediction.SSRCalc;
using EngineLayer.CrosslinkSearch;
using EngineLayer.SpectrumMatch;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;
using Proteomics.ProteolyticDigestion;
using StatisticalModels;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.CompilerServices;

namespace EngineLayer.FdrAnalysis
{
    public class FdrAnalysisEngine : MetaMorpheusEngine
    {
        private static readonly Lazy<ChronologerRetentionTimePredictor> _chronologerInstance =
            new Lazy<ChronologerRetentionTimePredictor>(
                () => new ChronologerRetentionTimePredictor(),
                System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);

        // mzLib's fine-tuned, modification-aware Chronologer: the published model's % acetonitrile scale, plus tokens for
        // modifications the published weights drop (deamidation, carbamylation, hydroxylation, citrullination, TMTpro, ...)
        private static readonly Lazy<ChronologerRetentionTimePredictor> _chronologerPtmInstance =
            new Lazy<ChronologerRetentionTimePredictor>(
                () => ChronologerRetentionTimePredictor.CreatePtm(),
                System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);

        // When non-null, GetChronologer() and GetChronologerPtm() call this factory instead of their Lazy<>.
        // Used exclusively by unit tests to inject a throwing factory without touching the readonly fields.
        internal static Func<ChronologerRetentionTimePredictor> _chronologerFactoryOverride = null;

        // ChronologerPtm's steepness model: each peptide's covariates for a per-file calibration of PEP's retention times
        private static readonly Lazy<PeptideSteepnessPredictor> _peptideSteepnessInstance =
            new Lazy<PeptideSteepnessPredictor>(
                () => PeptideSteepnessPredictor.CreatePtm(),
                System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);

        // When non-null, GetPeptideSteepness() calls this factory instead of its Lazy<>. Unit tests only.
        internal static Func<PeptideSteepnessPredictor> _steepnessFactoryOverride = null;

        private List<SpectralMatch> AllPsms;
        private readonly int MassDiffAcceptorNumNotches;
        private readonly string AnalysisType;
        private readonly string OutputFolder; // used for storing PEP training models  
        private readonly bool DoPEP;
        private readonly bool IterativePepTraining;
        /// <summary>
        /// Above this many PSMs (and, separately, peptides) q-values use the (D+1)/T estimate and PEP is computed.
        /// Settable only so unit tests, whose data sets are small, can reach each branch.
        /// </summary>
        public static int PsmCountThresholdForInvertedQvalue { get; private set; } = 1000;
        /// <summary>
        /// This is to be used only for unit testing. Threshold for q-value calculation is set to 1000
        /// However, many unit tests don't generate that many PSMs. Therefore, this property is used to override the threshold
        /// to enable PEP calculation in unit tests with lower number of PSMs
        /// </summary>
        public static bool QvalueThresholdOverride   // property
        {
            get; private set;
        }
        public FdrAnalysisEngine(List<SpectralMatch> psms, int massDiffAcceptorNumNotches, CommonParameters commonParameters,
            List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters, List<string> nestedIds, string analysisType = "PSM", 
            bool doPEP = true, string outputFolder = null, bool iterativePepTraining = false) : base(commonParameters, fileSpecificParameters, nestedIds)
        {
            AllPsms = psms.OrderByDescending(p => p).ToList();
            MassDiffAcceptorNumNotches = massDiffAcceptorNumNotches;
            AnalysisType = analysisType;
            OutputFolder = outputFolder;
            DoPEP = doPEP;
            IterativePepTraining = iterativePepTraining;
            if (AllPsms.Any())
                AddPsmAndPeptideFdrInfoIfNotPresent();
            if (fileSpecificParameters == null) throw new ArgumentNullException("file specific parameters cannot be null");
        }

        private void AddPsmAndPeptideFdrInfoIfNotPresent()
        {
            foreach (var psm in AllPsms.Where(p=> p.PsmFdrInfo == null))
            {
                psm.PsmFdrInfo = new FdrInfo();                
            }

            foreach (var psm in AllPsms.Where(p => p.PeptideFdrInfo == null))
            {
                psm.PeptideFdrInfo = new FdrInfo();
            }
        }

        protected override MetaMorpheusEngineResults RunSpecific()
        {
            FdrAnalysisResults myAnalysisResults = new FdrAnalysisResults(this, AnalysisType);

            Status("Running FDR analysis...");
            DoFalseDiscoveryRateAnalysis(myAnalysisResults);
            Status("Done.");
            FilterType filter = CommonParameters.IdentificationFilter;
            double threshold = CommonParameters.FilterThreshold;
            myAnalysisResults.PsmsWithin1PercentFdr = AllPsms.Count(b => !b.IsDecoy && FilteredPsms.Passes(b, peptideLevel: false, filter, threshold));
            myAnalysisResults.IdentificationFilter = FilteredPsms.Describe(filter, threshold);

            return myAnalysisResults;
        }

        private void DoFalseDiscoveryRateAnalysis(FdrAnalysisResults myAnalysisResults) => DoFalseDiscoveryRateAnalysis(AllPsms, DoPEP, FileSpecificParameters, OutputFolder, myAnalysisResults, CommonParameters, IterativePepTraining);

        internal static void DoFalseDiscoveryRateAnalysis(List<SpectralMatch> allPsms, bool doPep, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters, string outputFolder, FdrAnalysisResults myAnalysisResults, CommonParameters commonParameters, bool iterativePepTraining = false)
        {
            // Stop if canceled
            if (GlobalVariables.StopLoops) { return; }

            // calculate FDR on a per-protease basis (targets and decoys for a specific protease)
            var psmsGroupedByProtease = allPsms.GroupBy(p => p.DigestionParams.DigestionAgent);

            foreach (var proteasePsms in psmsGroupedByProtease)
            {
                var psms = proteasePsms.OrderByDescending(p => p).ToList();
                var peptides = FilteredPsms.Filter(psms,
                    commonParameters,
                    includeDecoys: true,
                    includeContaminants: true,
                    includeAmbiguous: true,
                    includeHighQValuePsms: true,
                    filterAtPeptideLevel: true).FilteredPsmsList;
                // Each peptide's best-scoring match, the one PEP trains on. Every peptide-level pass below uses these.
                var bestMatchOfEachPeptide = peptides;

                // Whether this pass leaves PEP q-values from a trained model at each level (FdrInfo.PepTrained). A pass
                // asked to train starts from "not trained"; a pass that trains nothing (doPep false) leaves the record an
                // earlier pass made, as it reuses that pass's PEPs. It must never stamp: over matches whose PEPs are all
                // exactly 0, as a trained model's confident targets often are, it would mark them untrained.
                bool? pepTrainedPsmLevel = doPep ? false : null, pepTrainedPeptideLevel = doPep ? false : null;
                if ((psms.Count > PsmCountThresholdForInvertedQvalue || QvalueThresholdOverride) & doPep)
                {
                    CalculateQValue(psms, peptideLevelCalculation: false, pepCalculation: false);
                    if (peptides.Count > PsmCountThresholdForInvertedQvalue || QvalueThresholdOverride)
                    {
                        CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: false);

                        //PEP will model will be developed using peptides and then applied to all PSMs.
                        bool trained = Compute_PEPValue(myAnalysisResults, psms, fileSpecificParameters, outputFolder, iterativePepTraining);
                        pepTrainedPsmLevel = trained;
                        pepTrainedPeptideLevel = trained;

                        // each peptide's best-scoring match is ordered by its PEP from good to bad
                        // The PSMs are sorted once, for both: the peptide-level pass in between changes neither PEP nor
                        // anything the default comparer reads, so sorting them again gave this same order.
                        var psmsByPep = psms.OrderBy(p => p.FdrInfo.PEP).ThenByDescending(p => p).ToList();
                        peptides = bestMatchOfEachPeptide.OrderBy(p => p.FdrInfo.PEP).ThenByDescending(p => p).ToList();
                        CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: true);

                        psms = psmsByPep;
                        CalculateQValue(psms, peptideLevelCalculation: false, pepCalculation: true);
                        
                    }
                    else //we have more than 100 psms but less than 100 peptides so
                    {
                        //this will be done using PSMs because we dont' have enough peptides
                        // The PEP engine still trains at the peptide level whenever there are 100 or more distinct
                        // full sequences, and labels its positives by peptide q-value. Without this those q-values
                        // stay at their default and no target is ever a positive, so PEP fails for every data set
                        // with 100 to 1000 peptides.
                        CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: false);
                        bool trained = Compute_PEPValue(myAnalysisResults, psms, fileSpecificParameters, outputFolder, iterativePepTraining);
                        // Both levels follow the training (review of #2982): the peptide-level PEP q-values are computed here
                        // too, as in the branch above, so the PEP q-value filter does not judge a search's PSMs by PEP and
                        // its peptides by the notch.
                        pepTrainedPsmLevel = trained;
                        pepTrainedPeptideLevel = trained;
                        var psmsByPep = psms.OrderBy(p => p.FdrInfo.PEP).ThenByDescending(p => p).ToList();
                        peptides = bestMatchOfEachPeptide.OrderBy(p => p.FdrInfo.PEP).ThenByDescending(p => p).ToList();
                        CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: true);
                        psms = psmsByPep;
                        CalculateQValue(psms, peptideLevelCalculation: false, pepCalculation: true);
                    }
                }
                else if(psms.Any(psm => psm.FdrInfo.PEP > 0)) 
                {
                    // If PEP's have been calculated, but doPEP = false, then we don't want to train another model,
                    // but we do want to calculate pep q-values
                    // really, in this case, we only need to run one or the other (i.e., only peptides or psms are passed in)
                    // but there's no mechanism to pass that info to the FDR analysis engine, so we'll do this for now
                    // These PEPs are an earlier pass's, so that pass's record of whether it trained stands.
                    pepTrainedPsmLevel = null;
                    pepTrainedPeptideLevel = null;
                    // Sorted once for both passes, as above
                    var psmsByPep = psms.OrderBy(p => p.FdrInfo.PEP).ThenByDescending(p => p).ToList();
                    peptides = bestMatchOfEachPeptide.OrderBy(p => p.FdrInfo.PEP).ThenByDescending(p => p).ToList();
                    CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: true);

                    psms = psmsByPep;
                    CalculateQValue(psms, peptideLevelCalculation: false, pepCalculation: true);
                }

                //we do this section last so that target and decoy counts written in the psmtsv files are appropriate for the sort order which is by MM score
                peptides = bestMatchOfEachPeptide
                    .OrderByDescending(p => p) // Sort using the default comparer before calculating Q Values
                    .ToList();
                CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: false);

                psms = psms.OrderByDescending(p => p).ToList();
                CalculateQValue(psms, peptideLevelCalculation: false, pepCalculation: false);

                if (pepTrainedPsmLevel.HasValue)
                {
                    foreach (var psm in psms)
                    {
                        if (psm.PsmFdrInfo != null) psm.PsmFdrInfo.PepTrained = pepTrainedPsmLevel.Value;
                        if (psm.PeptideFdrInfo != null) psm.PeptideFdrInfo.PepTrained = pepTrainedPeptideLevel.Value;
                    }
                }

                CountPsm(psms, commonParameters);
            }
        }

        /// <summary>
        /// Peptide-level q-values for the matches ambiguous only in where their modifications sit
        /// (<see cref="SpectralMatch.IsLocalizationAmbiguous"/>), which <see cref="DoFalseDiscoveryRateAnalysis"/> cannot
        /// give them: it keys a peptide by its full sequence, which such a match does not have, so all of them share one
        /// entry with every other ambiguous match. Here each set of them with one site-free identity
        /// (<see cref="SpectralMatch.GetSiteFreeIdentity"/>) is one more peptide beside the full-sequence peptides, and the
        /// final peptide-level passes are re-run as that method runs them: per digestion agent, the best-scoring match of
        /// each peptide, targets and decoys alike, PEP q-values when PEPs exist, then q-values.
        /// Returns each set's best match, carrying its q-values in <see cref="SpectralMatch.PeptideFdrInfo"/>.
        /// It writes onto the matches it is given, the full-sequence peptides' best matches included, so a caller that
        /// must keep the stored values takes an <see cref="FdrInfoSnapshot"/> first.
        /// </summary>
        public static List<SpectralMatch> CalculateLocalizationAmbiguousPeptideQValues(IEnumerable<SpectralMatch> psms)
        {
            var bestMatchOfEachSet = new List<SpectralMatch>();
            foreach (var proteasePsms in psms.GroupBy(p => p.DigestionParams.DigestionAgent))
            {
                var peptides = proteasePsms
                    .OrderByDescending(p => p)
                    .GroupBy(p => (p.FullSequence, SiteFreeIdentity: p.FullSequence == null && p.IsLocalizationAmbiguous ? p.GetSiteFreeIdentity() : null))
                    .Select(p => p.First())
                    .OrderBy(p => p.FdrInfo.PEP)
                    .ThenByDescending(p => p)
                    .ToList();

                if (proteasePsms.Any(p => p.FdrInfo.PEP > 0))
                {
                    CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: true);
                }

                peptides = peptides.OrderByDescending(p => p).ToList();
                CalculateQValue(peptides, peptideLevelCalculation: true, pepCalculation: false);
                bestMatchOfEachSet.AddRange(peptides.Where(p => p.FullSequence == null && p.IsLocalizationAmbiguous));
            }

            return bestMatchOfEachSet;
        }

        /// <summary>
        /// This methods assumes that PSMs are already sorted appropriately for downstream usage
        /// Then, it counts the number of targets and (fractional) decoys, writes those values to the 
        /// appropriate FdrInfo (PSM or Peptide level), and calculates q-values
        /// </summary>
        public static void CalculateQValue(List<SpectralMatch> psms, bool peptideLevelCalculation, bool pepCalculation = false)
        {
            double cumulativeTarget = 0;
            double cumulativeDecoy = 0;

            //set up arrays for local FDRs
            var cumulativeTargetPerNotch = NotchDictionary(psms, 0.0);
            var cumulativeDecoyPerNotch = NotchDictionary(psms, 0.0);

            // Target and decoy hypotheses of one PSM, counted per notch. Nothing below depends on the order of the
            // hypotheses or of the notches - each notch's running total gets exactly one addition per PSM, and the
            // counts are whole numbers - so they are read in the order they were added, which skips the sort
            // BestMatchingBioPolymersWithSetMods performs on every enumeration, and grouped without LINQ.
            var notchCounts = new List<(int Notch, int Targets, int Decoys)>(8);

            //Assign FDR values to PSMs
            foreach (var psm in psms)
            {
                if (GlobalVariables.StopLoops) { break; }

                // Group all hypotheses by notch
                var hypotheses = psm.HypothesesInAddedOrder;
                notchCounts.Clear();
                for (int h = 0; h < hypotheses.Count; h++)
                {
                    int notch = hypotheses[h].Notch;
                    int group = 0;
                    while (group < notchCounts.Count && notchCounts[group].Notch != notch)
                    {
                        group++;
                    }
                    if (group == notchCounts.Count)
                    {
                        notchCounts.Add((notch, 0, 0));
                    }
                    var counts = notchCounts[group];
                    notchCounts[group] = hypotheses[h].IsDecoy
                        ? (counts.Notch, counts.Targets, counts.Decoys + 1)
                        : (counts.Notch, counts.Targets + 1, counts.Decoys);
                }

                // Aggregate FDR Counts
                double totalHits = hypotheses.Count;
                double totalTargetHits = 0;
                double totalDecoyHits = 0;

                foreach (var (notch, targets, decoys) in notchCounts)
                {
                    double groupTargetHits = targets;
                    double groupDecoyHits = decoys;

                    totalTargetHits += groupTargetHits;
                    totalDecoyHits += groupDecoyHits;

                    cumulativeTargetPerNotch[notch] += groupTargetHits / totalHits;
                    cumulativeDecoyPerNotch[notch] += groupDecoyHits / totalHits;
                }

                cumulativeTarget += totalTargetHits / totalHits;
                cumulativeDecoy += totalDecoyHits / totalHits;

                // Set FDR Counts
                psm.GetFdrInfo(peptideLevelCalculation).CumulativeDecoy = cumulativeDecoy;
                psm.GetFdrInfo(peptideLevelCalculation).CumulativeTarget = cumulativeTarget;

                if (notchCounts.Count == 1) // Notch Unambiguous Psm
                {
                    int psmNotch = notchCounts[0].Notch;
                    psm.GetFdrInfo(peptideLevelCalculation).CumulativeDecoyNotch = cumulativeDecoyPerNotch[psmNotch];
                    psm.GetFdrInfo(peptideLevelCalculation).CumulativeTargetNotch = cumulativeTargetPerNotch[psmNotch];
                }
                else // Notch Ambiguous Psm
                {
                    foreach (var hyp in hypotheses)
                    {
                        int psmNotch = hyp.Notch;
                        if (peptideLevelCalculation)
                        {
                            hyp.PeptideCumulativeTargetNotch = cumulativeTargetPerNotch[psmNotch];
                            hyp.PeptideCumulativeDecoyNotch = cumulativeDecoyPerNotch[psmNotch];
                        }
                        else
                        {
                            hyp.CumulativeTargetNotch = cumulativeTargetPerNotch[psmNotch];
                            hyp.CumulativeDecoyNotch = cumulativeDecoyPerNotch[psmNotch];
                        }
                    }
                }
            }

            // Set FDR values
            if (pepCalculation)
            {
                PepQValueInverted(psms, peptideLevelAnalysis: peptideLevelCalculation);
                EstimatePep(psms, peptideLevel: peptideLevelCalculation);
            }
            else
            {
                //the QValueThreshodOverride condition here can be problematic in unit tests. 
                if (psms.Count < PsmCountThresholdForInvertedQvalue && !QvalueThresholdOverride)
                {
                   QValueTraditional(psms, peptideLevelAnalysis: peptideLevelCalculation);
                }
                else
                {
                    QValueInverted(psms, peptideLevelAnalysis: peptideLevelCalculation);
                }
            }
        }

        /// <summary>
        /// Writes <see cref="FdrInfo.EstimatedPep"/> at one level for the matches of one PEP q-value pass. It is the
        /// posterior error probability that mzLib's <see cref="TargetDecoyPep"/> reads off the target-decoy distribution
        /// of the classifier PEP within these matches. Decoys are counted per hypothesis, as <see cref="CalculateQValue"/>
        /// counts them, so a match half target and half decoy is half a decoy.
        /// <para>
        /// Only the reported value changes. Ranking, q-values and rules keep reading <see cref="FdrInfo.PEP"/>, and the
        /// estimate never decreases as that increases, so nothing ordered by PEP can change. Nothing is written when the
        /// classifier gave every match the same value (PEP was not trained), when a value is not finite, or when the
        /// matches hold no targets or no decoys. A value from an earlier pass is then left as it was.
        /// </para>
        /// </summary>
        internal static void EstimatePep(List<SpectralMatch> matches, bool peptideLevel)
        {
            var scores = new double[matches.Count];
            var decoyFraction = new double[matches.Count];
            bool varies = false;
            for (int i = 0; i < matches.Count; i++)
            {
                // TargetDecoyPep ranks higher-is-better. Negation is exact, so the order is the PEP order, ties included.
                scores[i] = -matches[i].FdrInfo.PEP;
                if (!double.IsFinite(scores[i])) { return; }
                varies |= scores[i] != scores[0];

                var hypotheses = matches[i].HypothesesInAddedOrder;
                int decoys = 0;
                for (int h = 0; h < hypotheses.Count; h++)
                {
                    if (hypotheses[h].IsDecoy) { decoys++; }
                }
                decoyFraction[i] = (double)decoys / hypotheses.Count;
            }
            if (!varies) { return; }

            var estimate = TargetDecoyPep.Estimate(scores, decoyFraction);
            if (estimate.Status != TargetDecoyPepStatus.Estimated) { return; }
            for (int i = 0; i < matches.Count; i++)
            {
                matches[i].GetFdrInfo(peptideLevel).EstimatedPep = estimate.Peps[i];
            }
        }

        /// <summary>
        /// This method is used only to calculate q-values for total PSM counts below 100
        /// </summary>
        private static void QValueTraditional(List<SpectralMatch> psms, bool peptideLevelAnalysis)
        {
            double qValue = 0;
            Dictionary<int, double> qValueNotch = NotchDictionary(psms, 0.0);

            for (int i = 0; i < psms.Count; i++)
            {
                // Stop if canceled
                if (GlobalVariables.StopLoops) { break; }
                qValue = Math.Max(qValue, psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeDecoy / Math.Max(psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeTarget, 1));
                psms[i].GetFdrInfo(peptideLevelAnalysis).QValue = Math.Min(qValue, 1);

                // notch ambiguous
                if (psms[i].Notch is null)
                {
                    foreach (var notchGroup in psms[i].BestMatchingBioPolymersWithSetMods.GroupBy(p => p.Notch))
                    {
                        int notch = notchGroup.Key;
                        var first = notchGroup.First();

                        double cumDecoyNotch = peptideLevelAnalysis
                            ? first.PeptideCumulativeDecoyNotch!.Value
                            : first.CumulativeDecoyNotch!.Value;
                        double cumTargetNotch = peptideLevelAnalysis
                            ? first.PeptideCumulativeTargetNotch!.Value
                            : first.CumulativeTargetNotch!.Value;

                        qValueNotch[notch] = Math.Max(qValueNotch[notch], cumDecoyNotch / Math.Max(cumTargetNotch, 1));
                        foreach (var hyp in notchGroup)
                        {
                            if (peptideLevelAnalysis)
                            {
                                hyp.PeptideQValueNotch = Math.Min(qValueNotch[notch], 1);
                            }
                            else
                            {
                                hyp.QValueNotch = Math.Min(qValueNotch[notch], 1);
                            }
                        }
                    }
                }
                else // notch unambiguous - original implementation. 
                {
                    int notch = psms[i].Notch.Value;
                    qValueNotch[notch] = Math.Max(qValueNotch[notch], psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeDecoyNotch / Math.Max(psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeTargetNotch, 1));
                    psms[i].GetFdrInfo(peptideLevelAnalysis).QValueNotch = Math.Min(qValueNotch[notch], 1);
                }
            }
        }

        private static void QValueInverted(List<SpectralMatch> psms, bool peptideLevelAnalysis)
        {
            Dictionary<int, double> qValueNotch = NotchDictionary(psms, 2.0);
            psms.Reverse();
            //this calculation is performed from bottom up. So, we begin the loop by computing qValue
            //and qValueNotch for the last/lowest scoring psm in the bunch
            double qValue = (psms[0].GetFdrInfo(peptideLevelAnalysis).CumulativeDecoy + 1) / psms[0].GetFdrInfo(peptideLevelAnalysis).CumulativeTarget;

            //Assign FDR values to PSMs
            for (int i = 0; i < psms.Count; i++)
            {
                // Stop if canceled
                if (GlobalVariables.StopLoops) { break; }

                qValue = Math.Min(qValue, (psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeDecoy + 1) / Math.Max(psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeTarget, 1));
                psms[i].GetFdrInfo(peptideLevelAnalysis).QValue = Math.Min(qValue, 1);

                // Notch ambiguous
                if (psms[i].Notch is null)
                {
                    foreach (var notchGroup in psms[i].BestMatchingBioPolymersWithSetMods.GroupBy(p => p.Notch))
                    {
                        int notch = notchGroup.Key;
                        var first = notchGroup.First();

                        double cumDecoyNotch = peptideLevelAnalysis
                            ? first.PeptideCumulativeDecoyNotch!.Value
                            : first.CumulativeDecoyNotch!.Value;
                        double cumTargetNotch = peptideLevelAnalysis
                            ? first.PeptideCumulativeTargetNotch!.Value
                            : first.CumulativeTargetNotch!.Value;

                        qValueNotch[notch] = Math.Min(qValueNotch[notch], (cumDecoyNotch + 1) / Math.Max(cumTargetNotch, 1));
                        foreach (var hyp in notchGroup)
                        {
                            if (peptideLevelAnalysis)
                            {
                                hyp.PeptideQValueNotch = Math.Min(qValueNotch[notch], 1);
                            }
                            else
                            {
                                hyp.QValueNotch = Math.Min(qValueNotch[notch], 1);
                            }
                        }
                    }
                }
                else
                {
                    int notch = psms[i].Notch.Value;
                    qValueNotch[notch] = Math.Min(qValueNotch[notch], (psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeDecoyNotch + 1) / Math.Max(psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeTargetNotch, 1));
                    psms[i].GetFdrInfo(peptideLevelAnalysis).QValueNotch = Math.Min(qValueNotch[notch], 1);
                }
            }
            psms.Reverse(); //we inverted the psms for this calculation. now we need to put them back into the original order
        }

        /// <summary>
        /// A dictionary from every notch any hypothesis of <paramref name="psms"/> has to <paramref name="initialValue"/>.
        /// The same keys and values the LINQ it replaces built; it reads each match's hypotheses in the order they were added,
        /// because a set of notches does not depend on order and BestMatchingBioPolymersWithSetMods sorts on every enumeration.
        /// </summary>
        private static Dictionary<int, double> NotchDictionary(List<SpectralMatch> psms, double initialValue)
        {
            var notches = new Dictionary<int, double>();
            foreach (var psm in psms)
            {
                var hypotheses = psm.HypothesesInAddedOrder;
                for (int h = 0; h < hypotheses.Count; h++)
                {
                    notches.TryAdd(hypotheses[h].Notch, initialValue);
                }
            }
            return notches;
        }

        public static void PepQValueInverted(List<SpectralMatch> psms, bool peptideLevelAnalysis)
        {
            psms.Reverse();
            //this calculation is performed from bottom up. So, we begin the loop by computing qValue
            //and qValueNotch for the last/lowest scoring psm in the bunch
            double qValue = (psms[0].GetFdrInfo(peptideLevelAnalysis).CumulativeDecoy + 1) / psms[0].GetFdrInfo(peptideLevelAnalysis).CumulativeTarget;

            //Assign FDR values to PSMs
            for (int i = 0; i < psms.Count; i++)
            {
                // Stop if canceled
                if (GlobalVariables.StopLoops) { break; }

                qValue = Math.Min(qValue, (psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeDecoy + 1) / psms[i].GetFdrInfo(peptideLevelAnalysis).CumulativeTarget);

                psms[i].GetFdrInfo(peptideLevelAnalysis).PEP_QValue = qValue;
            }
            psms.Reverse(); //we inverted the psms for this calculation. now we need to put them back into the original order
        }

        /// <summary>
        /// The key of <see cref="PsmData.trainingInfos"/> whose features PEP trains on for this kind of match.
        /// </summary>
        public static string GetPepSearchType(SpectralMatch psm) => psm switch
        {
            OligoSpectralMatch => "RNA",
            PeptideSpectralMatch p when p.DigestionParams.DigestionAgent is Protease { Name: "top-down" } => "top-down",
            CrosslinkSpectralMatch => "crosslink",
            _ => "standard"
        };

        /// <summary>
        /// Trains PEP on <paramref name="psms"/> and gives each its PEP. Returns false when training failed (no PEP was
        /// assigned), true otherwise.
        /// </summary>
        public static bool Compute_PEPValue(FdrAnalysisResults myAnalysisResults, List<SpectralMatch> psms, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters, string outputFolder, bool iterativePepTraining = false)
        {
            // Currently, searches of mixed data (bottom-up + top-down) are not supported
            // PEP will be calculated based on the search type of the first file/PSM in the list, which isn't ideal
            // This will be addressed in a future release

            string searchType = GetPepSearchType(psms[0]);

            var rtPredictor = GetRTPredictor(searchType, fileSpecificParameters);
            // ChronologerPtm's retention times are calibrated per file with its steepness model
            var steepness = rtPredictor != null && PredictsWithChronologerPtm(searchType, fileSpecificParameters) ? GetPeptideSteepness() : null;
            // Iteration is on by default (SearchParameters.IterativePepTraining), read only by PostSearchAnalysisTask's main
            // FDR pass. Every other caller trains once, as before iteration existed: glyco, crosslink and nonspecific
            // searches, and the variant-peptide passes.
            var pepEngine = new PepAnalysisEngine(psms, searchType, fileSpecificParameters, outputFolder, rtPredictor, steepness)
            {
                MaxTrainingRounds = iterativePepTraining ? PepAnalysisEngine.IterativeTrainingRoundCap : 1
            };
            myAnalysisResults.BinarySearchTreeMetrics = pepEngine.ComputePEPValuesForAllPSMs();
            return !pepEngine.TrainingFailed;
        }

        private static IRetentionTimePredictor GetRTPredictor(string searchType, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters)
        {
            if (searchType != "standard")
                return null;

            return GetRequestedRTPredictorName(fileSpecificParameters) switch
            {
                RTPredictorNames.Chronologer => GetChronologer(),
                RTPredictorNames.ChronologerPtm => GetChronologerPtm(),
                RTPredictorNames.SSRCalc => new SSRCalc3RetentionTimePredictor(),
                RTPredictorNames.Prosit2019iRT => new Prosit2019iRT(),
                RTPredictorNames.Prosit2020iRTTMT => new Prosit2020iRTTMT(),
                _ => null
            };
        }

        /// <summary>
        /// The retention-time predictor the search asked for: the first file's, because PEP trains one model for all files.
        /// Null when there is no first file or it has no parameters.
        /// </summary>
        internal static string GetRequestedRTPredictorName(List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters)
            => fileSpecificParameters.FirstOrDefault().fileSpecificParameters?.RTPredictorName;

        /// <summary>
        /// Whether PEP predicts retention times with ChronologerPtm: only when the search names it. Every other predictor,
        /// the published Chronologer included, is calibrated as before and never meets the steepness model.
        /// </summary>
        private static bool PredictsWithChronologerPtm(string searchType, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters) =>
            searchType == "standard"
            && GetRequestedRTPredictorName(fileSpecificParameters) == RTPredictorNames.ChronologerPtm;

        private static bool _alreadyWarnedAboutChronologer = false;

        /// <summary>
        /// Chronologer runs on TorchSharp, whose native libraries aren't present in every installation.
        /// When they're missing, we return null (as GetRTPredictor already does for unrecognized predictors) so that
        /// PEP falls back to the default retention time predictor. A missing predictor should cost PEP accuracy,
        /// not the entire search.
        /// </summary>
        internal static IRetentionTimePredictor GetChronologer() => LoadChronologer(() => _chronologerInstance.Value);

        /// <summary>
        /// mzLib's fine-tuned, modification-aware Chronologer (<see cref="ChronologerRetentionTimePredictor.CreatePtm"/>),
        /// with the same fallback as <see cref="GetChronologer"/>: it runs on TorchSharp too.
        /// </summary>
        internal static IRetentionTimePredictor GetChronologerPtm() => LoadChronologer(() => _chronologerPtmInstance.Value);

        private static bool _alreadyWarnedAboutSteepness = false;

        /// <summary>
        /// ChronologerPtm's steepness model (<see cref="PeptideSteepnessPredictor.CreatePtm"/>), or null when it cannot be
        /// loaded: PEP then calibrates nothing with it and keeps its binned retention-time z-score, with one warning. It runs
        /// on TorchSharp, as Chronologer does.
        /// </summary>
        internal static PeptideSteepnessPredictor GetPeptideSteepness()
        {
            try
            {
                return _steepnessFactoryOverride != null
                    ? _steepnessFactoryOverride()
                    : _peptideSteepnessInstance.Value;
            }
            catch (Exception e)
            {
                if (!_alreadyWarnedAboutSteepness)
                {
                    _alreadyWarnedAboutSteepness = true;
                    WarnStatic("ChronologerPtm's steepness calibration was skipped due to an exception (" + e.Message.Trim() +
                        "). PEP will use ChronologerPtm's retention times without it.");
                }
                return null;
            }
        }

        private static IRetentionTimePredictor LoadChronologer(Func<ChronologerRetentionTimePredictor> load)
        {
            try
            {
                return _chronologerFactoryOverride != null
                    ? _chronologerFactoryOverride()
                    : load();
            }
            catch (Exception e)
            {
                if (_alreadyWarnedAboutChronologer)
                {
                    return null;
                }
                _alreadyWarnedAboutChronologer = true;
                if (e is DllNotFoundException || e.InnerException is DllNotFoundException)
                {
                    WarnStatic("Chronologer retention time prediction was skipped because its native libraries could not be loaded (" + e.Message.Trim() +
                        "). PEP will be calculated using the SSRCalc3 retention time predictor instead, and will be less accurate. " +
                        "Uninstalling, then reinstalling MetaMorpheus should restore the missing files.");
                }
                else
                {
                    WarnStatic("Chronologer retention time prediction was skipped due to an exception (" + e.Message.Trim() +
                        "). PEP will be calculated using the SSRCalc3 retention time predictor instead, and will be less accurate." );
                }
                return null;
            }
        }

        /// <summary>
        /// Sets each PSM's Spectrum Match Count, for the psmtsv output: how many PSMs with its full sequence pass the
        /// search's identification filter at its threshold (<see cref="CommonParameters.IdentificationFilter"/>; the
        /// default parameters when <paramref name="commonParameters"/> is null).
        /// </summary>
        public static void CountPsm(List<SpectralMatch> proteasePsms, CommonParameters commonParameters = null)
        {
            commonParameters ??= new CommonParameters();
            FilterType filter = commonParameters.IdentificationFilter;
            double threshold = commonParameters.FilterThreshold;

            // exclude ambiguous psms
            var allUnambiguousPsms = proteasePsms.Where(psm => psm.FullSequence != null).ToList();

            var unambiguousPsmsLessThanOnePercentFdr = allUnambiguousPsms
                .Where(psm => FilteredPsms.Passes(psm, peptideLevel: false, filter, threshold))
                .GroupBy(p => p.FullSequence);

            Dictionary<string, int> sequenceToPsmCount = new Dictionary<string, int>();

            foreach (var sequenceGroup in unambiguousPsmsLessThanOnePercentFdr)
            {
                sequenceToPsmCount.TryAdd(sequenceGroup.First().FullSequence, sequenceGroup.Count());
            }

            foreach (SpectralMatch psm in allUnambiguousPsms)
            {
                if (sequenceToPsmCount.TryGetValue(psm.FullSequence, out int count))
                {
                    psm.PsmCount = count;
                }
            }
        }
    }
}
