using Chemistry;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.SSRCalc;
using EngineLayer.CrosslinkSearch;
using EngineLayer.FdrAnalysis;
using MathNet.Numerics.Statistics;
using Microsoft.ML;
using Microsoft.ML.Data;
using MassSpectrometry;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using Proteomics.RetentionTimePrediction;
using System;
using System.Collections.Concurrent;
using System.Runtime.CompilerServices;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using Omics.Modifications;
using Omics;
using Easy.Common.Extensions;
using System.Threading;
using EngineLayer.SpectrumMatch;

namespace EngineLayer
{
    public class PepAnalysisEngine
    {
        #region Tree Setup
        private int _randomSeed = 42;

        /// <summary>
        /// RNA training sets smaller than this get <see cref="GetTreeOptions"/>'s small model. With a few hundred
        /// examples the 400-tree model fits the training data exactly and returns PEP of only 0 or 1. Protein
        /// searches keep the 400-tree model at any size: on small protein test sets the small model accepted
        /// about a third fewer PSMs.
        /// </summary>
        public const int SmallTrainingSetThreshold = 1000;

        /// <summary>
        /// The most one tree may add to or take from a match's raw score. A leaf's output is its mean gradient over its mean
        /// hessian, times the learning rate: 1 for a pure leaf of the first tree, falling to 0.5 as the model gets its
        /// matches right. Only matches the model has wrong push it past 1, and then without bound, because a confidently
        /// wrong match has a full gradient and almost no hessian. At FastTree's own limit of 100 one such leaf outweighs
        /// the other 399 trees (PEP is exactly 0 from a raw score of about 43), so poor matches that fell in it ranked first.
        /// </summary>
        public const double MaximumTreeOutput = 1;

        /// <summary>
        /// This method contains the hyper-parameters that will be used when training the machine learning model
        /// </summary>
        /// <returns> Options object to be passed in to the FastTree constructor </returns>
        public Microsoft.ML.Trainers.FastTree.FastTreeBinaryTrainer.Options BGDTreeOptions => GetTreeOptions(SearchType, int.MaxValue, _randomSeed);

        /// <summary>
        /// Hyper-parameters for a training set of <paramref name="trainingExampleCount"/> examples (all four
        /// groups): the established 400-tree model, or, for RNA below <see cref="SmallTrainingSetThreshold"/>,
        /// a 50-tree model with larger leaves.
        /// </summary>
        public static Microsoft.ML.Trainers.FastTree.FastTreeBinaryTrainer.Options GetTreeOptions(string searchType, int trainingExampleCount, int seed)
        {
            bool small = searchType == "RNA" && trainingExampleCount < SmallTrainingSetThreshold;
            return new Microsoft.ML.Trainers.FastTree.FastTreeBinaryTrainer.Options
            {
                NumberOfThreads = 1,
                NumberOfTrees = small ? 50 : 400,
                MinimumExampleCountPerLeaf = small ? 20 : 10,
                NumberOfLeaves = small ? 8 : 20,
                LearningRate = small ? 0.1 : 0.2,
                MaximumTreeOutput = MaximumTreeOutput,
                LabelColumnName = "Label",
                FeatureColumnName = "Features",
                Seed = seed,
                FeatureSelectionSeed = seed,
                RandomStart = false
            };
        }

        /// <summary>
        /// The <see cref="QValueCutoffForPepCalculation"/> the search window starts from. RNA uses 0.05 because short
        /// oligonucleotides give few decoys, so a stricter cutoff leaves too few positives, and few long ones, to train
        /// on. PEPAnalysisEngine still raises lower values to 0.005 (0.025 for top-down).
        /// </summary>
        public static double DefaultQValueCutoffForPepCalculation(bool isRna, bool isTopDown) =>
            isRna ? 0.05 : isTopDown ? 0.025 : 0.005;

        #endregion

        #region Semi-Supervised Learning

        /// <summary>
        /// The most training rounds any caller gets. <see cref="MaxTrainingRounds"/> is clamped to it, and it is
        /// what <see cref="FdrAnalysisEngine"/> asks for when iterative training is switched on
        /// (<c>SearchParameters.IterativePepTraining</c>). A safety stop, not the number of rounds that
        /// will run: <see cref="TrainingImprovementTolerance"/> decides that.
        /// </summary>
        public const int IterativeTrainingRoundCap = 10;

        /// <summary>
        /// Upper bound on training rounds. The default of 1 trains once, on labels from the search-score
        /// q-value, which is the algorithm this engine had before iteration existed. Values above 1 turn on
        /// semi-supervised iteration, and the stopping criterion then decides how many rounds actually run.
        /// Clamped to [1, <see cref="IterativeTrainingRoundCap"/>]. Ignored (one round) when training falls back
        /// to PSM level; see <see cref="ComputePEPValuesForAllPSMs"/>.
        /// </summary>
        public int MaxTrainingRounds { get; set; } = 1;

        /// <summary>
        /// True when <see cref="ComputePEPValuesForAllPSMs"/> gave up before training (a training group lacked positive or
        /// negative examples). No PEP was assigned then: every PEP keeps the value it had.
        /// </summary>
        public bool TrainingFailed { get; private set; }

        /// <summary>
        /// Stop when a round grows the accepted target count by less than this fraction. 0.001 = 0.1%.
        /// </summary>
        public double TrainingImprovementTolerance { get; set; } = 0.001;

        /// <summary>
        /// The PEP q-value below which a target peptide counts as "accepted" when judging whether a round
        /// helped. The q-value is computed the way <see cref="FdrAnalysisEngine"/> computes the peptide PEP q-value
        /// (see <see cref="CountAcceptedPeptides"/>). The count is not the one written to the results files, which
        /// FilteredPsms takes after DisambiguationEngine, at q &lt;= the threshold, without contaminants or ambiguous
        /// sequences. It moves with that count, which is all a stopping rule needs.
        /// </summary>
        public double AcceptanceQValueCutoff { get; set; } = 0.01;

        /// <summary>
        /// Picks a fold's positives for the next round from its own model's PEPs on its own training
        /// matches. <see cref="SelectPositives"/> at <see cref="QValueCutoff"/>. Settable only so tests can
        /// reach the path where a later round has no positives.
        /// </summary>
        internal Func<List<SpectralMatch>, double[], HashSet<SpectralMatch>> SelectNextRoundPositives { get; set; }

        /// <summary>
        /// Counts the target peptides a round accepts, for the stopping rule. <see cref="CountAcceptedPeptides"/>
        /// at <see cref="AcceptanceQValueCutoff"/>. Settable only so tests can reach the paths where a round after
        /// round 0 is kept, which the small test files cannot reach on their own.
        /// </summary>
        internal Func<List<SpectralMatch>, int> CountAcceptedTargets { get; set; }

        /// <summary>
        /// Feature vectors, computed once and reused for every training round.
        /// <remarks>
        /// EVERY field of <see cref="PsmData"/> except Label is round-invariant: each one derives from
        /// the match, the hypothesis, or a dictionary built once in the constructor
        /// (FileSpecificMedianFragmentMassErrors, ChargeStateMode, chimeraCountDictionary, the
        /// hydrophobicity tables). Retention-time prediction is deterministic from those fixed inputs.
        /// So recomputing them per round re-derives bit-identical values -- and RT prediction is the
        /// single most expensive thing this engine does (~67% of an entire search before #2841).
        ///
        /// This is only CORRECT because this engine removes no hypotheses. `Ambiguity` reads
        /// BestMatchingBioPolymersWithSetMods.Count(); a removal would leave the survivors' cached vectors counting
        /// hypotheses that are gone. Removal by PEP happens afterwards, in
        /// <see cref="SpectrumMatch.DisambiguationEngine"/>, from the per-hypothesis PEPs this engine records.
        ///
        /// The cached instances are never handed out: callers get a copy via <see cref="PsmData.WithLabel"/>.
        /// Memory: one PsmData (~200 B) per hypothesis for the engine's lifetime. That is tens of MB for a
        /// few hundred thousand matches and some hundreds of MB for multi-million-match runs. The entry
        /// count is written to pep_training_rounds.txt.
        /// </remarks>
        /// </summary>
        private readonly ConcurrentDictionary<SpectralMatchHypothesis, PsmData> _featureCache
            = new ConcurrentDictionary<SpectralMatchHypothesis, PsmData>(new HypothesisReferenceComparer());

        /// <summary>
        /// Identity comparer for hypotheses used as cache keys.
        /// <remarks>
        /// SpectralMatchHypothesis's OWN equality cannot be used here: Equals compares
        /// MatchedIons.Count while GetHashCode hashes the MatchedIons reference, so two instances can
        /// be Equal yet hash differently. That violates the hash/equals contract and would make
        /// dictionary lookups miss unpredictably. Identity is what we actually want anyway -- each
        /// hypothesis instance belongs to exactly one match, so the reference identifies the pair.
        /// </remarks>
        /// </summary>
        private sealed class HypothesisReferenceComparer : IEqualityComparer<SpectralMatchHypothesis>
        {
            public bool Equals(SpectralMatchHypothesis x, SpectralMatchHypothesis y) => ReferenceEquals(x, y);

            public int GetHashCode(SpectralMatchHypothesis obj) => RuntimeHelpers.GetHashCode(obj);
        }

        #endregion

        //These two dictionaries contain the average and standard deviations of hydrophobicitys measured in 1 minute increments accross each raw
        //file separately. An individully measured hydrobophicty calculated for a specific PSM sequence is compared to these values by computing
        //the z-score. That z-score is used as a feature for machine learning.
        //Separate dictionaries are created for peptides with modifications because SSRcalc doesn't really do a good job predicting hyrophobicity

        //The first string in the dictionary is the filename
        //The value of the dictionary is another dictionary that profiles the hydrophobicity behavior.
        //Each key is a retention time rounded to the nearest minute.
        //The value Tuple is the average and standard deviation, respectively, of the predicted hydrophobicities of the observed peptides eluting at that rounded retention time.
        public Dictionary<string, Dictionary<int, Tuple<double, double>>> FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified { get; private set; }
        public Dictionary<string, Dictionary<int, Tuple<double, double>>> FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified { get; private set; }
        public Dictionary<string, Dictionary<int, Tuple<double, double>>> FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE { get; private set; }

        /// <summary>
        /// A dictionary which stores the chimeric ID string in the key and the number of chimeric identifications as the vale
        /// </summary>
        private Dictionary<string, int> chimeraCountDictionary = new Dictionary<string, int>();
        public Dictionary<string, float> FileSpecificMedianFragmentMassErrors { get; private set; }
        public Dictionary<string, CommonParameters> FileSpecificParametersDictionary { get; private set; }
        public int ChargeStateMode { get; private set; }

        public double QValueCutoff { get; }
        public bool UsePeptideLevelQValueForTraining = true;
        public string[] TrainingVariables { get; }
        public string OutputFolder { get; }
        public List<SpectralMatch> AllPsms { get; }
        public string SearchType { get; }
        public IRetentionTimePredictor RetentionTimePredictor { get; }

        /// <summary>
        /// The retention-time predictor the search asked for, when this engine was given none and uses SSRCalc3 in its
        /// place; null when the engine got the predictor it was meant to have. The results text reports it.
        /// </summary>
        private readonly string _replacedRetentionTimePredictor;

        /// <summary>
        /// Each hypothesis's prediction from the round being scored. Written to the hypotheses only after the loop
        /// has decided which round to keep (<see cref="RecordHypothesisPeps"/>), so a rejected round leaves no trace.
        /// </summary>
        private ConcurrentDictionary<SpectralMatch, (List<SpectralMatchHypothesis> Hypotheses, List<double> Predictions)> _roundPredictions;

        /// <summary>
        /// This method is used to compute the PEP values for all PSMs in a dataset. 
        /// </summary>
        /// <param name="psms"></param>
        /// <param name="searchType"></param>
        /// <param name="fileSpecificParameters"></param>
        /// <param name="outputFolder"></param>
        /// <returns></returns>
        public void SetFileSpecificParameters(List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters)
        {
            FileSpecificParametersDictionary = fileSpecificParameters.ToDictionary(p => Path.GetFileName(p.fileName), p => p.fileSpecificParameters);
        }

        public PepAnalysisEngine(List<SpectralMatch> psms, string searchType, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters, string outputFolder, IRetentionTimePredictor? rtPredictor = null)
        {
            // This creates a new list of PSMs, but does not clone the Psms themselves.
            // This allows the PSMs to be modified and the order to be preserved
            AllPsms = psms.OrderByDescending(p => p).ToList();
            TrainingVariables = PsmData.trainingInfos[searchType];
            OutputFolder = outputFolder;
            SearchType = searchType;
            SetFileSpecificParameters(fileSpecificParameters);

            // Predict every distinct peptidoform once, in batches, before anything else needs a retention
            // time. Chronologer serialises its model behind a process-wide lock, so asking it for one
            // peptide at a time -- which is what both consumers below used to do, one of them from a
            // 32-thread Parallel.ForEach -- spends the run queueing rather than predicting. Warming here
            // leaves every later call a dictionary lookup.
            IRetentionTimePredictor basePredictor = rtPredictor ?? new SSRCalc3RetentionTimePredictor();
            _replacedRetentionTimePredictor = rtPredictor == null ? fileSpecificParameters.First().fileSpecificParameters.RTPredictorName : null;
            RetentionTimePredictor = TrainingVariables.Contains("HydrophobicityZScore")
                ? PrewarmedRetentionTimePredictor.Warm(basePredictor, PeptidesToPredict(psms), MaxThreadsForWarming(fileSpecificParameters))
                : basePredictor;

            BuildFileSpecificDictionaries(psms, TrainingVariables);
            double minQ = searchType == "top-down" ? 0.025 : 0.005; // Less stringent FDR cut-off for top-down
            QValueCutoff = Math.Max(fileSpecificParameters.Select(t => t.fileSpecificParameters.QValueCutoffForPepCalculation).Min(), minQ);
            // If we have more than 100 peptides, we will train on the peptide level. Otherwise, we will train on the PSM level
            UsePeptideLevelQValueForTraining = psms.Select(psm => psm.FullSequence).Distinct().Count(seq => seq.IsNotNullOrEmpty()) >= 100;
            SelectNextRoundPositives = (matches, pep) => SelectPositives(matches, pep, QValueCutoff);
            CountAcceptedTargets = matches => CountAcceptedPeptides(matches, AcceptanceQValueCutoff);
        }

        /// <summary>
        /// Every peptidoform a retention time will be wanted for. Both consumers guard on
        /// <see cref="PeptideWithSetModifications"/> before predicting, so warming anything else would
        /// populate entries that are never read.
        /// </summary>
        /// <remarks>
        /// A CZE file's PSMs are scored on electrophoretic mobility, not retention time, so the only ones the
        /// predictor sees are the q &lt;= 0.01 targets that <see cref="ComputeRetentionTimeEquivalentValues"/>
        /// puts in the reference distribution. Warming the rest would be inference nothing reads.
        /// </remarks>
        private IEnumerable<IRetentionPredictable> PeptidesToPredict(IEnumerable<SpectralMatch> psms)
        {
            foreach (SpectralMatch psm in psms ?? Enumerable.Empty<SpectralMatch>())
            {
                bool fileIsCze = psm.FullFilePath != null
                    && FileSpecificParametersDictionary.TryGetValue(Path.GetFileName(psm.FullFilePath), out CommonParameters fileParams)
                    && fileParams.SeparationType == "CZE";
                if (fileIsCze && (psm.IsDecoy || psm.FdrInfo.QValue > 0.01))
                {
                    continue;
                }

                foreach (SpectralMatchHypothesis match in psm.BestMatchingBioPolymersWithSetMods)
                {
                    if (match.SpecificBioPolymer is PeptideWithSetModifications peptide)
                    {
                        yield return peptide;
                    }
                }
            }
        }

        /// <summary>
        /// Only parallelises the batched predictor's CPU-side encode phase; inference is serialised under
        /// the model lock regardless. Falls back to 1 when no file-specific parameters were supplied.
        /// </summary>
        private static int MaxThreadsForWarming(
            List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters)
        {
            int configured = fileSpecificParameters?
                .Select(p => p.fileSpecificParameters?.MaxThreadsToUsePerFile ?? 1)
                .DefaultIfEmpty(1)
                .Max() ?? 1;
            return Math.Max(1, configured);
        }

        public string ComputePEPValuesForAllPSMs()
        {
            List<SpectralMatchGroup> peptideGroups = UsePeptideLevelQValueForTraining
                ? SpectralMatchGroup.GroupByBaseSequence(AllPsms)
                : SpectralMatchGroup.GroupByIndividualPsm(AllPsms);

            if (UsePeptideLevelQValueForTraining && (peptideGroups.Count(g => g.BestMatch.IsDecoy) < 4 || peptideGroups.Count(g => !g.BestMatch.IsDecoy) < 4))
            {
                // If we don't have enough peptides to train at the peptide level, we will train at the PSM level
                peptideGroups = SpectralMatchGroup.GroupByIndividualPsm(AllPsms);
                UsePeptideLevelQValueForTraining = false;
            }

            int numGroups = 4;
            List<int>[] peptideGroupIndices = GetPeptideGroupIndices(peptideGroups, numGroups);
            int maxThreads = FileSpecificParametersDictionary.Values.FirstOrDefault().MaxThreadsToUsePerFile;
            // Clamped here rather than trusted from the caller, so no caller can exceed the cap.
            int maxRounds = Math.Clamp(MaxTrainingRounds, 1, IterativeTrainingRoundCap);
            // Iteration relabels each fold from its own model's scores, which keeps held-out data out of the labels
            // only if every match to a sequence sits in one fold. At PSM level (fewer than 100 peptides, or too few
            // target or decoy peptides) the folds split matches, not sequences, so one sequence can sit on both sides.
            // Train once there, as before iteration existed, and say so in the results.
            bool iterationSkippedAtPsmLevel = maxRounds > 1 && !UsePeptideLevelQValueForTraining;
            if (iterationSkippedAtPsmLevel)
            {
                maxRounds = 1;
            }
            // With iteration off, neither the progress file nor the round lines in the results block exist, so the
            // output is the train-once engine's.
            bool iterating = maxRounds > 1;
            void Progress(string line)
            {
                if (iterating)
                {
                    WriteRoundProgress(line);
                }
            }

            // Timings go to pep_training_rounds.txt, never to the results block (see below).
            Progress($"=== PEP {DateTime.Now:yyyy-MM-dd HH:mm:ss}  search type {SearchType}, " +
                $"digestion {string.Join("+", AllPsms.Select(p => p.DigestionParams?.DigestionAgent?.Name).Distinct())}, " +
                $"{AllPsms.Count} matches, {peptideGroups.Count} training groups " +
                $"({(UsePeptideLevelQValueForTraining ? "peptide" : "PSM")} level), max rounds {maxRounds} ===");
            var roundClock = System.Diagnostics.Stopwatch.StartNew();

            // Round 0's labels come from the search-score q-value. They depend on no model and no fold, so the
            // four groups are built once, in parallel, before anything trains -- as before iteration existed.
            IEnumerable<PsmData>[] roundZeroData = new IEnumerable<PsmData>[numGroups];
            bool allGroupsHavePositiveAndNegativeTrainingExamples = true;
            Parallel.ForEach(
                Enumerable.Range(0, numGroups),
                new ParallelOptions { MaxDegreeOfParallelism = maxThreads },
                group =>
                {
                    roundZeroData[group] = CreatePsmData(SearchType, peptideGroups, peptideGroupIndices[group]);
                    if (!HasPositiveAndNegativeExamples(roundZeroData[group]))
                    {
                        allGroupsHavePositiveAndNegativeTrainingExamples = false;
                    }
                });
            // Checked for every group, before any fold trains or scores, so a failure leaves no PEP half-assigned.
            // It also guarantees that each held-out fold, which is evaluated against these same labels, has both classes.
            if (!allGroupsHavePositiveAndNegativeTrainingExamples)
            {
                TrainingFailed = true;
                return "Posterior error probability analysis failed. This can occur for small data sets when some sample groups are missing positive or negative training examples." +
                    $" Training q-value cutoff {QValueCutoff} ({(UsePeptideLevelQValueForTraining ? "peptide" : "PSM")} level); positives/negatives per group: " +
                    string.Join(", ", roundZeroData.Select(g => $"{g.Count(p => p.Label)}/{g.Count(p => !p.Label)}")) +
                    $"; targets with peptide q <= cutoff {AllPsms.Count(p => !p.IsDecoy && p.PeptideFdrInfo?.QValue <= QValueCutoff)}" +
                    $", with PSM q <= cutoff {AllPsms.Count(p => !p.IsDecoy && p.PsmFdrInfo?.QValue <= QValueCutoff)}" +
                    $", min target peptide q {AllPsms.Where(p => !p.IsDecoy).Select(p => p.PeptideFdrInfo?.QValue ?? 9).DefaultIfEmpty(9).Min()}";
            }
            Progress($"round 0 features built  ({roundClock.Elapsed.TotalSeconds:F1} s)");
            roundClock.Restart();

            MLContext mlContext = new MLContext(seed: _randomSeed);
            TransformerChain<BinaryPredictionTransformer<Microsoft.ML.Calibrators.CalibratedModelParametersBase<Microsoft.ML.Trainers.FastTree.FastTreeBinaryModelParameters, Microsoft.ML.Calibrators.PlattCalibrator>>>[] trainedModels = new TransformerChain<BinaryPredictionTransformer<Microsoft.ML.Calibrators.CalibratedModelParametersBase<Microsoft.ML.Trainers.FastTree.FastTreeBinaryModelParameters, Microsoft.ML.Calibrators.PlattCalibrator>>>[numGroups];

            int trainingExampleCount = roundZeroData.Sum(g => g.Count());
            var treeOptions = GetTreeOptions(SearchType, trainingExampleCount, _randomSeed);
            Progress($"{trainingExampleCount} training examples: {treeOptions.NumberOfTrees} trees, {treeOptions.NumberOfLeaves} leaves");
            var trainer = mlContext.BinaryClassification.Trainers.FastTree(treeOptions);
            var pipeline = mlContext.Transforms.Concatenate("Features", TrainingVariables)
                .Append(trainer);

            // What each fold's model trains on: the three groups it does not score.
            var trainingGroupIndices = new List<int>[numGroups];
            var trainingData = new List<PsmData>[numGroups];
            for (int fold = 0; fold < numGroups; fold++)
            {
                trainingGroupIndices[fold] = Enumerable.Range(0, numGroups).Where(g => g != fold)
                    .SelectMany(g => peptideGroupIndices[g]).ToList();
                //concat doesn't work in a loop, therefore I had to hard code the concat to group 3 out of 4 lists. if the const int numGroups value is changed, then the concat has to be changed accordingly.
                var others = Enumerable.Range(0, numGroups).Where(g => g != fold).ToList();
                trainingData[fold] = roundZeroData[others[0]].Concat(roundZeroData[others[1]].Concat(roundZeroData[others[2]])).ToList();
            }

            List<CalibratedBinaryClassificationMetrics> allMetrics = new List<CalibratedBinaryClassificationMetrics>();
            int positiveTrainingCount = roundZeroData.SelectMany(p => p).Count(p => p.Label);
            int negativeTrainingcount = roundZeroData.SelectMany(p => p).Count(p => !p.Label);
            int roundsRun = 0;
            var roundLog = new StringBuilder();
            int previousAccepted = 0;
            // Snapshot so a round that makes things worse can be undone. One double per PSM.
            double[] bestPepSnapshot = null;
            // The predictions of the round whose PEPs are kept; written to the hypotheses after the loop.
            ConcurrentDictionary<SpectralMatch, (List<SpectralMatchHypothesis> Hypotheses, List<double> Predictions)> keptRoundPredictions = null;

            for (int round = 0; round < maxRounds; round++)
            {
                // A cancelled run starts no further round, as Compute_PSM_PEP stops scoring.
                if (round > 0 && GlobalVariables.StopLoops)
                {
                    break;
                }

                if (round > 0)
                {
                    // FOLD-LOCAL, MODEL-LOCAL LABELS. Each fold's next positives come from ITS OWN previous
                    // model's scores on ITS OWN training folds, as in mokapot's brew(). No model that saw a
                    // fold's held-out data takes part in that fold's labels, and no held-out score is read.
                    // All four label sets are derived before any model is refitted or any PEP overwritten,
                    // so the result does not depend on the order the folds run in.
                    bool foldStarved = false;
                    var nextTrainingData = new List<PsmData>[numGroups];
                    for (int fold = 0; fold < numGroups && !foldStarved; fold++)
                    {
                        var trainingMatches = trainingGroupIndices[fold]
                            .SelectMany(i => peptideGroups[i].GetBestMatches())
                            .Where(m => m != null)
                            .ToList();
                        double[] ownPep = PredictPep(mlContext, trainedModels[fold], trainingMatches, maxThreads);
                        HashSet<SpectralMatch> positives = SelectNextRoundPositives(trainingMatches, ownPep);
                        nextTrainingData[fold] = CreatePsmData(SearchType, peptideGroups, trainingGroupIndices[fold], positives.Contains);
                        foldStarved = !HasPositiveAndNegativeExamples(nextTrainingData[fold]);
                    }

                    if (foldStarved)
                    {
                        // Nothing has been refitted or rescored this round, so the previous round's PEPs stand.
                        Progress($"round {round}: a fold has no positive or no negative examples; keeping round {round - 1}");
                        break;
                    }

                    trainingData = nextTrainingData;
                }

                _roundPredictions = new();
                var roundMetrics = new List<CalibratedBinaryClassificationMetrics>();
                for (int fold = 0; fold < numGroups; fold++)
                {
                    trainedModels[fold] = pipeline.Fit(mlContext.Data.LoadFromEnumerable(trainingData[fold]));

                    // Evaluated against the round-0 labels in every round: a fixed yardstick, the one master used,
                    // and one that the all-groups check above guarantees has both classes.
                    var myPredictions = trainedModels[fold].Transform(mlContext.Data.LoadFromEnumerable(roundZeroData[fold]));
                    roundMetrics.Add(mlContext.BinaryClassification.Evaluate(data: myPredictions, labelColumnName: "Label", scoreColumnName: "Score"));

                    //model is trained on peptides but here we can use that to compute PEP for all PSMs
                    Compute_PSM_PEP(peptideGroups, peptideGroupIndices[fold], mlContext, trainedModels[fold], SearchType, OutputFolder);
                }

                // Only after every fold of this round has scored. REPORTING and the stopping decision only --
                // never labels. With iteration off the verdict after round 0 is KeepAndStop whatever the count.
                int accepted = iterating ? CountAcceptedTargets(AllPsms) : 0;
                var verdict = JudgeRound(round, accepted, previousAccepted, TrainingImprovementTolerance, maxRounds);
                Progress($"round {round}: accepted {accepted}  {verdict}  ({roundClock.Elapsed.TotalSeconds:F1} s)");
                roundClock.Restart();

                if (verdict == RoundVerdict.RevertAndStop)
                {
                    // No better than the round before. Keep the better one -- an unguarded loop can make a
                    // search worse and nothing downstream would notice.
                    RestorePepValues(bestPepSnapshot);
                    break;
                }

                if (maxRounds > 1)
                {
                    bestPepSnapshot = SnapshotPepValues();
                }
                allMetrics = roundMetrics;
                keptRoundPredictions = _roundPredictions;
                if (round > 0)
                {
                    // Averaged over the folds: each peptide appears in the training set of 3 of the 4 models.
                    positiveTrainingCount = trainingData.Sum(d => d.Count(p => p.Label)) / (numGroups - 1);
                    negativeTrainingcount = trainingData.Sum(d => d.Count(p => !p.Label)) / (numGroups - 1);
                }
                roundsRun = round + 1;
                previousAccepted = accepted;
                // NO TIMINGS in the results block. It is compared for byte equality across two runs of
                // the same data by PepAnalysisEngineHasReproducibleOutput, and a wall clock is not
                // reproducible. Timings go to pep_training_rounds.txt, which nothing asserts on.
                roundLog.AppendLine($"*         round {round}:  accepted {accepted}");

                if (verdict == RoundVerdict.KeepAndStop)
                {
                    break;
                }
            }

            Progress($"done: {roundsRun} round(s) kept; feature cache holds {_featureCache.Count} vectors");

            RecordHypothesisPeps(keptRoundPredictions);

            string output = iterating
                ? AggregateMetricsForOutput(allMetrics, positiveTrainingCount, negativeTrainingcount, QValueCutoff,
                    roundsRun, previousAccepted, roundLog.ToString())
                : AggregateMetricsForOutput(allMetrics, positiveTrainingCount, negativeTrainingcount, QValueCutoff);

            if (iterationSkippedAtPsmLevel)
            {
                output += Environment.NewLine
                          + "Iterative PEP training was not run: too few peptides to train at peptide level, and PSM-level "
                          + "folds can split one sequence between training and held-out data. PEP was trained once.";
            }

            // Surface which retention-time model PEP used, and how many distinct peptidoforms it was asked about.
            // Without the count the batching is invisible in the log and a regression -- someone reintroducing a
            // per-peptide call -- would show up only as the run getting slower again.
            if (RetentionTimePredictor is PrewarmedRetentionTimePredictor prewarmed)
            {
                output += Environment.NewLine
                          + "Retention times predicted by " + prewarmed.PredictorName + " for " + prewarmed.WarmedSequenceCount
                          + " distinct peptidoforms, in batches, and " + prewarmed.MissCount + " one at a time";
                // The warning raised when a predictor cannot be loaded goes to the console once per process. This says
                // it in the results of every search it affected.
                if (_replacedRetentionTimePredictor != null)
                {
                    output += Environment.NewLine
                              + "Warning: the retention-time predictor this search asked for, " + _replacedRetentionTimePredictor
                              + ", could not be used. PEP used " + prewarmed.PredictorName + " instead and may be less accurate.";
                }
                if (prewarmed.FailedChunkCount > 0)
                {
                    output += Environment.NewLine
                              + "Warning: " + prewarmed.FailedChunkCount
                              + " batch(es) of retention-time predictions failed and were predicted one at a time instead ("
                              + prewarmed.FirstChunkFailure + ")";
                }
            }

            return output;
        }

        /// <summary>
        /// What to do after a training round has scored every fold.
        /// </summary>
        internal enum RoundVerdict
        {
            /// <summary>Keep this round and train another.</summary>
            Continue,
            /// <summary>Keep this round and stop: the cap is reached or the gain fell below the tolerance.</summary>
            KeepAndStop,
            /// <summary>This round accepted no more than the last one. Restore the last one and stop.</summary>
            RevertAndStop
        }

        /// <summary>
        /// The stopping rule, as a pure function so that every branch can be tested without training a model.
        /// A round is kept only if it accepts MORE targets than the round before, and the loop continues only
        /// while the relative gain is at least <paramref name="tolerance"/> and the cap allows another round.
        /// </summary>
        internal static RoundVerdict JudgeRound(int round, int accepted, int previousAccepted, double tolerance, int maxRounds)
        {
            if (round > 0 && accepted <= previousAccepted)
            {
                return RoundVerdict.RevertAndStop;
            }

            if (round + 1 >= maxRounds)
            {
                return RoundVerdict.KeepAndStop;
            }

            double improvement = round == 0 || previousAccepted == 0
                ? double.PositiveInfinity
                : (accepted - previousAccepted) / (double)previousAccepted;
            return improvement < tolerance ? RoundVerdict.KeepAndStop : RoundVerdict.Continue;
        }

        private static bool HasPositiveAndNegativeExamples(IEnumerable<PsmData> data)
        {
            return data.Any(p => p.Label) && data.Any(p => !p.Label);
        }

        /// <summary>
        /// Sets the following static properties: ChargeStateMode, FileSpecificMedianFragmentMassErrors, FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified, FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified, and FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE
        /// </summary>
        /// <param name="trainingData"> The PSMs that will be used for training </param>
        /// <param name="trainingVariables"> An array of training variables from PsmData.trainingInfos dictionary </param>
        public void BuildFileSpecificDictionaries(List<SpectralMatch> trainingData, string[] trainingVariables)
        {
            FileSpecificMedianFragmentMassErrors = GetFileSpecificMedianFragmentMassError(trainingData);
            ChargeStateMode = GetChargeStateMode(trainingData);

            if (trainingVariables.Contains("HydrophobicityZScore"))
            {
                FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified = ComputeRetentionTimeEquivalentValues(trainingData, false, RetentionTimePredictor);
                FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified = ComputeRetentionTimeEquivalentValues(trainingData, true, RetentionTimePredictor);
                FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE = ComputeMobilityValues(trainingData);
            }
            if (trainingVariables.Contains("ChimeraCount"))
            {
                chimeraCountDictionary = trainingData.GroupBy(p => p.ChimeraIdString).ToDictionary(g => g.Key, g => g.Count());
            }
        }

        /// <summary>
        /// Appends one line of per-round progress to <c>pep_training_rounds.txt</c> in the output
        /// folder, flushed immediately so it can be watched while the engine is still running.
        /// Best-effort: progress reporting must never take a search down.
        /// </summary>
        private void WriteRoundProgress(string line)
        {
            if (string.IsNullOrEmpty(OutputFolder))
            {
                return;
            }

            try
            {
                File.AppendAllText(Path.Combine(OutputFolder, "pep_training_rounds.txt"),
                    $"{DateTime.Now:HH:mm:ss}  {line}{Environment.NewLine}");
            }
            catch (IOException)
            {
                // A locked or unwritable output folder is not a reason to fail the analysis.
            }
            catch (UnauthorizedAccessException)
            {
            }
        }

        /// <summary>
        /// Captures the PEP currently assigned to every match, so a round that turns out to be worse
        /// than its predecessor can be undone. One double per PSM.
        /// </summary>
        private double[] SnapshotPepValues()
        {
            var snapshot = new double[AllPsms.Count];
            for (int i = 0; i < AllPsms.Count; i++)
            {
                snapshot[i] = AllPsms[i].PsmFdrInfo.PEP;
            }

            return snapshot;
        }

        private void RestorePepValues(double[] snapshot)
        {
            if (snapshot == null)
            {
                return;
            }

            for (int i = 0; i < AllPsms.Count && i < snapshot.Length; i++)
            {
                AllPsms[i].PsmFdrInfo.PEP = snapshot[i];
                AllPsms[i].PeptideFdrInfo.PEP = snapshot[i];
            }
        }

        /// <summary>
        /// Writes each hypothesis's PEP from the round whose PEPs were kept, for
        /// <see cref="SpectrumMatch.DisambiguationEngine"/> to judge after FDR. Taken from the kept round, not the
        /// last round scored: <see cref="RestorePepValues"/> restores only the match-level PEP. The best hypothesis's
        /// PEP equals the match's, because the match's is 1 minus the highest prediction.
        /// </summary>
        private static void RecordHypothesisPeps(
            ConcurrentDictionary<SpectralMatch, (List<SpectralMatchHypothesis> Hypotheses, List<double> Predictions)> keptRoundPredictions)
        {
            if (keptRoundPredictions == null)
            {
                return;
            }

            foreach (var (_, (hypotheses, predictions)) in keptRoundPredictions)
            {
                for (int i = 0; i < hypotheses.Count; i++)
                {
                    hypotheses[i].PEP = 1 - predictions[i];
                }
            }
        }

        /// <summary>
        /// Round 0's rule for a positive training example: the SEARCH-SCORE q-value, which is all this
        /// engine used before iteration existed. Later rounds use <see cref="SelectPositives"/> instead.
        /// </summary>
        private bool IsPositiveBySearchScore(SpectralMatch psm)
        {
            return psm.GetFdrInfo(UsePeptideLevelQValueForTraining).QValue <= QValueCutoff;
        }

        /// <summary>
        /// PEP (1 - the best hypothesis's predicted probability) of each match under the given model, written
        /// to an array and NOT to the match. Used to relabel a model's own training folds, which must never
        /// disturb the PEPs other folds have assigned.
        /// </summary>
        private double[] PredictPep(MLContext mLContext,
            TransformerChain<BinaryPredictionTransformer<Microsoft.ML.Calibrators.CalibratedModelParametersBase<Microsoft.ML.Trainers.FastTree.FastTreeBinaryModelParameters, Microsoft.ML.Calibrators.PlattCalibrator>>> trainedModel,
            List<SpectralMatch> matches, int maxThreads)
        {
            var pep = new double[matches.Count];
            var predictionEnginePerThread =
                new ThreadLocal<PredictionEngine<PsmData, TruePositivePrediction>>(
                    () => mLContext.Model.CreatePredictionEngine<PsmData, TruePositivePrediction>(trainedModel),
                    trackAllValues: true);
            try
            {
                Parallel.ForEach(Partitioner.Create(0, matches.Count),
                    new ParallelOptions { MaxDegreeOfParallelism = maxThreads },
                    range =>
                    {
                        // Stop loop if canceled
                        if (GlobalVariables.StopLoops) { return; }

                        var threadPredictionEngine = predictionEnginePerThread.Value;
                        for (int i = range.Item1; i < range.Item2; i++)
                        {
                            double best = double.MinValue;
                            foreach (SpectralMatchHypothesis hypothesis in matches[i].BestMatchingBioPolymersWithSetMods)
                            {
                                best = Math.Max(best, threadPredictionEngine.Predict(GetFeatures(SearchType, matches[i], hypothesis)).Probability);
                            }
                            pep[i] = 1 - best;
                        }
                    });
            }
            finally
            {
                foreach (var engine in predictionEnginePerThread.Values)
                {
                    engine?.Dispose();
                }

                predictionEnginePerThread.Dispose();
            }

            return pep;
        }

        /// <summary>
        /// The next round's positive training examples: walk the matches in order of the model's own PEP,
        /// accumulate a target-decoy q-value, and take every target ranked at or above the last target
        /// whose q-value is within <paramref name="qValueCutoff"/>.
        /// <remarks>
        /// The cut is by RANK, not by PEP value. A threshold (PEP &lt;= t) would also admit every target
        /// tied at t, including tied targets the sweep had ordered past the point where q crosses the cutoff;
        /// ties are common where the calibrated output saturates near 0. Within a tie the order is the
        /// default SpectralMatch comparer's, as in <see cref="FdrAnalysisEngine"/>.
        ///
        /// The population is GetBestMatches(), one per full sequence: the unit the model is trained on.
        /// SpectralMatchGroup.BestMatch (one per BASE sequence) would silently drop every modified variant.
        /// </remarks>
        /// </summary>
        internal static HashSet<SpectralMatch> SelectPositives(List<SpectralMatch> matches, double[] pep, double qValueCutoff)
        {
            int[] order = Enumerable.Range(0, matches.Count)
                .OrderBy(i => pep[i])
                .ThenByDescending(i => matches[i])
                .ToArray();

            // The q-value FdrAnalysisEngine.QValueInverted gives round 0's labels, so every round labels on the
            // same FDR definition: fractional target and decoy counts per hypothesis, (decoys + 1) / targets,
            // swept forward and then minimised from the bottom up so that q is monotone in rank.
            var q = new double[order.Length];
            double cumulativeTarget = 0;
            double cumulativeDecoy = 0;
            for (int r = 0; r < order.Length; r++)
            {
                var hypotheses = matches[order[r]].BestMatchingBioPolymersWithSetMods;
                double totalHits = hypotheses.Count();
                double targetHits = hypotheses.Count(h => !h.IsDecoy);
                cumulativeTarget += targetHits / totalHits;
                cumulativeDecoy += (totalHits - targetHits) / totalHits;

                q[r] = (cumulativeDecoy + 1) / Math.Max(cumulativeTarget, 1);
            }

            double best = double.PositiveInfinity;
            for (int r = order.Length - 1; r >= 0; r--)
            {
                best = Math.Min(best, q[r]);
                q[r] = best;
            }

            int lastRank = -1;
            for (int r = 0; r < order.Length; r++)
            {
                if (!matches[order[r]].IsDecoy && q[r] <= qValueCutoff)
                {
                    lastRank = r;
                }
            }

            var positives = new HashSet<SpectralMatch>(ReferenceEqualityComparer.Instance);
            for (int r = 0; r <= lastRank; r++)
            {
                if (!matches[order[r]].IsDecoy)
                {
                    positives.Add(matches[order[r]]);
                }
            }

            return positives;
        }

        /// <summary>
        /// Target peptides whose peptide-level PEP q-value is below <paramref name="qValueCutoff"/>, computed
        /// the way <see cref="FdrAnalysisEngine"/> computes the reported one: the best-scoring match per full
        /// sequence, the one PEP trains on, ranked by its PEP, fractional target and decoy counts per hypothesis
        /// as in CalculateQValue, and q = min over the tail of (decoys + 1) / targets as in PepQValueInverted.
        /// Reads the matches' current PEP. For reporting and the stopping decision only -- never labels.
        /// <remarks>
        /// Not written through CalculateQValue itself because that method stores its counts on the matches,
        /// and FdrAnalysisEngine leaves some of those fields untouched after PEP, so writing them here
        /// would change output.
        /// </remarks>
        /// </summary>
        internal static int CountAcceptedPeptides(IEnumerable<SpectralMatch> psms, double qValueCutoff)
        {
            var peptides = psms
                .Where(p => p != null)
                .CollapseToPeptides(filterAtPeptideLevel: true)
                .OrderBy(p => p.FdrInfo.PEP)
                .ThenByDescending(p => p)
                .ToList();

            var q = new double[peptides.Count];
            double cumulativeTarget = 0;
            double cumulativeDecoy = 0;
            for (int i = 0; i < peptides.Count; i++)
            {
                double totalHits = peptides[i].BestMatchingBioPolymersWithSetMods.Count();
                double targetHits = peptides[i].BestMatchingBioPolymersWithSetMods.Count(h => !h.IsDecoy);
                cumulativeTarget += targetHits / totalHits;
                cumulativeDecoy += (totalHits - targetHits) / totalHits;
                q[i] = (cumulativeDecoy + 1) / cumulativeTarget;
            }

            int accepted = 0;
            double best = double.PositiveInfinity;
            for (int i = peptides.Count - 1; i >= 0; i--)
            {
                best = Math.Min(best, q[i]);
                if (!peptides[i].IsDecoy && best < qValueCutoff)
                {
                    accepted++;
                }
            }

            return accepted;
        }

        public static List<int>[] GetPeptideGroupIndices(List<SpectralMatchGroup> peptides, int numGroups)
        {
            List<int>[] groupsOfIndices = new List<int>[numGroups];

            List<int> targetIndices = new List<int>();
            List<int> decoyIndices = new List<int>();
            for (int i = 0; i < peptides.Count; i++)
            {
                if (peptides[i].BestMatch.IsDecoy)
                {
                    decoyIndices.Add(i);
                }
                else
                {
                    targetIndices.Add(i);
                }
            }

            var targetIndexGroups = DivideListIntoGroups(targetIndices, numGroups);
            var decoyIndexGroups = DivideListIntoGroups(decoyIndices, numGroups);

            for (int i = 0; i < numGroups; i++)
            {
                groupsOfIndices[i] = targetIndexGroups[i].Concat(decoyIndexGroups[i]).ToList();
            }

            return groupsOfIndices;
        }

        /// <summary>
        /// This takes in a list of ints, and partitions them into numGroups partitions,
        /// e.g., partition 1 = [0, 4, 8...], partition 2 = [1, 5, 9...], etc.
        /// </summary>
        /// <returns>A list containing numGroups partitions (lists of ints) </returns>
        static List<List<int>> DivideListIntoGroups(List<int> list, int numGroups)
        {
            var groups = new List<List<int>>();
            for (int i = 0; i < numGroups; i++)
            {
                groups.Add(new List<int>());
            }

            int mainIndex = 0;
            while (mainIndex < list.Count)
            {
                int subIndex = 0;
                while (subIndex < numGroups && mainIndex < list.Count)
                {
                    groups[subIndex].Add(list[mainIndex]);

                    subIndex++;
                    mainIndex++;
                }
            }

            return groups;
        }


        /// <summary>
        /// Training data for the given groups, labelled by the search-score q-value (round 0's rule).
        /// </summary>
        public IEnumerable<PsmData> CreatePsmData(string searchType,
            List<SpectralMatchGroup> peptideGroups, List<int> peptideGroupIndices)
        {
            return CreatePsmData(searchType, peptideGroups, peptideGroupIndices, IsPositiveBySearchScore);
        }

        /// <summary>
        /// Training data for the given groups. Decoys are negatives; a target is a positive when
        /// <paramref name="isPositive"/> says so and is left out otherwise. The rule is a parameter, not
        /// engine state, so the labels a caller gets never depend on what ran before.
        /// </summary>
        private List<PsmData> CreatePsmData(string searchType,
            List<SpectralMatchGroup> peptideGroups, List<int> peptideGroupIndices, Func<SpectralMatch, bool> isPositive)
        {
            List<PsmData> psmDataList = new List<PsmData>();

            for (int i = 0; i < peptideGroupIndices.Count; i++)
            {
                int modCount = 0;
                foreach (var psm in peptideGroups[peptideGroupIndices[i]].GetBestMatches().Where(psm => psm != null))
                {
                    PsmData newPsmData = new PsmData();
                    if (searchType == "crosslink" && ((CrosslinkSpectralMatch)psm)?.BetaPeptide != null)
                    {
                        CrosslinkSpectralMatch csm = (CrosslinkSpectralMatch)psm;

                        bool label;
                        if (csm.IsDecoy || csm.BetaPeptide.IsDecoy)
                        {
                            label = false;
                            newPsmData = CreateCachedPsmDataEntry(searchType, csm, csm.BestMatchingBioPolymersWithSetMods.First(), label);
                        }
                        else if (!csm.IsDecoy && !csm.BetaPeptide.IsDecoy && isPositive(csm))
                        {
                            label = true;
                            newPsmData = CreateCachedPsmDataEntry(searchType, csm, csm.BestMatchingBioPolymersWithSetMods.First(), label);
                        }
                        else
                        {
                            continue;
                        }
                        psmDataList.Add(newPsmData);
                    }
                    else
                    {
                        double bmp = 0;
                        foreach (SpectralMatchHypothesis bestMatch in psm.BestMatchingBioPolymersWithSetMods)
                        {
                            bool label;
                            double bmpc = psm.BestMatchingBioPolymersWithSetMods.Count();
                            if (bestMatch.SpecificBioPolymer.Parent.IsDecoy)
                            {
                                label = false;
                                newPsmData = CreateCachedPsmDataEntry(searchType, psm, bestMatch, label);
                            }
                            else if (!bestMatch.SpecificBioPolymer.Parent.IsDecoy
                                && isPositive(psm))
                            {
                                label = true;
                                newPsmData = CreateCachedPsmDataEntry(searchType, psm, bestMatch, label);
                            }
                            else
                            {
                                continue;
                            }
                            psmDataList.Add(newPsmData);

                            bmp += 1.0;
                        }
                    }
                    modCount++;
                }
            }

            return psmDataList;
        }

        public static string AggregateMetricsForOutput(List<CalibratedBinaryClassificationMetrics> allMetrics,
            int positiveTrainingCount, int negativeTrainingCount, double qValueCutoff,
            int trainingRounds = 1, int acceptedTargets = 0, string roundLog = null)

        {
            List<double> accuracy = allMetrics.Select(m => m.Accuracy).ToList();
            List<double> areaUnderRocCurve = allMetrics.Select(m => m.AreaUnderRocCurve).ToList();
            List<double> areaUnderPrecisionRecallCurve = allMetrics.Select(m => m.AreaUnderPrecisionRecallCurve).ToList();
            List<double> F1Score = allMetrics.Select(m => m.F1Score).ToList();
            List<double> logLoss = allMetrics.Select(m => m.LogLoss).ToList();
            List<double> logLossReduction = allMetrics.Select(m => m.LogLossReduction).ToList();
            List<double> positivePrecision = allMetrics.Select(m => m.PositivePrecision).ToList();
            List<double> positiveRecall = allMetrics.Select(m => m.PositiveRecall).ToList();
            List<double> negativePrecision = allMetrics.Select(m => m.NegativePrecision).ToList();
            List<double> negativeRecall = allMetrics.Select(m => m.NegativeRecall).ToList();

            // log-loss can stochastically take on a value of infinity.
            // correspondingly, log-loss reduction can be negative infinity.
            // when this happens for one or more of the metrics, it can lead to uninformative numbers.
            // so, unless they are all infinite, we remove them from the average. If they are all infinite, we report that.

            logLoss.RemoveAll(x => x == Double.PositiveInfinity);
            logLossReduction.RemoveAll(x => x == Double.NegativeInfinity);

            double logLossAverage = Double.PositiveInfinity;
            double logLossReductionAverage = Double.NegativeInfinity;

            if ((logLoss != null) && (logLoss.Any()))
            {
                logLossAverage = logLoss.Average();
            }

            if ((logLossReduction != null) && (logLossReduction.Any()))
            {
                logLossReductionAverage = logLossReduction.Average();
            }

            StringBuilder s = new StringBuilder();
            s.AppendLine();
            s.AppendLine("************************************************************");
            s.AppendLine("*       Metrics for Determination of PEP Using Binary Classification      ");
            s.AppendLine("*-----------------------------------------------------------");
            s.AppendLine("*       Accuracy:  " + accuracy.Average());
            s.AppendLine("*       Area Under Curve:  " + areaUnderRocCurve.Average());
            s.AppendLine("*       Area under Precision recall Curve:  " + areaUnderPrecisionRecallCurve.Average());
            s.AppendLine("*       F1Score:  " + F1Score.Average());
            s.AppendLine("*       LogLoss:  " + logLossAverage);
            s.AppendLine("*       LogLossReduction:  " + logLossReductionAverage);
            s.AppendLine("*       PositivePrecision:  " + positivePrecision.Average());
            s.AppendLine("*       PositiveRecall:  " + positiveRecall.Average());
            s.AppendLine("*       NegativePrecision:  " + negativePrecision.Average());
            s.AppendLine("*       NegativeRecall:  " + negativeRecall.Average());
            s.AppendLine("*       Q-Value Cutoff for Training Targets:  " + qValueCutoff);
            s.AppendLine("*       Targets Used for Training:  " + positiveTrainingCount);
            s.AppendLine("*       Decoys Used for Training:  " + negativeTrainingCount);
            // Only when iterating, so that a train-once run's block is the one it had before iteration existed.
            if (!string.IsNullOrEmpty(roundLog))
            {
                s.AppendLine("*       Training Rounds Run:  " + trainingRounds);
                s.Append(roundLog);
            }
            if (acceptedTargets > 0)
            {
                s.AppendLine($"*       Target {GlobalVariables.AnalyteType.GetUniqueFormLabel()}s Accepted After Training (stopping count, before disambiguation):  " + acceptedTargets);
            }
            s.AppendLine("************************************************************");
            return s.ToString();
        }

        /// <summary>
        /// Assigns a PEP to every spectral match in the given groups. This method scores; it removes nothing. It records
        /// each hypothesis's prediction so that <see cref="RecordHypothesisPeps"/> can write the kept round's to the
        /// hypotheses after the training loop.
        /// </summary>
        public void Compute_PSM_PEP(List<SpectralMatchGroup> peptideGroups,
            List<int> peptideGroupIndices,
            MLContext mLContext, TransformerChain<BinaryPredictionTransformer<Microsoft.ML.Calibrators.CalibratedModelParametersBase<Microsoft.ML.Trainers.FastTree.FastTreeBinaryModelParameters, Microsoft.ML.Calibrators.PlattCalibrator>>> trainedModel, string searchType, string outputFolder)
        {
            int maxThreads = FileSpecificParametersDictionary.Values.FirstOrDefault().MaxThreadsToUsePerFile;

            var predictionEnginePerThread =
                new ThreadLocal<PredictionEngine<PsmData, TruePositivePrediction>>(
                    () => mLContext.Model.CreatePredictionEngine<PsmData, TruePositivePrediction>(trainedModel),
                    trackAllValues: true);

            try
            {
                Parallel.ForEach(Partitioner.Create(0, peptideGroupIndices.Count),
                    new ParallelOptions { MaxDegreeOfParallelism = maxThreads },
                    (range, loopState) =>
                    {
                        // Stop loop if canceled
                        if (GlobalVariables.StopLoops) { return; }

                        // one prediction engine per thread, because the prediction engine is not thread-safe
                        var threadPredictionEngine = predictionEnginePerThread.Value;

                        List<double> pepValuePredictions = new List<double>();
                        for (int i = range.Item1; i < range.Item2; i++)
                        {
                            foreach (SpectralMatch psm in peptideGroups[peptideGroupIndices[i]])
                            {
                                if (psm != null)
                                {
                                    pepValuePredictions.Clear();

                                    // One prediction per ambiguous match hypothesis. The PSM takes the best of them, and the
                                    // others stay in place for the DisambiguationEngine to judge.
                                    var hypotheses = psm.BestMatchingBioPolymersWithSetMods.ToList();
                                    foreach (SpectralMatchHypothesis bestMatch in hypotheses)
                                    {
                                        PsmData pd = CreateCachedPsmDataEntry(searchType, psm, bestMatch, !bestMatch.IsDecoy);
                                        var pepValuePrediction = threadPredictionEngine.Predict(pd);
                                        pepValuePredictions.Add(pepValuePrediction.Probability);
                                        //A score is available using the variable pepvaluePrediction.Score
                                    }

                                    AssignPep(psm, pepValuePredictions);
                                    _roundPredictions?.TryAdd(psm, (hypotheses, pepValuePredictions.ToList()));
                                }

                            }
                        }
                    });
            }
            finally
            {
                foreach (var engine in predictionEnginePerThread.Values)
                {
                    engine?.Dispose();
                }

                predictionEnginePerThread.Dispose();
            }
        }

        /// <summary>
        /// Sets the PSM's PEP from the best of its hypotheses' predictions.
        /// </summary>
        public static void AssignPep(SpectralMatch psm, List<double> pepValuePredictions)
        {
            psm.PsmFdrInfo.PEP = 1 - pepValuePredictions.Max();
            psm.PeptideFdrInfo.PEP = 1 - pepValuePredictions.Max();
        }

        /// <summary>
        /// The feature vector of one hypothesis, computed afresh on every call, so a caller that changes the match
        /// between calls sees the change. The engine's own training loop uses the cached
        /// <see cref="CreateCachedPsmDataEntry"/> instead.
        /// </summary>
        public PsmData CreateOnePsmDataEntry(string searchType, SpectralMatch psm, SpectralMatchHypothesis tentativeSpectralMatch, bool label)
        {
            psm.PsmData_forPEPandPercolator = ComputeFeatures(searchType, psm, tentativeSpectralMatch).WithLabel(label);
            return psm.PsmData_forPEPandPercolator;
        }

        /// <summary>
        /// <see cref="CreateOnePsmDataEntry"/> from <see cref="_featureCache"/>. Only for the training loop, whose
        /// inputs do not change while it runs (see the cache's remarks).
        /// </summary>
        private PsmData CreateCachedPsmDataEntry(string searchType, SpectralMatch psm, SpectralMatchHypothesis tentativeSpectralMatch, bool label)
        {
            // A COPY, never the cached instance. Training and prediction both come through here,
            // ML.NET enumerates its training set lazily, and handing out one shared object would
            // let prediction mutate a Label inside a training list a later fold is about to fit on.
            psm.PsmData_forPEPandPercolator = GetFeatures(searchType, psm, tentativeSpectralMatch).WithLabel(label);
            return psm.PsmData_forPEPandPercolator;
        }

        /// <summary>
        /// The feature vector of one hypothesis, from <see cref="_featureCache"/>. Only Label changes between
        /// training rounds. Everything else is a pure function of inputs that are fixed for the lifetime of
        /// this engine, and computing it is dominated by retention-time prediction. The returned instance is
        /// the cached one: read it, never modify it. Its Label is meaningless.
        /// </summary>
        private PsmData GetFeatures(string searchType, SpectralMatch psm, SpectralMatchHypothesis tentativeSpectralMatch)
        {
            return _featureCache.GetOrAdd(tentativeSpectralMatch, _ => ComputeFeatures(searchType, psm, tentativeSpectralMatch));
        }

        private PsmData ComputeFeatures(string searchType, SpectralMatch psm, SpectralMatchHypothesis tentativeSpectralMatch)
        {
            double normalizationFactor = tentativeSpectralMatch.SpecificBioPolymer.BaseSequence.Length;
            float totalMatchingFragmentCount = 0;
            float internalMatchingFragmentCount = 0;
            float intensity = 0;
            float chargeDifference = 0;
            float deltaScore = 0;
            int notch = 0;
            float ambiguity = 0;
            float modCount = 0;
            float absoluteFragmentMassError = 0;
            float spectralAngle = 0;
            float hasSpectralAngle = 0;
            float chimeraCount = 0;
            float peaksInPrecursorEnvelope = 0;
            float mostAbundantPrecursorPeakIntensity = 0;
            float fractionalIntensity = 0;

            float missedCleavages = 0;
            float charge = Math.Abs(psm.ScanPrecursorCharge);
            float notchlessAbsoluteDeltaMass = 0;
            float longestSeq = 0;
            float complementaryIonCount = 0;
            float hydrophobicityZscore = float.NaN;
            float hasHydrophobicity = 0;
            bool isVariantPeptide = false;

            //crosslink specific features
            float alphaIntensity = 0;
            float betaIntensity = 0;
            float longestFragmentIonSeries_Alpha = 0;
            float longestFragmentIonSeries_Beta = 0;
            float isDeadEnd = 0;
            float isLoop = 0;
            float isInter = 0;
            float isIntra = 0;

            double multiplier = 10;
            if (searchType != "crosslink")
            {
                if (searchType == "top-down")
                {
                    normalizationFactor = 1.0;
                }
                // count only terminal fragment ions
                totalMatchingFragmentCount = (float)(Math.Round(tentativeSpectralMatch.MatchedIons.Count(p => p.NeutralTheoreticalProduct.SecondaryProductType == null) / normalizationFactor * multiplier, 0));
                internalMatchingFragmentCount = (float)(Math.Round(tentativeSpectralMatch.MatchedIons.Count(p => p.NeutralTheoreticalProduct.SecondaryProductType != null) / normalizationFactor * multiplier, 0));
                intensity = (float)Math.Min(50, Math.Round((psm.Score - (int)psm.Score) / normalizationFactor * Math.Pow(multiplier, 2), 0));
                chargeDifference = -Math.Abs(ChargeStateMode - psm.ScanPrecursorCharge);
                deltaScore = (float)Math.Round(psm.DeltaScore / normalizationFactor * multiplier, 0);
                notch = tentativeSpectralMatch.Notch;
                modCount = Math.Min((float)tentativeSpectralMatch.SpecificBioPolymer.AllModsOneIsNterminus.Keys.Count(), 10);
                if (tentativeSpectralMatch.MatchedIons?.Count() > 0)
                {
                    absoluteFragmentMassError = (float)Math.Min(100.0, Math.Round(10.0 * Math.Abs(GetAverageFragmentMassError(tentativeSpectralMatch.MatchedIons) - FileSpecificMedianFragmentMassErrors[Path.GetFileName(psm.FullFilePath)])));
                }

                ambiguity = Math.Min((float)(psm.BestMatchingBioPolymersWithSetMods.Count() - 1), 10);
                double theoreticalMass = tentativeSpectralMatch.SpecificBioPolymer.MonoisotopicMass;
                double massDifference = psm.ScanPrecursorMass - theoreticalMass - tentativeSpectralMatch.Notch / MassDiffAcceptor.NotchScalar;
                notchlessAbsoluteDeltaMass = (float)Math.Abs(massDifference);
                //ambiguity = 10; // I'm pretty sure that you shouldn't train on ambiguity and its skewing the results
                longestSeq = (float)Math.Round(SpectralMatch.GetLongestIonSeriesBidirectional(tentativeSpectralMatch) / normalizationFactor * multiplier, 0);
                complementaryIonCount = (float)Math.Round(SpectralMatch.GetCountComplementaryIons(tentativeSpectralMatch) / normalizationFactor * multiplier, 0);
                isVariantPeptide = PeptideIsVariant(tentativeSpectralMatch.SpecificBioPolymer);
                spectralAngle = (float)psm.SpectralAngle;
                if (chimeraCountDictionary.TryGetValue(psm.ChimeraIdString, out int val))
                    chimeraCount = val;
                peaksInPrecursorEnvelope = psm.PrecursorScanEnvelopePeakCount;
                mostAbundantPrecursorPeakIntensity = (float)Math.Round((float)psm.PrecursorScanIntensity / normalizationFactor * multiplier, 0);
                fractionalIntensity = (float)psm.PrecursorFractionalIntensity;

                if (PsmHasSpectralAngle(psm))
                {
                    hasSpectralAngle = 1;
                }

                if (psm.DigestionParams.DigestionAgent.Name != "top-down")
                {
                    missedCleavages = tentativeSpectralMatch.SpecificBioPolymer.MissedCleavages;
                    var fileName = Path.GetFileName(psm.FullFilePath);
                    bool fileIsCzeSeparationType = FileSpecificParametersDictionary.TryGetValue(fileName, out var fileParams) && fileParams.SeparationType == "CZE";

                    if (searchType != "RNA")
                    {
                        if (!fileIsCzeSeparationType)
                        {
                            var isUnmodified = tentativeSpectralMatch.SpecificBioPolymer.BaseSequence.Equals(tentativeSpectralMatch.SpecificBioPolymer.FullSequence);
                            var dict = isUnmodified
                                ? FileSpecificTimeDependantHydrophobicityAverageAndDeviation_unmodified
                                : FileSpecificTimeDependantHydrophobicityAverageAndDeviation_modified;
                            hydrophobicityZscore = (float)Math.Round(GetRetentionTimeEquivalentZscore(psm, tentativeSpectralMatch.SpecificBioPolymer, dict, RetentionTimePredictor, out bool retentionTimePredicted) * 10.0, 0);
                            hasHydrophobicity = Convert.ToSingle(retentionTimePredicted);
                        }
                        else
                        {
                            hydrophobicityZscore = (float)Math.Round(GetMobilityZScore(psm, tentativeSpectralMatch.SpecificBioPolymer, out bool mobilityAvailable) * 10.0, 0);
                            hasHydrophobicity = Convert.ToSingle(mobilityAvailable);
                        }
                    }
                }
                //this is not for actual crosslinks but for the byproducts of crosslink loop links, deadends, etc.
                if (psm is CrosslinkSpectralMatch)
                {
                    CrosslinkSpectralMatch csm = (CrosslinkSpectralMatch)psm;
                    isDeadEnd = Convert.ToSingle((csm.CrossType == PsmCrossType.DeadEnd) || (csm.CrossType == PsmCrossType.DeadEndH2O) || (csm.CrossType == PsmCrossType.DeadEndNH2) || (csm.CrossType == PsmCrossType.DeadEndTris));
                    isLoop = Convert.ToSingle(csm.CrossType == PsmCrossType.Loop);
                }
            }
            else
            {
                CrosslinkSpectralMatch csm = (CrosslinkSpectralMatch)psm;
                var selectedAlphaPeptide = csm.BestMatchingBioPolymersWithSetMods.First();
                var selectedBetaPeptide = csm.BetaPeptide?.BestMatchingBioPolymersWithSetMods.First();

                float alphaNormalizationFactor = selectedAlphaPeptide.SpecificBioPolymer.BaseSequence.Length;
                float betaNormalizationFactor = selectedBetaPeptide == null ? (float)0 : selectedBetaPeptide.SpecificBioPolymer.BaseSequence.Length;
                float totalNormalizationFactor = alphaNormalizationFactor + betaNormalizationFactor;

                totalMatchingFragmentCount = (float)Math.Round(csm.XLTotalScore / totalNormalizationFactor * 10, 0);

                //Compute fragment mass error
                int alphaCount = 0;
                float alphaError = 0;
                if (selectedAlphaPeptide.MatchedIons?.Count > 0)
                {
                    alphaCount = selectedAlphaPeptide.MatchedIons.Count;
                    alphaError = Math.Abs(GetAverageFragmentMassError(selectedAlphaPeptide.MatchedIons));
                }
                int betaCount = 0;
                float betaError = 0;
                if (selectedBetaPeptide != null && selectedBetaPeptide.MatchedIons?.Count > 0)
                {
                    betaCount = selectedBetaPeptide.MatchedIons.Count;
                    betaError = Math.Abs(GetAverageFragmentMassError(selectedBetaPeptide.MatchedIons));
                }

                float averageError = 0;
                if ((alphaCount + betaCount) > 0)
                {
                    averageError = (alphaCount * alphaError + betaCount * betaError) / (alphaCount + betaCount);
                }

                absoluteFragmentMassError = (float)Math.Min(100, Math.Round(averageError - FileSpecificMedianFragmentMassErrors[Path.GetFileName(csm.FullFilePath)] * 10.0, 0));
                //End compute fragment mass error

                deltaScore = (float)Math.Round(csm.DeltaScore / totalNormalizationFactor * 10.0, 0);
                chargeDifference = -Math.Abs(ChargeStateMode - psm.ScanPrecursorCharge);
                alphaIntensity = (float)Math.Min(100, Math.Round((csm.Score - (int)csm.Score) / alphaNormalizationFactor * 100.0, 0));
                betaIntensity = csm.BetaPeptide == null ? (float)0 : (float)Math.Min(100.0, Math.Round((csm.BetaPeptide.Score - (int)csm.BetaPeptide.Score) / betaNormalizationFactor * 100.0, 0));
                longestFragmentIonSeries_Alpha = (float)Math.Round(SpectralMatch.GetLongestIonSeriesBidirectional(selectedAlphaPeptide) / alphaNormalizationFactor * 10.0, 0);
                longestFragmentIonSeries_Beta = selectedBetaPeptide == null ? (float)0 : SpectralMatch.GetLongestIonSeriesBidirectional(selectedBetaPeptide) / betaNormalizationFactor;
                longestFragmentIonSeries_Beta = (float)Math.Round(longestFragmentIonSeries_Beta * 10.0, 0);
                isInter = Convert.ToSingle(csm.CrossType == PsmCrossType.Inter);
                isIntra = Convert.ToSingle(csm.CrossType == PsmCrossType.Intra);
            }

            return new PsmData
            {
                TotalMatchingFragmentCount = totalMatchingFragmentCount,
                Intensity = intensity,
                PrecursorChargeDiffToMode = chargeDifference,
                DeltaScore = deltaScore,
                Notch = notch,
                ModsCount = modCount,
                AbsoluteAverageFragmentMassErrorFromMedian = absoluteFragmentMassError,
                MissedCleavagesCount = missedCleavages,
                Charge = charge,
                NotchlessAbsoluteDeltaMass = notchlessAbsoluteDeltaMass,
                Ambiguity = ambiguity,
                LongestFragmentIonSeries = longestSeq,
                ComplementaryIonCount = complementaryIonCount,
                HydrophobicityZScore = hydrophobicityZscore,
                HasHydrophobicity = hasHydrophobicity,
                IsVariantPeptide = Convert.ToSingle(isVariantPeptide),

                AlphaIntensity = alphaIntensity,
                BetaIntensity = betaIntensity,
                LongestFragmentIonSeries_Alpha = longestFragmentIonSeries_Alpha,
                LongestFragmentIonSeries_Beta = longestFragmentIonSeries_Beta,
                IsDeadEnd = isDeadEnd,
                IsLoop = isLoop,
                IsInter = isInter,
                IsIntra = isIntra,

                Label = false,

                SpectralAngle = spectralAngle,
                HasSpectralAngle = hasSpectralAngle,
                PeaksInPrecursorEnvelope = peaksInPrecursorEnvelope,
                ChimeraCount = chimeraCount,
                MostAbundantPrecursorPeakIntensity = mostAbundantPrecursorPeakIntensity,
                PrecursorFractionalIntensity = fractionalIntensity,
                InternalIonCount = internalMatchingFragmentCount,
                PrecursorDeconvolutionScore = (float)psm.PrecursorScanDeconvolutionScore,
            };
        }

        #region Dictionary Builder Functions and Utilities

        /// <summary>
        /// Here we're getting the most common charge state for precursors that are Targets with q<=0.01.

        public int GetChargeStateMode(List<SpectralMatch> psms)
        {
            return psms.Where(p => p.IsDecoy != true && p.GetFdrInfo(UsePeptideLevelQValueForTraining).QValue <= 0.01).Select(p => p.ScanPrecursorCharge).GroupBy(n => n).OrderByDescending(g => g.Count()).Select(g => g.Key).FirstOrDefault();
        }

        public Dictionary<string, Dictionary<int, Tuple<double, double>>> ComputeRetentionTimeEquivalentValues(List<SpectralMatch> psms, bool computeHydrophobicitiesforModifiedPeptides, IRetentionTimePredictor predictor)
        {
            //TODO change the tuple so the values have names
            Dictionary<string, Dictionary<int, Tuple<double, double>>> rtHydrophobicityAvgDev = new Dictionary<string, Dictionary<int, Tuple<double, double>>>();

            List<string> filenames = FileSpecificParametersDictionary.Select(kvp => Path.GetFileName(kvp.Key)).ToList();

            filenames = filenames.Distinct().ToList();

            foreach (string filename in filenames)
            {
                Dictionary<int, List<double>> hydrophobicities = new Dictionary<int, List<double>>();
                Dictionary<int, Tuple<double, double>> averagesCommaStandardDeviations = new Dictionary<int, Tuple<double, double>>();

                foreach (SpectralMatch psm in psms.Where(f => (f.FullFilePath == null || Path.GetFileName(f.FullFilePath) == filename) && f.FdrInfo.QValue <= 0.01 && !f.IsDecoy))
                {
                    List<string> fullSequences = new List<string>();
                    foreach (SpectralMatchHypothesis bestMatch in psm.BestMatchingBioPolymersWithSetMods)
                    {
                        if (fullSequences.Contains(bestMatch.SpecificBioPolymer.FullSequence))
                        {
                            continue;
                        }
                        fullSequences.Add(bestMatch.SpecificBioPolymer.FullSequence);

                        // A peptidoform the predictor cannot represent must not contribute to the reference
                        // distribution. `?? 0` would enter it as a predicted hydrophobicity of zero, which is a
                        // real and extreme value on this scale, and would drag the median and standard deviation
                        // that every other peptide in this retention-time bin is then scored against.
                        if (bestMatch.SpecificBioPolymer is not PeptideWithSetModifications pep)
                        {
                            continue;
                        }

                        double? predicted = predictor.PredictRetentionTimeEquivalent(pep, out _);
                        if (!predicted.HasValue)
                        {
                            continue;
                        }

                        double predictedHydrophobicity = predicted.Value;

                        //here i'm grouping this in 2 minute increments becuase there are cases where you get too few data points to get a good standard deviation an average. This is for stability.
                        int possibleKey = (int)(2 * Math.Round(psm.ScanRetentionTime / 2d, 0));

                        //First block of if statement is for modified peptides.
                        if (bestMatch.SpecificBioPolymer.AllModsOneIsNterminus.Any() && computeHydrophobicitiesforModifiedPeptides)
                        {
                            if (hydrophobicities.ContainsKey(possibleKey))
                            {
                                hydrophobicities[possibleKey].Add(predictedHydrophobicity);
                            }
                            else
                            {
                                hydrophobicities.Add(possibleKey, new List<double>() { predictedHydrophobicity });
                            }
                        }
                        //this second block of if statment is for unmodified peptides.
                        else if (!bestMatch.SpecificBioPolymer.AllModsOneIsNterminus.Any() && !computeHydrophobicitiesforModifiedPeptides)
                        {
                            if (hydrophobicities.ContainsKey(possibleKey))
                            {
                                hydrophobicities[possibleKey].Add(predictedHydrophobicity);
                            }
                            else
                            {
                                hydrophobicities.Add(possibleKey, new List<double>() { predictedHydrophobicity });
                            }
                        }
                    }
                }

                List<double> allSquaredHyrophobicityDifferences = new List<double>();

                foreach (int retentionTimeBin in hydrophobicities.Keys)
                {
                    //TODO consider using inner-quartile range instead of standard deviation
                    double averageHydrophobicity = hydrophobicities[retentionTimeBin].Average();
                    averagesCommaStandardDeviations.Add(retentionTimeBin, new Tuple<double, double>(averageHydrophobicity, hydrophobicities[retentionTimeBin].StandardDeviation()));
                    foreach (double hydrophobicity in hydrophobicities[retentionTimeBin])
                    {
                        double difference = Math.Abs(hydrophobicity - averageHydrophobicity);
                        if (!double.IsNaN(difference) && difference > 0)
                        {
                            allSquaredHyrophobicityDifferences.Add(Math.Pow(difference, 2));
                        }
                    }
                }

                //some standard deviations are too small or too large because of random reasons, so we replace those small numbers of oddballs with reasonable numbers.
                double globalStDev = 1;
                if (allSquaredHyrophobicityDifferences.Count() > 1)
                {
                    globalStDev = Math.Sqrt(allSquaredHyrophobicityDifferences.Sum() / (allSquaredHyrophobicityDifferences.Count() - 1));
                }

                Dictionary<int, Tuple<double, double>> stDevsToChange = new Dictionary<int, Tuple<double, double>>();
                foreach (KeyValuePair<int, Tuple<double, double>> item in averagesCommaStandardDeviations)
                {
                    //add stability. not allowing stdevs that are too small or too large at one position relative to the global stdev
                    //here we are finding which stdevs are out of whack.
                    if (Double.IsNaN(item.Value.Item2) || item.Value.Item2 < 0.5 || (item.Value.Item2 / globalStDev) > 3)
                    {
                        Tuple<double, double> pair = new Tuple<double, double>(averagesCommaStandardDeviations[item.Key].Item1, globalStDev);
                        stDevsToChange.Add(item.Key, pair);
                    }
                }
                //here we are replacing the stdevs that are out of whack.
                foreach (int key in stDevsToChange.Keys)
                {
                    averagesCommaStandardDeviations[key] = stDevsToChange[key];
                }

                rtHydrophobicityAvgDev.Add(filename, averagesCommaStandardDeviations);
            }
            return rtHydrophobicityAvgDev;
        }

        public Dictionary<string, Dictionary<int, Tuple<double, double>>> ComputeMobilityValues(List<SpectralMatch> psms)
        {
            Dictionary<string, Dictionary<int, Tuple<double, double>>> rtMobilityAvgDev = new Dictionary<string, Dictionary<int, Tuple<double, double>>>();

            List<string> filenames = FileSpecificParametersDictionary.Select(kvp => Path.GetFileName(kvp.Key)).ToList();

            filenames = filenames.Distinct().ToList();

            foreach (string filename in filenames)
            {
                Dictionary<int, List<double>> mobilities = new Dictionary<int, List<double>>();
                Dictionary<int, Tuple<double, double>> averagesCommaStandardDeviations = new Dictionary<int, Tuple<double, double>>();

                foreach (SpectralMatch psm in psms.Where(f => (f.FullFilePath == null || Path.GetFileName(f.FullFilePath) == filename) && f.FdrInfo.QValue <= 0.01 && !f.IsDecoy))
                {
                    List<string> fullSequences = new List<string>();
                    foreach (SpectralMatchHypothesis bestMatch in psm.BestMatchingBioPolymersWithSetMods)
                    {
                        if (fullSequences.Contains(bestMatch.SpecificBioPolymer.FullSequence))
                        {
                            continue;
                        }
                        fullSequences.Add(bestMatch.SpecificBioPolymer.FullSequence);

                        double predictedMobility = bestMatch.SpecificBioPolymer is PeptideWithSetModifications pep ? 100.0 * GetCifuentesMobility(pep) : 0;

                        //here i'm grouping this in 2 minute increments becuase there are cases where you get too few data points to get a good standard deviation an average. This is for stability.
                        int possibleKey = (int)(2 * Math.Round(psm.ScanRetentionTime / 2d, 0));

                        if (mobilities.ContainsKey(possibleKey))
                        {
                            mobilities[possibleKey].Add(predictedMobility);
                        }
                        else
                        {
                            mobilities.Add(possibleKey, new List<double> { predictedMobility });
                        }
                    }
                }

                List<double> allSquaredMobilityDifferences = new List<double>();

                foreach (int retentionTimeBin in mobilities.Keys)
                {
                    //TODO consider using inner-quartile range instead of standard deviation
                    double averageMobility = mobilities[retentionTimeBin].Average();
                    averagesCommaStandardDeviations.Add(retentionTimeBin, new Tuple<double, double>(averageMobility, mobilities[retentionTimeBin].StandardDeviation()));
                    foreach (double hydrophobicity in mobilities[retentionTimeBin])
                    {
                        double difference = Math.Abs(hydrophobicity - averageMobility);
                        if (!double.IsNaN(difference) && difference > 0)
                        {
                            allSquaredMobilityDifferences.Add(Math.Pow(difference, 2));
                        }
                    }
                }

                //some standard deviations are too small or too large because of random reasons, so we replace those small numbers of oddballs with reasonable numbers.
                double globalStDev = 1;
                if (allSquaredMobilityDifferences.Count() > 1)
                {
                    globalStDev = Math.Sqrt(allSquaredMobilityDifferences.Sum() / (allSquaredMobilityDifferences.Count() - 1));
                }

                Dictionary<int, Tuple<double, double>> stDevsToChange = new Dictionary<int, Tuple<double, double>>();

                GetStDevsToChange(stDevsToChange, averagesCommaStandardDeviations, globalStDev);
                UpdateOutOfRangeStDevsWithGlobalAverage(stDevsToChange, averagesCommaStandardDeviations);

                rtMobilityAvgDev.Add(filename, averagesCommaStandardDeviations);
            }
            return rtMobilityAvgDev;
        }

        /// <summary>
        /// This gathers a set of standard deviations that are outside the range of acceptable.
        /// </summary>
        public static void GetStDevsToChange(Dictionary<int, Tuple<double, double>> stDevsToChange, Dictionary<int, Tuple<double, double>> averagesCommaStandardDeviations, double globalStDev)
        {
            foreach (KeyValuePair<int, Tuple<double, double>> item in averagesCommaStandardDeviations)
            {
                //add stability. not allowing stdevs that are too small or too large at one position relative to the global stdev
                //here we are finding which stdevs are out of whack.
                if (Double.IsNaN(item.Value.Item2) || item.Value.Item2 < 0.05 || (item.Value.Item2 / globalStDev) > 3)
                {
                    Tuple<double, double> pair = new Tuple<double, double>(averagesCommaStandardDeviations[item.Key].Item1, globalStDev);
                    stDevsToChange.Add(item.Key, pair);
                }
            }
        }

        /// <summary>
        /// here we are replacing the stdevs that are out of whack.
        /// </summary>
        public static void UpdateOutOfRangeStDevsWithGlobalAverage(Dictionary<int, Tuple<double, double>> stDevsToChange, Dictionary<int, Tuple<double, double>> averagesCommaStandardDeviations)
        {
            foreach (int key in stDevsToChange.Keys)
            {
                averagesCommaStandardDeviations[key] = stDevsToChange[key];
            }
        }

        /// <summary>
        /// The predicted electrophoretic mobility PEP compares a CZE file's matches against (the Cifuentes and Poppe
        /// model: basic residues, less modifications that remove a charge, over mass^0.411). PEP scales it by 100.
        /// Public so MetaDraw can plot the same value.
        /// </summary>
        public static double GetCifuentesMobility(IBioPolymerWithSetMods pwsm)
        {
            int charge = 1 + pwsm.BaseSequence.Count(f => f == 'K') + pwsm.BaseSequence.Count(f => f == 'R') + pwsm.BaseSequence.Count(f => f == 'H') - CountModificationsThatShiftMobility(pwsm.AllModsOneIsNterminus.Values.AsEnumerable());// the 1 + is for N-terminal

            double mobility = (Math.Log(1 + 0.35 * (double)charge)) / Math.Pow(pwsm.MonoisotopicMass, 0.411);

            return mobility;
        }

        /// <param name="predictionAvailable">
        /// False when the returned z-score carries no information about this peptidoform: either the retention-time
        /// predictor could not produce a value for it -- Chronologer rejects a sequence longer than 50 residues,
        /// shorter than 7, or carrying a non-canonical amino acid such as selenocysteine, and any predictor can fail
        /// outright -- or there is no reference distribution for this file and retention-time bin to compare it
        /// against, or the z-score itself is NaN or infinite. In every case the z-score saturates at its maximum.
        /// Callers must surface this to the model (see PsmData.HasHydrophobicity) rather than letting the returned
        /// z-score stand on its own.
        /// </param>
        private static float GetRetentionTimeEquivalentZscore(SpectralMatch psm, IBioPolymerWithSetMods Peptide, Dictionary<string, Dictionary<int, Tuple<double, double>>> d, IRetentionTimePredictor predictor, out bool predictionAvailable)
        {
            predictionAvailable = false;
            //Using SSRCalc3 but probably any number of different calculators could be used instead. One could also use the CE mobility.
            double hydrophobicityZscore = double.NaN;

            if (d.ContainsKey(Path.GetFileName(psm.FullFilePath)))
            {
                int time = (int)(2 * Math.Round(psm.ScanRetentionTime / 2d, 0));
                if (d[Path.GetFileName(psm.FullFilePath)].Keys.Contains(time))
                {
                    // A failed prediction is not a hydrophobicity of zero. Zero is a real and extreme value on
                    // this scale, so `?? 0` turned "could not predict" into "disagrees with the observed
                    // retention time as badly as possible" -- the z-score saturates at the maximum below and the
                    // model reads it as strong evidence against the candidate. Report unavailability instead and
                    // let the companion feature tell the model to ignore the value.
                    if (Peptide is PeptideWithSetModifications pep)
                    {
                        double? predicted = predictor.PredictRetentionTimeEquivalent(pep, out _);
                        if (predicted.HasValue)
                        {
                            hydrophobicityZscore = Math.Abs(d[Path.GetFileName(psm.FullFilePath)][time].Item1 - predicted.Value) / d[Path.GetFileName(psm.FullFilePath)][time].Item2;
                            // A NaN or infinite z-score (NaN bin mean, zero or NaN deviation) saturates below
                            // like a missing value, so it is flagged like one.
                            predictionAvailable = double.IsFinite(hydrophobicityZscore);
                        }
                        // Otherwise leave the z-score at NaN. It saturates to the maximum below exactly as before,
                        // but predictionAvailable stays false, so HasHydrophobicity tells the model that the value
                        // carries no information about this peptidoform.
                    }
                }
            }

            double maxHydrophobicityZscore = 10; // each "Z" is one standard deviation. so, maxHydrophobicityZscore 10 is quite large
            if (double.IsNaN(hydrophobicityZscore) || double.IsInfinity(hydrophobicityZscore) || hydrophobicityZscore > maxHydrophobicityZscore)
            {
                hydrophobicityZscore = maxHydrophobicityZscore;
            }

            return (float)hydrophobicityZscore;
        }

        /// <param name="mobilityAvailable">
        /// False when there is no reference distribution for this file and retention-time bin, or the computed
        /// z-score is NaN or infinite, so the z-score saturates at its maximum and carries no information. Same
        /// meaning as the predictionAvailable flag of
        /// <see cref="GetRetentionTimeEquivalentZscore"/>, so HasHydrophobicity means one thing for LC and CZE alike.
        /// </param>
        private float GetMobilityZScore(SpectralMatch psm, IBioPolymerWithSetMods selectedPeptide, out bool mobilityAvailable)
        {
            mobilityAvailable = false;
            double mobilityZScore = double.NaN;

            if (FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE.ContainsKey(Path.GetFileName(psm.FullFilePath)))
            {
                int time = (int)(2 * Math.Round(psm.ScanRetentionTime / 2d, 0));
                if (FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE[Path.GetFileName(psm.FullFilePath)].Keys.Contains(time))
                {
                    double predictedMobility = 100.0 * GetCifuentesMobility(selectedPeptide);

                    mobilityZScore = Math.Abs(FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE[Path.GetFileName(psm.FullFilePath)][time].Item1 - predictedMobility) / FileSpecificTimeDependantHydrophobicityAverageAndDeviation_CZE[Path.GetFileName(psm.FullFilePath)][time].Item2;
                    // A NaN or infinite z-score (NaN mobility or bin mean, zero or NaN deviation) saturates below like a
                    // missing value, so it is flagged like one.
                    mobilityAvailable = double.IsFinite(mobilityZScore);
                }
            }

            double maxMobilityZscore = 10; // each "Z" is one standard deviation. so, maxHydrophobicityZscore 10 is quite large
            if (double.IsNaN(mobilityZScore) || double.IsInfinity(mobilityZScore) || mobilityZScore > maxMobilityZscore)
            {
                mobilityZScore = maxMobilityZscore;
            }

            return (float)mobilityZScore;
        }

        private static bool PeptideIsVariant(IBioPolymerWithSetMods bpwsm)
        {
            if (bpwsm is not PeptideWithSetModifications pwsm)
                return false;

            bool identifiedVariant = false;
            if (pwsm.Protein.AppliedSequenceVariations.Count() > 0)
            {
                foreach (var variant in pwsm.Protein.AppliedSequenceVariations)
                {
                    if (pwsm.IntersectsAndIdentifiesVariation(variant).identifies)
                    {
                        identifiedVariant = true;
                        break;
                    }
                }
            }
            return identifiedVariant;
        }

        private static bool PsmHasSpectralAngle(SpectralMatch psm)
        {
            return psm.SpectralAngle >= 0;
        }

        public static bool ContainsModificationsThatShiftMobility(IEnumerable<Modification> modifications)
        {
            List<string> shiftingModifications = new List<string> { "Acetylation", "Ammonia loss", "Carbamyl", "Deamidation", "Formylation",
                "N2-acetylarginine", "N6-acetyllysine", "N-acetylalanine", "N-acetylaspartate", "N-acetylcysteine", "N-acetylglutamate", "N-acetylglycine",
                "N-acetylisoleucine", "N-acetylmethionine", "N-acetylproline", "N-acetylserine", "N-acetylthreonine", "N-acetyltyrosine", "N-acetylvaline",
                "Phosphorylation", "Phosphoserine", "Phosphothreonine", "Phosphotyrosine", "Sulfonation" };

            return shiftingModifications.Concat(modifications.Select(m => m.OriginalId).Distinct()).GroupBy(s => s).Where(s => s.Count() > 1).Any();
        }

        public static int CountModificationsThatShiftMobility(IEnumerable<Modification> modifications)
        {
            List<string> shiftingModifications = new List<string> { "Acetylation", "Ammonia loss", "Carbamyl", "Deamidation", "Formylation",
                "N2-acetylarginine", "N6-acetyllysine", "N-acetylalanine", "N-acetylaspartate", "N-acetylcysteine", "N-acetylglutamate", "N-acetylglycine",
                "N-acetylisoleucine", "N-acetylmethionine", "N-acetylproline", "N-acetylserine", "N-acetylthreonine", "N-acetyltyrosine", "N-acetylvaline",
                "Phosphorylation", "Phosphoserine", "Phosphothreonine", "Phosphotyrosine", "Sulfonation" };

            return modifications.Select(n => n.OriginalId).Intersect(shiftingModifications).Count();
        }

        public static Dictionary<string, float> GetFileSpecificMedianFragmentMassError(List<SpectralMatch> psms)
        {
            Dictionary<string, float> fileSpecificMassErrors = new Dictionary<string, float>();
            foreach (string filename in psms.Select(p => Path.GetFileName(p.FullFilePath)).Distinct())
            {
                fileSpecificMassErrors.Add(filename, GetMedianAverageMassError(psms.Where(p => Path.GetFileName(p.FullFilePath) == filename)));
            }
            return fileSpecificMassErrors;
        }

        public static float GetMedianAverageMassError(IEnumerable<SpectralMatch> psms)
        {
            List<float> averageMassErrors = new List<float>();
            foreach (SpectralMatch psm in psms)
            {
                {
                    foreach (var bestMatch in psm.BestMatchingBioPolymersWithSetMods)
                    {
                        if (bestMatch.MatchedIons is { Count: > 0 })
                        {
                            averageMassErrors.Add(GetAverageFragmentMassError(bestMatch.MatchedIons));
                        }
                    }
                }
            }
            return averageMassErrors.Median();
        }

        public static float GetAverageFragmentMassError(IEnumerable<MatchedFragmentIon> matchedIons)
        {
            var matchedIonsGroupedByProductType = matchedIons.GroupBy(i => i.NeutralTheoreticalProduct.ProductType).OrderBy(i => i.Key).ToList();
            List<float> massErrors = new List<float>();
            foreach (var productType in matchedIonsGroupedByProductType)
            {
                var products = productType.OrderBy(p => p.NeutralTheoreticalProduct.FragmentNumber)
                    .ToList();

                for (int i = 0; i < products.Count; i++)
                {
                    MatchedFragmentIon ion = products[i];

                    float massError = (float)(ion.Mz.ToMass(ion.Charge) - ion.NeutralTheoreticalProduct.NeutralMass);
                    float ppmMassError = (float)(massError / ion.NeutralTheoreticalProduct.NeutralMass * 1e6);
                    massErrors.Add(ppmMassError);
                }
            }

            return massErrors.Average();
        }

        /// <summary>
        /// MSFragger hyperscore, as defined in Kong et al., "MSFragger: ultrafast and comprehensive peptide
        /// identification in shotgun proteomics", Nat. Methods 2017, 14, 513-520
        /// (https://pmc.ncbi.nlm.nih.gov/articles/PMC5409104/), Scoring and results reporting:
        ///     hyperscore = log(Nb! * Ny! * sum(I_b,i) * sum(I_y,i))
        /// i.e. the product of the separate N- and C-terminal intensity sums, not a single combined sum.
        /// The returned value is log10 (the paper writes "log"); check the base before comparing it with a
        /// hyperscore reported by MSFragger. A terminus with no matched ions contributes nothing to
        /// either the factorial or the intensity term (0! = 1, and its empty sum is left out of the
        /// product rather than zeroing it), so a one-sided match scores only on the side that matched.
        ///
        /// Generalised from b/y: Nb counts every matched N-terminal ion (a, b, c, ...) and Ny every
        /// C-terminal ion (x, y, z, ...), including each charge state and neutral-loss variant. Intensities
        /// are the raw <see cref="MatchedFragmentIon.Intensity"/>, so the score moves with total ion
        /// current; consider normalising to the base peak before using it as a feature.
        /// </summary>
        public static float GetFraggerHyperScore(SpectralMatch psm, IBioPolymerWithSetMods selectedPeptide)
        {
            var peptideFragmentIons = GetMatchedIons(psm, selectedPeptide);
            float nIonIntensitySum = 0;
            float cIonIntensitySum = 0;
            int nIonCount = 0;
            int cIonCount = 0;

            foreach (var ion in peptideFragmentIons)
            {
                if (ion.NeutralTheoreticalProduct.Terminus == FragmentationTerminus.N)
                {
                    nIonIntensitySum += (float)ion.Intensity;
                    nIonCount++;
                }
                else if (ion.NeutralTheoreticalProduct.Terminus == FragmentationTerminus.C)
                {
                    cIonIntensitySum += (float)ion.Intensity;
                    cIonCount++;
                }
            }

            float matched_n_IonCountFactorial = nIonCount > 0 ? GetLog10Factorial(nIonCount).Value : 0;
            float matched_c_IonCountFactorial = cIonCount > 0 ? GetLog10Factorial(cIonCount).Value : 0;

            double log10IntensityProduct = (nIonIntensitySum > 0 ? Math.Log10(nIonIntensitySum) : 0)
                                         + (cIonIntensitySum > 0 ? Math.Log10(cIonIntensitySum) : 0);

            return matched_n_IonCountFactorial + matched_c_IonCountFactorial + (float)log10IntensityProduct;
        }

        /// <summary>Largest offset, in m/z, over which fast xcorr averages the background (Eng et al. 2008).</summary>
        private const double XcorrMaxOffset = 75;

        /// <summary>Number of offsets in [-75, 75] excluding 0: the fixed divisor of the fast-xcorr background mean.</summary>
        private const double XcorrOffsetCount = 2 * XcorrMaxOffset;

        /// <summary>
        /// An approximation of the SEQUEST cross-correlation score (Eng, McCormack and Yates, J. Am. Soc.
        /// Mass Spectrom. 1994, 5, 976-989), using the "fast xcorr" observation of Eng et al., J. Proteome
        /// Res. 2008, 7, 4598-4602: subtracting from each intensity the mean intensity over the +/-75
        /// offsets lets xcorr be computed as a single dot product with the theoretical spectrum
        /// (explained at https://willfondrie.com/2019/02/an-intuitive-look-at-the-xcorr-score-function-in-proteomics/).
        ///
        /// Because the match is already chosen, the dot product is evaluated only at the matched ions.
        /// For each matched ion the background is the fast-xcorr mean, y' = y - (1/150) * sum of y(x + tau)
        /// over tau in [-75, 75], tau != 0: the summed intensity of the other peaks within +/-75 m/z divided
        /// by the fixed 150 offsets. Further differences from SEQUEST's or Comet's xcorr, so the values are
        /// not numerically comparable with theirs:
        /// - the unbinned centroid spectrum is used, with no 1.0005 Th binning;
        /// - intensities are raw, with no square root and no normalisation in 10 windows, so the score
        ///   scales with ion current (consider normalising to the base peak before using it as a feature);
        /// - every matched ion has unit theoretical intensity, with no flanking-peak or neutral-loss weights.
        /// </summary>
        /// <param name="spectrum">The MS2 spectrum the ions were matched in. Passed in because a
        /// <see cref="SpectralMatch"/> only retains its scan when a task opts in (see SetMs2Scan).</param>
        public static float Xcorr(SpectralMatch psm, IBioPolymerWithSetMods selectedPeptide, MzSpectrum spectrum)
        {
            double xcorr = 0;
            var xArray = spectrum.XArray;
            var yArray = spectrum.YArray;
            var fragments = GetMatchedIons(psm, selectedPeptide);

            foreach (var peptideFragmentIon in fragments)
            {
                int startIndex = Array.BinarySearch(xArray, peptideFragmentIon.Mz - XcorrMaxOffset);
                int endIndex = Array.BinarySearch(xArray, peptideFragmentIon.Mz + XcorrMaxOffset);

                // Ensure valid indices
                startIndex = startIndex < 0 ? ~startIndex : startIndex;
                endIndex = endIndex < 0 ? ~endIndex - 1 : endIndex;

                // No peaks within the window (an ion outside this spectrum's m/z range): no background
                // to subtract, and indexing xArray below would be out of range.
                if (endIndex < startIndex)
                {
                    xcorr += Math.Max(peptideFragmentIon.Intensity, 0);
                    continue;
                }

                // Intensity of the other peaks within +/-75 m/z
                double sum = 0;
                for (int i = startIndex; i <= endIndex; i++)
                {
                    sum += yArray[i];
                }
                sum -= peptideFragmentIon.Intensity; // Subtract the intensity of the current ion

                // Fast xcorr background: the mean over the fixed number of offsets, not over the m/z span
                // of whichever peaks happen to be present (which made the penalty depend on unrelated peaks).
                double background = sum / XcorrOffsetCount;

                xcorr += Math.Max(peptideFragmentIon.Intensity - background, 0);
            }

            return (float)xcorr;
        }

        /// <summary>
        /// The ions matched for <paramref name="selectedPeptide"/>. Throws if it is not one of the PSM's
        /// best-matching hypotheses, rather than silently scoring an empty ion list.
        /// </summary>
        private static List<MatchedFragmentIon> GetMatchedIons(SpectralMatch psm, IBioPolymerWithSetMods selectedPeptide)
        {
            return psm.BestMatchingBioPolymersWithSetMods
                .First(h => h.SpecificBioPolymer.Equals(selectedPeptide)).MatchedIons;
        }

        public static float? GetLog10Factorial(int n)
        {
            if (n < 1)
            {
                return null;
            }
            else
            {
                double log10Factorial = 0.0;
                for (int i = 1; i <= n; i++)
                {
                    log10Factorial += Math.Log10(i);
                }
                return (float)log10Factorial;
            }
        }
        #endregion
    }
}
