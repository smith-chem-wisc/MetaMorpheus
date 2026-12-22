using EngineLayer;
using Microsoft.ML;
using Microsoft.ML.Data;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Linq;

namespace Test
{
    /// <summary>
    /// Small RNA training sets get a smaller PEP model, and the PEP training q-value starts from a default per search type.
    /// </summary>
    [TestFixture]
    public static class PepModelSizeTests
    {
        [Test]
        public static void SmallRnaTrainingSetsGetTheSmallModel()
        {
            var options = PepAnalysisEngine.GetTreeOptions("RNA", PepAnalysisEngine.SmallTrainingSetThreshold - 1, 42);
            Assert.That(options.NumberOfTrees, Is.EqualTo(50));
            Assert.That(options.NumberOfLeaves, Is.EqualTo(8));
            Assert.That(options.MinimumExampleCountPerLeaf, Is.EqualTo(20));
            Assert.That(options.LearningRate, Is.EqualTo(0.1));
        }

        [TestCase("RNA", PepAnalysisEngine.SmallTrainingSetThreshold)]
        [TestCase("standard", PepAnalysisEngine.SmallTrainingSetThreshold - 1)]
        [TestCase("top-down", PepAnalysisEngine.SmallTrainingSetThreshold - 1)]
        public static void LargeRnaAndAllProteinTrainingSetsKeepTheEstablishedModel(string searchType, int trainingExampleCount)
        {
            var options = PepAnalysisEngine.GetTreeOptions(searchType, trainingExampleCount, 42);
            Assert.That(options.NumberOfTrees, Is.EqualTo(400));
            Assert.That(options.NumberOfLeaves, Is.EqualTo(20));
            Assert.That(options.MinimumExampleCountPerLeaf, Is.EqualTo(10));
            Assert.That(options.LearningRate, Is.EqualTo(0.2));
        }

        /// <summary>
        /// Easy negatives, easy positives, and a few positives that look like negatives. Once the model has the easy ones right,
        /// a leaf holding one of the few has a full gradient and almost no hessian. Without the limit its output runs away,
        /// and one tree then decides the PEP of every match in the leaf. The small RNA model stops early enough to pass it only slightly.
        /// </summary>
        [TestCase("standard", 100000, 5)]
        [TestCase("RNA", PepAnalysisEngine.SmallTrainingSetThreshold - 1, 1)]
        public static void NoTreeOutweighsTheOthersWhenAFewTrainingMatchesAreMisfits(string searchType, int trainingExampleCount, double exceededWithoutTheLimit)
        {
            var options = PepAnalysisEngine.GetTreeOptions(searchType, trainingExampleCount, 42);
            Assert.That(LargestTreeOutput(options), Is.LessThanOrEqualTo(PepAnalysisEngine.MaximumTreeOutput));

            // The same data with FastTree's default limit, so the assertion above is known to test something.
            options = PepAnalysisEngine.GetTreeOptions(searchType, trainingExampleCount, 42);
            options.MaximumTreeOutput = new Microsoft.ML.Trainers.FastTree.FastTreeBinaryTrainer.Options().MaximumTreeOutput;
            Assert.That(LargestTreeOutput(options), Is.GreaterThan(exceededWithoutTheLimit));
        }

        private class TrainingRow
        {
            public bool Label { get; set; }
            [VectorType(2)]
            public float[] Features { get; set; }
        }

        private static double LargestTreeOutput(Microsoft.ML.Trainers.FastTree.FastTreeBinaryTrainer.Options options)
        {
            var random = new Random(1);
            TrainingRow Row(bool label, double center) => new()
            {
                Label = label,
                Features = new[] { (float)(center + random.NextDouble()), (float)(center + random.NextDouble()) }
            };
            List<TrainingRow> rows = Enumerable.Range(0, 600).Select(_ => Row(false, 0))
                .Concat(Enumerable.Range(0, 100).Select(_ => Row(true, 2)))
                .Concat(Enumerable.Range(0, 5).Select(_ => Row(true, 0)))
                .ToList();

            var mlContext = new MLContext(seed: 42);
            var ensemble = mlContext.BinaryClassification.Trainers.FastTree(options).Fit(mlContext.Data.LoadFromEnumerable(rows))
                .Model.SubModel.TrainedTreeEnsemble;
            return ensemble.Trees.Zip(ensemble.TreeWeights, (tree, weight) => tree.LeafValues.Max(v => Math.Abs(v * weight))).Max();
        }

        [Test]
        [TestCase(false, false, 0.005)]
        [TestCase(false, true, 0.025)]
        [TestCase(true, false, 0.05)]
        [TestCase(true, true, 0.05)]
        public static void PepTrainingQValueDefaultsBySearchType(bool isRna, bool isTopDown, double expected)
        {
            Assert.That(PepAnalysisEngine.DefaultQValueCutoffForPepCalculation(isRna, isTopDown), Is.EqualTo(expected));
        }
    }
}
