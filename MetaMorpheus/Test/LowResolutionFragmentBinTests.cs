using Chemistry;
using EngineLayer;
using EngineLayer.Indexing;
using EngineLayer.ModernSearch;
using MassSpectrometry;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.Modifications;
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
    /// <summary>
    /// An observed LowCID peak must be looked up in the same fragment-index bin its theoretical fragment was indexed in.
    /// </summary>
    [TestFixture]
    public static class LowResolutionFragmentBinTests
    {
        private const string Sequence = "PEPTIDEWQLMNSTVYGAHFR";

        // the bin search used to compute, which truncated where the index rounds
        private static int TruncatedBin(double neutralMass) =>
            (int)(Math.Round(neutralMass / 1.0005079) * 1.0005079 * 1000);

        private static (IndexingResults index, PeptideWithSetModifications peptide, List<Product> products) IndexOnePeptide(CommonParameters commonParameters, double maxFragmentSize)
        {
            var fsp = new List<(string, CommonParameters)> { ("", commonParameters) };
            var index = (IndexingResults)new IndexingEngine(new List<Protein> { new Protein(Sequence, "P1") }, new List<Modification>(), new List<Modification>(),
                null, null, null, 1, DecoyType.None, commonParameters, fsp, maxFragmentSize, false, new List<FileInfo>(), TargetContaminantAmbiguity.RemoveContaminant, new List<string>()).Run();

            var peptide = (PeptideWithSetModifications)index.PeptideIndex.Single();
            var products = new List<Product>();
            peptide.Fragment(DissociationType.LowCID, FragmentationTerminus.Both, products);
            return (index, peptide, products);
        }

        private static SpectralMatch SearchOneScan(IndexingResults index, CommonParameters commonParameters, double[] peakMzs, double precursorMass)
        {
            var file = new TestDataFile(peakMzs.OrderBy(p => p).ToArray(), peakMzs.Select(_ => 1.0).ToArray(), precursorMass, 2);
            var scans = MetaMorpheusTask.GetMs2Scans(file, null, commonParameters).OrderBy(s => s.PrecursorMass).ToArray();
            var psms = new SpectralMatch[scans.Length];
            var fsp = new List<(string, CommonParameters)> { ("", commonParameters) };
            var acceptor = SearchTask.GetMassDiffAcceptor(commonParameters.PrecursorMassTolerance, MassDiffAcceptorType.Exact, null);

            new ModernSearchEngine(psms, scans, index.PeptideIndex, index.FragmentIndex, 0, commonParameters, fsp, acceptor, 0, new List<string>()).Run();
            return psms.Single();
        }

        [Test]
        public static void SearchFindsPeaksWhoseBinTruncationMissed()
        {
            var commonParameters = new CommonParameters(dissociationType: DissociationType.LowCID, scoreCutoff: 1, maxThreadsToUsePerFile: 1, doPrecursorDeconvolution: false,
                digestionParams: new DigestionParams(minPeptideLength: 1));
            var (index, peptide, products) = IndexOnePeptide(commonParameters, 30000);

            // keep only the fragments the old arithmetic sent to the wrong bin, so nothing else can make the match
            var missedMasses = products.Select(p => p.NeutralMass)
                .Where(m => TruncatedBin(m) != IndexingEngine.LowResolutionFragmentBin(m)).ToList();
            Assert.That(missedMasses, Has.Count.GreaterThanOrEqualTo(4));

            var psm = SearchOneScan(index, commonParameters, missedMasses.Select(m => m.ToMz(1)).ToArray(), peptide.MonoisotopicMass);

            Assert.That(psm, Is.Not.Null);
            Assert.That(psm.BaseSequence, Is.EqualTo(Sequence));
        }

        [Test]
        public static void ComplementaryIonsFindFragmentsOutsideTheIndex()
        {
            var commonParameters = new CommonParameters(dissociationType: DissociationType.LowCID, scoreCutoff: 1, maxThreadsToUsePerFile: 1, doPrecursorDeconvolution: false, addCompIons: true,
                digestionParams: new DigestionParams(minPeptideLength: 1));
            var probe = IndexOnePeptide(commonParameters, 30000);

            // index only fragments below half the peptide mass, then observe only fragments above it: each observed peak's
            // own bin is beyond the index, so the peptide can only be found through the complement of a peak
            double maxFragmentSize = Math.Floor(probe.peptide.MonoisotopicMass / 2);
            var (index, peptide, products) = IndexOnePeptide(commonParameters, maxFragmentSize);
            var heavyMasses = products.Select(p => p.NeutralMass).Where(m => m > maxFragmentSize + 2).ToList();
            Assert.That(heavyMasses, Has.Count.GreaterThanOrEqualTo(4));
            Assert.That(heavyMasses.All(m => IndexingEngine.LowResolutionFragmentBin(m) >= index.FragmentIndex.Length));

            var psm = SearchOneScan(index, commonParameters, heavyMasses.Select(m => m.ToMz(1)).ToArray(), peptide.MonoisotopicMass);

            Assert.That(psm, Is.Not.Null);
            Assert.That(psm.BaseSequence, Is.EqualTo(Sequence));
        }
    }
}
