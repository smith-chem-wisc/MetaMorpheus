using Chemistry;
using EngineLayer;
using MassSpectrometry;
using NUnit.Framework;
using Omics.Digestion;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using System.Collections.Generic;
using System.Linq;

namespace Test
{
    /// <summary>
    /// Protein Accession and Start and End Residues In Protein must pair entry-for-entry (#1882).
    /// </summary>
    [TestFixture]
    internal static class PsmTsvWriterAccessionResidueTests
    {
        private const string Peptide = "PEPTIDEK";

        private static Protein ProteinWithPeptideAt(string accession, int length, params int[] oneBasedStarts)
        {
            var residues = Enumerable.Repeat('A', length).ToArray();
            foreach (int start in oneBasedStarts)
                Peptide.CopyTo(0, residues, start - 1, Peptide.Length);
            return new Protein(new string(residues), accession);
        }

        private static (string Accession, string Residues) WriteRow(params (Protein Protein, int Start)[] hypotheses)
        {
            var peptides = hypotheses.Select(h => new PeptideWithSetModifications(h.Protein, new DigestionParams(),
                h.Start, h.Start + Peptide.Length - 1, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0)).ToList();
            Assert.That(peptides.All(p => p.FullSequence == Peptide));

            var scan = new Ms2ScanWithSpecificMass(
                new MsDataScan(new MzSpectrum(new double[,] { }), 0, 0, true, Polarity.Positive,
                    0, new MzLibUtil.MzRange(0, 0), "", MZAnalyzerType.FTICR, 0, null, null, ""),
                peptides[0].MonoisotopicMass.ToMz(1), 1, "", new CommonParameters());

            var psm = new PeptideSpectralMatch(peptides[0], 0, 10, 0, scan, new CommonParameters(), new List<MatchedFragmentIon>());
            foreach (var peptide in peptides.Skip(1))
                psm.AddOrReplace(peptide, 10, 0, true, new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();
            Assert.That(psm.FullSequence, Is.EqualTo(Peptide));

            var header = SpectralMatch.GetTabSeparatedHeader().Split('\t').ToList();
            var row = psm.ToString(new Dictionary<string, int>()).Split('\t');
            Assert.That(row.Length, Is.EqualTo(header.Count));
            return (row[header.IndexOf(SpectrumMatchFromTsvHeader.Accession)],
                row[header.IndexOf(SpectrumMatchFromTsvHeader.StartAndEndResiduesInFullSequence)]);
        }

        [Test]
        public static void SharedPeptide_TwoProteinsShareRangeThirdDiffers_ColumnsAligned()
        {
            var p1 = ProteinWithPeptideAt("P1", 80, 10);
            var p2 = ProteinWithPeptideAt("P2", 80, 10);
            var p3 = ProteinWithPeptideAt("P3", 80, 50);

            var (accession, residues) = WriteRow((p1, 10), (p2, 10), (p3, 50));

            Assert.Multiple(() =>
            {
                Assert.That(accession, Is.EqualTo("P1|P2|P3"));
                Assert.That(residues, Is.EqualTo("[10 to 17]|[10 to 17]|[50 to 57]"));
            });
        }

        [Test]
        public static void SharedPeptide_TandemRepeatInOneProtein_ColumnsAligned()
        {
            var p1 = ProteinWithPeptideAt("P1", 40, 1, 20);
            var p2 = ProteinWithPeptideAt("P2", 40, 1);

            var (accession, residues) = WriteRow((p1, 1), (p1, 20), (p2, 1));

            Assert.Multiple(() =>
            {
                Assert.That(accession, Is.EqualTo("P1|P1|P2"));
                Assert.That(residues, Is.EqualTo("[1 to 8]|[20 to 27]|[1 to 8]"));
            });
        }

        [Test]
        public static void SharedPeptide_AllProteinsSameRange_SingleRangeUnchanged()
        {
            var p1 = ProteinWithPeptideAt("P1", 80, 10);
            var p2 = ProteinWithPeptideAt("P2", 80, 10);
            var p3 = ProteinWithPeptideAt("P3", 80, 10);

            var (accession, residues) = WriteRow((p1, 10), (p2, 10), (p3, 10));

            Assert.Multiple(() =>
            {
                Assert.That(accession, Is.EqualTo("P1|P2|P3"));
                Assert.That(residues, Is.EqualTo("[10 to 17]"));
            });
        }

        [Test]
        public static void SingleProtein_SingleRange_Unchanged()
        {
            var (accession, residues) = WriteRow((ProteinWithPeptideAt("P1", 80, 10), 10));

            Assert.Multiple(() =>
            {
                Assert.That(accession, Is.EqualTo("P1"));
                Assert.That(residues, Is.EqualTo("[10 to 17]"));
            });
        }

        [Test]
        public static void SingleProtein_TandemRepeat_Unchanged()
        {
            var p1 = ProteinWithPeptideAt("P1", 40, 1, 20);

            var (accession, residues) = WriteRow((p1, 1), (p1, 20));

            Assert.Multiple(() =>
            {
                Assert.That(accession, Is.EqualTo("P1"));
                Assert.That(residues, Is.EqualTo("[1 to 8]|[20 to 27]"));
            });
        }
    }
}
