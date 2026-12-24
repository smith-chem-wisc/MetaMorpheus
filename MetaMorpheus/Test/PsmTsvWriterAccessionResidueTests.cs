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
using EngineLayer.FdrAnalysis;
using System;
using System.Collections.Generic;
using System.IO;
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

        private static Protein ProteinWithPeptideAt(string accession, int length, params int[] oneBasedStarts) =>
            ProteinWithPeptideAt(accession, length, null, null, null, Peptide, oneBasedStarts);

        private static Protein ProteinWithPeptideAt(string accession, int length, string gene, string organism, string fullName,
            string peptide, params int[] oneBasedStarts)
        {
            var residues = Enumerable.Repeat('A', length).ToArray();
            foreach (int start in oneBasedStarts)
                peptide.CopyTo(0, residues, start - 1, peptide.Length);
            var geneNames = gene == null ? new List<Tuple<string, string>>() : new List<Tuple<string, string>> { new("primary", gene) };
            return new Protein(new string(residues), accession, organism: organism, geneNames: geneNames, fullName: fullName);
        }

        // Builds the PSM for a set of equally scoring hypotheses (one per protein/start)
        private static PeptideSpectralMatch BuildPsm(bool expectUnambiguous, params (Protein Protein, int Start, int Length)[] hypotheses)
        {
            var peptides = hypotheses.Select(h => new PeptideWithSetModifications(h.Protein, new DigestionParams(),
                h.Start, h.Start + h.Length - 1, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0)).ToList();

            var scan = new Ms2ScanWithSpecificMass(
                new MsDataScan(new MzSpectrum(new double[,] { }), 0, 0, true, Polarity.Positive,
                    0, new MzLibUtil.MzRange(0, 0), "", MZAnalyzerType.FTICR, 0, null, null, ""),
                peptides[0].MonoisotopicMass.ToMz(1), 1, "", new CommonParameters());

            var psm = new PeptideSpectralMatch(peptides[0], 0, 10, 0, scan, new CommonParameters(), new List<MatchedFragmentIon>());
            foreach (var peptide in peptides.Skip(1))
                psm.AddOrReplace(peptide, 10, 0, true, new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();
            Assert.That(psm.FullSequence, expectUnambiguous ? Is.EqualTo(peptides[0].FullSequence) : Is.Null);
            return psm;
        }

        private static Dictionary<string, string> Columns(SpectralMatch psm)
        {
            var header = SpectralMatch.GetTabSeparatedHeader().Split('\t').ToList();
            var row = psm.ToString(new Dictionary<string, int>()).Split('\t');
            Assert.That(row.Length, Is.EqualTo(header.Count));
            return header.Zip(row).ToDictionary(p => p.First, p => p.Second);
        }

        private static Dictionary<string, string> WriteColumns(params (Protein Protein, int Start)[] hypotheses) =>
            Columns(BuildPsm(true, hypotheses.Select(h => (h.Protein, h.Start, Peptide.Length)).ToArray()));

        private static (string Accession, string Residues) WriteRow(params (Protein Protein, int Start)[] hypotheses)
        {
            var c = WriteColumns(hypotheses);
            return (c[SpectrumMatchFromTsvHeader.Accession], c[SpectrumMatchFromTsvHeader.StartAndEndResiduesInFullSequence]);
        }

        private static (string Accession, string Residues, string Name, string Gene, string Organism, string Ambiguity) ProteinColumns(
            Dictionary<string, string> c) =>
            (c[SpectrumMatchFromTsvHeader.Accession], c[SpectrumMatchFromTsvHeader.StartAndEndResiduesInFullSequence],
                c[SpectrumMatchFromTsvHeader.Name], c[SpectrumMatchFromTsvHeader.GeneName],
                c[SpectrumMatchFromTsvHeader.OrganismName], c[SpectrumMatchFromTsvHeader.AmbiguityLevel]);

        private static Protein Named(string accession, string gene, string organism, int length, params int[] starts) =>
            ProteinWithPeptideAt(accession, length, gene, organism, "Name " + accession, Peptide, starts);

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

        [Test]
        public static void SharedPeptide_TandemRepeat_NameGeneOrganismAlignedWithAccession()
        {
            var p1 = Named("P1", "GENE1", "Mouse", 40, 1, 20);
            var p2 = Named("P2", "GENE2", "Human", 40, 1);

            var c = ProteinColumns(WriteColumns((p1, 1), (p1, 20), (p2, 1)));

            Assert.Multiple(() =>
            {
                Assert.That(c.Accession, Is.EqualTo("P1|P1|P2"));
                Assert.That(c.Residues, Is.EqualTo("[1 to 8]|[20 to 27]|[1 to 8]"));
                Assert.That(c.Name, Is.EqualTo("Name P1|Name P1|Name P2"));
                Assert.That(c.Gene, Is.EqualTo("primary:GENE1|primary:GENE1|primary:GENE2"));
                Assert.That(c.Organism, Is.EqualTo("Mouse|Mouse|Human"));
            });
        }

        [Test]
        public static void SharedPeptide_SameRange_GenesPartiallyCollapse_OneGenePerAccession()
        {
            var p1 = Named("P1", "G1", "Mouse", 80, 10);
            var p2 = Named("P2", "G1", "Mouse", 80, 10);
            var p3 = Named("P3", "G2", "Mouse", 80, 10);

            var c = ProteinColumns(WriteColumns((p1, 10), (p2, 10), (p3, 10)));

            Assert.Multiple(() =>
            {
                Assert.That(c.Accession, Is.EqualTo("P1|P2|P3"));
                Assert.That(c.Residues, Is.EqualTo("[10 to 17]"));
                Assert.That(c.Name, Is.EqualTo("Name P1|Name P2|Name P3"));
                Assert.That(c.Gene, Is.EqualTo("primary:G1|primary:G1|primary:G2"));
                Assert.That(c.Organism, Is.EqualTo("Mouse"));
                Assert.That(c.Ambiguity, Is.EqualTo("2D"));
            });
        }

        [Test]
        public static void SharedPeptide_AllSameGeneAndName_SingleValues()
        {
            var p1 = ProteinWithPeptideAt("P1", 80, "G1", "Mouse", "Same name", Peptide, 10);
            var p2 = ProteinWithPeptideAt("P2", 80, "G1", "Mouse", "Same name", Peptide, 10);
            var p3 = ProteinWithPeptideAt("P3", 80, "G1", "Mouse", "Same name", Peptide, 50);

            var c = ProteinColumns(WriteColumns((p1, 10), (p2, 10), (p3, 50)));

            Assert.Multiple(() =>
            {
                Assert.That(c.Accession, Is.EqualTo("P1|P2|P3"));
                Assert.That(c.Residues, Is.EqualTo("[10 to 17]|[10 to 17]|[50 to 57]"));
                Assert.That(c.Name, Is.EqualTo("Same name"));
                Assert.That(c.Gene, Is.EqualTo("primary:G1"));
                Assert.That(c.Organism, Is.EqualTo("Mouse"));
                Assert.That(c.Ambiguity, Is.EqualTo("1"));
            });
        }

        [Test]
        public static void SingleProtein_TandemRepeat_NameGeneOrganismUnchanged()
        {
            var p1 = Named("P1", "G1", "Mouse", 40, 1, 20);

            var c = ProteinColumns(WriteColumns((p1, 1), (p1, 20)));

            Assert.Multiple(() =>
            {
                Assert.That(c.Accession, Is.EqualTo("P1"));
                Assert.That(c.Residues, Is.EqualTo("[1 to 8]|[20 to 27]"));
                Assert.That(c.Name, Is.EqualTo("Name P1"));
                Assert.That(c.Gene, Is.EqualTo("primary:G1"));
                Assert.That(c.Organism, Is.EqualTo("Mouse"));
                Assert.That(c.Ambiguity, Is.EqualTo("1"));
            });
        }

        [Test]
        public static void AmbiguousFullSequence_PerHypothesisColumnsUnchanged()
        {
            // PEPTIDEK and PEPTLDEK are isobaric, so the row has no single full sequence; hypotheses are ordered by sequence
            var p1 = Named("P1", "G1", "Mouse", 80, 10);
            var p2 = ProteinWithPeptideAt("P2", 80, "G1", "Mouse", "Name P2", "PEPTLDEK", 10);
            var p3 = Named("P3", "G2", "Human", 80, 30);

            var c = ProteinColumns(Columns(BuildPsm(false, (p1, 10, 8), (p2, 10, 8), (p3, 30, 8))));

            Assert.Multiple(() =>
            {
                Assert.That(c.Accession, Is.EqualTo("P1|P3|P2"));
                Assert.That(c.Residues, Is.EqualTo("[10 to 17]|[30 to 37]|[10 to 17]"));
                Assert.That(c.Name, Is.EqualTo("Name P1|Name P3|Name P2"));
                Assert.That(c.Gene, Is.EqualTo("primary:G1|primary:G2|primary:G1"));
                Assert.That(c.Organism, Is.EqualTo("Mouse|Human|Mouse"));
            });
        }

        [Test]
        public static void ReadBack_ProteinGroupInfosPairEachAccessionWithItsOwnGeneAndOrganism()
        {
            var genes = new Dictionary<string, (string Gene, string Organism)>
            {
                ["P1"] = ("GENE1", "Mouse"), ["P2"] = ("GENE2", "Human"),
                ["Q1"] = ("G1", "Mouse"), ["Q2"] = ("G1", "Mouse"), ["Q3"] = ("G2", "Mouse"),
            };
            Protein Make(string acc, int length, params int[] starts) => Named(acc, genes[acc].Gene, genes[acc].Organism, length, starts);

            var p1 = Make("P1", 40, 1, 20);
            var q1 = Make("Q1", 80, 10);
            var psms = new[]
            {
                BuildPsm(true, (p1, 1, 8), (p1, 20, 8), (Make("P2", 40, 1), 1, 8)),
                BuildPsm(true, (q1, 10, 8), (Make("Q2", 80, 10), 10, 8), (Make("Q3", 80, 10), 10, 8)),
            };
            foreach (var psm in psms)
                psm.PsmFdrInfo = new FdrInfo(); // the reader needs a parseable QValue

            string path = Path.Combine(TestContext.CurrentContext.TestDirectory,
                "AccessionGeneRoundTrip_" + Guid.NewGuid().ToString("N") + ".psmtsv");
            try
            {
                File.WriteAllLines(path, new[] { SpectralMatch.GetTabSeparatedHeader() }
                    .Concat(psms.Select(p => p.ToString(new Dictionary<string, int>()))));

                var readBack = SpectrumMatchTsvReader.ReadPsmTsv(path, out var warnings);

                Assert.That(warnings, Is.Empty);
                Assert.That(readBack, Has.Count.EqualTo(2));
                Assert.Multiple(() =>
                {
                    foreach (var record in readBack)
                    {
                        Assert.That(record.ProteinGroupInfos, Has.Count.EqualTo(3));
                        foreach (var (accession, gene, organism) in record.ProteinGroupInfos)
                        {
                            Assert.That(gene, Is.EqualTo("primary:" + genes[accession].Gene), $"gene paired with {accession}");
                            Assert.That(organism, Is.EqualTo(genes[accession].Organism), $"organism paired with {accession}");
                        }
                    }
                });
            }
            finally
            {
                if (File.Exists(path))
                    File.Delete(path);
            }
        }
    }
}
