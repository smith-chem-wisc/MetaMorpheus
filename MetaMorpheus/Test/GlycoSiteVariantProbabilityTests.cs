using EngineLayer;
using EngineLayer.DatabaseLoading;
using EngineLayer.GlycoSearch;
using EngineLayer.ModSearch;
using MassSpectrometry;
using Nett;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// O-Pair's site probabilities must cover every Ser and Thr that could carry the glycan.
    /// </summary>
    /// <remarks>
    /// <para><b>The bug this guards.</b> A glycan is loaded once for S and once for T, so one set of glycans is searched as
    /// several boxes. The search kept only the best-scoring box, and the probabilities were computed from it alone: when the
    /// S box won by a sliver of intensity, the T sites got no probability at all, and the S site was reported as certain.</para>
    /// <para><b>The data.</b> One EThcD spectrum of leukosialin (P16150), TTGSLEPSSGASGPQVSSVK with several O-glycans.</para>
    /// </remarks>
    [TestFixture]
    [NonParallelizable] // the glyco search and these tests write process-wide glycan state
    public static class GlycoSiteVariantProbabilityTests
    {
        private const string Peptide = "TTGSLEPSSGASGPQVSSVK";

        private static string GlycoTestData(string fileName) => Path.Combine(TestContext.CurrentContext.TestDirectory, "GlycoTestData", fileName);

        private static string Spectrum => GlycoTestData("2019_09_16_StcEmix_35trig_EThcD25_rep1_9906.mgf");

        /// <summary>Loads O-glycans from structures and returns the boxes of up to <paramref name="maxGlycans"/> of them.</summary>
        private static GlycanBox[] LoadBoxes(int maxGlycans)
        {
            GlycanBox.GlobalOGlycans = GlycanDatabase.LoadGlycan(GlycoTestData("OGlycan.gdb"), true, true).ToArray();
            return GlycanBox.BuildOGlycanBoxes(maxGlycans).ToArray();
        }

        private static GlycanBox Box(GlycanBox[] boxes, params (string Structure, string Motif)[] glycans)
        {
            var wanted = glycans.Select(g => g.Structure + g.Motif).OrderBy(g => g).ToList();
            return boxes.Single(b => b.ModIds.Select(id => GlycanBox.GlobalOGlycans[id].Struc + GlycanBox.GlobalOGlycans[id].Target)
                .OrderBy(g => g).SequenceEqual(wanted));
        }

        /// <summary>
        /// End to end: every glycan is given a probability on both residue types. The best site of the largest glycan is
        /// then no longer above O-Pair's 0.75 cutoff, as it was (0.807) while T1 and T2 could not be considered for it.
        /// </summary>
        [Test]
        public static void OGlycoSearch_GivesEveryGlycanAProbabilityOnBothSerAndThr()
        {
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, nameof(GlycoSiteVariantProbabilityTests));
            try
            {
                if (Directory.Exists(outputFolder))
                    Directory.Delete(outputFolder, true);
                var task = Toml.ReadFile<GlycoSearchTask>(GlycoTestData("GlycoSearchTaskconfigOGlycoTest_Run.toml"), MetaMorpheusTask.tomlConfig);
                new EverythingRunnerEngine(new List<(string, MetaMorpheusTask)> { ("Task", task) }, new List<string> { Spectrum },
                    new List<DbForTask> { new DbForTask(GlycoTestData("P16150.fasta"), false) }, outputFolder).Run();

                string[] lines = File.ReadAllLines(Path.Combine(outputFolder, "Task", "oglyco.psmtsv"));
                string[] header = lines[0].Split('\t');
                string[] psm = lines.Skip(1).Select(l => l.Split('\t')).Single(f => f[Array.IndexOf(header, "Base Sequence")] == Peptide);

                // {@site[glycan id,probability][...]}{@site...}; sites are one-based. The ids of one glycan on S and on T differ.
                var probabilities = Regex.Matches(psm[Array.IndexOf(header, "All SiteSpecific Localization Probability")], @"\{@(\d+)((?:\[[^\]]+\])+)\}")
                    .SelectMany(site => Regex.Matches(site.Groups[2].Value, @"\[(\d+),([^\]]+)\]").Select(pair => (
                        Residue: Peptide[int.Parse(site.Groups[1].Value) - 1],
                        Glycan: GlycanBox.GlobalOGlycans[int.Parse(pair.Groups[1].Value)].Struc,
                        Probability: double.Parse(pair.Groups[2].Value, CultureInfo.InvariantCulture))))
                    .ToLookup(p => p.Glycan);

                // Three sets of glycans tie on this spectrum; the largest glycan is in all of them, once.
                foreach (var glycan in probabilities)
                {
                    Assert.That(glycan.Select(p => p.Residue).Distinct(), Is.EquivalentTo(new[] { 'S', 'T' }), glycan.Key);
                }
                var largest = probabilities["(N(H)(N(H(A))(F)))"].ToList();
                Assert.That(largest.Sum(p => p.Probability), Is.EqualTo(1).Within(0.005));
                Assert.That(largest.Max(p => p.Probability), Is.EqualTo(0.589).Within(0.001));
            }
            finally
            {
                if (Directory.Exists(outputFolder))
                    Directory.Delete(outputFolder, true);
            }
        }

        /// <summary>
        /// Pooling the routes of a box's site variants gives exactly the probabilities of one graph in which every S and T
        /// is open to every glycan, which is how sites were scored before glycans were split by motif.
        /// </summary>
        [Test]
        public static void SiteVariantsTogether_GiveTheProbabilitiesOfOneSharedGraph()
        {
            GlycanBox[] boxes = LoadBoxes(2);
            GlycanBox onSerine = Box(boxes, ("(N)", "S"), ("(N(H))", "S"));
            List<GlycanBox> variants = boxes.Where(onSerine.HasSameGlycansAs).ToList();
            Assert.That(variants.Count, Is.EqualTo(4), "each of the two glycans on S or on T");

            var parameters = new CommonParameters(dissociationType: DissociationType.EThcD, trimMsMsPeaks: false);
            var scan = MetaMorpheusTask.GetMs2Scans(new MyFileManager(true).LoadFile(Spectrum, parameters), Spectrum, parameters).First();
            var peptide = new Protein(Peptide, "P16150").Digest(new DigestionParams(minPeptideLength: 1), new List<Modification>(), new List<Modification>())
                .First(p => p.BaseSequence == Peptide);
            var products = new List<Product>();
            peptide.Fragment(DissociationType.ETD, FragmentationTerminus.Both, products);

            Dictionary<(int Site, string Glycan), double> Probabilities(SortedDictionary<int, string> sites, IEnumerable<GlycanBox> graphBoxes)
            {
                var routes = new List<Route>();
                foreach (GlycanBox box in graphBoxes)
                {
                    var graph = new LocalizationGraph(sites, box, box.ChildGlycanBoxes, 0);
                    LocalizationGraph.LocalizeOGlycan(graph, scan, parameters.ProductMassTolerance, products);
                    routes.AddRange(LocalizationGraph.GetAllPaths_CalP(graph, 0.05, products.Count));
                }
                return LocalizationGraph.CalProbabilityForModSitePair(routes)
                    .ToDictionary(p => (p.Key.SiteIndex, GlycanBox.GlobalOGlycans[p.Key.ModId].Struc), p => p.Value);
            }

            var sites = GlycoSpectralMatch.GetPossibleModSites(peptide, new[] { "S", "T" });
            var allOpen = new SortedDictionary<int, string>(sites.ToDictionary(s => s.Key, _ => "S"));
            var pooled = Probabilities(sites, variants);
            var shared = Probabilities(allOpen, new[] { onSerine });

            Assert.That(pooled.Keys, Is.EquivalentTo(shared.Keys));
            Assert.That(pooled.Values.Distinct().Count(), Is.GreaterThan(2), "premise: the spectrum separates some sites");
            foreach (var site in shared)
            {
                Assert.That(pooled[site.Key], Is.EqualTo(site.Value).Within(1e-9), site.Key.ToString());
            }
        }

        /// <summary>
        /// Only the residue types may differ: not which glycans there are, nor how many.
        /// </summary>
        [Test]
        public static void HasSameGlycansAs_IgnoresResidueTypesOnly()
        {
            GlycanBox[] boxes = LoadBoxes(2);
            GlycanBox box = Box(boxes, ("(N)", "S"), ("(N(H))", "T"));

            Assert.That(box.HasSameGlycansAs(Box(boxes, ("(N)", "T"), ("(N(H))", "S"))), Is.True, "residue types swapped");
            Assert.That(box.HasSameGlycansAs(Box(boxes, ("(N)", "S"), ("(N)", "T"))), Is.False, "another glycan");
            Assert.That(box.HasSameGlycansAs(Box(boxes, ("(N(H))", "T"))), Is.False, "fewer glycans");
            // HexNAc2Hex: the same composition and mass, as one glycan rather than two
            Assert.That(box.HasSameGlycansAs(Box(boxes, ("(N(H)(N))", "S"))), Is.False, "one glycan of the same total mass");
        }
    }
}
