using Chemistry;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using NUnit.Framework;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// Two fixed modifications on one residue: digestion applies only one, and the user is told which.
    /// </summary>
    [TestFixture]
    [NonParallelizable] // subscribes to the static MetaMorpheusTask.WarnHandler
    public static class FixedModificationConflictsTests
    {
        private static Modification Mod(string motif, string location, string formula, string id = null, string type = "Test")
        {
            ModificationMotif.TryGetMotif(motif, out var target);
            return new Modification(_originalId: id ?? formula, _modificationType: type, _target: target,
                _locationRestriction: location, _chemicalFormula: ChemicalFormula.ParseFormula(formula));
        }

        /// <summary>The modification at each position of every peptide of a protein that has each motif used below.</summary>
        private static Dictionary<(int, int, int), Modification> Digest(params Modification[] fixedMods) =>
            new Protein("MCNASKPEPCTIDEKNGTCIKLQDWEKMCAK", "P1")
                .Digest(new DigestionParams(minPeptideLength: 1), fixedMods.ToList(), new List<Modification>())
                .SelectMany(p => p.AllModsOneIsNterminus.Select(m => (p.OneBasedStartResidue, p.OneBasedEndResidue, m.Key, m.Value)))
                .Distinct()
                .ToDictionary(m => (m.OneBasedStartResidue, m.OneBasedEndResidue, m.Key), m => m.Value);

        [TestCase("C", "C", "C")]
        [TestCase("X", "C", "C")]
        [TestCase("C", "X", "C")]
        [TestCase("N", "Nxs", "Nxs")]
        [TestCase("mC", "Cn", "mCn")]
        [TestCase("B", "N", "N")]
        [TestCase("D", "B", "D")]
        [TestCase("Z", "Q", "Q")]
        [TestCase("L", "J", "L")]
        [TestCase("C", "U", null)]
        [TestCase("Nxs", "Nxt", null)]
        [TestCase("B", "Z", null)]
        public static void ResidueConflictIsReportedExactlyWhenDigestionDropsAModification(string firstMotif, string secondMotif, string sharedMotif)
        {
            var first = Mod(firstMotif, "Anywhere.", "O1");
            var second = Mod(secondMotif, "Anywhere.", "C6H7N1O2");

            // where both fit, digestion keeps the later one
            var bothFit = Digest(first).Keys.Intersect(Digest(second).Keys).ToList();
            var together = Digest(first, second);
            Assert.That(bothFit.Any(), Is.EqualTo(sharedMotif != null), "premise: the test protein tells the two cases apart");
            Assert.That(bothFit.Select(place => together[place]), Is.All.EqualTo(second));

            // and one that fits nowhere else is never applied, so it is not listed as used
            var applied = FixedModificationConflicts.WithoutNeverApplied(new[] { first, second });
            Assert.That(applied.Where(mod => Digest(mod).Any()), Is.EquivalentTo(together.Values.Distinct()));

            var messages = FixedModificationConflicts.Describe(new[] { first, second });
            Assert.That(messages, sharedMotif == null
                ? Is.Empty
                : Is.EqualTo(new[]
                {
                    $"Fixed modification O1 on {firstMotif} (Test) will not be applied to {sharedMotif}. C6H7N1O2 on {secondMotif} (Test) will be used there instead, " +
                    "because a residue can carry only one fixed modification. Remove the one your sample does not have or, if a residue carries both, replace them with one custom modification of their combined mass."
                }));
        }

        [TestCase("Peptide N-terminal.", "Peptide N-terminal.", true)]
        [TestCase("Peptide C-terminal.", "Peptide C-terminal.", true)]
        [TestCase("N-terminal.", "N-terminal.", true)]
        [TestCase("N-terminal.", "Peptide N-terminal.", false)] // the protein's terminus is preferred on purpose
        [TestCase("Peptide N-terminal.", "Anywhere.", false)] // the terminus and the first residue are two places
        [TestCase("Anywhere.", "Peptide N-terminal.", false)]
        [TestCase("Peptide N-terminal.", "Peptide C-terminal.", false)]
        public static void TerminusConflict(string firstLocation, string secondLocation, bool conflict)
        {
            var mods = new[] { Mod("X", firstLocation, "O1"), Mod("X", secondLocation, "C6H7N1O2") };
            var applied = FixedModificationConflicts.WithoutNeverApplied(mods);
            Assert.That(applied, Is.EqualTo(conflict ? new[] { mods[1] } : mods));
            Assert.That(applied, Is.EquivalentTo(Digest(mods).Values.Distinct()), "the ones digestion uses");

            var messages = FixedModificationConflicts.Describe(mods);
            Assert.That(messages, conflict
                ? Is.EqualTo(new[]
                {
                    $"Fixed modification O1 on X (Test) will not be applied to X ({firstLocation.TrimEnd('.')}). C6H7N1O2 on X (Test) will be used there instead, " +
                    "because a terminus can carry only one fixed modification. Remove the one your sample does not have or, if a terminus carries both, replace them with one custom modification of their combined mass."
                })
                : Is.Empty);
        }

        /// <summary>
        /// With three, the one named must be the one digestion uses, also where that one has the mass of the modification that lost.
        /// </summary>
        [Test, Combinatorial]
        public static void OfThreeModificationsTheWarningsNameTheOneDigestionUses(
            [Values("C C C", "X C X", "X C C", "C X C", "X X C", "X C K", "N N Nxs", "N Nxs N", "X N Nxs")] string motifs,
            [Values("O1 O2 O1", "O1 O2 O3", "O3 O2 O1", "O1 O1 O2", "O1 O2 O2")] string formulas)
        {
            var mods = new[] { "First", "Middle", "Last" }
                .Zip(motifs.Split(' '), formulas.Split(' ')).Select(m => Mod(m.Second, "Anywhere.", m.Third, m.First)).ToArray();

            // at every place, what digestion used against what it did not use and has another mass
            var together = Digest(mods);
            var lostTo = mods.SelectMany(mod => Digest(mod).Keys
                    .Where(place => Math.Abs(together[place].MonoisotopicMass.Value - mod.MonoisotopicMass.Value) > 0.001)
                    .Select(place => (mod.OriginalId, together[place].OriginalId)))
                .Distinct();

            var warned = FixedModificationConflicts.Describe(mods)
                .Select(message => Regex.Match(message, @"^Fixed modification (\w+) on \w+ \(Test\) will not be applied to \w+\. (\w+) on \w+ \(Test\) will be used"))
                .Select(match => (match.Groups[1].Value, match.Groups[2].Value));
            Assert.That(warned, Is.EquivalentTo(lostTo));
        }

        /// <summary>The same for a terminus: of those with one location restriction, digestion uses the last that fits.</summary>
        [Test, Combinatorial]
        public static void OfThreeModificationsOfATerminusTheWarningsNameTheOneDigestionUses(
            [Values("Peptide N-terminal.", "N-terminal.")] string location,
            [Values("X X X", "X M X", "X M M", "M X M", "X X M", "M M X")] string motifs)
        {
            var mods = new[] { "First", "Middle", "Last" }
                .Zip(motifs.Split(' '), new[] { "O1", "O2", "O3" }).Select(m => Mod(m.Second, location, m.Third, m.First)).ToArray();

            var together = Digest(mods);
            var lostTo = mods.SelectMany(mod => Digest(mod).Keys.Where(place => together[place] != mod).Select(place => (mod.OriginalId, together[place].OriginalId))).Distinct();

            var warned = FixedModificationConflicts.Describe(mods)
                .Select(message => Regex.Match(message, @"^Fixed modification (\w+) on \w+ \(Test\) will not be applied to \w+ \((Peptide )?N-terminal\)\. (\w+) on \w+ \(Test\) will be used"))
                .Select(match => (match.Groups[1].Value, match.Groups[3].Value));
            Assert.That(warned, Is.EquivalentTo(lostTo));
            Assert.That(FixedModificationConflicts.WithoutNeverApplied(mods), Is.EquivalentTo(together.Values.Distinct()));
        }

        /// <summary>
        /// A protease's own modification (CNBr's homoserine lactone) has the location restriction of a terminus, but digestion puts it
        /// on the residue at the cut, so one of the terminus itself is applied beside it. Neither is a conflict or left out.
        /// </summary>
        [Test]
        public static void AProteaseModificationDoesNotCompeteWithOneOfTheTerminus(
            [Values("Peptide N-terminal.", "Peptide C-terminal.")] string location, [Values] bool proteaseFirst)
        {
            var mods = new List<Modification> { Mod("X", location, "O1", type: "Protease"), Mod("X", location, "O2") };
            if (!proteaseFirst)
            {
                mods.Reverse();
            }

            Assert.That(Digest(mods.ToArray()).Values.Distinct(), Is.EquivalentTo(mods), "premise: digestion applies both");
            Assert.That(FixedModificationConflicts.WithoutNeverApplied(mods), Is.EqualTo(mods));
            Assert.That(FixedModificationConflicts.Describe(mods), Is.Empty);
        }

        /// <summary>
        /// On X, N and Nxs, the one on N wins at N but not at Nxs, where the one on Nxs does: the message about N names that
        /// exception, and the two messages about Nxs name its winner. At N3 (an Nxs) of the test protein, digestion uses Last;
        /// at N16 (not one), Middle.
        /// </summary>
        [Test]
        public static void AWinnerThatLosesSomeOfItsPlacesToALaterOneIsNamedWithTheException()
        {
            var mods = new[] { Mod("X", "Anywhere.", "O1", "First"), Mod("N", "Anywhere.", "O2", "Middle"), Mod("Nxs", "Anywhere.", "O3", "Last") };

            var messages = FixedModificationConflicts.Describe(mods);

            Assert.That(messages.Select(m => m[..m.IndexOf(", because", StringComparison.Ordinal)]), Is.EqualTo(new[]
            {
                "Fixed modification First on X (Test) will not be applied to N. Middle on N (Test) will be used there instead, except at Nxs",
                "Fixed modification First on X (Test) will not be applied to Nxs. Last on Nxs (Test) will be used there instead",
                "Fixed modification Middle on N (Test) will not be applied to Nxs. Last on Nxs (Test) will be used there instead",
            }));
            // a peptide's modification keys count its N-terminus as 1, so residue r of the peptide is key r + 1
            var used = Digest(mods).Select(m => (Position: m.Key.Item1 + m.Key.Item3 - 2, m.Value.OriginalId)).Where(m => m.Position is 3 or 16).Distinct();
            Assert.That(used, Is.EquivalentTo(new[] { (3, "Last"), (16, "Middle") }));
        }

        /// <summary>
        /// The same for a terminus: on X, X and M, the second is used on every peptide but one starting with M, which gets the third.
        /// <see cref="OfThreeModificationsOfATerminusTheWarningsNameTheOneDigestionUses"/> checks these motifs against digestion.
        /// </summary>
        [Test]
        public static void AWinnerOfATerminusIsNamedWithTheExceptionToo()
        {
            const string location = "Peptide N-terminal.";
            var messages = FixedModificationConflicts.Describe(new[] { Mod("X", location, "O1", "First"), Mod("X", location, "O2", "Middle"), Mod("M", location, "O3", "Last") });

            Assert.That(messages.Select(m => m[..m.IndexOf(", because", StringComparison.Ordinal)]), Is.EqualTo(new[]
            {
                "Fixed modification First on X (Test) will not be applied to X (Peptide N-terminal). Middle on X (Test) will be used there instead, except at M",
                "Fixed modification First on X (Test) will not be applied to M (Peptide N-terminal). Last on M (Test) will be used there instead",
                "Fixed modification Middle on X (Test) will not be applied to M (Peptide N-terminal). Last on M (Test) will be used there instead",
            }));
        }

        /// <summary>Every peptide gets Last. First is not used either, but it has Last's mass, so the search is the same and only Middle is reported.</summary>
        [Test]
        public static void OfThreeModificationsOfATerminusOneWithTheMassOfTheUsedOneIsNotReported()
        {
            var messages = FixedModificationConflicts.Describe(new[]
            {
                Mod("X", "Peptide N-terminal.", "O1", "First"), Mod("X", "Peptide N-terminal.", "O2", "Middle"), Mod("X", "Peptide N-terminal.", "O1", "Last")
            });
            Assert.That(messages.Single(), Does.StartWith("Fixed modification Middle on X (Test) will not be applied to X (Peptide N-terminal). Last on X (Test) will be used there instead"));
        }

        [Test]
        public static void EqualMassesAreNotReported()
        {
            Assert.That(FixedModificationConflicts.Describe(new[] { Mod("C", "Anywhere.", "C2H3N1O1"), Mod("C", "Anywhere.", "H3C2O1N1") }), Is.Empty);
        }

        /// <summary>A label's own modifications (its K and N-terminal forms, say) are made to be used together, with the default fixed ones.</summary>
        [Test]
        public static void NoShippedMultiplexLabelConflictsWithItselfOrTheDefaults()
        {
            var defaults = GlobalVariables.AllModsKnown.Where(m => m.ModificationType == "Common Fixed").ToList();
            var labels = GlobalVariables.AllModsKnown.Where(m => m.ModificationType == "Multiplex Label").GroupBy(m => m.OriginalId).ToList();
            Assert.That(defaults, Is.Not.Empty);
            Assert.That(labels, Is.Not.Empty);
            Assert.That(labels.SelectMany(label => FixedModificationConflicts.Describe(defaults.Concat(label))), Is.Empty);
        }

        /// <summary>A task reports the conflict whatever the order in its settings file, and the default settings report nothing.</summary>
        [Test]
        public static void TaskWarnsAboutASecondCysteineReagent()
        {
            var defaultMods = new CommonParameters().ListOfModsFixed.ToList();
            var reagent = ("Unimod", "Nethylmaleimide on C");

            Assert.That(WarningsOfTaskWith(defaultMods), Is.Empty);
            Assert.That(WarningsOfTaskWith(defaultMods.Append(reagent)), Is.EqualTo(WarningsOfTaskWith(defaultMods.Prepend(reagent))));
            Assert.That(WarningsOfTaskWith(defaultMods.Append(reagent)), Is.EqualTo(new[]
            {
                "Fixed modification Carbamidomethyl on C (Common Fixed) will not be applied to C. Nethylmaleimide on C (Unimod) will be used there instead, " +
                "because a residue can carry only one fixed modification. Remove the one your sample does not have or, if a residue carries both, replace them with one custom modification of their combined mass."
            }));
        }

        /// <summary>The files that describe a search name only the fixed modifications it applied.</summary>
        [Test]
        public static void OutputsDoNotNameAFixedModificationThatWasNeverApplied()
        {
            string testData = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData");
            string output = Path.Combine(TestContext.CurrentContext.TestDirectory, nameof(OutputsDoNotNameAFixedModificationThatWasNeverApplied));
            var task = new SearchTask
            {
                SearchParameters = new SearchParameters { WriteSdrf = true, WritePepXml = true, DoLabelFreeQuantification = false },
                CommonParameters = new CommonParameters(listOfModsFixed: new CommonParameters().ListOfModsFixed.Append(("Unimod", "Nethylmaleimide on C")))
            };
            Directory.CreateDirectory(output);
            task.RunTask(output, new List<DbForTask> { new DbForTask(Path.Combine(testData, "smalldb.fasta"), false) },
                new List<string> { Path.Combine(testData, "SmallCalibratible_Yeast.mzML") }, "");

            Assert.That(File.ReadAllText(Path.Combine(output, "AutoGeneratedManuscriptProse.txt")),
                Does.Contain("fixed modifications = Carbamidomethyl on U, Nethylmaleimide on C; "));

            string pepXml = File.ReadAllText(Directory.GetFiles(output, "*.pep.XML", SearchOption.AllDirectories).Single());
            Assert.That(pepXml, Does.Contain("Fixed Modifications: Nethylmaleimide on C").And.Not.Contain("Fixed Modifications: Carbamidomethyl on C"));

            string mzId = File.ReadAllText(Directory.GetFiles(output, "*.mzID", SearchOption.AllDirectories).Single());
            Assert.That(Regex.Matches(mzId, "fixedMod=\"true\" massDelta=\"(\\d+)\\.\\d+\" residues=\"C\"").Select(m => m.Groups[1].Value), Is.EqualTo(new[] { "125" }));

            string sdrf = File.ReadAllText(Path.Combine(output, "experiment.sdrf.tsv"));
            Assert.That(sdrf, Does.Contain("NT=Nethylmaleimide;").And.Not.Contain("NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;"));

            Directory.Delete(output, true);
        }

        private static List<string> WarningsOfTaskWith(IEnumerable<(string, string)> fixedMods)
        {
            var warnings = new List<string>();
            EventHandler<StringEventArgs> collect = (_, e) => warnings.Add(e.S);
            MetaMorpheusTask.WarnHandler += collect;
            try
            {
                new ModLoadingTask { CommonParameters = new CommonParameters(listOfModsFixed: fixedMods) }.LoadMods();
            }
            finally
            {
                MetaMorpheusTask.WarnHandler -= collect;
            }
            return warnings;
        }

        private class ModLoadingTask : SearchTask
        {
            public void LoadMods() => LoadModifications("", out _, out _, out _);
        }
    }
}
