#nullable enable
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using EngineLayer;
using EngineLayer.DiaLibrarySearch;
using EngineLayer.SpectrumMatch;
using NUnit.Framework;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using UsefulProteomicsDatabases;

namespace Test.DiaLibrarySearch;

/// <summary>
/// Protein inference for the DIA search reuses MetaMorpheus's DDA engines unchanged (ProteinParsimonyEngine, then
/// ProteinScoringAndFdrEngine). The adapter's only job is to present each DIA peptide as the spectral match those
/// engines expect: mapped to every protein that yields it, carrying its peptide q-value and a positive score.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaProteinInferenceTests
{
    // Three proteins. LLLLLK is shared by A and B; EEEEER is unique to A, GGGGGR to B, and VVVVVK and TTTTTR to C.
    private static readonly List<Protein> Targets =
    [
        new("LLLLLKEEEEER", "A"),
        new("LLLLLKGGGGGR", "B"),
        new("VVVVVKTTTTTR", "C"),
    ];

    private static readonly CommonParameters Parameters = new(digestionParams: new DigestionParams(minPeptideLength: 5));

    private static List<Protein> TargetsAndDecoys() =>
        Targets.Concat(DecoyProteinGenerator.GenerateDecoys(Targets, DecoyType.Reverse)).ToList();

    private static Dictionary<string, List<PeptideWithSetModifications>> Index() =>
        DiaProteinInference.IndexPeptides(TargetsAndDecoys(), Parameters, [], []);

    private static DiaPeptideMatch Peptide(string sequence, double qValue, double score = 5, bool isDecoy = false, int index = 0) =>
        new(sequence, isDecoy, index, score, qValue);

    private static string DecoySequenceOf(string accession) =>
        Index().Where(e => e.Value.All(p => p.Parent.Accession == "DECOY_" + accession)).Select(e => e.Key)
            .OrderBy(s => s, StringComparer.Ordinal).First();

    [Test]
    public void APeptideMapsToEveryProteinThatYieldsIt()
    {
        var index = Index();

        Assert.That(index["LLLLLK"].Select(p => p.Parent.Accession), Is.EquivalentTo(new[] { "A", "B" }));
        Assert.That(index["EEEEER"].Select(p => p.Parent.Accession), Is.EquivalentTo(new[] { "A" }));
        Assert.That(index.Values.SelectMany(v => v).Count(p => p.Parent.IsDecoy), Is.GreaterThan(0), "decoy proteins are digested too");
    }

    /// <summary>
    /// Parsimony as in DDA: the shared peptide is explained by A, which has its own unique peptide, so B (seen only
    /// through the shared peptide) is not reported.
    /// </summary>
    [Test]
    public void ParsimonyExplainsASharedPeptideByTheProteinWithEvidenceOfItsOwn()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("LLLLLK", 0.001, index: 0),
            Peptide("EEEEER", 0.001, index: 1),
            Peptide("VVVVVK", 0.001, index: 2),
            Peptide("TTTTTR", 0.001, index: 3),
        };

        var result = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []);

        var names = result.ProteinGroups.Where(g => !g.IsDecoy).Select(g => g.ProteinGroupName).ToList();
        Assert.That(names, Is.EquivalentTo(new[] { "A", "C" }));
        var a = result.ProteinGroups.Single(g => g.ProteinGroupName == "A");
        Assert.That(a.AllPeptides.Select(p => p.FullSequence), Is.EquivalentTo(new[] { "LLLLLK", "EEEEER" }));
        // Unique among the groups reported: B is dropped, so the shared LLLLLK is A's alone (mzLib #1463, MetaMorpheus 1.1.13)
        Assert.That(a.UniquePeptides.Select(p => p.FullSequence), Is.EquivalentTo(new[] { "LLLLLK", "EEEEER" }));
        Assert.That(result.UnmappedPeptides, Is.EqualTo(0));
    }

    [Test]
    public void ADecoyPeptideMakesADecoyProteinGroup()
    {
        string decoy = DecoySequenceOf("C");
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", 0.001, score: 9, index: 0),
            Peptide(decoy, 0.002, score: 8, isDecoy: true, index: 1),
        };

        var result = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []);

        Assert.That(result.ProteinGroups.Single(g => g.IsDecoy).Proteins.Single().Accession, Is.EqualTo("DECOY_C"));
        Assert.That(result.ProteinGroups.Single(g => !g.IsDecoy).ProteinGroupName, Is.EqualTo("A"));
    }

    /// <summary>Only peptides that pass the q-value threshold count as evidence, exactly as DDA PSMs do.</summary>
    [Test]
    public void PeptidesAboveTheQValueThresholdAreNotEvidence()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", 0.001, index: 0),
            Peptide("VVVVVK", 0.5, index: 1),
        };

        var result = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []);

        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "A" }));
    }

    /// <summary>
    /// The DIA classifier's scores can be negative, and MetaMorpheus drops a spectral match scored at or below zero.
    /// A single order-preserving shift keeps every peptide, and the protein's best peptide is still the best scored.
    /// </summary>
    [Test]
    public void NegativeScoresAreShiftedNotDropped()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", 0.001, score: -1.5, index: 0),
            Peptide("LLLLLK", 0.001, score: -3.0, index: 1),
            Peptide("VVVVVK", 0.001, score: -7.25, index: 2),
        };

        var result = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []);

        Assert.That(result.SpectralMatches.Select(m => m.Score), Is.All.GreaterThan(0));
        Assert.That(result.SpectralMatches.OrderByDescending(m => m.Score).Select(m => m.FullSequence),
            Is.EqualTo(new[] { "EEEEER", "LLLLLK", "VVVVVK" }));
        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "A", "C" }));
    }

    [Test]
    public void EachSpectralMatchCarriesItsPeptideQValueAndPointsBackToItsPrecursor()
    {
        var peptides = new List<DiaPeptideMatch> { Peptide("EEEEER", 0.004, index: 41) };

        var match = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []).SpectralMatches.Single();

        Assert.That(match.FdrInfo.QValue, Is.EqualTo(0.004));
        Assert.That(match.FdrInfo.QValueNotch, Is.EqualTo(0.004));
        Assert.That(match.PeptideFdrInfo.QValue, Is.EqualTo(0.004));
        Assert.That(match.ScanNumber, Is.EqualTo(42), "one-based precursor index");
        Assert.That(match.FullFilePath, Is.EqualTo("run.raw"));
    }

    /// <summary>A peptide the database cannot yield is reported in a count, not silently lost.</summary>
    [Test]
    public void APeptideNoProteinYieldsIsCounted()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", 0.001, index: 0),
            Peptide("WWWWWK", 0.001, index: 1),
        };

        var result = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []);

        Assert.That(result.UnmappedPeptides, Is.EqualTo(1));
        Assert.That(result.UnmappedTargets, Is.EqualTo(1), "the task warns with this count");
        Assert.That(result.SpectralMatches.Select(m => m.FullSequence), Is.EqualTo(new[] { "EEEEER" }));
    }

    /// <summary>
    /// A decoy peptide must land on a decoy protein, a target on a target. A sequence found only on the other side is
    /// unmapped rather than given a label it does not have.
    /// </summary>
    [Test]
    public void APeptideNeverLandsOnAProteinOfTheOtherKind()
    {
        var peptides = new List<DiaPeptideMatch> { Peptide("EEEEER", 0.001, isDecoy: true) };

        var result = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []);

        Assert.That(result.UnmappedPeptides, Is.EqualTo(1));
        Assert.That(result.ProteinGroups, Is.Empty);
    }

    // Peptide-level decoys, as a library made by reversing peptides has them: each pairs with one target sequence.
    private static readonly Dictionary<string, string> TargetOfDecoy = new()
    {
        ["KLLLLL"] = "LLLLLK",
        ["REEEEE"] = "EEEEER",
        ["KVVVVV"] = "VVVVVK",
        ["KWWWWW"] = "WWWWWK",
        ["RGGGGG"] = "GGGGGR",
    };

    private static DiaProteinInferenceResult InferWithInheritedDecoys(List<DiaPeptideMatch> peptides) =>
        DiaProteinInference.Infer(peptides, Targets, Parameters, "run.raw", [], [],
            decoy => TargetOfDecoy.GetValueOrDefault(decoy));

    /// <summary>
    /// A library whose decoys are reversed peptides has no decoy proteins to digest. Each decoy then takes its target's
    /// proteins, as decoys: the decoy of a shared peptide is shared by the same decoy proteins, so the decoy side has
    /// the target side's protein structure and protein FDR stays fair.
    /// </summary>
    [Test]
    public void ADecoyPeptideInheritsItsTargetsProteinsAsDecoys()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("KLLLLL", 0.001, isDecoy: true, index: 0),
            Peptide("REEEEE", 0.001, isDecoy: true, index: 1),
            Peptide("RGGGGG", 0.001, isDecoy: true, index: 2),
            Peptide("KVVVVV", 0.001, isDecoy: true, index: 3),
        };

        var result = InferWithInheritedDecoys(peptides);

        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "DECOY_A", "DECOY_B", "DECOY_C" }));
        foreach (string name in new[] { "DECOY_A", "DECOY_B" })
        {
            var group = result.ProteinGroups.Single(g => g.ProteinGroupName == name);
            Assert.That(group.AllPeptides.Select(p => p.FullSequence), Does.Contain("KLLLLL"), $"the shared decoy is in {name}");
            Assert.That(group.UniquePeptides.Select(p => p.FullSequence), Does.Not.Contain("KLLLLL"));
        }
        Assert.That(result.ProteinGroups, Is.All.Matches<ProteinGroup>(g => g.IsDecoy));
    }

    /// <summary>
    /// For decoys made from decoy proteins the database does not hold (permuted ones, say), the library's recorded
    /// accessions place them: each decoy goes to every decoy protein its entry names, and only there. Here the database
    /// has targets only, so digestion could place none of them.
    /// </summary>
    [Test]
    public void ADecoyPeptideMapsToTheDecoyProteinsItsLibraryEntryNames()
    {
        // mzLib's permuted decoys are named DECOY_<target>_fold<n> (EntrapmentAccession.Format)
        var accessions = new Dictionary<string, string[]>
        {
            ["ELEELK"] = ["DECOY_A_fold1", "DECOY_B_fold1"],
            ["QQQQQR"] = ["DECOY_A_fold1"],
            ["SSSSSK"] = ["DECOY_B_fold1"],
            ["NNNNNR"] = ["DECOY_C_fold1"],
        };
        var peptides = accessions.Keys.Select((s, i) => Peptide(s, 0.001, isDecoy: true, index: i)).ToList();

        var result = DiaProteinInference.Infer(peptides, Targets, Parameters, "run.raw", [], [],
            decoyAccessionsOf: s => accessions.GetValueOrDefault(s));

        Assert.That(result.UnmappedPeptides, Is.Zero);
        Assert.That(result.ProteinGroups, Is.All.Matches<ProteinGroup>(g => g.IsDecoy));
        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "DECOY_A_fold1", "DECOY_B_fold1", "DECOY_C_fold1" }));
        var a = result.ProteinGroups.Single(g => g.ProteinGroupName == "DECOY_A_fold1");
        Assert.That(a.AllPeptides.Select(p => p.FullSequence), Is.EquivalentTo(new[] { "ELEELK", "QQQQQR" }));
        Assert.That(a.AllPeptides.Select(p => p.Parent.BaseSequence.Substring(p.OneBasedStartResidue - 1, p.Length)), Is.EquivalentTo(new[] { "ELEELK", "QQQQQR" }),
            "each decoy sits in its decoy protein's sequence where its positions say");
        var b = result.ProteinGroups.Single(g => g.ProteinGroupName == "DECOY_B_fold1");
        Assert.That(b.AllPeptides.Select(p => p.FullSequence), Is.EquivalentTo(new[] { "ELEELK", "SSSSSK" }));
    }

    /// <summary>
    /// Decoy accessions not prefixed DECOY_ (A_DECOY, B_DECOY) are prefixed, because the picked protein FDR reads the text
    /// before the first '_' as the decoy identifier: unprefixed, every group would strip to "DECOY" and all but one be dropped.
    /// </summary>
    [Test]
    public void UnprefixedDecoyAccessionsArePrefixedSoPickedFdrKeepsThemApart()
    {
        var accessions = new Dictionary<string, string[]> { ["QQQQQR"] = ["A_DECOY"], ["SSSSSK"] = ["B_DECOY"], ["NNNNNR"] = ["C_DECOY"] };
        var peptides = accessions.Keys.Select((s, i) => Peptide(s, 0.001, isDecoy: true, index: i)).ToList();

        var result = DiaProteinInference.Infer(peptides, Targets, Parameters, "run.raw", [], [],
            decoyAccessionsOf: s => accessions.GetValueOrDefault(s));

        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "DECOY_A_DECOY", "DECOY_B_DECOY", "DECOY_C_DECOY" }));
    }

    /// <summary>A decoy whose library entry names no protein is not evidence, and is counted, as an unmapped target is.</summary>
    [Test]
    public void ADecoyItsLibraryNamesNoProteinForIsCounted()
    {
        var peptides = new List<DiaPeptideMatch> { Peptide("ELEELK", 0.001, isDecoy: true, index: 0), Peptide("QQQQQR", 0.001, isDecoy: true, index: 1) };

        var result = DiaProteinInference.Infer(peptides, Targets, Parameters, "run.raw", [], [],
            decoyAccessionsOf: s => s == "ELEELK" ? ["A_DECOY"] : null);

        Assert.That(result.UnmappedPeptides, Is.EqualTo(1));
        Assert.That(result.UnmappedTargets, Is.Zero, "the unmapped peptide is a decoy");
        Assert.That(result.SpectralMatches.Select(m => m.FullSequence), Is.EquivalentTo(new[] { "ELEELK" }));
    }

    /// <summary>
    /// Picked protein FDR (PLAN D4) on a hand-built pair: a protein and its decoy compete, and only the better of the two
    /// counts. With the target better, its decoy is picked away and the target passes; with the decoy better, the decoy is
    /// kept. MetaMorpheus then adds the losing target back with its classic q-value; that value is not asserted, because
    /// the classic pass sorts on BestPeptideQValue and BestPeptideScore before they are set (ProteinScoringAndFdrEngine
    /// assigns them only in the picked loop), so it ranks groups in input order and here gives the losing target 0.
    /// </summary>
    [TestCase(false)]
    [TestCase(true)]
    public void PickedProteinFdrKeepsTheBetterOfATargetAndItsDecoy(bool decoyBetter)
    {
        string decoy = DecoySequenceOf("A");
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", decoyBetter ? 0.002 : 0.001, score: decoyBetter ? 8 : 10, index: 0),
            Peptide(decoy, decoyBetter ? 0.001 : 0.002, score: decoyBetter ? 10 : 8, isDecoy: true, index: 1),
        };

        var result = DiaProteinInference.Infer(peptides, TargetsAndDecoys(), Parameters, "run.raw", [], []);

        var names = result.ProteinGroups.Select(g => g.ProteinGroupName).ToList();
        if (decoyBetter)
        {
            Assert.That(names, Does.Contain("DECOY_A"), "the better decoy is kept");
        }
        else
        {
            Assert.That(names, Does.Not.Contain("DECOY_A"), "the worse decoy is picked away");
            Assert.That(result.ProteinGroups.Single(g => g.ProteinGroupName == "A").QValue, Is.Zero);
        }
    }

    [Test]
    public void DecoysAreMappedOneWayOnly()
    {
        var e = Assert.Throws<ArgumentException>(() => DiaProteinInference.Infer([], Targets, Parameters, "run.raw", [], [],
            targetSequenceOfDecoy: _ => null, decoyAccessionsOf: _ => null));
        Assert.That(e!.Message, Does.Contain("decoy"));
        Assert.Throws<ArgumentException>(() => DiaProteinInference.Infer([], Targets, Parameters, "run.raw", [], [], decoyAccessionsOf: _ => null, libraryProteins: []));
        Assert.Throws<ArgumentException>(() => DiaProteinInference.Infer([], Targets, Parameters, "run.raw", [], [], targetSequenceOfDecoy: _ => null, libraryProteins: []));
    }

    /// <summary>One decoy protein per target protein, whichever of its decoy peptides is seen; and with no other evidence, the shared decoy is explained by DECOY_A, as its target is by A.</summary>
    [Test]
    public void DecoysOfOneProteinShareOneDecoyProtein()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("KLLLLL", 0.001, isDecoy: true, index: 0),
            Peptide("REEEEE", 0.001, isDecoy: true, index: 1),
        };

        var result = InferWithInheritedDecoys(peptides);

        var a = result.ProteinGroups.Single(g => g.ProteinGroupName == "DECOY_A");
        Assert.That(a.Proteins, Has.Count.EqualTo(1));
        Assert.That(a.AllPeptides.Select(p => p.FullSequence), Is.EquivalentTo(new[] { "KLLLLL", "REEEEE" }));
    }

    /// <summary>
    /// Runs digested differently are inferred together, as DDA infers a search's proteases together. Each set's peptides are
    /// placed by that set's own digestion, so EEEEER, which Glu-C does not make, counts for the trypsin set only. One
    /// protein holds its peptides from both, and so does its decoy protein, which both libraries name by one accession. The
    /// lowest score of either set is the one every score is shifted by.
    /// </summary>
    [Test]
    public void PeptidesOfTwoDigestionsAreInferredTogether()
    {
        var gluC = new CommonParameters(digestionParams: new DigestionParams("Glu-C", maxMissedCleavages: 4, minPeptideLength: 5));
        static IReadOnlyList<string> DecoyOfA(string _) => ["DECOY_A_f1"];
        var tryptic = new DiaPeptideSet([Peptide("EEEEER", 0.001, score: -3, index: 0), Peptide("QQQQQR", 0.001, score: 2, isDecoy: true, index: 1)], Parameters, "trypsin.raw", DecoyOfA);
        var byGluC = new DiaPeptideSet([Peptide("LLLLLKE", 0.001, score: 4, index: 0), Peptide("EEEEER", 0.001, score: 1, index: 1), Peptide("QQQQQE", 0.001, score: 3, isDecoy: true, index: 2)],
            gluC, "gluC.raw", DecoyOfA);

        var result = DiaProteinInference.Infer([tryptic, byGluC], Targets, Parameters, [], []);

        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "A", "DECOY_A_f1" }));
        IEnumerable<(string, string)> PeptidesOf(string group) => result.ProteinGroups.Single(g => g.ProteinGroupName == group).AllPeptides
            .Select(p => (p.FullSequence, p.DigestionParams.DigestionAgent.Name));
        Assert.That(PeptidesOf("A"), Is.EquivalentTo(new[] { ("EEEEER", "trypsin"), ("LLLLLKE", "Glu-C") }));
        Assert.That(PeptidesOf("DECOY_A_f1"), Is.EquivalentTo(new[] { ("QQQQQR", "trypsin"), ("QQQQQE", "Glu-C") }));
        Assert.That(result.UnmappedTargets, Is.EqualTo(1), "EEEEER, in the Glu-C set");
        Assert.That(result.SpectralMatches.Select(m => (m.FullFilePath, m.Score)), Is.EquivalentTo(new[] { ("trypsin.raw", 1.0), ("trypsin.raw", 6.0), ("gluC.raw", 8.0), ("gluC.raw", 7.0) }));
    }

    /// <summary>
    /// A peptide scored in two groups of runs of one protease is one spectral match, its best, so its protein's count of them
    /// is what the same runs give in one group. Another protease's is evidence of its own, as parsimony takes it, and a decoy
    /// of the same sequence takes no target's place.
    /// </summary>
    [TestCase(false)]
    [TestCase(true)]
    public void APeptideOfTwoSetsOfOneProteaseIsCountedOnce(bool fromLibrary)
    {
        static CommonParameters By(string protease, int missedCleavages) => new(digestionParams: new DigestionParams(protease, maxMissedCleavages: missedCleavages, minPeptideLength: 5));
        DiaPeptideSet Set(string run, CommonParameters settings, params DiaPeptideMatch[] peptides) => fromLibrary
            ? new(peptides, settings, run, LibraryProteins: peptides.Select(p => new LibraryPeptideProteins(p.FullSequence, p.IsDecoy, ["A"])).ToList())
            : new(peptides, settings, run, _ => ["DECOY_A"]);

        DiaProteinInferenceResult Infer(params DiaPeptideMatch[] plain) => DiaProteinInference.Infer(
        [
            Set("plain.raw", By("trypsin", 2), plain),
            Set("noMissed.raw", By("trypsin", 0), Peptide("EEEEER", 0.001, score: 5), Peptide("LLLLLK", 0.001, score: 4)),
            Set("again.raw", By("trypsin", 1), Peptide("EEEEER", 0.001, score: 3)),
            Set("lysC.raw", By("Lys-C|P", 2), Peptide("EEEEER", 0.001, score: 1)),
        ], Targets, Parameters, [], []);

        var target = Peptide("EEEEER", 0.001, score: 2);
        Assert.That(Infer(target, Peptide("EEEEER", 0.001, score: 9, isDecoy: true)).SpectralMatches.Select(m => (m.FullFilePath, m.FullSequence, m.Score, m.IsDecoy)), Is.EquivalentTo(new[]
        {
            ("plain.raw", "EEEEER", 9.0, true), ("noMissed.raw", "EEEEER", 5.0, false), ("noMissed.raw", "LLLLLK", 4.0, false), ("lysC.raw", "EEEEER", 1.0, false),
        }));
        Assert.That(Infer(target).ProteinGroups.Single().AllPsmsBelowOnePercentFDR, Has.Count.EqualTo(3));
    }

    /// <summary>Groups fixed from the library take every set's library entries, and each set's peptides keep its own digestion.</summary>
    [Test]
    public void GroupsFixedFromTwoLibrariesHoldBothDigestionsPeptides()
    {
        var gluC = new CommonParameters(digestionParams: new DigestionParams("Glu-C", minPeptideLength: 5));
        var tryptic = new DiaPeptideSet([Peptide("EEEEER", 0.001)], Parameters, "trypsin.raw", LibraryProteins: [new("EEEEER", false, ["A"])]);
        var byGluC = new DiaPeptideSet([Peptide("LLLLLKE", 0.001)], gluC, "gluC.raw", LibraryProteins: [new("LLLLLKE", false, ["A"])]);

        var group = DiaProteinInference.Infer([tryptic, byGluC], Targets, Parameters, [], []).ProteinGroups.Single();

        Assert.That(group.ProteinGroupName, Is.EqualTo("A"));
        Assert.That(group.AllPeptides.Select(p => (p.FullSequence, p.DigestionParams.DigestionAgent.Name)), Is.EquivalentTo(new[] { ("EEEEER", "trypsin"), ("LLLLLKE", "Glu-C") }));
    }

    [Test]
    public void ADecoyWhoseTargetNoProteinYieldsIsCounted()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("KWWWWW", 0.001, isDecoy: true, index: 0),
            Peptide("KNOPAIR", 0.001, isDecoy: true, index: 1),
            Peptide("EEEEER", 0.001, index: 2),
        };

        var result = InferWithInheritedDecoys(peptides);

        Assert.That(result.UnmappedPeptides, Is.EqualTo(2));
        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "A" }));
    }

    // Groups fixed from the library before the data. A and B share LLLLLK; D and E hold the same peptides; F's only
    // peptide is one of C's; H's oxidized peptide is one the search's digestion (no variable modifications) cannot make.
    // Decoys name decoy accessions in the same pattern.
    private static readonly List<Protein> LibraryTargets =
    [
        .. Targets,
        new("IIIIIKMMMMMR", "D"),
        new("IIIIIKMMMMMR", "E"),
        new("VVVVVK", "F"),
        new("MMMMMKSSSSSR", "H"),
    ];

    private const string OxidizedM = "M[Common Variable:Oxidation on M]MMMMK";

    private static readonly Dictionary<string, IReadOnlyList<string>> Library = new()
    {
        ["LLLLLK"] = ["A", "B"],
        ["EEEEER"] = ["A"],
        ["GGGGGR"] = ["B"],
        ["VVVVVK"] = ["C", "F"],
        ["TTTTTR"] = ["C"],
        ["IIIIIK"] = ["D", "E"],
        ["MMMMMR"] = ["D", "E"],
        [OxidizedM] = ["H"],
        ["SSSSSR"] = ["H"],
        ["KLLLLL"] = ["DECOY_A", "DECOY_B"],
        ["REEEEE"] = ["DECOY_A"],
        ["RGGGGG"] = ["DECOY_B"],
        ["KVVVVV"] = ["DECOY_C", "DECOY_F"],
        ["RTTTTT"] = ["DECOY_C"],
    };

    private static readonly List<LibraryPeptideProteins> LibraryEntries =
        Library.Select(kv => new LibraryPeptideProteins(kv.Key, kv.Value.All(a => a.StartsWith("DECOY_", StringComparison.Ordinal)), kv.Value)).ToList();

    private static DiaProteinInferenceResult InferFromLibrary(List<DiaPeptideMatch> peptides, CommonParameters? parameters = null) =>
        DiaProteinInference.Infer(peptides, LibraryTargets, parameters ?? Parameters, "run.raw", [], [], libraryProteins: LibraryEntries);

    /// <summary>
    /// The case parsimony gets wrong (The et al., J Proteome Res 2018): B is absent, but its library peptides are a superset
    /// of what was seen of A (the shared LLLLLK) plus one weak hit of its own. Parsimony keeps B and ranks it on the strong
    /// shared peptide. With groups fixed from the library, A and B stay apart, the shared peptide counts for neither, and B
    /// is ranked on its own weak peptide.
    /// </summary>
    [Test]
    public void AnAbsentProteinIsRankedOnItsOwnPeptideNotOnOneItSharesWithAPresentProtein()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("LLLLLK", 0.001, score: 10, index: 0),
            Peptide("GGGGGR", 0.009, score: 2, index: 1),
        };

        var parsimony = DiaProteinInference.Infer(peptides, LibraryTargets, Parameters, "run.raw", [], []);
        var fixedGroups = InferFromLibrary(peptides);

        Assert.That(parsimony.ProteinGroups.Single(g => g.ProteinGroupName == "B").BestPeptideQValue, Is.EqualTo(0.001), "parsimony ranks B on the shared peptide");
        var b = fixedGroups.ProteinGroups.Single(g => !g.IsDecoy);
        Assert.That(b.ProteinGroupName, Is.EqualTo("B"));
        Assert.That(b.BestPeptideQValue, Is.EqualTo(0.009));
        Assert.That(b.UniquePeptides.Select(p => p.FullSequence), Is.EquivalentTo(new[] { "GGGGGR" }));
        Assert.That(b.AllPeptides.Select(p => p.FullSequence), Is.EquivalentTo(new[] { "LLLLLK", "GGGGGR" }), "the shared peptide is listed, not counted");
    }

    [Test]
    public void DecoysAreGroupedExactlyAsTargetsAre()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("KLLLLL", 0.001, score: 10, isDecoy: true, index: 0),
            Peptide("RGGGGG", 0.009, score: 2, isDecoy: true, index: 1),
            Peptide("KVVVVV", 0.001, isDecoy: true, index: 2),
        };

        var result = InferFromLibrary(peptides);

        Assert.That(result.ProteinGroups, Is.All.Matches<ProteinGroup>(g => g.IsDecoy));
        Assert.That(result.ProteinGroups.Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "DECOY_B", "DECOY_C" }));
        Assert.That(result.ProteinGroups.Single(g => g.ProteinGroupName == "DECOY_B").BestPeptideQValue, Is.EqualTo(0.009));
    }

    /// <summary>
    /// Classic target-decoy q-values on the groups, ranked on each group's best own peptide (q-value, then score), ties
    /// broken by accession, made monotone. Here the decoy group ranks second of three: D/T is 0, 1 and 1/2 down the list,
    /// so the decoy and the target below it both take 1/2. Peptides above the threshold are no evidence, as with parsimony: D|E
    /// is not reported on one, and A does not list one.
    /// </summary>
    [Test]
    public void GroupsTakeClassicQValuesRankedOnTheirBestOwnPeptide()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", 0.001, score: 10, index: 0),
            Peptide("REEEEE", 0.002, score: 9, isDecoy: true, index: 1),
            Peptide("TTTTTR", 0.003, score: 8, index: 2),
            Peptide("IIIIIK", 0.5, score: 1, index: 3),
            Peptide("LLLLLK", 0.5, score: 1, index: 4),
        };

        var result = InferFromLibrary(peptides, new CommonParameters(digestionParams: new DigestionParams(minPeptideLength: 5), filterThreshold: 0.05));

        Assert.That(result.ProteinGroups.Select(g => (g.ProteinGroupName, g.QValue)),
            Is.EqualTo(new[] { ("A", 0.0), ("DECOY_A", 0.5), ("C", 0.5) }));
        Assert.That(result.ProteinGroups[0].AllPeptides.Select(p => p.FullSequence), Is.EqualTo(new[] { "EEEEER" }));
    }

    [Test]
    public void FixedGroupsDoNotDependOnTheOrderOfThePeptides()
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("LLLLLK", 0.001, score: 7, index: 0),
            Peptide("EEEEER", 0.002, score: 5, index: 1),
            Peptide("GGGGGR", 0.002, score: 5, index: 2),
            Peptide("IIIIIK", 0.004, score: 3, index: 3),
            Peptide("KLLLLL", 0.003, score: 4, isDecoy: true, index: 4),
            Peptide("RTTTTT", 0.002, score: 5, isDecoy: true, index: 5),
        };
        static List<(string, double, double)> Groups(DiaProteinInferenceResult r) =>
            r.ProteinGroups.Select(g => (g.ProteinGroupName, g.QValue, g.BestPeptideQValue)).ToList();

        var forward = Groups(InferFromLibrary(peptides, new CommonParameters(digestionParams: new DigestionParams(minPeptideLength: 5), filterThreshold: 0.05)));
        peptides.Reverse();
        var reversed = Groups(InferFromLibrary(peptides, new CommonParameters(digestionParams: new DigestionParams(minPeptideLength: 5), filterThreshold: 0.05)));

        Assert.That(reversed, Is.EqualTo(forward));
        // A, B, D|E and DECOY_C have a peptide of their own; the shared LLLLLK and KLLLLL count for no one
        Assert.That(forward.Select(g => g.Item1), Is.EqualTo(new[] { "A", "B", "DECOY_C", "D|E" }));
    }

    /// <summary>
    /// A peptide the search's digestion cannot make (here a modification it is not given) is still the evidence its library
    /// entry says it is, placed on its library proteins.
    /// </summary>
    [Test]
    public void APeptideTheDigestionCannotMakeCountsForItsLibraryProteins()
    {
        var peptides = new List<DiaPeptideMatch> { Peptide(OxidizedM, 0.001, index: 0) };

        Assert.That(DiaProteinInference.Infer(peptides, LibraryTargets, Parameters, "run.raw", [], []).UnmappedTargets, Is.EqualTo(1));
        var result = InferFromLibrary(peptides);

        Assert.That(result.UnmappedPeptides, Is.Zero);
        var h = result.ProteinGroups.Single();
        Assert.That(h.ProteinGroupName, Is.EqualTo("H"));
        var placed = h.AllPeptides.Single();
        Assert.That(placed.Parent.BaseSequence.Substring(placed.OneBasedStartResidue - 1, placed.Length), Is.EqualTo("MMMMMK"),
            "placed in the database protein where its sequence is");
    }

    /// <summary>
    /// A decoy entry may name its target's own accession (A, not DECOY_A). It is prefixed, so the decoy protein stays a decoy
    /// group of its own instead of joining the target's.
    /// </summary>
    [Test]
    public void ADecoyEntryNamingItsTargetsAccessionMakesADecoyGroupOfItsOwn()
    {
        var entries = new List<LibraryPeptideProteins>
        {
            new("EEEEER", false, ["A"]),
            new("TTTTTR", false, ["C"]),
            new("REEEEE", true, ["A"]),
            new("RTTTTT", true, ["C"]),
        };
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", 0.001, score: 10, index: 0),
            Peptide("REEEEE", 0.001, score: 9, isDecoy: true, index: 1),
        };

        var result = DiaProteinInference.Infer(peptides, LibraryTargets, Parameters, "run.raw", [], [], libraryProteins: entries);

        Assert.That(result.ProteinGroups.Select(g => (g.ProteinGroupName, g.IsDecoy)), Is.EquivalentTo(new[] { ("A", false), ("DECOY_A", true) }));
    }

    [Test]
    public void ScoringFixedGroupsNeedsGroups()
    {
        Assert.Throws<ArgumentNullException>(() => new FixedGroupScoringAndFdrEngine(null!, [], Parameters, null, []));
    }

    /// <summary>
    /// A library may hold a decoy whose sequence is a target's (mzLib's builder drops such decoys; another tool may not). The
    /// two stay apart: the target's match is evidence for its own protein only, and that protein's group is fixed by targets
    /// alone, although the decoy protein holds its every sequence and one more.
    /// </summary>
    [Test]
    public void ADecoyWithATargetsSequenceDoesNotTouchTheTargetsGroup()
    {
        var entries = new List<LibraryPeptideProteins>
        {
            new("EEEEER", false, ["A"]),
            new("EEEEER", true, ["DECOY_C"]),
            new("RTTTTT", true, ["DECOY_C"]),
        };

        var result = DiaProteinInference.Infer([Peptide("EEEEER", 0.001, index: 0)], LibraryTargets, Parameters, "run.raw", [], [], libraryProteins: entries);

        var group = result.ProteinGroups.Single();
        Assert.That(group.ProteinGroupName, Is.EqualTo("A"));
        Assert.That(group.UniquePeptides.Select(p => (p.FullSequence, p.Parent.Accession)), Is.EqualTo(new[] { ("EEEEER", "A") }));
        Assert.That(result.SpectralMatches.Single().IsDecoy, Is.False);
    }

    /// <summary>
    /// The DIA search has no PEP, so whichever identification filter the search names, it reads the DIA peptide's
    /// q-value at the filter threshold. Under the PEP q-value filter (the bottom-up default) an untrained PEP falls back
    /// to the q-value notch, which the stand-in match sets to the peptide's q-value.
    /// </summary>
    [TestCase(FilterType.PepQValue)]
    [TestCase(FilterType.QValueNotch)]
    [TestCase(FilterType.QValue)]
    [TestCase(FilterType.QValueAndQValueNotch)]
    public void EveryIdentificationFilterReadsThePeptideQValue(FilterType filter)
    {
        var peptides = new List<DiaPeptideMatch>
        {
            Peptide("EEEEER", 0.001, index: 0),
            Peptide("VVVVVK", 0.02, index: 1),
        };
        Assert.That(Enum.GetValues<FilterType>(), Has.Length.EqualTo(4), "a new filter needs a case here");

        var strict = new CommonParameters(digestionParams: new DigestionParams(minPeptideLength: 5), identificationFilter: filter, filterThreshold: 0.01);
        var loose = new CommonParameters(digestionParams: new DigestionParams(minPeptideLength: 5), identificationFilter: filter, filterThreshold: 0.05);

        Assert.That(DiaProteinInference.Infer(peptides, TargetsAndDecoys(), strict, "run.raw", [], []).ProteinGroups
            .Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "A" }));
        Assert.That(DiaProteinInference.Infer(peptides, TargetsAndDecoys(), loose, "run.raw", [], []).ProteinGroups
            .Select(g => g.ProteinGroupName), Is.EquivalentTo(new[] { "A", "C" }));
    }
}
