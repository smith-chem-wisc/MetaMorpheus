#nullable enable
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using Chemistry;
using EngineLayer;
using EngineLayer.DiaLibrarySearch;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.SpectralMatch.MslSpectralLibrary;
using Proteomics;
using Proteomics.ProteolyticDigestion;

namespace Test.DiaLibrarySearch;

/// <summary>
/// A DIA identification as a spectral match at its apex scan (<see cref="DiaSpectralMatches"/>), for the search task's own
/// table writer. GLSDAEK is seen at 2+; its library holds y3, y4 and b2.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaSpectralMatchesTests
{
    private const string Sequence = "GLSDAEK";
    private static readonly double LibraryMz = new PeptideWithSetModifications(Sequence, []).MonoisotopicMass.ToMz(2);

    // Glu-C cuts after E, so the sequence holds one missed cleavage
    private static readonly CommonParameters GluC = new(digestionParams: new DigestionParams("Glu-C"));

    private static MslLibraryEntry Entry(string accession = "P1", bool isDecoy = false) => new()
    {
        FullSequence = Sequence, BaseSequence = Sequence, ChargeState = 2, PrecursorMz = LibraryMz, ProteinAccession = accession, IsDecoy = isDecoy,
        MatchedFragmentIons =
        [
            new MslFragmentIon { ProductType = ProductType.y, FragmentNumber = 3, Charge = 1, Mz = 347.1925f, Intensity = 1f },
            new MslFragmentIon { ProductType = ProductType.y, FragmentNumber = 4, Charge = 1, Mz = 462.2195f, Intensity = 0.5f },
            new MslFragmentIon { ProductType = ProductType.b, FragmentNumber = 2, Charge = 1, Mz = 171.1128f, Intensity = 0.25f },
        ],
    };

    /// <summary>An MS2 scan with two peaks in y3's tolerance, the farther one the taller, y4's peak, and none for b2.</summary>
    private static MsDataScan Apex() => new(new MzSpectrum([347.1925, 347.1960, 462.2195, 900.0], [10.0, 70.0, 40.0, 5.0], false), 42, 2, true, Polarity.Positive, 12.5,
        new MzRange(100, 1000), null, MZAnalyzerType.Orbitrap, 125.0, null, null, "scan=42", double.NaN, null, null, double.NaN, null, DissociationType.HCD, 40, null);

    private static DiaPrecursorMatch Match(double score, double ms1ErrorPpm) => new(7, Sequence, 2, LibraryMz, false, new Irt(1), new RtMinutes(12.5), new Irt(1), score, [])
    {
        ApexScanNumber = 42, Ms1ApexErrorPpm = ms1ErrorPpm,
    };

    private static SpectralMatch AtApex(double score = 2, double ms1ErrorPpm = 3, MslLibraryEntry? entry = null, params Protein[] database) =>
        DiaSpectralMatches.AtApex(Match(score, ms1ErrorPpm), entry ?? Entry(), Apex(), "run.raw", 20, GluC, database.ToDictionary(p => p.Accession));

    /// <summary>
    /// Each library fragment is the most intense peak in the tolerance, as the search reads it, with its own neutral mass and
    /// the residue it is cut at, counted from the N-terminus. One with no peak is not a matched ion.
    /// </summary>
    [Test]
    public void TheLibrarysFragmentsAreReadFromTheApexScan()
    {
        var ions = AtApex().MatchedFragmentIons;

        Assert.That(ions.Select(i => (i.Annotation, i.Mz, i.Intensity, i.NeutralTheoreticalProduct.ResiduePosition)), Is.EqualTo(new[] { ("y3+1", 347.1960, 70.0, 5), ("y4+1", 462.2195, 40.0, 4) }));
        Assert.That(ions[0].NeutralTheoreticalProduct.NeutralMass, Is.EqualTo(347.1925.ToMass(1)).Within(1e-3));
    }

    /// <summary>The scan's own number, time and peaks, and the precursor where MS1 saw it: the library's m/z where it did not.</summary>
    [Test]
    public void TheMatchCarriesItsApexScanAndTheMeasuredPrecursor()
    {
        var seen = AtApex(ms1ErrorPpm: 3);
        Assert.That((seen.ScanNumber, seen.ScanRetentionTime, seen.ScanExperimentalPeaks, seen.TotalIonCurrent, seen.PrecursorScanNumber), Is.EqualTo((42, 12.5, 4, 125.0, (int?)40)));
        Assert.That(seen.ScanPrecursorMonoisotopicPeakMz, Is.EqualTo(LibraryMz * (1 + 3e-6)).Within(1e-9));
        Assert.That(seen.PrecursorMassErrorPpm.Single(), Is.EqualTo(3).Within(0.02), "the error MS1 measured");
        Assert.That(AtApex(ms1ErrorPpm: double.NaN).ScanPrecursorMonoisotopicPeakMz, Is.EqualTo(LibraryMz));
        Assert.That(seen.SpectralAngle, Is.InRange(0.5, 1), "against the library's spectrum");
    }

    /// <summary>A spectral match drops a hypothesis scored at or below 0, and a DIA score can be there: the score is kept as it is.</summary>
    [TestCase(2.5)]
    [TestCase(0)]
    [TestCase(-1.25)]
    public void AnyScoreIsKept(double score)
    {
        var match = AtApex(score);

        Assert.That((match.Score, match.DeltaScore, match.FullSequence), Is.EqualTo((score, 0.0, Sequence)));
    }

    /// <summary>
    /// The peptide is placed in the database's protein of each accession its entry names, with the missed cleavage it holds. An
    /// accession the database lacks, or whose protein lacks the sequence, is listed as the library gives it. A decoy is never
    /// placed on a target protein.
    /// </summary>
    [Test]
    public void ThePeptideIsPlacedOnTheProteinsItsEntryNames()
    {
        var protein = new Protein("MKGLSDAEKR", "P1", organism: "Homo sapiens");
        var other = new Protein("MAAAAK", "P2");

        var placed = AtApex(entry: Entry("P1|P2|P3"), database: [protein, other]).BestMatchingBioPolymersWithSetMods.Select(h => h.SpecificBioPolymer).ToDictionary(p => p.Parent.Accession);

        Assert.That(placed.Keys, Is.EquivalentTo(new[] { "P1", "P2", "P3" }));
        Assert.That(placed["P1"].Parent, Is.SameAs(protein));
        Assert.That((placed["P1"].OneBasedStartResidue, placed["P1"].OneBasedEndResidue, placed["P1"].MissedCleavages), Is.EqualTo((3, 9, 1)));
        Assert.That(placed["P2"].Parent.BaseSequence, Is.EqualTo(Sequence));

        var decoy = AtApex(entry: Entry("P1", isDecoy: true), database: [protein]);
        Assert.That(decoy.IsDecoy);
        Assert.That(decoy.BestMatchingBioPolymersWithSetMods.Single().SpecificBioPolymer.Parent, Is.Not.SameAs(protein));
    }

    /// <summary>
    /// A peptide a protein holds more than once is placed wherever the search's digestion makes it: after a cut, at the
    /// protein's start, or after the initiator methionine where that is cleaved. Where the digestion makes it at no place, it is
    /// placed at the first. Glu-C cuts after E, so GLSDAEKE is made at a start after E.
    /// </summary>
    [TestCase("AEGLSDAEKEGLSDAEKE", new[] { 3, 11 }, TestName = "MadeAtBoth")]
    [TestCase("AKGLSDAEKEGLSDAEKE", new[] { 11 }, TestName = "TheFirstIsInsideALongerPeptide")]
    [TestCase("AEGLSDAEKKGLSDAEKEGLSDAEKE", new[] { 19 }, TestName = "TheFirstDoesNotEndAtACut")]
    [TestCase("MGLSDAEKEGLSDAEKE", new[] { 2, 10 }, TestName = "AfterTheInitiatorMethionine")]
    [TestCase("AKGLSDAEKEKGLSDAEKE", new[] { 3 }, TestName = "MadeAtNeither")]
    public void ARepeatedPeptideIsPlacedWhereTheDigestionMakesIt(string protein, int[] starts)
    {
        const string peptide = "GLSDAEKE";
        var entry = Entry();
        entry.FullSequence = entry.BaseSequence = peptide;

        var placed = AtApex(entry: entry, database: [new Protein(protein, "P1")]).BestMatchingBioPolymersWithSetMods.Select(h => h.SpecificBioPolymer).ToList();

        Assert.That(placed.Select(p => p.OneBasedStartResidue), Is.EquivalentTo(starts));
        Assert.That(placed.Select(p => p.OneBasedEndResidue - p.OneBasedStartResidue + 1), Is.All.EqualTo(peptide.Length));
    }

    /// <summary>Only the modifications the search does not fix count as variable, as in the search task's table.</summary>
    [Test]
    public void AFixedModificationIsNotCountedAsVariable()
    {
        var entry = Entry();
        entry.BaseSequence = "GCSMAEK";
        entry.FullSequence = "GC[Common Fixed:Carbamidomethyl on C]SM[Common Variable:Oxidation on M]AEK";

        var peptide = (PeptideWithSetModifications)AtApex(entry: entry).BestMatchingBioPolymersWithSetMods.Single().SpecificBioPolymer;

        Assert.That((peptide.NumMods, peptide.NumFixedMods, peptide.NumVariableMods, peptide.Description), Is.EqualTo((2, 1, 1, "full")));
    }
}
