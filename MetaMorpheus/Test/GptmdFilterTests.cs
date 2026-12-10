using NUnit.Framework;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;
using Chemistry;
using EngineLayer;
using MassSpectrometry;
using Omics.Modifications;
using System.Linq;
using EngineLayer.FdrAnalysis;

namespace Test;

[TestFixture]
public class GptmdFilterTests
{
    // Helper to create a dummy PeptideWithSetModifications
    public static PeptideWithSetModifications DummyPeptide(bool isDecoy = false) => new("PEPTIDE", [], p: new Proteomics.Protein("PEPTIDE", "a", isDecoy: isDecoy));
    private static Modification DummyMod() => new("a", "a", "a", "a", DummyMotif(), "Anywhere.", null, 20);
    private static ModificationMotif DummyMotif() => ModificationMotif.TryGetMotif("X", out var motif) ? motif : null;
    // Helper to create a dummy SpectralMatch
    public static SpectralMatch DummySpectralMatch(double score = 5, int notch = 0, bool isDecoy=false) => new PeptideSpectralMatch(DummyPeptide(isDecoy), notch, score, 0,
        new Ms2ScanWithSpecificMass(
            new MsDataScan(new MzSpectrum(new double[] { 1 }, new double[] { 1 }, false), 0, 1, true,
                MassSpectrometry.Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap, double.NaN,
                null, null, "scan=1", double.NaN, null, null, double.NaN, null, DissociationType.AnyActivationType,
                0, null),
            (new Proteomics.AminoAcidPolymer.Peptide(DummyPeptide().BaseSequence).MonoisotopicMass + 21.981943)
            .ToMz(1), 1, "filepath", new CommonParameters())
        ,
        new(), new List<MatchedFragmentIon>())
    {
        PsmFdrInfo = new FdrInfo(), PeptideFdrInfo = new FdrInfo()
    };

    // Helper to create a dummy MatchedFragmentIon
    private MatchedFragmentIon CreateIon(FragmentationTerminus terminus, int fragmentNumber, int residuePosition)
    {
        var product = new Product(ProductType.b, terminus, 0, fragmentNumber, residuePosition, 0, 0);
        return new MatchedFragmentIon(product, 100, 100, 1);
    }

    [Test]
    public void ImprovedScoreFilter_Passes_ReturnsTrueIfNewScoreGreater()
    {
        var filter = new ImprovedScoreFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            newScore: 2.0,
            originalScore: 1.0,
            matchedIons: null,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("ImprovedScoreFilter"));
    }

    [Test]
    public void ImprovedScoreFilter_Passes_ReturnsFalseIfNewScoreNotGreater()
    {
        var filter = new ImprovedScoreFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            newScore: 1.0,
            originalScore: 2.0,
            matchedIons: null,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsFalseIfNoMatchedIons()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            matchedIons: null,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("DualDirectionalIonCoverageFilter"));
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsTrueIfBothDirectionsCovered()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 5, residuePosition: 5), // covers N-term
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 3)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsFalseIfOnlyOneDirectionCovered()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 3, residuePosition: 2)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfNoMatchedIons()
    {
        var filter = new FlankingIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            matchedIons: null,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("FlankingIonCoverageFilter"));
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsTrueIfBothFlanksCovered()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2), // left flank
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 4)  // right flank
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfOnlyLeftFlankCovered()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfOnlyRightFlankCovered()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 4)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [TestCase(FragmentationTerminus.C, 3)]
    [TestCase(FragmentationTerminus.ThreePrime, 3)]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseForTwoIonsAtSameCleavage(
        FragmentationTerminus cTerminus, int cResiduePosition)
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2),
            CreateIon(cTerminus, fragmentNumber: 5, residuePosition: cResiduePosition)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void ImprovedScoreFilter_Passes_ReturnsFalseIfScoresAreEqual()
    {
        var filter = new ImprovedScoreFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            newScore: 1.0,
            originalScore: 1.0,
            matchedIons: null,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsFalseIfEmptyMatchedIons()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            new List<MatchedFragmentIon>(),
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("DualDirectionalIonCoverageFilter"));
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsTrueIfFivePrimeAndThreePrimeCovered()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.FivePrime, fragmentNumber: 4, residuePosition: 4), // N-term
            CreateIon(FragmentationTerminus.ThreePrime, fragmentNumber: 5, residuePosition: 1) // C-term
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfEmptyMatchedIons()
    {
        var filter = new FlankingIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            new List<MatchedFragmentIon>(),
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfBothFlanksAreSameIon()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2), // left flank only
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2)  // duplicate left flank
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("FlankingIonCoverageFilter"));
    }

    [TestCase(7, FragmentationTerminus.C, 1, "Anywhere.", true, TestName = "LastResidueIonFilter_LastResidue_Y1Seen")]
    [TestCase(7, FragmentationTerminus.ThreePrime, 1, "Anywhere.", true, TestName = "LastResidueIonFilter_LastResidue_RnaEquivalentSeen")]
    [TestCase(7, FragmentationTerminus.C, 2, "Anywhere.", false, TestName = "LastResidueIonFilter_LastResidue_OnlyY2Seen")]
    [TestCase(7, FragmentationTerminus.N, 1, "Anywhere.", false, TestName = "LastResidueIonFilter_LastResidue_OnlyB1Seen")]
    [TestCase(7, FragmentationTerminus.N, 6, "Anywhere.", false, TestName = "LastResidueIonFilter_LastResidue_OnlyBBeforeLastSeen")]
    [TestCase(6, FragmentationTerminus.C, 2, "Anywhere.", true, TestName = "LastResidueIonFilter_AnyOtherResidue")]
    [TestCase(7, FragmentationTerminus.C, 2, "Peptide C-terminal.", true, TestName = "LastResidueIonFilter_TerminalModification")]
    public void LastResidueIonFilter_NeedsY1ForAModificationOnTheLastResidue(int site, FragmentationTerminus terminus, int fragmentNumber,
        string locationRestriction, bool passes)
    {
        var ions = new List<MatchedFragmentIon> { CreateIon(terminus, fragmentNumber, 1) };
        var mod = new Modification("a", "a", "a", "a", DummyMotif(), locationRestriction, null, 20);

        Assert.That(new LastResidueIonFilter().Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, ions, site, 7, mod), Is.EqualTo(passes));
    }

    [Test]
    public void LastResidueIonFilter_BBeforeLastWithAFragmentCarryingTheModification_Passes()
    {
        var ions = new List<MatchedFragmentIon> { CreateIon(FragmentationTerminus.N, 6, 6), CreateIon(FragmentationTerminus.C, 3, 5) };

        Assert.That(new LastResidueIonFilter().Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, ions, 7, 7, DummyMod()), Is.True);
    }

    [Test]
    public void LastResidueIonFilter_WithoutIons_FailsOnlyTheLastResidue()
    {
        var filter = new LastResidueIonFilter();

        Assert.That(filter.Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, null, 7, 7, DummyMod()), Is.False);
        Assert.That(filter.Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, null, 6, 7, DummyMod()), Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsFalseIfNoMatchedIons()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            matchedIons: null,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsFalseIfEmptyMatchedIons()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            new List<MatchedFragmentIon>(),
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromNTerm()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 4, residuePosition: 3) // covers N-term, residuePosition >= site
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromCTerm()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.C, fragmentNumber: 5, residuePosition: 3)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromFivePrime()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.FivePrime, fragmentNumber: 5, residuePosition: 4) // covers N-term, residuePosition >= site
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromThreePrime()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.ThreePrime, fragmentNumber: 5, residuePosition: 3)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsFalseIfNeitherDirectionCovered()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 1), // residuePosition < site, not covered
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 5)  // residuePosition >= site, not covered
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_NTerminalAcetylation_PassesWithOneDirection()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        // Only N-term ion present
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 1, residuePosition: 1)
        };
        var nTermAcetyl = GlobalVariables.AllModsKnown.First(p => p.IdWithMotif.Contains("Acetylation") && p.LocationRestriction.Contains("terminal"));

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            nTermAcetyl);

        Assert.That(result, Is.True);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_NTerminalAcetylation_PassesWithOneFlank()
    {
        var filter = new FlankingIonCoverageFilter();

        // Only right flank present (site-1)
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 1, residuePosition: 1)
        };

        // N-terminal acetylation mod with "terminal" in LocationRestriction
        var nTermAcetyl = GlobalVariables.AllModsKnown.First(p => p.IdWithMotif.Contains("Acetylation") && p.LocationRestriction.Contains("terminal"));

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            nTermAcetyl);

        Assert.That(result, Is.True);
    }
}

