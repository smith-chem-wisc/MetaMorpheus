#nullable enable
using System;
using Omics.Fragmentation;
using System.Collections.Generic;
using Omics;
using System.Linq;
using Omics.Modifications;

namespace EngineLayer;

public interface IGptmdFilter
{
    public static string GetFilterTypeName(IGptmdFilter filter) => filter.GetType().Name;

    bool Passes(
        IBioPolymerWithSetMods candidatePeptide,
        SpectralMatch psm,
        double newScore,
        double originalScore,
        List<MatchedFragmentIon> matchedIons,
        int peptideOneBasedModSite,
        int peptideLength, 
        Modification modAttemptingToAdd);

    /// <summary>
    /// Whether this filter looks at the modification at all. One that does not, because the task limits it to others, passes it.
    /// </summary>
    bool Judges(Modification modification) => true;
}

/// <summary>
/// Requires that the new score is greater than the original score.
/// </summary>
public sealed class ImprovedScoreFilter : IGptmdFilter
{
    public bool Passes(
        IBioPolymerWithSetMods candidatePeptide,
        SpectralMatch psm,
        double newScore,
        double originalScore,
        List<MatchedFragmentIon> matchedIons,
        int peptideOneBasedModSite,
        int peptideLength,
        Modification modAttemptingToAdd)
    {
        return newScore > originalScore;
    }
}

/// <summary>
/// Requires the mod site to be covered by at least one N-terminal and one C-terminal ion.
/// That is, ions from both directions must include the mod, even if not flanking it. No N-terminal ion
/// includes the peptide's last residue and no C-terminal ion its first, so there the peptide's end counts.
/// </summary>
public sealed class DualDirectionalIonCoverageFilter : IGptmdFilter
{
    public bool Passes(
        IBioPolymerWithSetMods candidatePeptide,
        SpectralMatch psm,
        double newScore,
        double originalScore,
        List<MatchedFragmentIon> matchedIons,
        int peptideOneBasedModSite,
        int peptideLength,
        Modification modAttemptingToAdd)
    {
        if (matchedIons == null || matchedIons.Count == 0)
            return false;

        int site = peptideOneBasedModSite;

        // No N-terminal ion holds the last residue and no C-terminal ion the first, so the peptide's ends count
        bool coveredFromNTerm = site == peptideLength || matchedIons.Any(m =>
           m.NeutralTheoreticalProduct.ProductType == ProductType.M ||
           (m.NeutralTheoreticalProduct.Terminus is FragmentationTerminus.N or FragmentationTerminus.FivePrime &&
            m.NeutralTheoreticalProduct.ResiduePosition >= site)
        );

        bool coveredFromCTerm = site == 1 || matchedIons.Any(m =>
           m.NeutralTheoreticalProduct.ProductType == ProductType.M ||
           (m.NeutralTheoreticalProduct.Terminus is FragmentationTerminus.C or FragmentationTerminus.ThreePrime &&
            m.NeutralTheoreticalProduct.ResiduePosition <= site)
        );

        return coveredFromNTerm && coveredFromCTerm;
    }
}

/// <summary>
/// Requires the mod site to be covered by at least one N-terminal or one C-terminal ion.
/// That is, ions from one direction must include the mod, even if not flanking it.
/// </summary>
public sealed class UniDirectionalIonCoverageFilter : IGptmdFilter
{
    public bool Passes(
        IBioPolymerWithSetMods candidatePeptide,
        SpectralMatch psm,
        double newScore,
        double originalScore,
        List<MatchedFragmentIon> matchedIons,
        int peptideOneBasedModSite,
        int peptideLength,
        Modification modAttemptingToAdd)
    {
        if (matchedIons == null || matchedIons.Count == 0)
            return false;

        int site = peptideOneBasedModSite;

        bool coveredFromNTerm = matchedIons.Any(m =>
            m.NeutralTheoreticalProduct.ProductType == ProductType.M ||
            (m.NeutralTheoreticalProduct.Terminus is FragmentationTerminus.N or FragmentationTerminus.FivePrime &&
             m.NeutralTheoreticalProduct.ResiduePosition >= site)
        );

        bool coveredFromCTerm = matchedIons.Any(m =>
            m.NeutralTheoreticalProduct.ProductType == ProductType.M ||
            (m.NeutralTheoreticalProduct.Terminus is FragmentationTerminus.C or FragmentationTerminus.ThreePrime &&
             m.NeutralTheoreticalProduct.ResiduePosition <= site)
        );

        return coveredFromNTerm || coveredFromCTerm;
    }
}

/// <summary>
/// Requires flanking ions — a fragment from *before* and one from *after* the mod site,
/// regardless of fragmentation direction. The peptide's ends count as flanks, so a mod on the first
/// or last residue needs only the fragment on its other side.
/// </summary>
public sealed class FlankingIonCoverageFilter : IGptmdFilter
{
    public bool Passes(
        IBioPolymerWithSetMods candidatePeptide,
        SpectralMatch psm,
        double newScore,
        double originalScore,
        List<MatchedFragmentIon> matchedIons,
        int peptideOneBasedModSite,
        int peptideLength,
        Modification modAttemptingToAdd)
    {
        if (matchedIons == null || matchedIons.Count == 0)
            return false;

        int site = peptideOneBasedModSite;

        // No fragment breaks a bond outside the peptide, so its ends count as flanks
        bool leftFlank = site == 1 || matchedIons.Any(m => CleavesAt(m, site - 1));

        bool rightFlank = site == peptideLength || matchedIons.Any(m => CleavesAt(m, site));

        return leftFlank && rightFlank;
    }

    private static bool CleavesAt(MatchedFragmentIon ion, int position)
    {
        Product product = ion.NeutralTheoreticalProduct;
        return product.Terminus switch
        {
            FragmentationTerminus.N or FragmentationTerminus.FivePrime => product.ResiduePosition == position,
            FragmentationTerminus.C or FragmentationTerminus.ThreePrime => product.ResiduePosition - 1 == position,
            _ => false
        };
    }
}

