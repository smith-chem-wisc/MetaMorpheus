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
/// That is, ions from both directions must include the mod, even if not flanking it.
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

        if (modAttemptingToAdd.LocationRestriction.Contains("terminal", StringComparison.InvariantCultureIgnoreCase))
            return coveredFromCTerm || coveredFromNTerm;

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
/// regardless of fragmentation direction.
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

        bool leftFlank = matchedIons.Any(m => CleavesAt(m, site - 1));

        bool rightFlank = matchedIons.Any(m => CleavesAt(m, site));

        if (modAttemptingToAdd.LocationRestriction.Contains("terminal", StringComparison.InvariantCultureIgnoreCase))
            return leftFlank || rightFlank;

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

/// <summary>
/// Requires a modification on the peptide's last residue to be placed by a fragment that ends there: y1, or b(n-1) together with a C-terminal
/// fragment that carries the modification. b(n-1) alone does not carry its mass, so it cannot show that the mass is real.
/// Without either, the modification may be on a residue before the last.
/// </summary>
public sealed class LastResidueIonFilter : IGptmdFilter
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
        if (peptideOneBasedModSite < peptideLength
            || modAttemptingToAdd.LocationRestriction.Contains("terminal", StringComparison.InvariantCultureIgnoreCase))
            return true;

        if (matchedIons == null)
            return false;

        // Every C-terminal fragment holds the last residue, so it carries the modification
        var cTerminal = matchedIons.Where(m => m.NeutralTheoreticalProduct.Terminus is FragmentationTerminus.C or FragmentationTerminus.ThreePrime).ToList();
        bool beforeLast = matchedIons.Any(m => m.NeutralTheoreticalProduct.Terminus is FragmentationTerminus.N or FragmentationTerminus.FivePrime
            && m.NeutralTheoreticalProduct.FragmentNumber == peptideLength - 1);

        return cTerminal.Any(m => m.NeutralTheoreticalProduct.FragmentNumber == 1) || (beforeLast && cTerminal.Count > 0);
    }
}
