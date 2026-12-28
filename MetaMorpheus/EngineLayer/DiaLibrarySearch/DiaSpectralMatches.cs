#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using Chemistry;
using MassSpectrometry;
using MassSpectrometry.MzSpectra;
using MzLibUtil;
using Omics;
using Omics.Digestion;
using Omics.Fragmentation;
using Omics.SpectralMatch.MslSpectralLibrary;
using Proteomics;
using Proteomics.ProteolyticDigestion;

namespace EngineLayer.DiaLibrarySearch;

/// <summary>
/// DIA identifications as the spectral matches MetaMorpheus's psmtsv writer takes, so a DIA search's precursors and peptides
/// can be written in the search task's own format and read by whatever reads that. Each is the identification at its apex MS2
/// scan: that scan's number, time and peaks, and the library's fragments found in it.
/// </summary>
/// <remarks>
/// These are for writing. A DIA identification is a peak group, scored over many scans (<see cref="DiaPrecursorMatch"/>); its
/// score and q-value are the DIA search's, not a score of the apex scan. A match has no runner-up, so its delta score is 0.
/// </remarks>
public static class DiaSpectralMatches
{
    /// <summary>
    /// A match at its apex scan, on the proteins its library entry names: the database's protein of that accession where it
    /// holds the sequence, at each place the digestion makes it; otherwise (a decoy, or a library made from another database) a
    /// protein of that accession that is the peptide alone, with no name, gene or organism.
    /// </summary>
    /// <param name="apex">The match's apex MS2 scan (<see cref="DiaPrecursorMatch.ApexScanNumber"/>).</param>
    /// <param name="fragmentTolerancePpm">The tolerance the run was searched with.</param>
    /// <param name="database">The protein database's proteins, by accession.</param>
    public static SpectralMatch AtApex(DiaPrecursorMatch match, MslLibraryEntry entry, MsDataScan apex, string fullFilePath, double fragmentTolerancePpm,
        CommonParameters commonParameters, IReadOnlyDictionary<string, Protein> database)
    {
        ArgumentNullException.ThrowIfNull(match);
        ArgumentNullException.ThrowIfNull(entry);
        ArgumentNullException.ThrowIfNull(apex);
        // Where the precursor was seen in MS1, so the mass difference is the one measured; where it was not, the library's m/z
        double precursorMz = double.IsNaN(match.Ms1ApexErrorPpm) ? match.PrecursorMz : match.PrecursorMz * (1 + match.Ms1ApexErrorPpm * 1e-6);
        var scan = new Ms2ScanWithSpecificMass(apex, precursorMz, match.Charge, fullFilePath, commonParameters, Array.Empty<IsotopicEnvelope>());
        var library = entry.ToLibrarySpectrum();
        var ions = IonsIn(apex.MassSpectrum, library.MatchedFragmentIons, entry.BaseSequence.Length, fragmentTolerancePpm);
        var peptides = (entry.ProteinAccession ?? "").Split('|').SelectMany(accession => Place(entry, accession, commonParameters, database)).ToList();

        // A spectral match keeps no hypothesis scored at or below 0, and a DIA score can be there: built at 1, then given its own
        var spectralMatch = new PeptideSpectralMatch(peptides[0], 0, 1, match.PrecursorIndex, scan, commonParameters, ions);
        foreach (var peptide in peptides.Skip(1))
            spectralMatch.AddOrReplace(peptide, 1, 0, true, ions);
        spectralMatch.Score = spectralMatch.RunnerUpScore = match.Score;
        spectralMatch.SpectralAngle = new SpectralSimilarity(apex.MassSpectrum, library.XArray, library.YArray, SpectralSimilarity.SpectrumNormalizationScheme.SquareRootSpectrumSum,
            fragmentTolerancePpm, allPeaks: false).SpectralContrastAngle() ?? spectralMatch.SpectralAngle;
        spectralMatch.ResolveAllAmbiguities();
        return spectralMatch;
    }

    private static IEnumerable<PeptideWithSetModifications> Place(MslLibraryEntry entry, string accession, CommonParameters commonParameters, IReadOnlyDictionary<string, Protein> database)
    {
        var digestionParams = commonParameters.DigestionParams;
        int length = entry.BaseSequence.Length;
        var starts = !entry.IsDecoy && database.TryGetValue(accession, out var protein) ? StartsIn(protein, entry.BaseSequence, digestionParams) : [];
        protein = starts.Count > 0 ? database[accession] : new Protein(entry.BaseSequence, accession, isDecoy: entry.IsDecoy, isEntrapment: entry.IsEntrapment);
        int fixedMods = IBioPolymerWithSetMods.GetModificationDictionaryFromFullSequence(entry.FullSequence, GlobalVariables.AllModsKnownDictionary).Values
            .Count(mod => commonParameters.ListOfModsFixed.Contains((mod.ModificationType, mod.IdWithMotif)));
        int missedCleavages = digestionParams.DigestionAgent.GetDigestionSiteIndices(entry.BaseSequence).Count(site => site > 0 && site < length);
        return starts.DefaultIfEmpty(1).Select(start => new PeptideWithSetModifications(entry.FullSequence, GlobalVariables.AllModsKnownDictionary, fixedMods, digestionParams, protein,
            start, start + length - 1, missedCleavages, CleavageSpecificity.Full, "full"));
    }

    /// <summary>
    /// The one-based residues a peptide starts at in a protein: every place the search's digestion makes it, or, where it makes
    /// it at none, the first place the sequence is found. Empty when the protein does not hold it.
    /// </summary>
    private static List<int> StartsIn(Protein protein, string sequence, IDigestionParams digestionParams)
    {
        var starts = new List<int>();
        for (int i = protein.BaseSequence.IndexOf(sequence, StringComparison.Ordinal); i >= 0; i = protein.BaseSequence.IndexOf(sequence, i + 1, StringComparison.Ordinal))
            starts.Add(i + 1);
        if (starts.Count < 2)
            return starts;
        bool retainMethionine = (digestionParams as DigestionParams)?.InitiatorMethionineBehavior == InitiatorMethionineBehavior.Retain;
        var made = starts.Where(start => digestionParams.SpecificDigestionAgent.GetCleavageSpecificity(protein, start, start + sequence.Length - 1, retainMethionine) >= digestionParams.SearchModeType).ToList();
        return made.Count > 0 ? made : starts.Take(1).ToList();
    }

    /// <summary>
    /// The library's fragments found in a scan, each at the most intense peak within the tolerance, as the search reads them. A
    /// library ion converted to a <see cref="MatchedFragmentIon"/> has no neutral mass, which the writer takes mass errors from,
    /// and may have no residue position, which sequence coverage needs: both are set here.
    /// </summary>
    internal static List<MatchedFragmentIon> IonsIn(MzSpectrum spectrum, IEnumerable<MatchedFragmentIon> libraryIons, int peptideLength, double tolerancePpm)
    {
        var tolerance = new PpmTolerance(tolerancePpm);
        var found = new List<MatchedFragmentIon>();
        foreach (var ion in libraryIons)
        {
            if (spectrum.Extract(tolerance.GetRange(ion.Mz)).MaxBy(p => p.Intensity) is not { } peak)
                continue;
            var product = ion.NeutralTheoreticalProduct;
            int residue = product.Terminus switch
            {
                FragmentationTerminus.N => product.FragmentNumber,
                FragmentationTerminus.C => peptideLength - product.FragmentNumber + 1,
                _ => product.ResiduePosition,
            };
            found.Add(new MatchedFragmentIon(new Product(product.ProductType, product.Terminus, ion.Mz.ToMass(ion.Charge), product.FragmentNumber, residue, product.NeutralLoss,
                product.SecondaryProductType, product.SecondaryFragmentNumber), peak.Mz, peak.Intensity, ion.Charge));
        }
        return found;
    }
}
