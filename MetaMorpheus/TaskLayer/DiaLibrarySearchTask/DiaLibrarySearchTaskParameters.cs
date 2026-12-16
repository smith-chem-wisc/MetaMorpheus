#nullable enable
using System.Collections.Generic;
using EngineLayer.DiaLibrarySearch;

namespace TaskLayer;

/// <summary>How a predicted library's decoys are made (<see cref="DiaLibrarySearchTaskParameters.LibraryDecoys"/>).</summary>
public enum DiaLibraryDecoys
{
    /// <summary>A composition-preserving permutation of each target protein's pieces, named DECOY_&lt;accession&gt;_f1.</summary>
    Permuted,

    /// <summary>Each target protein reversed, named DECOY_&lt;accession&gt;.</summary>
    Reversed,
}

/// <summary>
/// The settings a user sets for a DIA library search, as TOML. Only what a user should touch is here; the engine's
/// <see cref="DiaLibrarySearchParameters"/> (a positional record holding a run's calibration, which TOML cannot carry) is
/// built from these at run time, everything else at the engine's benchmarked defaults.
/// </summary>
public class DiaLibrarySearchTaskParameters
{
    /// <summary>
    /// Fragment m/z tolerance, ppm. 20 by default, for Orbitrap MS2; set 10 for Orbitrap Astral MS2, which gained 2.5-13% on
    /// PXD071205's 5-min runs (see <see cref="DiaLibrarySearchParameters.FragmentTolerancePpm"/>). A file's own
    /// ProductMassTolerance takes its place for that file.
    /// </summary>
    public double FragmentTolerancePpm { get; set; } = new DiaLibrarySearchParameters().FragmentTolerancePpm;

    /// <summary>
    /// MS1 precursor m/z tolerance, ppm, around the run's calibrated MS1 offset. A file's own PrecursorMassTolerance takes
    /// its place for that file.
    /// </summary>
    public double Ms1TolerancePpm { get; set; } = new DiaLibrarySearchParameters().Ms1TolerancePpm;

    /// <summary>Seed for the classifier, so a search can be repeated exactly.</summary>
    public int ClassifierSeed { get; set; } = new DiaLibrarySearchParameters().ClassifierSeed;

    /// <summary>
    /// Whether the precursor, peptide and protein-group tables list the decoys (label D) that pass the q-value threshold, as
    /// the search task's SearchParameters.WriteDecoys does. True by default. results.txt counts targets either way.
    /// </summary>
    public bool WriteDecoys { get; set; } = true;

    /// <summary>
    /// Whether the tables list contaminants (label C: a target whose proteins are all in a contaminant database), as the
    /// search task's SearchParameters.WriteContaminants does. True by default. results.txt counts them either way.
    /// </summary>
    public bool WriteContaminants { get; set; } = true;

    /// <summary>
    /// The precursor charges a predicted library holds, when the search is given proteins and no library
    /// (<see cref="DiaLibrarySearchTask"/>). 2 and 3 by default, as in the benchmark libraries; Prosit 2025 takes 1 to 6.
    /// </summary>
    public List<int> LibraryPrecursorCharges { get; set; } = [2, 3];

    /// <summary>
    /// The normalized collision energy a predicted library's spectra are predicted at: set the runs' HCD energy. 27 by
    /// default, the energy of the HeLa benchmark runs (PXD005573, PXD022589); PXD071205's Astral runs were 25.
    /// </summary>
    public int LibraryNce { get; set; } = 27;

    /// <summary>
    /// How a predicted library's decoys are made. Permuted by default: each decoy protein a composition-preserving
    /// permutation of its target's tryptic pieces (mzLib's entrapment generator), so every target peptide has a near-isomeric
    /// decoy, as in the benchmark libraries. A library whose digestion cannot be permuted (a rule such as trypsin|P's, a
    /// protease that cleaves at most residues, semi-specific digestion) gets reversed decoys instead, and the search says so.
    /// </summary>
    public DiaLibraryDecoys LibraryDecoys { get; set; } = DiaLibraryDecoys.Permuted;

    /// <summary>
    /// Infer protein groups (parsimony and protein FDR) and write AllDiaProteinGroups.tsv when a protein database is given,
    /// as the other searches' DoParsimony. Off, no groups are inferred or written; the databases still load, so contaminants
    /// keep their labels, and the precursor and peptide tables are unchanged.
    /// </summary>
    public bool DoParsimony { get; set; } = true;

    /// <summary>
    /// Protein groups fixed from the library before the data (<see cref="EngineLayer.FixedProteinGroups"/>), each ranked on
    /// the peptides no other group holds, instead of parsimony over the peptides seen. Off by default: DDA's protein FDR is
    /// parsimony's, and the two modes keep one method until this one is measured on both.
    /// </summary>
    public bool ProteinGroupsFromLibrary { get; set; }

    /// <summary>
    /// With a library given, whether the protein-database proteins it names no target of (the contaminants, say) are
    /// predicted too, complete with decoys, as a library is predicted when none is given (Prosit 2025 through Koina, network
    /// access required), their times put on the library's own iRT scale by a fit to its targets, and searched with it. Off by
    /// default: a search given a library otherwise runs offline, and should
    /// not start depending on Koina's uptime.
    /// </summary>
    public bool PredictProteinsNotInLibrary { get; set; }

    /// <summary>The engine's parameters for these settings, before a run's calibration is applied.</summary>
    public DiaLibrarySearchParameters ToEngineParameters() => new()
    {
        FragmentTolerancePpm = FragmentTolerancePpm,
        Ms1TolerancePpm = Ms1TolerancePpm,
        ClassifierSeed = ClassifierSeed,
    };
}
