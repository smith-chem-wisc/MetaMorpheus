#nullable enable
using EngineLayer.DiaLibrarySearch;

namespace TaskLayer;

/// <summary>
/// The settings a user sets for a DIA library search, as TOML. Only what a user should touch is here; the engine's
/// <see cref="DiaLibrarySearchParameters"/> (a positional record holding a run's calibration, which TOML cannot carry) is
/// built from these at run time, everything else at the engine's benchmarked defaults.
/// </summary>
public class DiaLibrarySearchTaskParameters
{
    /// <summary>
    /// Fragment m/z tolerance, ppm. 20 by default, for Orbitrap MS2; set 10 for Orbitrap Astral MS2, which gained 2.5-13% on
    /// PXD071205's 5-min runs (see <see cref="DiaLibrarySearchParameters.FragmentTolerancePpm"/>).
    /// </summary>
    public double FragmentTolerancePpm { get; set; } = new DiaLibrarySearchParameters().FragmentTolerancePpm;

    /// <summary>MS1 precursor m/z tolerance, ppm, around the run's calibrated MS1 offset.</summary>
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

    /// <summary>The engine's parameters for these settings, before a run's calibration is applied.</summary>
    public DiaLibrarySearchParameters ToEngineParameters() => new()
    {
        FragmentTolerancePpm = FragmentTolerancePpm,
        Ms1TolerancePpm = Ms1TolerancePpm,
        ClassifierSeed = ClassifierSeed,
    };
}
