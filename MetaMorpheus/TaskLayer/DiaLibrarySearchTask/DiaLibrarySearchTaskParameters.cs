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
    /// Protein groups fixed from the library before the data (<see cref="EngineLayer.FixedProteinGroups"/>), each ranked on
    /// the peptides no other group holds, instead of parsimony over the peptides seen. Off by default: DDA's protein FDR is
    /// parsimony's, and the two modes keep one method until this one is measured on both.
    /// </summary>
    public bool ProteinGroupsFromLibrary { get; set; }

    /// <summary>The engine's parameters for these settings, before a run's calibration is applied.</summary>
    public DiaLibrarySearchParameters ToEngineParameters() => new()
    {
        FragmentTolerancePpm = FragmentTolerancePpm,
        Ms1TolerancePpm = Ms1TolerancePpm,
        ClassifierSeed = ClassifierSeed,
    };
}
