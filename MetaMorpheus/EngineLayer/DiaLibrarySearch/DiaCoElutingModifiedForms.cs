#nullable enable
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using MzLibUtil;
using Readers;

namespace EngineLayer.DiaLibrarySearch;

/// <summary>A modified form flagged by <see cref="DiaCoElutingModifiedForms.Find"/>, and the unmodified form that explains it.</summary>
public sealed record DiaCoElutingModifiedForm(DiaPrecursorMatch Form, DiaPrecursorMatch UnmodifiedForm);

/// <summary>
/// Modified forms that are their unmodified form's signal. A modified form eluting with its unmodified form shares most of
/// its fragments, and a +0.98 Da modification (deamidation, citrullination) puts the rest on the unmodified form's 13C
/// isotopes, so the fragments alone can match it to the unmodified peptide's peak. A real modified form has a precursor
/// of its own at its own mass. A passing modified target is flagged when its unmodified form is identified with its apex
/// within <see cref="MaxApexGapMinutes"/> and has MS1 of its own, while it has none at its own mass. Nothing is removed or
/// rescored: the flags are reported beside the identifications.
/// </summary>
public static class DiaCoElutingModifiedForms
{
    /// <summary>The largest gap, in minutes, between a modified form's apex and its unmodified form's for them to co-elute.</summary>
    public const double MaxApexGapMinutes = 0.1;

    /// <summary>A precursor has MS1 of its own when its MS1 trace correlates with its fragments' profile above this.</summary>
    public const double MinMs1Correlation = 0.5;

    /// <summary>
    /// How many of the run's calibrated MS1 residual spreads (<see cref="Ms1OffsetModel.ResidualSpreadPpm"/>) an M0 may lie
    /// from the precursor's mass, after the run's offset, and still be its own.
    /// </summary>
    public const double Ms1ErrorSpreads = 3;

    private static readonly int Ms1CorrelationIndex = Array.IndexOf(DiaPrecursorMatch.FeatureNames, "Ms1Correlation");
    private static readonly int Ms1MassErrorIndex = Array.IndexOf(DiaPrecursorMatch.FeatureNames, "Ms1MassErrorPpm");

    /// <summary>
    /// The columns of AllDiaCoElutingModifiedForms.tsv; the first three join AllDiaPrecursors.tsv. The unmodified form passes
    /// its run's q-value threshold but not necessarily the global one, so it need not be in that table.
    /// </summary>
    public static readonly string Header = string.Join('\t', SpectrumMatchFromTsvHeader.FileName, SpectrumMatchFromTsvHeader.FullSequence,
        SpectrumMatchFromTsvHeader.PrecursorCharge, "Unmodified Full Sequence", "Unmodified Precursor Charge", "Apex Gap (min)",
        "Ms1 Correlation", "Unmodified Ms1 Correlation", "Ms1 Mass Error (ppm)", "Ms1 Mass Error Limit (ppm)");

    /// <summary>
    /// The largest MS1 error, in ppm after the run's offset, at which an M0 is a precursor's own: <see cref="Ms1ErrorSpreads"/>
    /// times the run's calibrated residual spread. With no calibrated spread, any M0 found within the search's MS1 tolerance.
    /// An M0 is only looked for within that tolerance, so where it is the narrower of the two it is the effective limit. For
    /// a +0.98 Da form, the unmodified form's 13C isotope lies 0.0193 Da above the M0 (19 ppm at 1 kDa, 6.4 at 3 kDa): below
    /// about 3.9 kDa it falls outside a 5 ppm tolerance, and the form reads as having no M0 at all.
    /// </summary>
    public static double Ms1ErrorLimitPpm(Ms1OffsetModel? offset) =>
        offset is { ResidualSpreadPpm: var spread } && double.IsFinite(spread) && spread > 0 ? Ms1ErrorSpreads * spread : double.PositiveInfinity;

    /// <summary>
    /// Whether a precursor has MS1 of its own at its own mass: its MS1 trace correlates with its fragments above
    /// <see cref="MinMs1Correlation"/>, and an M0 was found at its apex no further than <paramref name="ms1ErrorLimitPpm"/>.
    /// </summary>
    public static bool HasOwnMs1(DiaPrecursorMatch match, double ms1ErrorLimitPpm) =>
        match.Features[Ms1CorrelationIndex] > MinMs1Correlation && !double.IsNaN(match.Ms1ApexErrorPpm)
        && match.Features[Ms1MassErrorIndex] <= ms1ErrorLimitPpm;

    /// <summary>
    /// A precursor's unmodified form, as a key that equals the key of any precursor with the same base sequence and the
    /// same fixed modifications at the same places, and whether it carries any other modification.
    /// </summary>
    /// <param name="fixedModifications">The search's fixed modifications, as written in a full sequence: <c>Type:Id</c>.</param>
    public static (string Key, bool IsModified) UnmodifiedForm(string fullSequence, IReadOnlySet<string> fixedModifications)
    {
        var modifications = fullSequence.ParseModifications();
        string key = fullSequence.GetBaseSequenceFromFullSequence() + string.Concat(modifications
            .Where(m => fixedModifications.Contains(m.Value)).OrderBy(m => m.Key).Select(m => $"|{m.Key}:{m.Value}"));
        return (key, modifications.Values.Any(m => !fixedModifications.Contains(m)));
    }

    /// <summary>
    /// One run's flagged modified forms. Each modified target is set against the unmodified form of its sequence, at any
    /// charge, whose apex is nearest (a tie goes to the lower precursor index), and flagged when that apex is within
    /// <see cref="MaxApexGapMinutes"/>, the unmodified form has MS1 of its own (above <see cref="MinMs1Correlation"/>) and the
    /// modified form has none at its own mass (<see cref="HasOwnMs1"/>). Decoys are neither flagged nor partners.
    /// The partner need only pass the run's own q-value: it is evidence that the unmodified peptide is in the run, whether
    /// or not it is also reported. The nearest apex is the partner even when a farther co-eluting form has MS1 and it has
    /// none; the form is then not judged.
    /// </summary>
    /// <param name="passingTargets">The run's targets passing its q-value threshold.</param>
    /// <param name="fixedModifications">The search's fixed modifications (type, id), as <see cref="CommonParameters.ListOfModsFixed"/>.</param>
    /// <param name="ms1ErrorLimitPpm">The run's limit, from <see cref="Ms1ErrorLimitPpm(Ms1OffsetModel?)"/>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="passingTargets"/> or <paramref name="fixedModifications"/> is null.</exception>
    public static List<DiaCoElutingModifiedForm> Find(IReadOnlyList<DiaPrecursorMatch> passingTargets,
        IEnumerable<(string Type, string Id)> fixedModifications, double ms1ErrorLimitPpm)
    {
        ArgumentNullException.ThrowIfNull(passingTargets);
        ArgumentNullException.ThrowIfNull(fixedModifications);
        var fixedTokens = fixedModifications.Select(m => $"{m.Type}:{m.Id}").ToHashSet();

        var unmodified = new Dictionary<string, List<DiaPrecursorMatch>>();
        var modified = new List<(DiaPrecursorMatch Match, string Key)>();
        foreach (var match in passingTargets.Where(m => !m.IsDecoy))
        {
            var (key, isModified) = UnmodifiedForm(match.FullSequence, fixedTokens);
            if (isModified)
                modified.Add((match, key));
            else if (unmodified.TryGetValue(key, out var forms))
                forms.Add(match);
            else
                unmodified[key] = [match];
        }

        var flagged = new List<DiaCoElutingModifiedForm>();
        foreach (var (form, key) in modified)
        {
            if (!unmodified.TryGetValue(key, out var forms))
                continue;
            var partner = forms.OrderBy(u => Math.Abs(u.ApexRt.Value - form.ApexRt.Value)).ThenBy(u => u.PrecursorIndex).First();
            if (Math.Abs(partner.ApexRt.Value - form.ApexRt.Value) <= MaxApexGapMinutes
                && partner.Features[Ms1CorrelationIndex] > MinMs1Correlation && !HasOwnMs1(form, ms1ErrorLimitPpm))
                flagged.Add(new DiaCoElutingModifiedForm(form, partner));
        }
        return flagged;
    }

    /// <summary>A flagged form as a row of AllDiaCoElutingModifiedForms.tsv (<see cref="Header"/>); an infinite limit is left empty.</summary>
    public static string Row(string fileName, DiaCoElutingModifiedForm flagged, double ms1ErrorLimitPpm)
    {
        static string Number(double value) => double.IsFinite(value) ? value.ToString("R", CultureInfo.InvariantCulture) : "";
        var (form, partner) = (flagged.Form, flagged.UnmodifiedForm);
        return string.Join('\t', fileName, form.FullSequence, form.Charge.ToString(CultureInfo.InvariantCulture), partner.FullSequence,
            partner.Charge.ToString(CultureInfo.InvariantCulture), Number(Math.Abs(form.ApexRt.Value - partner.ApexRt.Value)),
            Number(form.Features[Ms1CorrelationIndex]), Number(partner.Features[Ms1CorrelationIndex]),
            Number(form.Features[Ms1MassErrorIndex]), Number(ms1ErrorLimitPpm));
    }
}
