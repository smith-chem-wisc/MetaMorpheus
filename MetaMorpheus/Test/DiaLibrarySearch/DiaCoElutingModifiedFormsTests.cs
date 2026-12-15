#nullable enable
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using EngineLayer.DiaLibrarySearch;
using MzLibUtil;
using NUnit.Framework;

namespace Test.DiaLibrarySearch;

/// <summary>
/// The MS1 rule (dia design/MS1_RULE_2026-12-08.md): a passing modified target is flagged when its unmodified form co-elutes
/// with MS1 of its own and it has none at its own mass.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaCoElutingModifiedFormsTests
{
    private const string Cam = "[Common Fixed:Carbamidomethyl on C]";
    private const string Deamidation = "[Common Artifact:Deamidation on N]";
    private const string Unmodified = "PEPC" + Cam + "NIDEK";
    private const string Deamidated = "PEPC" + Cam + "N" + Deamidation + "IDEK";
    private static readonly (string, string)[] FixedCam = [("Common Fixed", "Carbamidomethyl on C")];

    /// <summary>A passing match with the two MS1 features the rule reads; no M0 at the apex when <paramref name="m0Found"/> is false.</summary>
    private static DiaPrecursorMatch Match(int index, string sequence, double apexRt, double ms1Correlation, double ms1ErrorPpm = 1,
        int charge = 2, bool decoy = false, bool m0Found = true)
    {
        var features = new double[DiaPrecursorMatch.FeatureNames.Length];
        features[Array.IndexOf(DiaPrecursorMatch.FeatureNames, "Ms1Correlation")] = ms1Correlation;
        features[Array.IndexOf(DiaPrecursorMatch.FeatureNames, "Ms1MassErrorPpm")] = ms1ErrorPpm;
        return new DiaPrecursorMatch(index, sequence, charge, 500, decoy, new Irt(0), new RtMinutes(apexRt), new Irt(0), 1, features,
            decoy ? double.NaN : 0.001) { Ms1ApexErrorPpm = m0Found ? 0.5 : double.NaN };
    }

    private static List<DiaCoElutingModifiedForm> Find(double limitPpm, params DiaPrecursorMatch[] matches) =>
        DiaCoElutingModifiedForms.Find(matches, FixedCam, limitPpm);

    /// <summary>
    /// Flagged: the unmodified form's apex within 0.1 min with MS1 of its own, and the modified form without (its MS1
    /// correlation low), whichever comes first.
    /// </summary>
    [Test]
    public void AModifiedFormCoElutingWithoutItsOwnMs1IsFlagged()
    {
        var partner = Match(0, Unmodified, 30.00, 0.9);
        var form = Match(1, Deamidated, 30.07, 0.2);
        var flagged = Find(2.5, form, partner);
        Assert.That(flagged, Has.Count.EqualTo(1));
        Assert.That(flagged[0].Form, Is.SameAs(form));
        Assert.That(flagged[0].UnmodifiedForm, Is.SameAs(partner));
        Assert.That(Find(2.5, partner, Match(1, Deamidated, 29.93, 0.2)), Has.Count.EqualTo(1), "the apex before the partner's");
    }

    /// <summary>
    /// Kept: MS1 of its own at its own mass. An error at the limit is its own; just over the limit, or no M0 at the apex
    /// whatever the correlation, is not.
    /// </summary>
    [Test]
    public void AModifiedFormWithItsOwnMs1IsKept()
    {
        var partner = Match(0, Unmodified, 30.00, 0.9);
        Assert.That(Find(2.5, partner, Match(1, Deamidated, 30.02, 0.8, ms1ErrorPpm: 2.5)), Is.Empty, "own MS1 at the limit");
        Assert.That(Find(2.5, partner, Match(1, Deamidated, 30.02, 0.8, ms1ErrorPpm: 2.6)), Has.Count.EqualTo(1), "an M0 beyond the limit");
        Assert.That(Find(2.5, partner, Match(1, Deamidated, 30.02, 0.8, m0Found: false)), Has.Count.EqualTo(1), "no M0 at the apex");
        Assert.That(Find(2.5, partner, Match(1, Deamidated, 30.02, 0.5)), Has.Count.EqualTo(1), "a correlation of 0.5 is not above it");
    }

    /// <summary>Not judged: when the unmodified form has no MS1 of its own either, MS1 cannot tell the two apart.</summary>
    [Test]
    public void AFormWhoseUnmodifiedFormHasNoMs1IsNotJudged()
    {
        Assert.That(Find(2.5, Match(0, Unmodified, 30.00, 0.5), Match(1, Deamidated, 30.02, 0.1)), Is.Empty);
        Assert.That(Find(2.5, Match(0, Unmodified, 30.00, 0.51), Match(1, Deamidated, 30.02, 0.1)), Has.Count.EqualTo(1));
    }

    /// <summary>Apart: an unmodified form more than 0.1 min away, or none identified, flags nothing.</summary>
    [Test]
    public void AFormElutingApartOrAloneIsNotFlagged()
    {
        Assert.That(Find(2.5, Match(0, Unmodified, 30.00, 0.9), Match(1, Deamidated, 30.11, 0.1)), Is.Empty, "0.11 min apart");
        Assert.That(Find(2.5, Match(0, Unmodified, 30.00, 0.9), Match(1, Deamidated, 30.09, 0.1)), Has.Count.EqualTo(1), "0.09 min apart");
        Assert.That(Find(2.5, Match(1, Deamidated, 30.00, 0.1)), Is.Empty, "no unmodified form");
        Assert.That(Find(2.5, Match(0, "PEPC" + Cam + "NIDER", 30.00, 0.9), Match(1, Deamidated, 30.00, 0.1)), Is.Empty, "another sequence");
    }

    /// <summary>
    /// The unmodified form is set at any charge, and the nearest apex decides: here the 3+ form, which has MS1, although the
    /// 2+ form without it is identified too.
    /// </summary>
    [Test]
    public void TheNearestUnmodifiedFormAtAnyChargeIsThePartner()
    {
        var twoPlus = Match(0, Unmodified, 30.00, 0.2);
        var threePlus = Match(1, Unmodified, 30.05, 0.9, charge: 3);
        var flagged = Find(2.5, twoPlus, threePlus, Match(2, Deamidated, 30.06, 0.1));
        Assert.That(flagged.Single().UnmodifiedForm, Is.SameAs(threePlus));
        Assert.That(Find(2.5, twoPlus, threePlus, Match(2, Deamidated, 29.99, 0.1)), Is.Empty, "nearer the 2+ form, which has no MS1");
    }

    /// <summary>Decoys are neither flagged nor partners.</summary>
    [Test]
    public void DecoysAreNeitherFlaggedNorPartners()
    {
        Assert.That(Find(2.5, Match(0, Unmodified, 30.00, 0.9), Match(1, Deamidated, 30.02, 0.1, decoy: true)), Is.Empty);
        Assert.That(Find(2.5, Match(0, Unmodified, 30.00, 0.9, decoy: true), Match(1, Deamidated, 30.02, 0.1)), Is.Empty);
    }

    /// <summary>
    /// Only the search's fixed modifications leave a form unmodified, at the same places: with none fixed, the
    /// carbamidomethylated peptide is itself a modified form, and its fixed modification still has to match.
    /// </summary>
    [Test]
    public void OnlyTheFixedModificationsLeaveAFormUnmodified()
    {
        var fixedCam = new HashSet<string> { "Common Fixed:Carbamidomethyl on C" };
        var (unmodifiedKey, unmodifiedIsModified) = DiaCoElutingModifiedForms.UnmodifiedForm(Unmodified, fixedCam);
        var (deamidatedKey, deamidatedIsModified) = DiaCoElutingModifiedForms.UnmodifiedForm(Deamidated, fixedCam);
        Assert.That(unmodifiedIsModified, Is.False);
        Assert.That(deamidatedIsModified, Is.True);
        Assert.That(deamidatedKey, Is.EqualTo(unmodifiedKey));
        Assert.That(DiaCoElutingModifiedForms.UnmodifiedForm("PEPCNIDEK", fixedCam).Key, Is.Not.EqualTo(unmodifiedKey),
            "a cysteine without its fixed modification is another form");
        Assert.That(DiaCoElutingModifiedForms.UnmodifiedForm(Unmodified, new HashSet<string>()).IsModified, Is.True, "nothing fixed");

        var partner = Match(0, Unmodified, 30.00, 0.9);
        var form = Match(1, Deamidated, 30.02, 0.1);
        Assert.That(DiaCoElutingModifiedForms.Find([partner, form], [], 2.5), Is.Empty, "with nothing fixed, neither is unmodified");
        Assert.That(DiaCoElutingModifiedForms.Find([partner, form], [("Common Artifact", "Deamidation on N")], 2.5), Is.Empty,
            "with deamidation fixed and carbamidomethyl not, the deamidated form is not the other's modified form");
    }

    /// <summary>
    /// The limit is three times the run's calibrated MS1 residual spread; with no spread measured (a constant offset or
    /// none), any M0 found within the search's tolerance is the precursor's own.
    /// </summary>
    [Test]
    public void TheMs1LimitIsThreeCalibratedSpreads()
    {
        var model = Ms1OffsetModel.Fit(Enumerable.Range(0, 400).Select(i => (10 + i * 0.1, 1.0 + (i % 7 - 3) * 0.4)));
        Assert.That(model.ResidualSpreadPpm, Is.GreaterThan(0));
        Assert.That(DiaCoElutingModifiedForms.Ms1ErrorLimitPpm(model), Is.EqualTo(3 * model.ResidualSpreadPpm));
        Assert.That(DiaCoElutingModifiedForms.Ms1ErrorLimitPpm(Ms1OffsetModel.Constant(1.5)), Is.EqualTo(double.PositiveInfinity));
        Assert.That(DiaCoElutingModifiedForms.Ms1ErrorLimitPpm(null), Is.EqualTo(double.PositiveInfinity));

        var partner = Match(0, Unmodified, 30.00, 0.9);
        Assert.That(Find(double.PositiveInfinity, partner, Match(1, Deamidated, 30.02, 0.8, ms1ErrorPpm: 4.9)), Is.Empty);
        Assert.That(Find(double.PositiveInfinity, partner, Match(1, Deamidated, 30.02, 0.8, m0Found: false)), Has.Count.EqualTo(1));
    }

    /// <summary>
    /// A row of AllDiaCoElutingModifiedForms.tsv: the run, sequence and charge under mzLib's column names, so it joins
    /// AllDiaPrecursors.tsv; the partner; the gap; the MS1 evidence; and the limit, empty when there is none.
    /// </summary>
    [Test]
    public void ARowCarriesTheFormItsPartnerAndTheEvidence()
    {
        var header = DiaCoElutingModifiedForms.Header.Split('\t');
        Assert.That(header.Take(3), Is.EqualTo(new[] { "File Name", "Full Sequence", "Precursor Charge" }));
        var flagged = new DiaCoElutingModifiedForm(Match(1, Deamidated, 30.25, 0.125, ms1ErrorPpm: 4.75, charge: 3), Match(0, Unmodified, 30.0, 0.875));
        var row = DiaCoElutingModifiedForms.Row("a.mzML", flagged, 2.5).Split('\t');
        Assert.That(row, Is.EqualTo(new[] { "a.mzML", Deamidated, "3", Unmodified, "2", "0.25", "0.125", "0.875", "4.75", "2.5" }));
        Assert.That(DiaCoElutingModifiedForms.Row("a.mzML", flagged, double.PositiveInfinity).Split('\t').Last(), Is.Empty);
    }
}
