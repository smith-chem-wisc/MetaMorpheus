#nullable enable
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using EngineLayer.DiaLibrarySearch;
using MzLibUtil;
using NUnit.Framework;
using StatisticalModels;

namespace Test.DiaLibrarySearch;

/// <summary>
/// Peptide-level FDR for the DIA search. Precursors (charge states) collapse to peptides, each keeping its best-scoring
/// precursor. q-values then come from a fresh target-decoy competition among peptides, never inherited from precursors,
/// as MetaMorpheus's FdrAnalysisEngine does for DDA.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaPeptideFdrTests
{
    private static DiaPrecursorMatch Match(int index, string sequence, int charge, bool isDecoy, double score) =>
        new(index, sequence, charge, 500, isDecoy, new Irt(0), new RtMinutes(10), new Irt(0), score, [score], QValue: 0.5);

    [Test]
    public void ChargeStatesCollapseToThePeptidesBestPrecursor()
    {
        var precursors = new List<DiaPrecursorMatch>
        {
            Match(0, "PEPTIDEK", 2, false, 3.0),
            Match(1, "PEPTIDEK", 3, false, 7.0),
            Match(2, "EDITPEPK", 2, true, 1.0),
        };

        var peptides = DiaPeptideFdr.Assign(precursors);

        Assert.That(peptides, Has.Count.EqualTo(2));
        var peptide = peptides.Single(p => p.FullSequence == "PEPTIDEK");
        Assert.That(peptide.Score, Is.EqualTo(7.0));
        Assert.That(peptide.BestPrecursorIndex, Is.EqualTo(1));
        Assert.That(peptide.IsDecoy, Is.False);
    }

    /// <summary>
    /// The q-values are those of a fresh competition among peptides: the shared (D+1)/T over the peptides' best scores. Two
    /// charge states of a target no longer count twice.
    /// </summary>
    [Test]
    public void PeptideQValuesComeFromAFreshCompetitionAmongPeptides()
    {
        var random = new Random(3);
        var precursors = new List<DiaPrecursorMatch>();
        for (int i = 0; i < 300; i++)
        {
            bool decoy = i % 3 == 0;
            string sequence = $"PEP{i:D4}K";
            precursors.Add(Match(2 * i, sequence, 2, decoy, random.NextDouble() + (decoy ? 0 : 0.5)));
            precursors.Add(Match(2 * i + 1, sequence, 3, decoy, random.NextDouble() + (decoy ? 0 : 0.5)));
        }

        var peptides = DiaPeptideFdr.Assign(precursors);

        var expected = TargetDecoyQValues.Compute(peptides.Select(p => p.Score).ToArray(), peptides.Select(p => p.IsDecoy).ToArray());
        Assert.That(peptides, Has.Count.EqualTo(300));
        for (int i = 0; i < peptides.Count; i++)
            Assert.That(peptides[i].QValue, Is.EqualTo(expected[i]).Within(1e-12), peptides[i].FullSequence);
        Assert.That(peptides.All(p => p.Score == precursors.Where(m => m.FullSequence == p.FullSequence).Max(m => m.Score)));
    }

    /// <summary>Equal best scores go to the lower precursor index, so the choice never depends on input order.</summary>
    [Test]
    public void TiedChargeStatesKeepTheLowerPrecursorIndex()
    {
        var precursors = new List<DiaPrecursorMatch> { Match(9, "PEPTIDEK", 3, false, 5.0), Match(4, "PEPTIDEK", 2, false, 5.0) };

        Assert.That(DiaPeptideFdr.Assign(precursors).Single().BestPrecursorIndex, Is.EqualTo(4));
        Assert.That(DiaPeptideFdr.Assign(precursors.AsEnumerable().Reverse().ToList()).Single().BestPrecursorIndex, Is.EqualTo(4));
    }

    [Test]
    public void NoPrecursorsMeansNoPeptides()
    {
        Assert.That(DiaPeptideFdr.Assign([]), Is.Empty);
        Assert.Throws<ArgumentNullException>(() => DiaPeptideFdr.Assign(null!));
        Assert.That(new DiaPeptideFdr.BestPrecursors().Assign(), Is.Empty);
    }

    /// <summary>
    /// Several runs (PLAN D4, "peptide, global"): kept a run at a time, each peptide's best precursor over the runs gives
    /// the same peptides as pooling every run's matches, and each names the run its best precursor came from. A tie keeps
    /// the earlier run, as the pooled order does.
    /// </summary>
    [Test]
    public void PeptidesOverSeveralRunsAreThoseOfThePooledRuns()
    {
        var random = new Random(5);
        var runs = Enumerable.Range(0, 3).Select(r => Enumerable.Range(0, 200).Select(i =>
        {
            bool decoy = i % 4 == 0;
            int charge = 2 + i % 2;
            // Precursor 6 scores the same in every run, so the tie rule shows
            double score = i == 6 ? 2.0 : random.NextDouble() + (decoy ? 0 : 0.4);
            return Match(i, $"PEP{i / 2:D3}K", charge, decoy, score);
        }).ToList()).ToList();

        var best = new DiaPeptideFdr.BestPrecursors();
        for (int r = 0; r < runs.Count; r++)
            best.Add($"run{r}.mzML", runs[r]);
        var peptides = best.Assign();

        var pooled = DiaPeptideFdr.Assign(runs.SelectMany(run => run).ToList());
        Assert.That(peptides.Select(p => p.Peptide), Is.EqualTo(pooled));
        foreach (var (peptide, precursor, run) in peptides)
        {
            Assert.That(precursor.PrecursorIndex, Is.EqualTo(peptide.BestPrecursorIndex));
            Assert.That(precursor.Score, Is.EqualTo(peptide.Score));
            int r = int.Parse(run[3..4]);
            Assert.That(runs[r], Does.Contain(precursor), "the run named holds the best precursor");
            Assert.That(runs.Take(r).SelectMany(x => x).Where(m => m.FullSequence == peptide.FullSequence && m.IsDecoy == peptide.IsDecoy),
                Has.None.Matches<DiaPrecursorMatch>(m => m.Score >= peptide.Score), "no earlier run scored as well");
        }
        Assert.That(peptides.Single(p => p.Peptide.BestPrecursorIndex == 6).Run, Is.EqualTo("run0.mzML"));
    }

    /// <summary>
    /// Groups of runs that share a protease but not a library: each group keeps its own peptides, with their best precursors in
    /// its own library, and their q-values are those of every run pooled.
    /// </summary>
    [Test]
    public void GroupsOfOneProteaseShareTheirPeptidesQValues()
    {
        var random = new Random(5);
        // The second group's library holds the same peptides at other indices, and 40 of its own
        List<DiaPrecursorMatch> Run(int firstIndex, int count) => Enumerable.Range(0, count)
            .Select(i => Match(firstIndex + i, $"PEP{i:D3}K", 2, i % 4 == 0, random.NextDouble() + (i % 4 == 0 ? 0 : 0.4))).ToList();
        List<DiaPrecursorMatch> first = Run(0, 200), second = Run(1000, 240);
        var groups = new[] { first, second }.Select((run, g) =>
        {
            var best = new DiaPeptideFdr.BestPrecursors();
            best.Add($"run{g}.mzML", run);
            return best;
        }).ToList();

        var peptides = DiaPeptideFdr.BestPrecursors.Assign(groups);

        var pooled = DiaPeptideFdr.Assign(first.Concat(second).ToList()).ToDictionary(p => p.FullSequence, p => p.QValue);
        Assert.That(peptides.Select(g => g.Count), Is.EqualTo(new[] { 200, 240 }));
        foreach (var (group, run) in peptides.Zip(new[] { first, second }))
            foreach (var (peptide, precursor, _) in group)
            {
                Assert.That(run, Does.Contain(precursor));
                Assert.That((peptide.BestPrecursorIndex, peptide.Score), Is.EqualTo((precursor.PrecursorIndex, precursor.Score)));
                Assert.That(peptide.QValue, Is.EqualTo(pooled[peptide.FullSequence]), peptide.FullSequence);
            }
        Assert.That(groups[0].Assign().Select(p => p.Peptide.QValue), Is.Not.EqualTo(peptides[0].Select(p => p.Peptide.QValue)), "one group alone would give others");
        Assert.That(DiaPeptideFdr.BestPrecursors.Assign([groups[0]]).Single(), Is.EqualTo(groups[0].Assign()), "a protease with one group keeps that group's");
    }
}
