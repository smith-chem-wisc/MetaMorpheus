#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using EngineLayer.SpectrumMatch;
using Omics;

namespace EngineLayer;

/// <summary>
/// Protein groups fixed before the data, from the peptides the search space records for each protein (The et al., J Am Soc
/// Mass Spectrom 2016): proteins with the same peptides form one group, and a protein whose peptides are all another's forms
/// none. A peptide is a group's own when exactly one group holds it. Ranking each group on its own peptides only keeps a
/// peptide shared by a present and an absent protein from vouching for the absent one, which parsimony over the observed
/// peptides does not (The et al., J Proteome Res 2018).
/// </summary>
/// <remarks>
/// The groups depend on the search space alone, never on which peptides were seen, so they are the same in every run and
/// for any order of the input. Targets and decoys must be described alike, or decoy groups stop standing for false target
/// groups.
/// </remarks>
public sealed class FixedProteinGroups
{
    private readonly List<string[]> _members = [];
    private readonly Dictionary<string, int> _groupOfSequence = new(StringComparer.Ordinal);

    /// <param name="entries">Each peptide of the search space with the accessions of every protein that holds it.</param>
    /// <exception cref="ArgumentNullException"><paramref name="entries"/> is null.</exception>
    public FixedProteinGroups(IEnumerable<(string Sequence, IEnumerable<string> Accessions)> entries)
    {
        ArgumentNullException.ThrowIfNull(entries);
        var peptidesOf = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
        foreach (var (sequence, accessions) in entries)
        {
            foreach (string accession in accessions)
            {
                if (!peptidesOf.TryGetValue(accession, out var set))
                {
                    peptidesOf[accession] = set = new HashSet<string>(StringComparer.Ordinal);
                }
                set.Add(sequence);
            }
        }

        // proteins with the same peptides are one candidate group
        var candidates = peptidesOf
            .GroupBy(kv => string.Join("\u0001", kv.Value.Order(StringComparer.Ordinal)), StringComparer.Ordinal)
            .Select(g => (Members: g.Select(kv => kv.Key).Order(StringComparer.Ordinal).ToArray(), Peptides: g.First().Value))
            .OrderBy(c => c.Members[0], StringComparer.Ordinal)
            .ToList();
        var holders = new Dictionary<string, List<int>>(StringComparer.Ordinal);
        for (int i = 0; i < candidates.Count; i++)
        {
            foreach (string sequence in candidates[i].Peptides)
            {
                if (!holders.TryGetValue(sequence, out var list))
                {
                    holders[sequence] = list = [];
                }
                list.Add(i);
            }
        }

        // a candidate whose peptides are all another's is no group: any superset holds its rarest peptide
        var groupOfCandidate = new int[candidates.Count];
        for (int i = 0; i < candidates.Count; i++)
        {
            var peptides = candidates[i].Peptides;
            string rarest = peptides.MinBy(s => holders[s].Count)!;
            bool inAnother = holders[rarest].Any(j => j != i && candidates[j].Peptides.Count > peptides.Count && peptides.IsSubsetOf(candidates[j].Peptides));
            groupOfCandidate[i] = inAnother ? -1 : _members.Count;
            if (!inAnother)
            {
                _members.Add(candidates[i].Members);
            }
        }
        foreach (var (sequence, list) in holders)
        {
            var groups = list.Select(i => groupOfCandidate[i]).Where(g => g >= 0).Distinct().ToList();
            _groupOfSequence[sequence] = groups.Count == 1 ? groups[0] : -1;
        }
    }

    /// <summary>Each group's protein accessions, in ordinal order; a group's index is its place here.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Members => _members;

    /// <summary>The group a peptide is its own peptide of, or -1 when it is shared or no group holds it.</summary>
    public int GroupOwning(string sequence) => _groupOfSequence.TryGetValue(sequence, out int group) ? group : -1;
}

/// <summary>
/// Scores protein groups fixed before the data (<see cref="FixedProteinGroups"/>) on their own peptides only: each group's
/// <see cref="Omics.BioPolymerGroup.BioPolymerGroup.UniqueBioPolymersWithSetMods"/> as built, matched by the spectral matches
/// that pass the search's identification filter. A group with no such match is not reported. Classic target-decoy q-values
/// (D/T, made monotone) on the groups ranked by their best own peptide, ties broken by the group's first accession so that
/// the result does not depend on input order. No picked competition: it pairs a decoy with its own target, which a decoy
/// that picks up its own target's signal makes unfair.
/// </summary>
public sealed class FixedGroupScoringAndFdrEngine : ProteinScoringAndFdrEngine
{
    private readonly List<ProteinGroup> _groups;
    private readonly IList<SpectralMatch> _matches;

    /// <param name="proteinGroups">The groups, their unique peptides set to their own peptides.</param>
    /// <param name="matches">Every spectral match; those passing the identification filter are the evidence.</param>
    /// <exception cref="ArgumentNullException"><paramref name="proteinGroups"/> or <paramref name="matches"/> is null.</exception>
    public FixedGroupScoringAndFdrEngine(List<ProteinGroup> proteinGroups, IList<SpectralMatch> matches, CommonParameters commonParameters,
        List<(string fileName, CommonParameters fileSpecificParameters)>? fileSpecificParameters, List<string> nestedIds)
        : base(proteinGroups ?? throw new ArgumentNullException(nameof(proteinGroups)), matches ?? throw new ArgumentNullException(nameof(matches)),
            noOneHitWonders: false, treatModPeptidesAsDifferentPeptides: true, mergeIndistinguishableProteinGroups: false, commonParameters,
            fileSpecificParameters!, nestedIds, labelPeptidesUniqueToOneGroup: false)
    {
        _groups = proteinGroups;
        _matches = matches;
    }

    protected override MetaMorpheusEngineResults RunSpecific()
    {
        var results = new ProteinScoringAndFdrResults(this) { QValueThreshold = CommonParameters.FilterThreshold };
        var passing = _matches.FilterByQValue(includeHighQValuePsms: false, qValueThreshold: CommonParameters.FilterThreshold,
            filterAtPeptideLevel: false, filterType: FilterType).ToList();
        var matchesOf = new Dictionary<IBioPolymerWithSetMods, List<SpectralMatch>>();
        foreach (var match in passing)
        {
            foreach (var peptide in match.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer))
            {
                if (!matchesOf.TryGetValue(peptide, out var list))
                {
                    matchesOf[peptide] = list = [];
                }
                list.Add(match);
            }
        }

        var scored = new List<ProteinGroup>();
        foreach (var group in _groups)
        {
            foreach (var peptide in group.UniquePeptides)
            {
                if (matchesOf.TryGetValue(peptide, out var own))
                {
                    group.AllPsmsBelowOnePercentFDR.UnionWith(own);
                }
            }
            if (group.AllPsmsBelowOnePercentFDR.Count > 0)
            {
                group.Score();
                scored.Add(group);
            }
        }

        bool byPep = RankingFilter == FilterType.PepQValue;
        PopulateBestPeptideMetrics(scored, _matches, siteAmbiguousPepQValues: byPep);
        var ranked = scored
            .OrderBy(g => byPep ? g.BestPeptidePepQValue : g.BestPeptideQValue)
            .ThenByDescending(g => g.BestPeptideScore)
            .ThenBy(g => g.Proteins.Select(p => p.Accession).Min(StringComparer.Ordinal), StringComparer.Ordinal)
            .ToList();
        int targets = 0, decoys = 0;
        var q = new double[ranked.Count];
        for (int i = 0; i < ranked.Count; i++)
        {
            if (ranked[i].IsDecoy) decoys++; else targets++;
            ranked[i].CumulativeTarget = targets;
            ranked[i].CumulativeDecoy = decoys;
            q[i] = 1d * decoys / targets;
        }
        for (int i = ranked.Count - 1; i >= 0; i--)
        {
            ranked[i].QValue = i == ranked.Count - 1 ? q[i] : Math.Min(q[i], ranked[i + 1].QValue);
            ranked[i].CalculateSequenceCoverage();
        }
        results.SortedAndScoredProteinGroups = ranked;
        return results;
    }
}
