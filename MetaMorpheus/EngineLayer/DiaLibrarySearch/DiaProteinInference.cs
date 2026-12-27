#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using Chemistry;
using EngineLayer.FdrAnalysis;
using MassSpectrometry;
using MzLibUtil;
using Omics;
using Omics.Digestion;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;

namespace EngineLayer.DiaLibrarySearch;

/// <summary>Protein groups inferred from one DIA run's peptides, and the spectral matches they were inferred from.</summary>
/// <param name="ProteinGroups">MetaMorpheus's scored protein groups, with its protein q-values, best first.</param>
/// <param name="SpectralMatches">One per mapped peptide and protease, in the order of the peptides given.</param>
/// <param name="UnmappedPeptides">Peptides no protein of their own kind (target or decoy) yields; not used as evidence.</param>
/// <param name="UnmappedTargets">
/// The targets among <paramref name="UnmappedPeptides"/>. Decoys can map by the library's accessions where their targets
/// do not, so these shrink the target side alone.
/// </param>
public sealed record DiaProteinInferenceResult(List<ProteinGroup> ProteinGroups, List<SpectralMatch> SpectralMatches, int UnmappedPeptides,
    int UnmappedTargets);

/// <summary>One library entry's peptide and the accessions of the proteins it records, for groups fixed from the library.</summary>
/// <param name="FullSequence">The entry's full sequence.</param>
/// <param name="IsDecoy">Whether the entry is a decoy; a decoy accession not prefixed DECOY_ is prefixed.</param>
/// <param name="Accessions">The proteins the entry names.</param>
public sealed record LibraryPeptideProteins(string FullSequence, bool IsDecoy, IReadOnlyList<string> Accessions);

/// <summary>The peptides of runs that share a digestion and a library, for protein inference over every run of a search.</summary>
/// <param name="CommonParameters">Those runs' settings: their digestion places the peptides on the proteins.</param>
/// <param name="FullFilePath">The run the peptides came from; any one of several.</param>
/// <param name="DecoyAccessionsOf">As the decoyAccessionsOf of <see cref="DiaProteinInference"/>'s Infer.</param>
/// <param name="LibraryProteins">As its libraryProteins; given for every set or for none.</param>
/// <param name="IonsOf">The fragments a peptide was seen by, for the groups' fragment sequence coverage; null, or null for a peptide, leaves it uncovered.</param>
public sealed record DiaPeptideSet(IReadOnlyList<DiaPeptideMatch> Peptides, CommonParameters CommonParameters, string FullFilePath,
    Func<string, IReadOnlyList<string>?>? DecoyAccessionsOf = null, IReadOnlyCollection<LibraryPeptideProteins>? LibraryProteins = null,
    Func<DiaPeptideMatch, List<MatchedFragmentIon>?>? IonsOf = null);

/// <summary>
/// Protein inference for the DIA search, by MetaMorpheus's DDA engines unchanged: <see cref="ProteinParsimonyEngine"/>
/// then <see cref="ProteinScoringAndFdrEngine"/>, as PostSearchAnalysisTask runs them. This class is only the boundary:
/// it presents each DIA peptide as the spectral match those engines expect.
/// </summary>
/// <remarks>
/// One spectral match per peptide, not per precursor: the peptide carries a q-value for targets and decoys alike, which
/// protein FDR needs. Proteins come from digesting the database with the search's digestion parameters, as in DDA, so
/// the library's decoys must be digests of decoy proteins (as the library builder makes them).
/// </remarks>
public static class DiaProteinInference
{
    /// <summary>Every peptide the proteins yield under these digestion parameters, keyed by full sequence.</summary>
    /// <param name="only">If given, index only these full sequences (a whole proteome yields millions).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static Dictionary<string, List<PeptideWithSetModifications>> IndexPeptides(IEnumerable<Protein> proteins,
        CommonParameters commonParameters, List<Modification> fixedModifications, List<Modification> variableModifications,
        IReadOnlySet<string>? only = null)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(commonParameters);
        ArgumentNullException.ThrowIfNull(fixedModifications);
        ArgumentNullException.ThrowIfNull(variableModifications);

        var index = new Dictionary<string, List<PeptideWithSetModifications>>();
        foreach (var protein in proteins)
        {
            foreach (var peptide in protein.Digest(commonParameters.DigestionParams, fixedModifications, variableModifications).Cast<PeptideWithSetModifications>())
            {
                if (only is not null && !only.Contains(peptide.FullSequence))
                {
                    continue;
                }
                if (!index.TryGetValue(peptide.FullSequence, out var list))
                {
                    index[peptide.FullSequence] = list = [];
                }
                list.Add(peptide);
            }
        }
        return index;
    }

    /// <summary>
    /// Infers and scores protein groups from one run's peptides (<see cref="DiaPeptideFdr.Assign"/>), targets and decoys.
    /// Peptides passing the search's identification filter at <see cref="CommonParameters.FilterThreshold"/> are the
    /// evidence, as PSMs are in DDA. Every filter reads the peptide's q-value: the stand-in matches carry it as their
    /// q-value and q-value notch, and their PEP is untrained, so the PEP q-value filter falls back to the notch.
    /// </summary>
    /// <param name="proteins">Target and decoy proteins: the database the library was built from.</param>
    /// <param name="fullFilePath">The run the peptides came from.</param>
    /// <param name="targetSequenceOfDecoy">
    /// For a library whose decoys are reversed peptides rather than digests of decoy proteins: the target full sequence
    /// a decoy was made from, or null if none. Each decoy then takes its target's proteins, as decoy proteins. Null maps
    /// decoys by digesting the decoy proteins in <paramref name="proteins"/>.
    /// </param>
    /// <param name="decoyAccessionsOf">
    /// For a library whose decoys are digests of decoy proteins <paramref name="proteins"/> does not hold (permuted
    /// ones, say): the decoy protein accessions the library records for a decoy full sequence, or null if it names none.
    /// Each accession becomes one decoy protein holding exactly the decoy peptides that name it, so the decoy side keeps
    /// the protein structure the library was built with, whatever made its decoys.
    /// </param>
    /// <param name="libraryProteins">
    /// Every library entry, target and decoy alike, with the proteins it records: when given, protein groups are fixed from
    /// the library before the data (<see cref="FixedProteinGroups"/>) instead of parsimony over the peptides seen, and each
    /// group is ranked on its own peptides only (<see cref="FixedGroupScoringAndFdrEngine"/>). Each peptide is placed on its
    /// library proteins: a database protein of that accession where its sequence is, otherwise a protein made of that
    /// accession's library peptides laid end to end. Null keeps parsimony.
    /// </param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Decoys are given two ways to map.</exception>
    public static DiaProteinInferenceResult Infer(IReadOnlyList<DiaPeptideMatch> peptides, IEnumerable<Protein> proteins,
        CommonParameters commonParameters, string fullFilePath, List<Modification> fixedModifications, List<Modification> variableModifications,
        Func<string, string?>? targetSequenceOfDecoy = null, Func<string, IReadOnlyList<string>?>? decoyAccessionsOf = null,
        IReadOnlyCollection<LibraryPeptideProteins>? libraryProteins = null)
    {
        ArgumentNullException.ThrowIfNull(peptides);
        ArgumentNullException.ThrowIfNull(fullFilePath);
        if (targetSequenceOfDecoy is not null && decoyAccessionsOf is not null)
        {
            throw new ArgumentException("Give one way to map decoy peptides: by their targets or by their library accessions, not both.", nameof(decoyAccessionsOf));
        }
        if (libraryProteins is not null && (targetSequenceOfDecoy is not null || decoyAccessionsOf is not null))
        {
            throw new ArgumentException("Groups fixed from the library place every peptide by its library entry; give no other way to map decoys.", nameof(libraryProteins));
        }
        return Infer([new DiaPeptideSet(peptides, commonParameters, fullFilePath, decoyAccessionsOf, libraryProteins)], proteins, commonParameters,
            fixedModifications, variableModifications, targetSequenceOfDecoy);
    }

    /// <summary>
    /// Infers and scores protein groups once, from the peptides of every digestion a search used: each set's peptides are
    /// placed on the proteins by its own digestion, and parsimony weighs them protease by protease, as in DDA.
    /// </summary>
    /// <param name="commonParameters">The search's own settings, for the identification filter.</param>
    public static DiaProteinInferenceResult Infer(IReadOnlyList<DiaPeptideSet> sets, IEnumerable<Protein> proteins, CommonParameters commonParameters,
        List<Modification> fixedModifications, List<Modification> variableModifications, Func<string, string?>? targetSequenceOfDecoy = null)
    {
        var placement = sets.Any(s => s.LibraryProteins is not null) ? new LibraryPlacement(sets.SelectMany(s => s.LibraryProteins ?? []), proteins) : null;
        IDecoyMap? decoys = targetSequenceOfDecoy is not null ? new InheritedDecoys(targetSequenceOfDecoy)
            : sets.Any(s => s.DecoyAccessionsOf is not null) ? new LibraryDecoys(sets)
            : null;
        double shift = ScoreShift(sets.SelectMany(s => s.Peptides));
        var matches = new List<SpectralMatch>();
        int unmapped = 0, unmappedTargets = 0;
        foreach (var set in sets)
        {
            var index = placement is not null
                ? set.Peptides.Select(p => p.FullSequence).Distinct(StringComparer.Ordinal).ToDictionary(s => s, s => placement.Place(s, set.CommonParameters.DigestionParams), StringComparer.Ordinal)
                : IndexPeptides(proteins, set.CommonParameters, fixedModifications, variableModifications, set.Peptides
                    .Where(p => !p.IsDecoy || set.DecoyAccessionsOf is null)
                    .Select(p => p.IsDecoy && targetSequenceOfDecoy is not null ? targetSequenceOfDecoy(p.FullSequence) : p.FullSequence)
                    .OfType<string>().ToHashSet());
            matches.AddRange(BuildSpectralMatches(set, index, decoys, shift, ref unmapped, ref unmappedTargets));
        }
        // A peptide that several sets of one protease hold is one match, its best, as it is when those runs share a set; parsimony
        // weighs another protease's apart
        matches = matches.GroupBy(m => (m.FullSequence, m.IsDecoy, m.BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer.DigestionParams.DigestionAgent))
            .Select(peptide => peptide.MaxBy(m => m.Score)!).ToList();
        if (placement is not null)
        {
            return InferFromLibrary(placement, matches, commonParameters, unmapped, unmappedTargets);
        }

        var parsimony = (ProteinParsimonyResults)new ProteinParsimonyEngine(matches, modPeptidesAreDifferent: false,
            commonParameters!, null, []).Run();
        var scored = (ProteinScoringAndFdrResults)new ProteinScoringAndFdrEngine(parsimony.ProteinGroups, matches,
            noOneHitWonders: false, treatModPeptidesAsDifferentPeptides: false, mergeIndistinguishableProteinGroups: true,
            commonParameters!, null, []).Run();

        return new DiaProteinInferenceResult(scored.SortedAndScoredProteinGroups, matches, unmapped, unmappedTargets);
    }

    /// <summary>
    /// Protein groups fixed from the library before the data (<see cref="Infer"/>'s <c>libraryProteins</c>): each peptide
    /// placed on its library proteins, every group listing the placed peptides of its proteins, and a group's own peptides
    /// (<see cref="ProteinGroup.UniquePeptides"/>) those no other group holds.
    /// </summary>
    private static DiaProteinInferenceResult InferFromLibrary(LibraryPlacement placement, List<SpectralMatch> matches, CommonParameters commonParameters,
        int unmapped, int unmappedTargets)
    {
        var placed = matches.SelectMany(m => m.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer))
            .ToLookup(p => p.Parent.Accession, StringComparer.Ordinal);
        var groups = FixedProteinGroups.Of(placement.ProteinsOfPeptides).Where(members => members.Any(placed.Contains))
            .Select(members => new ProteinGroup(members.Select(a => (IBioPolymer)placement.ProteinOf(a)).ToHashSet(), members.SelectMany(a => placed[a]).ToHashSet(), []))
            .ToList();
        // A peptide seen is listed by every group that holds it, so one a single group lists is that group's own
        ProteinScoringAndFdrEngine.LabelPeptidesUniqueToOneGroup(groups, treatModPeptidesAsDifferentPeptides: true);
        var scored = (ProteinScoringAndFdrResults)new FixedGroupScoringAndFdrEngine(groups, matches, commonParameters, null, []).Run();
        return new DiaProteinInferenceResult(scored.SortedAndScoredProteinGroups, matches, unmapped, unmappedTargets);
    }

    /// <summary>The constant that brings the lowest score to 1: MetaMorpheus ignores a match scored at or below zero.</summary>
    /// <remarks>
    /// The constant is set by the lowest score among all the peptides, decoys included, so that no decoy is dropped. A
    /// group's written score is a sum of shifted peptide scores, so it is comparable within one search, not across
    /// searches. Protein q-values and the order of groups do not depend on it: picked protein FDR ranks on each group's
    /// best peptide, and one constant added to every score keeps that order.
    /// </remarks>
    private static double ScoreShift(IEnumerable<DiaPeptideMatch> peptides) => Math.Max(0, 1 - peptides.Select(p => p.Score).DefaultIfEmpty(1).Min());

    /// <summary>One spectral match per peptide that a protein of its own kind yields, attached to every such protein.</summary>
    private static List<SpectralMatch> BuildSpectralMatches(DiaPeptideSet set, Dictionary<string, List<PeptideWithSetModifications>> index, IDecoyMap? decoys,
        double shift, ref int unmapped, ref int unmappedTargets)
    {
        var matches = new List<SpectralMatch>();
        foreach (var peptide in set.Peptides)
        {
            var yields = peptide.IsDecoy && decoys is not null
                ? decoys.Yields(peptide.FullSequence, index, set.CommonParameters.DigestionParams)
                : index.TryGetValue(peptide.FullSequence, out var all)
                    ? all.Where(p => p.Parent.IsDecoy == peptide.IsDecoy).ToList()
                    : [];
            if (yields.Count == 0)
            {
                unmapped++;
                if (!peptide.IsDecoy)
                    unmappedTargets++;
                continue;
            }

            double score = peptide.Score + shift;
            var scan = SyntheticScan(peptide, yields[0], set.CommonParameters, set.FullFilePath);
            var ions = set.IonsOf?.Invoke(peptide) ?? [];
            var match = new PeptideSpectralMatch(yields[0], 0, score, peptide.BestPrecursorIndex, scan, set.CommonParameters, ions);
            foreach (var other in yields.Skip(1))
            {
                match.AddOrReplace(other, score, 0, true, ions);
            }
            match.ResolveAllAmbiguities();
            match.SetFdrValues(0, 0, peptide.QValue, 0, 0, peptide.QValue, double.NaN, pepQValue: 2);
            match.PeptideFdrInfo = new FdrInfo { QValue = peptide.QValue, QValueNotch = peptide.QValue, PEP = double.NaN, PEP_QValue = 2 };
            matches.Add(match);
        }
        return matches;
    }

    /// <summary>
    /// A stand-in scan: a DIA peptide is a chromatographic peak group, not one scan. Its scan number is the one-based
    /// library index of the peptide's best precursor, so each match points back to the precursor it came from.
    /// </summary>
    private static Ms2ScanWithSpecificMass SyntheticScan(DiaPeptideMatch peptide, PeptideWithSetModifications sequence,
        CommonParameters commonParameters, string fullFilePath)
    {
        int scanNumber = peptide.BestPrecursorIndex + 1;
        var scan = new MsDataScan(new MzSpectrum([1.0], [1.0], false), scanNumber, 2, true, Polarity.Positive, double.NaN,
            new MzRange(0, 1), null, MZAnalyzerType.Orbitrap, double.NaN, null, null, $"scan={scanNumber}", double.NaN, null,
            null, double.NaN, null, DissociationType.HCD, null, null);
        const int charge = 2;
        return new Ms2ScanWithSpecificMass(scan, sequence.MonoisotopicMass.ToMz(charge), charge, fullFilePath, commonParameters,
            Array.Empty<IsotopicEnvelope>());
    }

    /// <summary>Where decoy peptides go when digesting the database is not how the library made them.</summary>
    private interface IDecoyMap
    {
        /// <summary>The decoy proteins' peptides a decoy full sequence is under a digestion, or none.</summary>
        List<PeptideWithSetModifications> Yields(string decoyFullSequence, Dictionary<string, List<PeptideWithSetModifications>> index, IDigestionParams digestionParams);
    }

    /// <summary>
    /// Decoy peptides placed by the decoy protein accessions their library entries record: one decoy protein per accession,
    /// its sequence the decoys that name it laid end to end, each at its own positions. An accession that two sets name is
    /// one decoy protein holding the decoys of both, as its target is one protein under both digestions.
    /// </summary>
    /// <remarks>
    /// MetaMorpheus's picked protein FDR reads a decoy accession's text before its first '_' as the decoy identifier and
    /// pairs groups by what is left (<see cref="ProteinScoringAndFdrEngine"/>). An accession not prefixed DECOY_ (say
    /// P1_DECOY) would make each protein its own identifier and every stripped name the same, merging unrelated decoy
    /// proteins, so such an accession is prefixed DECOY_. mzLib's own decoy and entrapment accessions already are.
    /// </remarks>
    private sealed class LibraryDecoys : IDecoyMap
    {
        internal const string DecoyPrefix = "DECOY_";
        private readonly Dictionary<(string FullSequence, IDigestionParams Digestion), List<PeptideWithSetModifications>> _placed = [];

        public LibraryDecoys(IEnumerable<DiaPeptideSet> sets)
        {
            var byAccession = new Dictionary<string, SortedDictionary<string, HashSet<IDigestionParams>>>(StringComparer.Ordinal);
            foreach (var set in sets)
            {
                foreach (string sequence in set.Peptides.Where(p => p.IsDecoy).Select(p => p.FullSequence))
                {
                    foreach (string given in set.DecoyAccessionsOf?.Invoke(sequence) ?? [])
                    {
                        string accession = given.StartsWith(DecoyPrefix, StringComparison.Ordinal) ? given : DecoyPrefix + given;
                        if (!byAccession.TryGetValue(accession, out var named))
                        {
                            byAccession[accession] = named = new(StringComparer.Ordinal);
                        }
                        if (!named.TryGetValue(sequence, out var digestions))
                        {
                            named[sequence] = digestions = [];
                        }
                        digestions.Add(set.CommonParameters.DigestionParams);
                    }
                }
            }
            foreach (var (accession, named) in byAccession)
            {
                var sequences = named.Keys.ToList();
                var bases = sequences.Select(s => new PeptideWithSetModifications(s, GlobalVariables.AllModsKnownDictionary).BaseSequence).ToList();
                var protein = new Protein(string.Concat(bases), accession, isDecoy: true);
                int start = 1;
                for (int i = 0; i < sequences.Count; i++)
                {
                    foreach (var digestionParams in named[sequences[i]])
                    {
                        var peptide = new PeptideWithSetModifications(sequences[i], GlobalVariables.AllModsKnownDictionary, digestionParams: digestionParams, p: protein,
                            oneBasedStartResidueInProtein: start, oneBasedEndResidueInProtein: start + bases[i].Length - 1, missedCleavages: 0,
                            cleavageSpecificity: CleavageSpecificity.Full);
                        if (!_placed.TryGetValue((sequences[i], digestionParams), out var placed))
                        {
                            _placed[(sequences[i], digestionParams)] = placed = [];
                        }
                        placed.Add(peptide);
                    }
                    start += bases[i].Length;
                }
            }
        }

        public List<PeptideWithSetModifications> Yields(string decoyFullSequence, Dictionary<string, List<PeptideWithSetModifications>> index, IDigestionParams digestionParams) =>
            _placed.TryGetValue((decoyFullSequence, digestionParams), out var placed) ? placed : [];
    }

    /// <summary>
    /// Every peptide, target and decoy, placed by the proteins its library entry records. An accession is the database
    /// protein of that accession when the database holds it, of the same kind, with every one of the accession's library
    /// peptides in its sequence; otherwise a protein made of those library peptides laid end to end. A decoy accession not
    /// prefixed DECOY_ is prefixed, as <see cref="LibraryDecoys"/> does.
    /// </summary>
    private sealed class LibraryPlacement
    {
        private readonly Dictionary<(string FullSequence, bool IsDecoy), List<string>> _accessionsOf = [];
        private readonly Dictionary<string, SortedSet<string>> _sequencesOf = new(StringComparer.Ordinal);
        private readonly Dictionary<string, bool> _isDecoy = new(StringComparer.Ordinal);
        private readonly Dictionary<string, Protein> _database = new(StringComparer.Ordinal);
        private readonly Dictionary<string, Protein> _proteins = new(StringComparer.Ordinal);

        public LibraryPlacement(IEnumerable<LibraryPeptideProteins> entries, IEnumerable<Protein> database)
        {
            foreach (var entry in entries)
            {
                if (!_accessionsOf.TryGetValue((entry.FullSequence, entry.IsDecoy), out var accessions))
                {
                    _accessionsOf[(entry.FullSequence, entry.IsDecoy)] = accessions = [];
                }
                foreach (string given in entry.Accessions.Where(a => a.Length > 0))
                {
                    string accession = entry.IsDecoy && !given.StartsWith(LibraryDecoys.DecoyPrefix, StringComparison.Ordinal) ? LibraryDecoys.DecoyPrefix + given : given;
                    if (!accessions.Contains(accession, StringComparer.Ordinal))
                    {
                        accessions.Add(accession);
                    }
                    if (!_sequencesOf.TryGetValue(accession, out var sequences))
                    {
                        _sequencesOf[accession] = sequences = new SortedSet<string>(StringComparer.Ordinal);
                    }
                    sequences.Add(entry.FullSequence);
                    _isDecoy[accession] = entry.IsDecoy;
                }
            }
            foreach (var protein in database)
            {
                _database.TryAdd(protein.Accession, protein);
            }
        }

        /// <summary>
        /// Each library peptide's proteins, for <see cref="FixedProteinGroups"/>. A decoy with a target's sequence is a peptide
        /// of its own, so a target protein's group never depends on a decoy protein.
        /// </summary>
        public IEnumerable<IReadOnlyCollection<string>> ProteinsOfPeptides => _accessionsOf.Values;

        public Protein ProteinOf(string accession)
        {
            if (_proteins.TryGetValue(accession, out var known))
            {
                return known;
            }
            bool isDecoy = _isDecoy[accession];
            var bases = _sequencesOf[accession].Select(BaseOf).ToList();
            var protein = _database.TryGetValue(accession, out var fromDatabase) && fromDatabase.IsDecoy == isDecoy
                && bases.All(b => fromDatabase.BaseSequence.Contains(b, StringComparison.Ordinal))
                ? fromDatabase
                : new Protein(string.Concat(bases), accession, isDecoy: isDecoy);
            _proteins[accession] = protein;
            return protein;
        }

        /// <summary>The peptide in each protein its library entries name, targets' and decoys' alike.</summary>
        public List<PeptideWithSetModifications> Place(string fullSequence, IDigestionParams digestionParams)
        {
            string baseSequence = BaseOf(fullSequence);
            var placed = new List<PeptideWithSetModifications>();
            foreach (string accession in new[] { false, true }.SelectMany(isDecoy => _accessionsOf.GetValueOrDefault((fullSequence, isDecoy)) ?? []))
            {
                var protein = ProteinOf(accession);
                int start = protein.BaseSequence.IndexOf(baseSequence, StringComparison.Ordinal) + 1;
                placed.Add(new PeptideWithSetModifications(fullSequence, GlobalVariables.AllModsKnownDictionary, digestionParams: digestionParams, p: protein,
                    oneBasedStartResidueInProtein: start, oneBasedEndResidueInProtein: start + baseSequence.Length - 1, missedCleavages: 0,
                    cleavageSpecificity: CleavageSpecificity.Full));
            }
            return placed;
        }

        private static string BaseOf(string fullSequence) =>
            new PeptideWithSetModifications(fullSequence, GlobalVariables.AllModsKnownDictionary).BaseSequence;
    }

    /// <summary>
    /// Decoy peptides that take their target's proteins: one decoy protein per target protein (its reverse, accession
    /// prefixed DECOY_), with each decoy peptide placed where its target sits, mirrored.
    /// </summary>
    private sealed class InheritedDecoys(Func<string, string?> targetSequenceOf) : IDecoyMap
    {
        private readonly Dictionary<Protein, Protein> _decoyProteins = new(ReferenceEqualityComparer.Instance);

        public List<PeptideWithSetModifications> Yields(string decoyFullSequence, Dictionary<string, List<PeptideWithSetModifications>> index, IDigestionParams digestionParams)
        {
            string? target = targetSequenceOf(decoyFullSequence);
            if (target is null || !index.TryGetValue(target, out var targets))
            {
                return [];
            }
            return targets.Where(t => !t.Parent.IsDecoy).Select(t => DecoyOf(t, decoyFullSequence)).ToList();
        }

        private PeptideWithSetModifications DecoyOf(PeptideWithSetModifications target, string decoyFullSequence)
        {
            var protein = target.Protein;
            if (!_decoyProteins.TryGetValue(protein, out var decoyProtein))
            {
                decoyProtein = new Protein(new string(protein.BaseSequence.Reverse().ToArray()), "DECOY_" + protein.Accession, isDecoy: true);
                _decoyProteins[protein] = decoyProtein;
            }
            int length = protein.Length;
            return new PeptideWithSetModifications(decoyFullSequence, GlobalVariables.AllModsKnownDictionary,
                digestionParams: target.DigestionParams, p: decoyProtein,
                oneBasedStartResidueInProtein: length - target.OneBasedEndResidue + 1,
                oneBasedEndResidueInProtein: length - target.OneBasedStartResidue + 1,
                missedCleavages: target.MissedCleavages, cleavageSpecificity: target.CleavageSpecificityForFdrCategory,
                pairedTargetDecoySequence: target.FullSequence);
        }
    }
}