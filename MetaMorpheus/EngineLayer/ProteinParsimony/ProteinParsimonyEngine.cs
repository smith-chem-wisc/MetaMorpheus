using EngineLayer.ProteinParsimony;
using Proteomics;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Reflection.Metadata.Ecma335;
using System.Threading.Tasks;
using Omics;
using IDigestionParams = Omics.Digestion.IDigestionParams;
using Transcriptomics.Digestion;
using Transcriptomics;
using EngineLayer.SpectrumMatch;
using MzLibUtil;
using System.Threading;

namespace EngineLayer
{
    public class ProteinParsimonyEngine : MetaMorpheusEngine
    {
        private static readonly HashSetPool<IBioPolymer> BioPolymerHashSetPool = new(256);
        private static readonly HashSetPool<SpectralMatchHypothesis> HypothesisHashSetPool = new(256);

        /// <summary>
        /// All peptides meeting the prefiltering criteria for parsimony (e.g., peptides from non-ambiguous high-confidence PSMs)
        /// </summary>
        private readonly HashSet<IBioPolymerWithSetMods> _fdrFilteredPeptides;

        private readonly List<SpectralMatch> _fdrFilteredPsms;
        private readonly List<SpectralMatch> _allPsms;

        /// <summary>
        /// User-selectable option that treats differently-modified forms of a peptide as different peptides for the purposes of parsimony
        /// </summary>
        private readonly bool _treatModPeptidesAsDifferentPeptides;

        /// <summary>
        /// Takes every PSM from the search; the engine filters them for parsimony itself. All of them are kept so that
        /// protein associations of low-confidence PSMs can be removed when a parsimonious protein explains them.
        /// </summary>
        public ProteinParsimonyEngine(List<SpectralMatch> unFilteredPsmsForParsimony, bool modPeptidesAreDifferent, CommonParameters commonParameters, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters, List<string> nestedIds)
            : this(FilteredPsms.Filter(unFilteredPsmsForParsimony,
                    commonParams: commonParameters,
                    includeDecoys: true,
                    includeContaminants: true,
                    includeAmbiguous: false,
                    includeHighQValuePsms: false).FilteredPsmsList,
                unFilteredPsmsForParsimony, modPeptidesAreDifferent, commonParameters, fileSpecificParameters, nestedIds) { }

        /// <summary>
        /// Takes PSMs the caller has already filtered; they are used as-is and not filtered again. As with the constructor
        /// that filters, <paramref name="allPsms"/> are the PSMs whose protein associations are trimmed after parsimony.
        /// </summary>
        public ProteinParsimonyEngine(FilteredPsms filteredPsms, List<SpectralMatch> allPsms, bool modPeptidesAreDifferent, CommonParameters commonParameters, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters, List<string> nestedIds)
            : this(filteredPsms.FilteredPsmsList, allPsms, modPeptidesAreDifferent, commonParameters, fileSpecificParameters, nestedIds) { }

        /// <param name="psmsForParsimony">PSMs to build parsimony from, used as-is (no q-value filtering here)</param>
        /// <param name="allPsms">PSMs whose protein associations may be pruned after parsimony</param>
        protected ProteinParsimonyEngine(List<SpectralMatch> psmsForParsimony, List<SpectralMatch> allPsms, bool modPeptidesAreDifferent, CommonParameters commonParameters, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters, List<string> nestedIds) : base(commonParameters, fileSpecificParameters, nestedIds)
        {
            _treatModPeptidesAsDifferentPeptides = modPeptidesAreDifferent;

            // parsimony will only use non-ambiguous, high-confidence PSMs
            // KEEP contaminants for use in parsimony!
            if (modPeptidesAreDifferent)
            {
                _fdrFilteredPsms = psmsForParsimony.Where(p => p.FullSequence != null).ToList();
            }
            else
            {
                _fdrFilteredPsms = psmsForParsimony.Where(p => p.BaseSequence != null).ToList();
            }

            // peptides to use in parsimony = peptides observed in high-confidence PSMs (including decoys)
            _fdrFilteredPeptides = new HashSet<IBioPolymerWithSetMods>();
            foreach (var psm in _fdrFilteredPsms)
            {
                foreach (var peptide in psm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer))
                {
                    _fdrFilteredPeptides.Add(peptide);
                }
            }

            // we're storing all PSMs (not just FDR-filtered ones) here because we will remove some protein associations
            // from low-confidence PSMs if they can be explained by a parsimonious protein
            _allPsms = allPsms;
        }

        protected override MetaMorpheusEngineResults RunSpecific()
        {
            ProteinParsimonyResults myAnalysisResults = new ProteinParsimonyResults(this);

            myAnalysisResults.ProteinGroups = RunProteinParsimonyEngine(out int hypothesesAdded, out int hypothesesRemoved);
            myAnalysisResults.HypothesesRemoved = hypothesesRemoved;
            myAnalysisResults.HypothesesAdded = hypothesesAdded;

            return myAnalysisResults;
        }

        /// <summary>
        /// TODO: Summarize parsimony;
        /// Parsimony algorithm based on: https://www.ncbi.nlm.nih.gov/pubmed/14632076 Anal Chem. 2003 Sep 1;75(17):4646-58.
        /// TODO: Note describing that peptide objects with the same sequence are associated with different proteins
        /// </summary>
        private List<ProteinGroup> RunProteinParsimonyEngine(out int hypothesesAdded, out int hypothesesRemoved)
        {
            hypothesesAdded = 0;
            hypothesesRemoved = 0;

            // if there are no peptides observed, there are no proteins; return an empty list of protein groups
            if (_fdrFilteredPeptides.Count == 0)
            {
                return new List<ProteinGroup>();
            }

            // stage 5's trim can resolve PSMs that were ambiguous going in; repeat until it resolves none
            HashSet<IBioPolymerWithSetMods> uniquePeptides;
            do
            {
                uniquePeptides = RunParsimonyPass(ref hypothesesAdded, ref hypothesesRemoved);
            } while (AddPsmsResolvedByTrimming());

            // construct protein groups
            List<ProteinGroup> proteinGroups = ConstructProteinGroups(uniquePeptides);

            // finished with parsimony
            return proteinGroups;
        }

        /// <summary>
        /// One pass of parsimony stages 0-5 over <see cref="_fdrFilteredPeptides"/>. Returns the database-level unique peptides.
        /// </summary>
        private HashSet<IBioPolymerWithSetMods> RunParsimonyPass(ref int hypothesesAdded, ref int hypothesesRemoved)
        {
            // parsimonious list of proteins built by this protein parsimony engine
            HashSet<IBioPolymer> parsimoniousProteinList = new();

            // list of peptides that can only be digestion products of one protein in the proteome (considering different protease digestion rules)
            HashSet<IBioPolymerWithSetMods> uniquePeptides = new();

            // Parsimony stage 0: create peptide-protein associations if needed because the user wants a modification-agnostic parsimony
            // this is needed for edge cases digesting a protein .xml from UniProt that has peptide sequences shared between proteins
            // that have unevenly-shared modifications
            if (!_treatModPeptidesAsDifferentPeptides)
            {
                foreach (var protease in _fdrFilteredPsms.GroupBy(p => p.DigestionParams.DigestionAgent))
                {
                    Dictionary<string, List<SpectralMatch>> sequenceWithPsms = new Dictionary<string, List<SpectralMatch>>();

                    // for each protease, match the base sequence of each peptide to its PSMs
                    foreach (SpectralMatch psm in protease)
                    {
                        if (sequenceWithPsms.TryGetValue(psm.BaseSequence, out List<SpectralMatch> peptidesForThisBaseSequence))
                        {
                            peptidesForThisBaseSequence.Add(psm);
                        }
                        else
                        {
                            sequenceWithPsms[psm.BaseSequence] = new List<SpectralMatch> { psm };
                        }
                    }

                    var sequenceWithPsmsList = sequenceWithPsms.ToList();

                    // create new peptide-protein associations as needed
                    int added = 0;
                    Parallel.ForEach(Partitioner.Create(0, sequenceWithPsmsList.Count),
                        new ParallelOptions { MaxDegreeOfParallelism = CommonParameters.MaxThreadsToUsePerFile },
                        (range, loopState) =>
                        {
                            for (int i = range.Item1; i < range.Item2; i++)
                            {
                                var baseSequence = sequenceWithPsmsList[i];

                                var peptidesWithNotchInfo = HypothesisHashSetPool.Get();
                                var proteinsForThisBaseSequence = BioPolymerHashSetPool.Get();
                                bool hasModifiedPeptide = false;

                                try
                                {
                                    foreach (var psm in baseSequence.Value)
                                    {
                                        foreach (var peptideWithNotchInfo in psm.BestMatchingBioPolymersWithSetMods)
                                        {
                                            if (peptidesWithNotchInfo.Add(peptideWithNotchInfo))
                                            {
                                                if (peptideWithNotchInfo.SpecificBioPolymer.NumMods > 0)
                                                {
                                                    hasModifiedPeptide = true;
                                                }

                                                proteinsForThisBaseSequence.Add(peptideWithNotchInfo.SpecificBioPolymer.Parent);
                                            }
                                        }
                                    }

                                    // if the base seq has >1 PeptideWithSetMods object and has >0 mods, it might need to be matched to new proteins
                                    if (peptidesWithNotchInfo.Count <= 1 || !hasModifiedPeptide)
                                    {
                                        continue;
                                    }

                                    bool needToAddPeptideToProteinAssociations = false;

                                    // numProteinsForThisBaseSequence is the total number of proteins that this base sequence is a digestion product of
                                    int numProteinsForThisBaseSequence = proteinsForThisBaseSequence.Count;

                                    if (numProteinsForThisBaseSequence == 1)
                                    {
                                        continue;
                                    }

                                    foreach (var psm in baseSequence.Value)
                                    {
                                        // numProteinsForThisPsm is the number of proteins that this PSM's peptides are associated with
                                        var proteinsForThisPsm = BioPolymerHashSetPool.Get();
                                        try
                                        {
                                            foreach (var peptideWithNotch in psm.BestMatchingBioPolymersWithSetMods)
                                            {
                                                proteinsForThisPsm.Add(peptideWithNotch.SpecificBioPolymer.Parent);
                                            }

                                            int numProteinsForThisPsm = proteinsForThisPsm.Count;

                                            if (numProteinsForThisPsm != numProteinsForThisBaseSequence)
                                            {
                                                // this PSM is not matched to all the proteins that it should be matched to
                                                // at this point we know that we need to make some new peptide-protein associations
                                                needToAddPeptideToProteinAssociations = true;
                                            }
                                        }
                                        finally
                                        {
                                            BioPolymerHashSetPool.Return(proteinsForThisPsm);
                                        }
                                    }

                                    if (!needToAddPeptideToProteinAssociations)
                                    {
                                        continue;
                                    }

                                    // this gets the digestion info for all of the peptide-protein associations that should exist
                                    var proteinToPeptideInfo = new Dictionary<IBioPolymer,
                                        (IDigestionParams DigestParams, int OneBasedStart, int OneBasedEnd, int MissedCleavages, int Notch,
                                        Omics.Digestion.CleavageSpecificity CleavageSpecificity)>();

                                    foreach (SpectralMatch psm in baseSequence.Value)
                                    {
                                        foreach (var peptideWithNotch in psm.BestMatchingBioPolymersWithSetMods)
                                        {
                                            IBioPolymerWithSetMods peptide = peptideWithNotch.SpecificBioPolymer;
                                            IBioPolymer protein = peptide.Parent;

                                            if (!proteinToPeptideInfo.ContainsKey(protein))
                                            {
                                                proteinToPeptideInfo.Add(protein,
                                                    (peptideWithNotch.SpecificBioPolymer.DigestionParams,
                                                    peptideWithNotch.SpecificBioPolymer.OneBasedStartResidue,
                                                    peptideWithNotch.SpecificBioPolymer.OneBasedEndResidue,
                                                    peptideWithNotch.SpecificBioPolymer.MissedCleavages,
                                                    peptideWithNotch.Notch,
                                                    peptideWithNotch.SpecificBioPolymer.CleavageSpecificityForFdrCategory));
                                            }
                                        }
                                    }

                                    // create any new associations that need to be made
                                    foreach (SpectralMatch psm in baseSequence.Value)
                                    {
                                        var tentativeMatch = psm.BestMatchingBioPolymersWithSetMods.First();
                                        IBioPolymerWithSetMods originalPeptide = tentativeMatch.SpecificBioPolymer;
                                        List<MatchedFragmentIon> mfi = tentativeMatch.MatchedIons;
                                        var psmProteins = BioPolymerHashSetPool.Get();
                                        try
                                        {
                                            foreach (var peptideWithNotch in psm.BestMatchingBioPolymersWithSetMods)
                                            {
                                                psmProteins.Add(peptideWithNotch.SpecificBioPolymer.Parent);
                                            }

                                            foreach (var proteinWithDigestInfo in proteinToPeptideInfo)
                                            {
                                                if (!psmProteins.Contains(proteinWithDigestInfo.Key))
                                                {
                                                    IBioPolymerWithSetMods pep;
                                                    if (GlobalVariables.AnalyteType is AnalyteType.Oligo)
                                                    {
                                                        pep = new OligoWithSetMods(proteinWithDigestInfo.Key as NucleicAcid, proteinWithDigestInfo.Value.DigestParams as RnaDigestionParams, proteinWithDigestInfo.Value.OneBasedStart, proteinWithDigestInfo.Value.OneBasedEnd, proteinWithDigestInfo.Value.MissedCleavages, proteinWithDigestInfo.Value.CleavageSpecificity, originalPeptide.AllModsOneIsNterminus, originalPeptide.NumFixedMods);
                                                    }
                                                    else
                                                    {
                                                        pep = new PeptideWithSetModifications(proteinWithDigestInfo.Key as Protein, proteinWithDigestInfo.Value.DigestParams, proteinWithDigestInfo.Value.OneBasedStart, proteinWithDigestInfo.Value.OneBasedEnd, proteinWithDigestInfo.Value.CleavageSpecificity, originalPeptide.Description, proteinWithDigestInfo.Value.MissedCleavages, originalPeptide.AllModsOneIsNterminus, originalPeptide.NumFixedMods);
                                                    }

                                                    lock (_fdrFilteredPeptides)
                                                    {
                                                        _fdrFilteredPeptides.Add(pep);
                                                    }

                                                    var hypothesis = new SpectralMatchHypothesis(proteinWithDigestInfo.Value.Notch, pep, mfi, psm.Score);
                                                    hypothesis.QValueNotch = tentativeMatch.QValueNotch;
                                                    hypothesis.CumulativeTargetNotch = tentativeMatch.CumulativeTargetNotch;
                                                    hypothesis.CumulativeDecoyNotch = tentativeMatch.CumulativeDecoyNotch;
                                                    hypothesis.PeptideQValueNotch = tentativeMatch.PeptideQValueNotch;
                                                    hypothesis.PeptideCumulativeTargetNotch = tentativeMatch.PeptideCumulativeTargetNotch;
                                                    hypothesis.PeptideCumulativeDecoyNotch = tentativeMatch.PeptideCumulativeDecoyNotch;

                                                    if (psm.AddProteinMatch(hypothesis))
                                                        Interlocked.Increment(ref added);
                                                }
                                            }
                                        }
                                        finally
                                        {
                                            BioPolymerHashSetPool.Return(psmProteins);
                                        }
                                    }
                                }
                                finally
                                {
                                    HypothesisHashSetPool.Return(peptidesWithNotchInfo);
                                    BioPolymerHashSetPool.Return(proteinsForThisBaseSequence);
                                }
                            }
                        }
                    );
                    hypothesesAdded += added;
                }
            }

            // Parsimony stage 1: add proteins with unique peptides (for each protease)
            var peptidesGroupedByProtease = _fdrFilteredPeptides.GroupBy(p => p.DigestionParams.DigestionAgent);
            foreach (var peptidesForThisProtease in peptidesGroupedByProtease)
            {
                Dictionary<string, List<IBioPolymer>> peptideSequenceToProteinsForThisProtease = new();
                Dictionary<string, List<IBioPolymerWithSetMods>> sequenceToPwsm = new();

                foreach (IBioPolymerWithSetMods peptide in peptidesForThisProtease)
                {
                    string sequence = peptide.BaseSequence;
                    if (_treatModPeptidesAsDifferentPeptides)
                    {
                        //these and next set to full sequence but might be base sequence. treat modified as unique makes sense to use full
                        sequence = peptide.FullSequence;
                    }

                    if (peptideSequenceToProteinsForThisProtease.TryGetValue(sequence, out List<IBioPolymer> proteinsForThisPeptideSequence))
                    {
                        proteinsForThisPeptideSequence.Add(peptide.Parent);
                    }
                    else
                    {
                        peptideSequenceToProteinsForThisProtease.Add(sequence, new List<IBioPolymer> { peptide.Parent });
                    }

                    if (sequenceToPwsm.TryGetValue(sequence, out List<IBioPolymerWithSetMods> peptidesForThisSequence))
                    {
                        peptidesForThisSequence.Add(peptide);
                    }
                    else
                    {
                        sequenceToPwsm.Add(sequence, new List<IBioPolymerWithSetMods> { peptide });
                    }
                }

                // A sequence is unique when ONE protein contains it. That protein can appear in the list several times
                // (once per modified form, per full sequence of an ambiguous match, per position of a repeat), so count
                // distinct proteins, not list entries.
                foreach (var uniquePeptide in peptideSequenceToProteinsForThisProtease.Where(p => p.Value.Distinct().Count() == 1))
                {
                    // add the protein with the unique peptide to the parsimonious protein list
                    IBioPolymer proteinWithUniquePeptideSequence = uniquePeptide.Value.First();
                    parsimoniousProteinList.Add(proteinWithUniquePeptideSequence);

                    // add every peptide with this sequence (each form, each position) to the list of unique peptides;
                    // a form left out would be reported as shared
                    uniquePeptides.UnionWith(sequenceToPwsm[uniquePeptide.Key]);
                }
            }

            // Parsimony stage 2: build the peptide-protein matching structure for the parsimony greedy algorithm
            // and remove all peptides observed by proteins with unique peptides
            Dictionary<ParsimonySequence, List<IBioPolymer>> peptideSequenceToProteins = new();

            // this dictionary associates proteins w/ all peptide sequences (list will NOT shrink over time)
            // this is used in case of greedy algorithm ties to figure out which protein has more total peptides observed
            Dictionary<IBioPolymer, HashSet<ParsimonySequence>> proteinToPepSeqMatch = new();

            foreach (var peptide in _fdrFilteredPeptides)
            {
                ParsimonySequence sequence = new ParsimonySequence(peptide, _treatModPeptidesAsDifferentPeptides);

                if (peptideSequenceToProteins.TryGetValue(sequence, out List<IBioPolymer> proteinsForThisPeptideSequence))
                {
                    proteinsForThisPeptideSequence.Add(peptide.Parent);
                }
                else
                {
                    peptideSequenceToProteins.Add(sequence, new List<IBioPolymer> { peptide.Parent });
                }

                if (proteinToPepSeqMatch.TryGetValue(peptide.Parent, out var peptideSequences))
                {
                    peptideSequences.Add(sequence);
                }
                else
                {
                    proteinToPepSeqMatch.Add(peptide.Parent, new HashSet<ParsimonySequence> { sequence });
                }
            }

            // remove the peptides observed by proteins with unique peptides
            HashSet<ParsimonySequence> toRemove = new HashSet<ParsimonySequence>();
            foreach (var seq in peptideSequenceToProteins)
            {
                bool observedAlready = seq.Value.Any(p => parsimoniousProteinList.Contains(p));

                if (observedAlready)
                {
                    toRemove.Add(seq.Key);
                }
            }
            foreach (var sequence in toRemove)
            {
                peptideSequenceToProteins.Remove(sequence);
            }

            if (peptideSequenceToProteins.Any())
            {
                // Parsimony stage 3: greedy algorithm

                // dictionary with proteins as keys and list of associated peptide sequences as the values.
                // this data structure makes parsimony easier because the algorithm can look up a protein's peptides
                // to remove them from the list of available peptides. this list will shrink as the algorithm progresses
                var algDictionary = new Dictionary<IBioPolymer, HashSet<string>>();
                var algDictionaryProtease = new Dictionary<IBioPolymer, HashSet<ParsimonySequence>>();
                foreach (var kvp in peptideSequenceToProteins)
                {
                    foreach (var protein in kvp.Value)
                    {
                        if (algDictionaryProtease.TryGetValue(protein, out HashSet<ParsimonySequence> peptideSequencesWithProtease))
                        {
                            peptideSequencesWithProtease.Add(kvp.Key);
                        }
                        else
                        {
                            algDictionaryProtease.Add(protein, new HashSet<ParsimonySequence> { kvp.Key });
                        }

                        if (algDictionary.TryGetValue(protein, out HashSet<string> peptideSequences))
                        {
                            peptideSequences.Add(kvp.Key.Sequence);
                        }
                        else
                        {
                            algDictionary.Add(protein, new HashSet<string> { kvp.Key.Sequence });
                        }
                    }
                }

                // *** greedy algorithm loop
                // The next best protein is the one with:
                // 1. the most new peptide sequences and then (in case of a tie),
                // 2. the most total peptides observed for the protein, regardless if they're unaccounted for or not,
                // and then the first in algDictionary's order. Proteins are kept in buckets by their count of new sequences,
                // each ordered by that tie-break, so a pick does not scan (and hash the sequence of) every remaining protein:
                // that was quadratic in the number of proteins left. algDictionary is only removed from in this loop, so the
                // remaining proteins keep their relative order.
                var proteinRank = new Dictionary<IBioPolymer, int>(algDictionary.Count);
                foreach (var (protein, rank) in algDictionary.Keys
                    .Select((protein, order) => (protein, order))
                    .OrderByDescending(p => proteinToPepSeqMatch[p.protein].Count)
                    .ThenBy(p => p.order)
                    .Select((p, rank) => (p.protein, rank)))
                {
                    proteinRank.Add(protein, rank);
                }
                var proteinsByRank = new IBioPolymer[proteinRank.Count];
                foreach (var (protein, rank) in proteinRank)
                {
                    proteinsByRank[rank] = protein;
                }

                int numNewSeqs = algDictionary.Max(p => p.Value.Count);
                var proteinsByNewSeqCount = new SortedSet<int>[numNewSeqs + 1];
                for (int count = 0; count <= numNewSeqs; count++)
                {
                    proteinsByNewSeqCount[count] = new SortedSet<int>();
                }
                foreach (var (protein, peptideSequences) in algDictionary)
                {
                    proteinsByNewSeqCount[peptideSequences.Count].Add(proteinRank[protein]);
                }

                while (numNewSeqs != 0)
                {
                    int bestRank = proteinsByNewSeqCount[numNewSeqs].Min;
                    IBioPolymer bestProtein = proteinsByRank[bestRank];

                    parsimoniousProteinList.Add(bestProtein);

                    // remove observed peptide seqs
                    List<ParsimonySequence> observedPeptides = algDictionaryProtease[bestProtein].ToList();
                    foreach (ParsimonySequence peptide in observedPeptides)
                    {
                        List<IBioPolymer> proteinsWithThisPeptide = peptideSequenceToProteins[peptide];

                        foreach (IBioPolymer protein in proteinsWithThisPeptide)
                        {
                            HashSet<string> newSequences = algDictionary[protein];
                            if (newSequences.Remove(peptide.Sequence))
                            {
                                int rank = proteinRank[protein];
                                proteinsByNewSeqCount[newSequences.Count + 1].Remove(rank);
                                proteinsByNewSeqCount[newSequences.Count].Add(rank);
                            }
                            algDictionaryProtease[protein].Remove(peptide);
                        }
                    }

                    proteinsByNewSeqCount[algDictionary[bestProtein].Count].Remove(bestRank);
                    algDictionary.Remove(bestProtein);
                    algDictionaryProtease.Remove(bestProtein);

                    while (numNewSeqs > 0 && proteinsByNewSeqCount[numNewSeqs].Count == 0)
                    {
                        numNewSeqs--;
                    }
                }

                // *** done with greedy algorithm

                // Parsimony stage 4: add back indistinguishable proteins (proteins that have identical peptide sets as parsimonious proteins)
                // Every peptide set a parsimonious protein has, looked up by set equality: one lookup per protein instead of
                // comparing it with every parsimonious protein that has as many peptides.
                // A parsimonious protein matching its own set is already in the list, so adding it again changes nothing.
                var parsimoniousPeptideSets = new HashSet<HashSet<ParsimonySequence>>(PeptideSetComparer.Instance);
                foreach (IBioPolymer parsimonyProtein in parsimoniousProteinList)
                {
                    parsimoniousPeptideSets.Add(proteinToPepSeqMatch[parsimonyProtein]);
                }

                var indistinguishableProteins = new List<IBioPolymer>();
                foreach (var (otherProtein, peptideSequences) in proteinToPepSeqMatch)
                {
                    // if the two proteins have the same set of peptide sequences, they're indistinguishable
                    if (parsimoniousPeptideSets.Contains(peptideSequences))
                    {
                        indistinguishableProteins.Add(otherProtein);
                    }
                }

                foreach (var protein in indistinguishableProteins)
                {
                    parsimoniousProteinList.Add(protein);
                }
            }

            // Parsimony stage 5: remove peptide objects that do not have proteins in the parsimonious list
            foreach (SpectralMatch psm in _allPsms)
            {
                // if this PSM has a protein in the parsimonious list, it removes the proteins NOT in the parsimonious list
                // otherwise, no proteins are removed (i.e., for PSMs that cannot be explained by a parsimonious protein,
                // no protein associations are removed)
                if (psm.BestMatchingBioPolymersWithSetMods.Any(p => parsimoniousProteinList.Contains(p.SpecificBioPolymer.Parent)))
                {
                    hypothesesRemoved += psm.TrimProteinMatches(parsimoniousProteinList);
                }
            }

            return uniquePeptides;
        }

        /// <summary>
        /// Stage 5 can resolve a PSM that was ambiguous when <see cref="_fdrFilteredPeptides"/> was built. Adds PSMs that
        /// now pass the constructor's filter, and their peptides, so parsimony and the groups see them and scoring, the
        /// protein table and both quantification paths read the same peptide set. Returns whether any were added.
        /// </summary>
        private bool AddPsmsResolvedByTrimming()
        {
            var alreadyUsed = new HashSet<SpectralMatch>(_fdrFilteredPsms);
            var resolved = FilteredPsms.Filter(_allPsms,
                    commonParams: CommonParameters,
                    includeDecoys: true,
                    includeContaminants: true,
                    includeAmbiguous: false,
                    includeHighQValuePsms: false)
                .FilteredPsmsList
                .Where(p => !alreadyUsed.Contains(p)
                    && (_treatModPeptidesAsDifferentPeptides ? p.FullSequence != null : p.BaseSequence != null))
                .ToList();

            foreach (var psm in resolved)
            {
                _fdrFilteredPsms.Add(psm);
                foreach (var peptide in psm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer))
                {
                    _fdrFilteredPeptides.Add(peptide);
                }
            }

            return resolved.Count > 0;
        }

        /// <summary>
        /// Compares peptide sets by their contents. The hash does not depend on the order the set holds its sequences in,
        /// and equal sets are decided by <see cref="HashSet{T}.SetEquals"/>, as the pairwise comparison did.
        /// </summary>
        private sealed class PeptideSetComparer : IEqualityComparer<HashSet<ParsimonySequence>>
        {
            public static readonly PeptideSetComparer Instance = new();

            public bool Equals(HashSet<ParsimonySequence> x, HashSet<ParsimonySequence> y)
            {
                if (ReferenceEquals(x, y))
                    return true;
                if (x is null || y is null || x.Count != y.Count)
                    return false;
                return x.SetEquals(y);
            }

            public int GetHashCode(HashSet<ParsimonySequence> set)
            {
                int sum = 0;
                int xor = 0;
                foreach (ParsimonySequence sequence in set)
                {
                    int hash = sequence.GetHashCode();
                    sum = unchecked(sum + hash);
                    xor ^= hash;
                }
                return System.HashCode.Combine(set.Count, sum, xor);
            }
        }

        /// <summary>
        /// Builds protein groups after parsimony. Each protein group will only have 1 protein at this point.
        /// Indistinguishable protein groups will be merged during scoring for computational efficiency reasons
        /// (it's easier to tell when two protein groups are identical after they're scored)
        /// </summary>
        private List<ProteinGroup> ConstructProteinGroups(HashSet<IBioPolymerWithSetMods> uniquePeptides)
        {
            List<ProteinGroup> proteinGroups = new List<ProteinGroup>();
            var proteinToPeptidesMatching = new Dictionary<IBioPolymer, HashSet<IBioPolymerWithSetMods>>();

            foreach (var bioPolymerWithSetMods in _fdrFilteredPeptides)
            {
                var peptide = bioPolymerWithSetMods;
                if (proteinToPeptidesMatching.TryGetValue(peptide.Parent, out HashSet<IBioPolymerWithSetMods> peptidesHere))
                {
                    peptidesHere.Add(peptide);
                }
                else
                {
                    proteinToPeptidesMatching.Add(peptide.Parent, new HashSet<IBioPolymerWithSetMods> { peptide });
                }
            }

            foreach (var kvp in proteinToPeptidesMatching)
            {
                var allPeptidesHere = proteinToPeptidesMatching[kvp.Key];
                var uniquePeptidesHere = new HashSet<IBioPolymerWithSetMods>(allPeptidesHere.Where(p => uniquePeptides.Contains(p)));

                proteinGroups.Add(new ProteinGroup(new HashSet<IBioPolymer> { kvp.Key }, allPeptidesHere, uniquePeptidesHere));
            }

            foreach (var proteinGroup in proteinGroups)
            {
                proteinGroup.AllPeptides.RemoveWhere(p => !proteinGroup.Proteins.Contains(p.Parent));
                proteinGroup.DisplayModsOnPeptides = _treatModPeptidesAsDifferentPeptides;
            }

            return proteinGroups;
        }
    }
}
