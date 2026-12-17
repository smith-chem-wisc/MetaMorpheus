using Proteomics;
using FlashLFQ;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using MassSpectrometry;
using Omics.Modifications;
using Omics;
using Omics.BioPolymer;
using Omics.BioPolymerGroup;
using Omics.SpectralMatch;
using Transcriptomics.Digestion;
using MzLibUtil;
using System;
using System.Buffers;

namespace EngineLayer
{
    /// <summary>
    /// MetaMorpheus-specific protein group, extending the generic BioPolymerGroup from mzLib.
    /// Adds PEP-based scoring, SILAC-aware peptide output, and MetaMorpheus-specific TSV column names.
    /// Quantification and modification occupancy are handled by the base class's SampleGroupResult system.
    ///
    /// Backward-compatible alias properties (e.g., Proteins, AllPeptides, ProteinGroupScore) delegate
    /// to the corresponding BioPolymerGroup base properties. Consumers should gradually migrate to
    /// the base class names.
    ///
    /// Score() is handled entirely by the base class.
    /// CalculateSequenceCoverage() is hidden (via new) because it accesses MetaMorpheus-specific
    /// SpectralMatch members (GetAminoAcidCoverage, BestMatchingBioPolymersWithSetMods,
    /// FragmentCoveragePositionInPeptide) that are not on the ISpectralMatch interface.
    /// GetTabSeparatedHeader() OVERRIDES rather than hides. It still writes MetaMorpheus column names
    /// and BestPeptidePEP, but because ToString() also overrides, the pair now dispatches together:
    /// a BioPolymerGroup reference gets MetaMorpheus columns above MetaMorpheus rows instead of base
    /// column names above MetaMorpheus rows.
    /// </summary>
    public class ProteinGroup : BioPolymerGroup
    {
        public ProteinGroup(HashSet<IBioPolymer> proteins, HashSet<IBioPolymerWithSetMods> peptides,
            HashSet<IBioPolymerWithSetMods> uniquePeptides)
            : base(proteins, peptides, uniquePeptides)
        {
            AllPsmsBelowOnePercentFDR = new HashSet<ISpectralMatch>();
            SequenceCoverageFraction = new List<double>();
            SequenceCoverageDisplayList = new List<string>();
            SequenceCoverageDisplayListWithMods = new List<string>();
            FragmentSequenceCoverageDisplayList = new List<string>();
            BestPeptideScore = 0;
        }

        #region Backward-Compatible Property Aliases

        /// <summary>Maps to <see cref="BioPolymerGroup.BioPolymers"/>.</summary>
        public HashSet<IBioPolymer> Proteins
        {
            get => BioPolymers;
            set => BioPolymers = value;
        }

        /// <summary>Maps to <see cref="BioPolymerGroup.BioPolymerGroupName"/>.</summary>
        public string ProteinGroupName => BioPolymerGroupName;

        /// <summary>Maps to <see cref="BioPolymerGroup.BioPolymerGroupScore"/>.</summary>
        public double ProteinGroupScore
        {
            get => BioPolymerGroupScore;
            set => BioPolymerGroupScore = value;
        }

        /// <summary>Maps to <see cref="BioPolymerGroup.AllBioPolymersWithSetMods"/>.</summary>
        public HashSet<IBioPolymerWithSetMods> AllPeptides
        {
            get => AllBioPolymersWithSetMods;
            set => AllBioPolymersWithSetMods = value;
        }

        /// <summary>Maps to <see cref="BioPolymerGroup.UniqueBioPolymersWithSetMods"/>.</summary>
        public HashSet<IBioPolymerWithSetMods> UniquePeptides
        {
            get => UniqueBioPolymersWithSetMods;
            set => UniqueBioPolymersWithSetMods = value;
        }

        /// <summary>Maps to <see cref="BioPolymerGroup.BestBioPolymerWithSetModsScore"/>.</summary>
        public double BestPeptideScore
        {
            get => BestBioPolymerWithSetModsScore;
            set => BestBioPolymerWithSetModsScore = value;
        }

        /// <summary>Maps to <see cref="BioPolymerGroup.BestBioPolymerWithSetModsQValue"/>.</summary>
        public double BestPeptideQValue
        {
            get => BestBioPolymerWithSetModsQValue;
            set => BestBioPolymerWithSetModsQValue = value;
        }

        /// <summary>Maps to <see cref="BioPolymerGroup.ListOfBioPolymersOrderedByAccession"/>.</summary>
        public List<IBioPolymer> ListOfProteinsOrderedByAccession => ListOfBioPolymersOrderedByAccession;

        /// <summary>
        /// Snapshot view of <see cref="BioPolymerGroup.SamplesForQuantification"/> filtered to SpectraFileInfo.
        /// The getter returns a fresh read-only copy on every call, so mutating the returned value has no
        /// effect on the protein group; assign a new collection through the setter to change it.
        /// SpectraFileInfo only: isobaric samples are dropped by the getter, so a round-trip loses them.
        /// </summary>
        public IReadOnlyList<SpectraFileInfo> FilesForQuantification
        {
            get => SamplesForQuantification?.OfType<SpectraFileInfo>().ToList();
            set => SamplesForQuantification = value?.Cast<ISampleInfo>().ToList();
        }

        /// <summary>
        /// Snapshot view of <see cref="BioPolymerGroup.IntensitiesBySample"/> keyed by SpectraFileInfo.
        /// The getter returns a fresh read-only copy on every call, so mutating the returned value has no
        /// effect on the protein group; assign a new dictionary through the setter to change it.
        /// SpectraFileInfo only: isobaric samples are dropped by the getter, so a round-trip loses them.
        /// This matches <see cref="FilesForQuantification"/>, which is the companion view over the same
        /// backing store -- the two describe the same subset and should agree on what happens to a
        /// sample they cannot represent.
        /// </summary>
        public IReadOnlyDictionary<SpectraFileInfo, double> IntensitiesByFile
        {
            get => IntensitiesBySample?
                .Where(kvp => kvp.Key is SpectraFileInfo)
                .ToDictionary(kvp => (SpectraFileInfo)kvp.Key, kvp => kvp.Value);
            set => IntensitiesBySample = value?.ToDictionary(kvp => (ISampleInfo)kvp.Key, kvp => kvp.Value);
        }

        #endregion

        #region MetaMorpheus-Specific Properties

        /// <summary>
        /// The minimum Posterior Error Probability (PEP) over the peptides of the PSMs in <see cref="AllPsmsBelowOnePercentFDR"/>,
        /// each peptide's PEP being its best-scoring match's, the match PEP trains on.
        /// Lower values indicate higher confidence. Populated during protein FDR.
        /// </summary>
        public double BestPeptidePEP { get; set; }

        /// <summary>
        /// The lowest peptide-level PEP q-value over the same peptides, each read off the same match. Populated during
        /// protein FDR; under the PEP q-value filter the groups are ranked by it.
        /// </summary>
        public double BestPeptidePepQValue { get; set; }

        /// <summary>
        /// The lowest peptide-level estimated PEP (<see cref="FdrAnalysis.FdrInfo.EstimatedPep"/>) over the same peptides,
        /// each read off the same match; the lowest PSM-level one when no peptide has an estimate (every match is
        /// ambiguous, say); null when nothing was estimated. The "Best Peptide PEP" column reports it; ranking keeps using
        /// <see cref="BestPeptidePEP"/> and <see cref="BestPeptidePepQValue"/>.
        /// </summary>
        public double? BestPeptideEstimatedPEP { get; set; }

        /// <summary>
        /// True when FlashLFQ returned results for this run. Gates the IntensityOccupancy columns in both
        /// the header and the row, and is assigned uniformly so every group carries the same schema.
        /// </summary>
        public bool HasPeptideLevelQuantification { get; set; }

        /// <summary>
        /// The spectra files this run searched. A sample group whose files are all absent from this set
        /// describes no file any spectrum could have come from, so its PSM-derived columns are omitted
        /// rather than written as measured zeros. SILAC is the case that needs it: quantification invents
        /// one file per label, and a PSM records the real file it was acquired in. Intensities are
        /// unaffected, since those come from the quantifier rather than from a PSM lookup.
        /// Null keeps every column, which is the behaviour wherever nothing sets this.
        /// </summary>
        public HashSet<string> SearchedSpectraFilePaths { get; set; }

        // The Intensity_ gate is BioPolymerGroup.HasAssignedSampleIntensities, inherited rather than
        // restated. This class carried a private copy of the same expression while the base member was
        // private; 1.0.589 exposes it as protected, so the copy is gone. Its reasoning -- why the gate
        // is a property of the whole group and not the per-group SampleGroupResult.HasIntensityData,
        // and why both SamplesForQuantification and IntensitiesBySample are required -- lives on the
        // base member, which is now the only place it is written down.

        // Fails open: an unset path list or a group with no file info means we cannot tell, and dropping
        // columns on a guess is worse than keeping them.
        private bool WasSearched(SampleGroupResult group) =>
            SearchedSpectraFilePaths == null
            || group.FilesInGroup == null
            || group.FilesInGroup.Count == 0
            || group.FilesInGroup.Values.Any(f => f is SpectraFileInfo spectraFile
                && SearchedSpectraFilePaths.Contains(spectraFile.FullFilePathWithExtension));

        // Sequence coverage stored as flat lists (MM-specific format).
        // BioPolymerGroup uses CoverageResult instead; these are kept for TSV output compatibility.
        public List<double> SequenceCoverageFraction { get; private set; }
        public List<string> SequenceCoverageDisplayList { get; private set; }
        public List<string> SequenceCoverageDisplayListWithMods { get; private set; }
        public List<string> FragmentSequenceCoverageDisplayList { get; private set; }

        private string UniquePeptidesOutput;
        private string SharedPeptidesOutput;

        #endregion

        #region Peptide Output

        /// <summary>
        /// The number of distinct unique peptides: distinct full sequences when modified peptides are displayed as
        /// different, distinct base sequences otherwise. This is the "Number of Unique Peptides" column and mzIdentML's
        /// MS:1001097. <see cref="UniquePeptides"/> holds one peptide per protein, so a group of N indistinguishable
        /// proteins holds each of its peptides N times; count it through here, not by its size.
        /// </summary>
        public int NumberOfUniquePeptides => DisplayModsOnPeptides
            ? UniquePeptides.Select(p => p.FullSequence).Distinct().Count()
            : UniquePeptides.Select(p => p.BaseSequence).Distinct().Count();

        /// <summary>
        /// Populates unique and shared peptide output strings, converting to light SILAC sequences if needed.
        /// </summary>
        public void GetIdentifiedPeptidesOutput(List<SilacLabel> labels)
        {
            var SharedPeptides = AllPeptides.Except(UniquePeptides);
            if (labels == null)
            {
                if (!DisplayModsOnPeptides)
                {
                    UniquePeptidesOutput =
                        GlobalVariables.CheckLengthOfOutput(string.Join("|",
                            UniquePeptides.Select(p => p.BaseSequence).Distinct()));
                    SharedPeptidesOutput =
                        GlobalVariables.CheckLengthOfOutput(string.Join("|",
                            SharedPeptides.Select(p => p.BaseSequence).Distinct()));
                }
                else
                {
                    UniquePeptidesOutput =
                        GlobalVariables.CheckLengthOfOutput(string.Join("|",
                            UniquePeptides.Select(p => p.FullSequence).Distinct()));
                    SharedPeptidesOutput =
                        GlobalVariables.CheckLengthOfOutput(string.Join("|",
                            SharedPeptides.Select(p => p.FullSequence).Distinct()));
                }
            }
            else
            {
                if (!DisplayModsOnPeptides)
                {
                    UniquePeptidesOutput = GlobalVariables.CheckLengthOfOutput(string.Join("|",
                        UniquePeptides.Select(p =>
                            SilacConversions.GetAmbiguousLightSequence(p.BaseSequence, labels, true)).Distinct()));
                    SharedPeptidesOutput = GlobalVariables.CheckLengthOfOutput(string.Join("|",
                        SharedPeptides.Select(p =>
                            SilacConversions.GetAmbiguousLightSequence(p.BaseSequence, labels, true)).Distinct()));
                }
                else
                {
                    UniquePeptidesOutput = GlobalVariables.CheckLengthOfOutput(string.Join("|",
                        UniquePeptides.Select(p =>
                            SilacConversions.GetAmbiguousLightSequence(p.FullSequence, labels, false)).Distinct()));
                    SharedPeptidesOutput = GlobalVariables.CheckLengthOfOutput(string.Join("|",
                        SharedPeptides.Select(p =>
                            SilacConversions.GetAmbiguousLightSequence(p.FullSequence, labels, false)).Distinct()));
                }
            }
        }

        #endregion

        #region TSV Output (MetaMorpheus column names, base quantification format)

        /// <summary>
        /// MetaMorpheus TSV header with "Protein" column names and BestPeptidePEP.
        /// Quantification/occupancy columns use the base BioPolymerGroup SampleGroupResult format.
        /// </summary>
        public override string GetTabSeparatedHeader()
        {
            var sb = new StringBuilder();
            sb.Append("Protein Accession" + '\t');
            sb.Append("Gene" + '\t');
            sb.Append("Organism" + '\t');
            sb.Append("Protein Full Name" + '\t');
            sb.Append("Protein Unmodified Mass" + '\t');
            sb.Append("Number of Proteins in Group" + '\t');
            sb.Append("Unique Peptides" + '\t');
            sb.Append("Shared Peptides" + '\t');
            sb.Append("Number of Peptides" + '\t');
            sb.Append("Number of Unique Peptides" + '\t');
            sb.Append("Sequence Coverage Fraction" + '\t');
            sb.Append("Sequence Coverage" + '\t');
            sb.Append("Sequence Coverage with Mods" + '\t');
            sb.Append("Fragment Sequence Coverage" + '\t');

            // Quantification and occupancy columns from the base SampleGroupResult system. Which of them
            // appear depends on whether the sample group's files were searched and whether quantification ran.
            if (SampleGroupResults != null)
            {
                foreach (var group in SampleGroupResults)
                {
                    bool searched = WasSearched(group);

                    if (searched)
                        sb.Append($"SpectralCount_{group.Label}\t");
                    if (HasAssignedSampleIntensities)
                        sb.Append($"Intensity_{group.Label}\t");
                    if (searched)
                        sb.Append($"CountOccupancy_{group.Label}\t");
                    if (searched && HasPeptideLevelQuantification)
                        sb.Append($"IntensityOccupancy_{group.Label}\t");
                }
            }

            sb.Append("Number of PSMs" + '\t');
            sb.Append("Protein Decoy/Contaminant/Target" + '\t');
            sb.Append("Protein Cumulative Target" + '\t');
            sb.Append("Protein Cumulative Decoy" + '\t');
            sb.Append("Protein QValue" + '\t');
            sb.Append("Best Peptide Score" + '\t');
            sb.Append("Best Peptide Notch QValue" + '\t');
            sb.Append("Best Peptide PEP");
            return sb.ToString();
        }

        public override string ToString()
        {
            var sb = new StringBuilder();

            // list of protein accession numbers
            sb.Append(ProteinGroupName);
            sb.Append("\t");

            // genes
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|",
                ListOfProteinsOrderedByAccession.Select(p => p.GeneNames.Select(x => x.Item2).FirstOrDefault()))));
            sb.Append("\t");

            // organisms
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|",
                ListOfProteinsOrderedByAccession.Select(p => p.Organism).Distinct())));
            sb.Append("\t");

            // list of protein names
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|",
                ListOfProteinsOrderedByAccession.Select(p => p.FullName).Distinct())));
            sb.Append("\t");

            // list of masses
            var sequences = ListOfProteinsOrderedByAccession.GroupBy(p => p.BaseSequence).Select(g => g.First());
            List<double> masses = new List<double>();
            foreach (var biopolymer in sequences)
            {
                string sequence = biopolymer.BaseSequence;
                try
                {
                    if (GlobalVariables.AnalyteType == AnalyteType.Oligo)
                    {
                        // use the RNA's own termini so any user-chosen cap is included
                        var rna = biopolymer as Transcriptomics.NucleicAcid;
                        masses.Add(new OligoWithSetMods(sequence, GlobalVariables.AllRnaModsKnownDictionary,
                            fivePrimeTerminus: rna?.FivePrimeTerminus, threePrimeTerminus: rna?.ThreePrimeTerminus).MonoisotopicMass);
                    }
                    else
                        masses.Add(new Proteomics.AminoAcidPolymer.Peptide(sequence).MonoisotopicMass);
                }
                catch (System.Exception)
                {
                    masses.Add(double.NaN);
                }
            }
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|", masses)));
            sb.Append("\t");

            // number of proteins in group
            sb.Append("" + Proteins.Count);
            sb.Append("\t");

            // list of unique peptides
            if (UniquePeptidesOutput != null)
            {
                sb.Append(GlobalVariables.CheckLengthOfOutput(UniquePeptidesOutput));
            }

            sb.Append("\t");

            // list of shared peptides
            if (SharedPeptidesOutput != null)
            {
                sb.Append(GlobalVariables.CheckLengthOfOutput(SharedPeptidesOutput));
            }
            sb.Append("\t");

            // number of peptides
            if (!DisplayModsOnPeptides)
                sb.Append("" + AllPeptides.Select(p => p.BaseSequence).Distinct().Count());
            else
                sb.Append("" + AllPeptides.Select(p => p.FullSequence).Distinct().Count());
            sb.Append("\t");

            // number of unique peptides
            sb.Append("" + NumberOfUniquePeptides);
            sb.Append("\t");

            // sequence coverage percent
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|",
                SequenceCoverageFraction.Select(p => string.Format("{0:0.#####}", p)))));
            sb.Append("\t");

            // sequence coverage
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|", SequenceCoverageDisplayList)));
            sb.Append("\t");

            // sequence coverage with mods
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|", SequenceCoverageDisplayListWithMods)));
            sb.Append("\t");

            // fragment sequence coverage
            sb.Append(GlobalVariables.CheckLengthOfOutput(string.Join("|", FragmentSequenceCoverageDisplayList)));
            sb.Append("\t");

            // Emitted under exactly the conditions the header uses, so the two cannot drift apart.
            if (SampleGroupResults != null)
            {
                bool isProteinLevel = GroupType == BioPolymerGroupType.Parent;
                IEnumerable<string> orderedKeys = isProteinLevel
                    ? ListOfProteinsOrderedByAccession.Select(p => p.Accession)
                    : AllPeptides.Select(p => p.BaseSequence).Distinct().OrderBy(s => s);

                foreach (var group in SampleGroupResults)
                {
                    // Gated exactly as the header is, so the two cannot drift apart.
                    bool searched = WasSearched(group);

                    if (searched)
                    {
                        sb.Append(group.SpectralCount);
                        sb.Append("\t");
                    }

                    if (HasAssignedSampleIntensities)
                    {
                        // Empty rather than 0 when this group has nothing: the cell must not
                        // assert a measurement that was not made.
                        if (group.HasIntensityData && group.Intensity > 0)
                            sb.Append(group.Intensity);
                        sb.Append("\t");
                    }

                    if (searched)
                    {
                        sb.Append(GlobalVariables.CheckLengthOfOutput(group.FormatOccupancy(orderedKeys, isProteinLevel, intensityBased: false)));
                        sb.Append("\t");
                    }

                    if (searched && HasPeptideLevelQuantification)
                    {
                        sb.Append(GlobalVariables.CheckLengthOfOutput(group.FormatOccupancy(orderedKeys, isProteinLevel, intensityBased: true)));
                        sb.Append("\t");
                    }
                }
            }

            // number of PSMs for listed peptides
            sb.Append("" + AllPsmsBelowOnePercentFDR.Count);
            sb.Append("\t");

            // decoy / contaminant / target, with entrapment written ET or ED. Each flag is true when any
            // member is, and MergeWith recomputes all three from the merged members (mzLib 1.0.597, #1526).
            sb.Append(DecoyContaminantTargetLabel.For(IsDecoy, IsContaminant, IsEntrapment));
            sb.Append("\t");

            // cumulative target
            sb.Append(CumulativeTarget);
            sb.Append("\t");

            // cumulative decoy
            sb.Append(CumulativeDecoy);
            sb.Append("\t");

            // q value
            sb.Append(QValue);
            sb.Append("\t");

            // best peptide score
            sb.Append(BestPeptideScore);
            sb.Append("\t");

            // best peptide q value
            sb.Append(BestPeptideQValue);
            sb.Append("\t");

            // best peptide PEP: the estimated one where it exists (see BestPeptideEstimatedPEP)
            sb.Append(BestPeptideEstimatedPEP ?? BestPeptidePEP);

            return sb.ToString();
        }

        #endregion

        #region Coverage

        /// <summary>
        /// Computes sequence coverage using MetaMorpheus-specific SpectralMatch members
        /// (GetAminoAcidCoverage, BestMatchingBioPolymersWithSetMods, FragmentCoveragePositionInPeptide).
        /// Results are stored in the flat list properties (SequenceCoverageFraction, etc.)
        /// rather than in <see cref="BioPolymerGroup.CoverageResult"/>.
        /// </summary>
        public new void CalculateSequenceCoverage()
        {
            var proteinsWithUnambigSeqPsms = new Dictionary<IBioPolymer, List<IBioPolymerWithSetMods>>();
            var proteinsWithPsmsWithLocalizedMods = new Dictionary<IBioPolymer, List<IBioPolymerWithSetMods>>();

            foreach (var protein in Proteins)
            {
                proteinsWithUnambigSeqPsms.Add(protein, new List<IBioPolymerWithSetMods>());
                proteinsWithPsmsWithLocalizedMods.Add(protein, new List<IBioPolymerWithSetMods>());
            }

            foreach (var psm in AllPsmsBelowOnePercentFDR.Cast<SpectralMatch>())
            {
                // null BaseSequence means that the amino acid sequence is ambiguous; do not use these to calculate sequence coverage
                if (psm.BaseSequence != null)
                {
                    psm.GetAminoAcidCoverage();

                    foreach (var peptide in psm.BestMatchingBioPolymersWithSetMods
                        .Select(p => p.SpecificBioPolymer).DistinctBy(pep => pep.FullSequence))
                    {
                        // might be unambiguous but also shared; make sure this protein group contains this peptide+protein combo
                        if (Proteins.Contains(peptide.Parent))
                        {
                            proteinsWithUnambigSeqPsms[peptide.Parent].Add(peptide);

                            // null FullSequence means that mods were not successfully localized; do not display them on the sequence coverage mods info
                            if (peptide.FullSequence != null)
                            {
                                proteinsWithPsmsWithLocalizedMods[peptide.Parent].Add(peptide);
                            }
                        }
                    }
                }
            }

            //Calculate sequence coverage at the amino acid level by looking at fragment specific coverage
            //loop through proteins
            foreach (IBioPolymer protein in ListOfProteinsOrderedByAccession)
            {
                //create a hash set for storing covered one-based residue numbers of protein
                int proteinLength = protein.BaseSequence.Length;
                char[] fragmentCoverageArray = ArrayPool<char>.Shared.Rent(proteinLength);
                protein.BaseSequence.AsSpan().ToLowerInvariant(fragmentCoverageArray);

                //loop through PSMs
                foreach (SpectralMatch psm in AllPsmsBelowOnePercentFDR.Cast<SpectralMatch>()
                    .Where(psm => psm.BaseSequence != null))
                {
                    //Calculate the covered bases within the psm. This is one based numbering for the peptide only
                    psm.GetAminoAcidCoverage();
                    if (psm.FragmentCoveragePositionInPeptide == null) continue;

                    //loop through each peptide within the psm
                    IEnumerable<IBioPolymerWithSetMods> pwsms = psm.BestMatchingBioPolymersWithSetMods
                        .Select(p => p.SpecificBioPolymer)
                        .Where(p => p.Parent.Accession == protein.Accession);

                    foreach (var pwsm in pwsms)
                    {
                        //add the peptide start position within the protein to each covered index of the psm
                        foreach (var position in psm.FragmentCoveragePositionInPeptide)
                        {
                            int proteinPosition = position + pwsm.OneBasedStartResidue - 1;
                            fragmentCoverageArray[proteinPosition - 1] = char.ToUpperInvariant(fragmentCoverageArray[proteinPosition - 1]);
                        }
                    }
                }
                FragmentSequenceCoverageDisplayList.Add(new string(fragmentCoverageArray, 0, proteinLength));
                ArrayPool<char>.Shared.Return(fragmentCoverageArray);
            }

            HashSet<int> coveredOneBasedResidues = new HashSet<int>();
            HashSet<(int Key, Modification Value)> modsOnThisProtein = new HashSet<(int Key, Modification Value)>();

            //Calculates the coverage at the peptide level... if a peptide is present all of the AAs in the peptide are covered
            foreach (var protein in ListOfProteinsOrderedByAccession)
            {
                modsOnThisProtein.Clear();
                coveredOneBasedResidues.Clear();

                int coveredResidues = 0; 

                int proteinLength = protein.BaseSequence.Length;
                char[] coverageArray = ArrayPool<char>.Shared.Rent(proteinLength);
                protein.BaseSequence.AsSpan().ToLowerInvariant(coverageArray);

                // get residue numbers of each peptide in the protein and identify them as observed if the sequence is unambiguous
                foreach (var peptide in proteinsWithUnambigSeqPsms[protein])
                {
                    for (int i = peptide.OneBasedStartResidue; i <= peptide.OneBasedEndResidue; i++)
                    {
                        if (coveredOneBasedResidues.Add(i))
                        {
                            coverageArray[i - 1] = char.ToUpperInvariant(coverageArray[i - 1]);
                            coveredResidues++;
                        }
                    }
                }

                // add the percent coverage
                SequenceCoverageFraction.Add((double)coveredResidues / proteinLength);

                // add the coverage display
                string sequenceCoverageDisplay = new string(coverageArray, 0, proteinLength);
                SequenceCoverageDisplayList.Add(sequenceCoverageDisplay);
                ArrayPool<char>.Shared.Return(coverageArray);

                // put mods in the sequence coverage display
                // get mods to display in sequence (only unambiguously identified mods)
                foreach (var pep in proteinsWithPsmsWithLocalizedMods[protein])
                {
                    foreach (var mod in pep.AllModsOneIsNterminus)
                    {
                        if (!mod.Value.ModificationType.Contains("PeptideTermMod")
                            && !mod.Value.ModificationType.Contains("Common Variable")
                            && !mod.Value.ModificationType.Contains("Common Fixed"))
                        {
                            modsOnThisProtein.Add((pep.OneBasedStartResidue + mod.Key - 2, mod.Value));
                        }
                    }
                }

                var tempMods = modsOnThisProtein.OrderBy(p => p.Key).ToList();
                foreach (var mod in tempMods)
                {
                    if (mod.Value.LocationRestriction.Equals("N-terminal.") || mod.Value.LocationRestriction.Equals("5'-Terminal."))
                    {
                        sequenceCoverageDisplay = sequenceCoverageDisplay.Insert(0, $"[{mod.Value.IdWithMotif}]-");
                    }
                    else if (mod.Value.LocationRestriction.Equals("Anywhere."))
                    {
                        int modStringIndex = sequenceCoverageDisplay.Length - (protein.Length - mod.Key);
                        sequenceCoverageDisplay = sequenceCoverageDisplay.Insert(modStringIndex, $"[{mod.Value.IdWithMotif}]");
                    }
                    else if (mod.Value.LocationRestriction.Equals("C-terminal.") || mod.Value.LocationRestriction.Equals("3'-Terminal."))
                    {
                        sequenceCoverageDisplay = sequenceCoverageDisplay.Insert(sequenceCoverageDisplay.Length, $"-[{mod.Value.IdWithMotif}]");
                    }
                }

                SequenceCoverageDisplayListWithMods.Add(sequenceCoverageDisplay);
            }
        }

        #endregion

        #region Merge and Subset

        /// <summary>
        /// Merges another ProteinGroup into this one. Delegates entirely to
        /// <see cref="BioPolymerGroup.MergeWith"/> which handles PSMs, biopolymers, peptides, and name.
        /// </summary>
        public void MergeProteinGroupWith(ProteinGroup other)
        {
            base.MergeWith(other);
        }

        /// <summary>
        /// Creates a ProteinGroup subset containing only data from the specified spectra file.
        /// </summary>
        public ProteinGroup ConstructSubsetProteinGroup(string fullFilePath, List<SilacLabel> silacLabels = null)
        {
            var allPsmsForThisFile =
                new HashSet<ISpectralMatch>(
                    AllPsmsBelowOnePercentFDR.Where(p => p.FullFilePath.Equals(fullFilePath)));
            var allPeptidesForThisFile =
                new HashSet<IBioPolymerWithSetMods>(
                    allPsmsForThisFile.SelectMany(p => p.GetIdentifiedBioPolymersWithSetMods()));
            var allUniquePeptidesForThisFile =
                new HashSet<IBioPolymerWithSetMods>(UniquePeptides.Intersect(allPeptidesForThisFile));

            ProteinGroup subsetPg = new ProteinGroup(Proteins, allPeptidesForThisFile, allUniquePeptidesForThisFile)
            {
                AllPsmsBelowOnePercentFDR = allPsmsForThisFile,
                DisplayModsOnPeptides = DisplayModsOnPeptides,
                // the sites seen modified anywhere in the search, not just in this file, so a site this file
                // covers but never saw modified is reported as 0/N rather than left out
                OccupancySitesToReport = OccupancySitesToReport
            };

            // Both adapters rebuild their collection on every read, so snapshot each one.
            var filesForQuantification = FilesForQuantification;
            var intensitiesByFile = IntensitiesByFile;

            SpectraFileInfo spectraFileInfo = null;
            if (filesForQuantification != null)
            {
                spectraFileInfo = filesForQuantification.Where(p => p.FullFilePathWithExtension == fullFilePath)
                    .FirstOrDefault();
                //check that file name wasn't changed (can occur in SILAC searches)
                if (!MzLibUtil.ClassExtensions.IsNullOrEmpty(silacLabels) && spectraFileInfo == null)
                {
                    foreach (SilacLabel label in silacLabels)
                    {
                        string fakeFilePath = SilacConversions
                            .GetHeavyFileInfo(new SpectraFileInfo(fullFilePath, "", 0, 0, 0), label)
                            .FullFilePathWithExtension;
                        spectraFileInfo = filesForQuantification.Where(p => p.FullFilePathWithExtension == fakeFilePath)
                            .FirstOrDefault();
                        if (spectraFileInfo != null)
                        {
                            break;
                        }
                    }

                    //if still no hits, might be SILAC turnover
                    if (spectraFileInfo == null)
                    {
                        string filepathWithoutExtension = Path.Combine(Path.GetDirectoryName(fullFilePath),
                            Path.GetFileNameWithoutExtension(fullFilePath));
                        string extension = Path.GetExtension(fullFilePath);
                        string fakeFilePath = filepathWithoutExtension + SilacConversions.ORIGINAL_TURNOVER_LABEL_NAME +
                                              extension;
                        spectraFileInfo = filesForQuantification.Where(p => p.FullFilePathWithExtension == fakeFilePath)
                            .FirstOrDefault();
                    }
                }

                if (spectraFileInfo != null)
                {
                    subsetPg.FilesForQuantification = new List<SpectraFileInfo> { spectraFileInfo };
                }
            }

            if (intensitiesByFile == null || spectraFileInfo == null)
            {
                subsetPg.IntensitiesByFile = null;
            }
            else
            {
                subsetPg.IntensitiesByFile = new Dictionary<SpectraFileInfo, double>
                    { { spectraFileInfo, intensitiesByFile[spectraFileInfo] } };
            }

            // The PSMs carry their own share of the quantified area, so the subset inherits it by
            // holding the same PSM objects; only the column gate needs passing along.
            subsetPg.HasPeptideLevelQuantification = HasPeptideLevelQuantification;
            subsetPg.SearchedSpectraFilePaths = SearchedSpectraFilePaths;

            return subsetPg;
        }

        #endregion

        #region Equality

        /// <summary>
        /// Compares by ordered accession list.
        /// </summary>
        public bool Equals(ProteinGroup grp)
        {
            //Check for null and compare run-time types.
            if (grp == null) 
            {
                return false;
            }
            else if (!this.ListOfProteinsOrderedByAccession.Select(a=>a.Accession).ToList().SequenceEqual(grp.ListOfProteinsOrderedByAccession.Select(a => a.Accession).ToList()))
            {
                return false;
            }

            return true;
        }

        #endregion
    }
}
