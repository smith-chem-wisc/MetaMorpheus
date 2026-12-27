using Omics;
using Omics.BioPolymer;
using Omics.Digestion;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using EngineLayer.ModSearch;
using Omics.Modifications;
using Readers;

namespace EngineLayer.GlycoSearch
{
    //Localization of multiple glycans on one peptides can be divide into the following groups based on the quanlity of the localization. Similar to Proteomform Level.
    public class GlycoSpectralMatch : SpectralMatch
    {
        public GlycoSpectralMatch(PeptideWithSetModifications theBestPeptide, int notch, double score, int scanIndex, Ms2ScanWithSpecificMass scan, CommonParameters commonParameters, List<MatchedFragmentIon> matchedFragmentIons)
            : base(theBestPeptide, notch, score, scanIndex, scan, commonParameters, matchedFragmentIons)
        {

        }

        public int Rank { get; set; }
        public Dictionary<int, List<MatchedFragmentIon>> ChildMatchedFragmentIons { get; set; }
        //Glyco properties
        public List<Glycan> NGlycan { get; set; }  //Identified NGlycan
        public List<int> NGlycanLocalizations { get; set; }

        public static GlycanBox[] GlycanBoxes { get; set; }

        public List<LocalizationGraph> LocalizationGraphs { get; set; }  //Graph-based Localization information.

        /// <summary>
        /// Graphs of the same glycans as <see cref="LocalizationGraphs"/> on other residue types (a glycan on S rather than T)
        /// that scored lower. Their sites are candidates too, so the site probabilities are shared among both lists. Let go of
        /// once the probabilities are computed.
        /// </summary>
        public List<LocalizationGraph> LowerScoringSiteVariants { get; set; }
        public List<Route> Routes { get; set; } //Localized modification sites and modfication ID.

        public double ScanInfo_p { get; set; }  //Scan P value, Used for Localization probability calculation. Ref PhosphoRS paper.

        public int Thero_n { get; set; } //Scan n value. Used for Localization probability calculation. Ref PhosphoRS paper.

        /// <summary>
        /// The dictionary of all unique ModSitePair and its probability.
        /// </summary>
        public Dictionary<ModSitePair, double> ModSitePairProbDict { get; set; }
        public double PeptideScore { get; set; } //Scores from only mathced peptide fragments.
        public double GlycanScore { get; set; } //Scores from only matched Y ions. 
        public double DiagnosticIonScore { get; set; } //Since every glycopeptide generate DiagnosticIon, it is important to seperate the score. 

        public double R138vs144 { get; set; } // The intensity ratio of this 138 and 144 could be a signature for O-glycan or N-glycan.
        public List<ModSitePair> LocalizedGlycan { get; set; } // The ModSite with confidence defined.
        public LocalizationLevel LocalizationLevel { get; set; }

        /// <summary>
        /// Try to get the Motifs information from the peptide sequence.
        /// Format is (AAindex, motif), like (2, T), (3, S)
        /// </summary>
        /// <param name="peptide"> full peptide sequence ex. "PTLFKNVSLYK" </param>
        /// <param name="motifs"> modificatino AA ex. "S","T"</param>
        /// <returns> int[], the Modpositon index list ex.[9,3] </returns>
        /// <summary>
        /// A position-free placeholder modification for each motif string, used only to test where the motif fits, or null when
        /// the string is not a valid motif. Built once per motif rather than once per peptide.
        /// </summary>
        private static readonly System.Collections.Concurrent.ConcurrentDictionary<string, Modification> MotifPlaceholders = new();

        private static Modification MotifPlaceholder(string motif)
        {
            return MotifPlaceholders.GetOrAdd(motif, m =>
                ModificationMotif.TryGetMotif(m, out ModificationMotif aMotif) //Check if the motif is valid, and creat the motif object from the string.
                    ? new Modification(_target: aMotif, _locationRestriction: "Anywhere.")
                    : null);
        }

        public static SortedDictionary<int, string> GetPossibleModSites(PeptideWithSetModifications peptide, string[] motifs)
        {
            SortedDictionary<int, string> modMotif = new SortedDictionary<int, string>();

            foreach (var mtf in motifs) //iterate through all the modifications with motif.
            {
                var modWithMotif = MotifPlaceholder(mtf);
                if (modWithMotif == null)
                {
                    continue;
                }
                for (int r = 0; r < peptide.Length; r++)
                {
                    if (peptide.AllModsOneIsNterminus.Keys.Contains(r+2))
                    {
                        continue;
                    }
                    
                    //FullSequence is used here to avoid duplicated modification on same sites?
                    if (MotifFits(modWithMotif, peptide, r))
                    {
                        if (!modMotif.ContainsKey(r + 2)) //If the mod site is not in the dictionary, add it.
                        {
                            modMotif.Add(r + 2, modWithMotif.Target.ToString());
                        }
                    }
                }
            }
            return modMotif;
        }

        public static bool MotifExist(IBioPolymerWithSetMods peptide, string[] motifs)
        {
            foreach (var mtf in motifs)
            {
                var modWithMotif = MotifPlaceholder(mtf);
                if (modWithMotif == null)
                {
                    continue;
                }
                for (int r = 0; r < peptide.Length; r++)
                {
                    //Modification is not considered.                  
                    if (MotifFits(modWithMotif, peptide, r))
                    {
                        return true;
                    }
                }
            }

            return false;
        }

        // The motif is read in the protein, so a sequon the protease cut (N-K|S) is still a site. A peptide made from a
        // string has no protein and is read alone.
        private static bool MotifFits(Modification modWithMotif, IBioPolymerWithSetMods peptide, int zeroBasedResidue)
        {
            return peptide.Parent == null
                ? ModificationLocalization.ModFits(modWithMotif, peptide.BaseSequence, zeroBasedResidue + 1, peptide.Length, zeroBasedResidue + 1)
                : ModificationLocalization.ModFits(modWithMotif, peptide.Parent.BaseSequence, zeroBasedResidue + 1, peptide.Length, peptide.OneBasedStartResidue + zeroBasedResidue);
        }

        /// <summary>
        /// Generate the peptide header, ex File name, Precursor m/z, Score…
        /// </summary>
        /// <returns></returns>
        public static string GetTabSepHeaderSingle() //Most complicate part in this class
        {
            var sb = new StringBuilder();
            sb.Append(SpectrumMatchFromTsvHeader.FileName + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.Ms2ScanNumber + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.Ms2ScanRetentionTime + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.PrecursorScanNum + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.PrecursorMz + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.PrecursorCharge + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.PrecursorMass + '\t');

            sb.Append(SpectrumMatchFromTsvHeader.ProteinAccession + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.OrganismName + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.ProteinName + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.MissedCleavages + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.StartAndEndResiduesInProtein + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.BaseSequence + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.FlankingResidues + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.FullSequence + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.NumberOfMods + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.PeptideMonoMass + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.Notch + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.Score + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.RankLabel + '\t');

            sb.Append(SpectrumMatchFromTsvHeader.MatchedIonSeries + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.MatchedIonMzRatios + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.MatchedIonMassDiffDa + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.MatchedIonMassDiffPpm + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.MatchedIonIntensities + '\t');

            sb.Append(SpectrumMatchFromTsvHeader.MatchedIonCounts + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.DecoyContaminantTarget + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.QValue + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.QValueNotch + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.PEP + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.PEP_QValue);

            return sb.ToString();
        }

        /// <summary>
        /// Generate the glyco header ex Localization Score, Yion Score…
        /// </summary>
        /// <returns></returns>
        public static string GetTabSeperatedHeaderGlyco()
        {
            var sb = new StringBuilder();

            sb.Append("\t");//provides the separation needed from GetTabSepHeaderSingle()
            sb.Append(SpectrumMatchFromTsvHeader.LocalizationScore + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.YionScore + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.DiagonosticIonScore + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.NumberOfGlycan + '\t');//Not used for N-Glyco
            sb.Append(SpectrumMatchFromTsvHeader.TotalGlycanSite + '\t');//Not used for N-Glyco
            sb.Append(SpectrumMatchFromTsvHeader.GlycanMass + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.GlycanComposition + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.NGlycanMotifCheck + '\t');//Not used for N-Glyco
            sb.Append(SpectrumMatchFromTsvHeader.R138144 + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.GlycanStructure + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.GlycanLocalizationLevel + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.LocalizedGlycanInPeptide + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.LocalizedGlycanInProtein + '\t');
            sb.Append(SpectrumMatchFromTsvHeader.AllPotentialGlycanLocalization + '\t');//Not used for N-Glyco
            sb.Append(SpectrumMatchFromTsvHeader.AllSiteSpecificLocalizationProbability);//Not used for N-Glyco

            return sb.ToString();
        }

        /// <summary>
        /// Put the psm data into the corresponding columns.
        /// </summary>
        /// <returns></returns>
        public string SingleToString()
        {
            var sb = new StringBuilder();
            sb.Append(FullFilePath + "\t");
            sb.Append(ScanNumber + "\t");
            sb.Append(ScanRetentionTime + "\t");
            sb.Append(PrecursorScanNumber + "\t");
            sb.Append(ScanPrecursorMonoisotopicPeakMz + "\t");
            sb.Append(ScanPrecursorCharge + "\t");
            sb.Append(ScanPrecursorMass + "\t");

            var proteinAccessionString = Accession ?? PsmTsvWriter.Resolve(BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer.Parent.Accession), FullSequence).ResolvedString;
            sb.Append(proteinAccessionString + "\t");
            sb.Append(Organism + "\t");
            sb.Append(PsmTsvWriter.Resolve(BestMatchingBioPolymersWithSetMods.Select(b => b.SpecificBioPolymer.Parent.FullName), FullSequence).ResolvedString + "\t"); //protein name
            sb.Append(PsmTsvWriter.Resolve(BestMatchingBioPolymersWithSetMods.Select(b => b.SpecificBioPolymer.MissedCleavages)).ResolvedString + "\t"); 
            int _FirstOneBasedStartResidueInProtein = OneBasedStartResidue.HasValue ? OneBasedStartResidue.Value : BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer.OneBasedStartResidue;
            int _FirstOneBasedEndResidueInProtein = OneBasedEndResidue.HasValue ? OneBasedEndResidue.Value : BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer.OneBasedEndResidue; ;

            if (OneBasedStartResidue.HasValue)
            {
                sb.Append("[" + OneBasedStartResidue.Value.ToString() + " to " +  OneBasedEndResidue.Value.ToString() + "]" + '\t');
            }
            else
            {
                sb.Append("\t");
            }
            
            sb.Append(BaseSequence + "\t");
            sb.Append(BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer.PreviousResidue + "," + BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer.NextResidue + "\t");
            sb.Append(FullSequence + "\t");
            sb.Append(BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer.AllModsOneIsNterminus.Count + "\t");

            sb.Append((BioPolymerWithSetModsMonoisotopicMass.HasValue ? BioPolymerWithSetModsMonoisotopicMass.Value.ToString() : "---")); sb.Append("\t");
            // The precursor mass offset the match was found at, in Da (0 = observed precursor mass, 1.00335 = one 13C peak heavy),
            // written as the Classic and Modern searches write it; notch-ambiguous matches list each offset.
            sb.Append(PsmTsvWriter.Resolve(BestMatchingBioPolymersWithSetMods.Select(b => b.Notch / MassDiffAcceptor.NotchScalar)).ResolvedString); sb.Append("\t");
            sb.Append(Score + "\t");
            sb.Append(Rank + "\t");

            if (ChildMatchedFragmentIons == null)
            {
                foreach (var mid in MatchedIonDataDictionary(this.MatchedFragmentIons))
                {
                    sb.Append(mid.Value);
                    sb.Append("\t");
                }
            }
            else
            {
                StringBuilder[] scanFragmentStringbuilder = new StringBuilder[6];
                int i = 0;
                foreach (var mid in MatchedIonDataDictionary(this.MatchedFragmentIons))
                {
                    scanFragmentStringbuilder[i] = new StringBuilder();
                    scanFragmentStringbuilder[i].Append("{" + ScanNumber + "@" + mid.Value + "}");
                    i++;
                }
                foreach (var childScan in ChildMatchedFragmentIons)
                {
                    int j = 0;
                    int oneBasedScan = childScan.Key;
                    foreach (var mid in MatchedIonDataDictionary(childScan.Value))
                    {
                        scanFragmentStringbuilder[j].Append("{" + oneBasedScan + "@" + mid.Value + "}");
                        j++;
                    }

                }
                foreach (var s in scanFragmentStringbuilder)
                {
                    sb.Append(s.ToString() + "\t");
                }
            }

            sb.Append(PsmTsvWriter.Resolve(BestMatchingBioPolymersWithSetMods.Select(b => DecoyContaminantTargetLabel.For(b.SpecificBioPolymer.Parent))).ResolvedString); sb.Append("\t");


            sb.Append(FdrInfo!=null? FdrInfo.QValue.ToString() : "-1" );  sb.Append("\t");

            // q-value among matches at the same precursor mass offset, written as the standard PSM writer writes it: a match tied across
            // notches reports its best surviving hypothesis's
            sb.Append(FdrInfo != null ? PsmTsvWriter.NotchFdrColumns(this, FdrInfo, false).QValueNotch : "-1"); sb.Append("\t");

            sb.Append("0" + "\t"); //This is space for PEP

            sb.Append("0"); //This is space for PEP Q-value

            return sb.ToString();
        }

        /// <summary>
        /// Put the glycan data into the corresponding columns.
        /// </summary>
        /// <returns></returns>
        public string GlycoToString()
        {
            var sb = new StringBuilder();

            if (Routes != null)//this gets the o-glyco
            {
                sb.Append(LocalizationGraphs.First().TotalScore + "\t");

                sb.Append(GlycanScore + "\t");

                sb.Append(DiagnosticIonScore + "\t");

                var glycanBox = GlycanBoxes[Routes.First().ModBoxId];

                sb.Append(glycanBox.NumberOfMods + "\t");

                sb.Append(LocalizationGraphs.First().ModPos.Count + "\t");

                sb.Append(glycanBox.Mass + "\t");

                sb.Append(Glycan.GetKindString(glycanBox.Kind)); sb.Append("\t");

                var NSiteExist = MotifExist(BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer, new string[] { "Nxt", "Nxs" });

                sb.Append(NSiteExist); sb.Append("\t");

                sb.Append(R138vs144.ToString()); sb.Append("\t");

                //Get glycans
                var glycans = new Glycan[glycanBox.NumberOfMods];
                for (int i = 0; i < glycanBox.NumberOfMods; i++)
                {
                    glycans[i] = glycanBox.ModIds[i] >= 0?  GlycanBox.GlobalOGlycans[glycanBox.ModIds[i]] : GlycanBox.GlobalNGlycans[glycanBox.ModIds[i]];
                } //Convert the glycanBox index into the real glycan object. ex. [H1N1, H2N2A1, H2N2A1F1]

                if (glycans.First().Struc != null)
                {
                    sb.Append(string.Join(",", glycans.Where(p => p.Struc != null).Select(p => p.Struc.ToString()).ToArray())); //ex. (N(H)),(N(H(A))(N(H))),(N(H)(N(H(A))(F))
                }
                sb.Append("\t");

                sb.Append(CorrectLocalizationLevel(ModSitePairProbDict, LocalizationGraphs.First(), Routes.First(), LocalizedGlycan, LocalizationLevel)); sb.Append("\t");

                string local_peptide = "";
                string local_protein = "";
                LocalizedSiteSpeciLocalInfo(ModSitePairProbDict, LocalizedGlycan, OneBasedStartResidue, ref local_peptide, ref local_protein);
                sb.Append(local_peptide); sb.Append("\t");
                sb.Append(local_protein); sb.Append("\t");

                sb.Append(AllLocalizationInfo(Routes)); sb.Append("\t");

                sb.Append(SiteSpeciLocalInfo(ModSitePairProbDict));
            }
            else if (GlycanScore > 0)//this gets the N-glcyo that remain
            {
                sb.Append("\t"); //Localization score

                sb.Append(GlycanScore + "\t");

                sb.Append(DiagnosticIonScore + "\t");

                sb.Append("\t"); //number of mods

                sb.Append( "\t"); //mod pos length

                sb.Append((double)NGlycan.First().Mass / 1E5 + "\t");

                sb.Append(Glycan.GetKindString(NGlycan.First().Kind) + "\t");

                var NSiteExist = MotifExist(BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer, new string[] { "Nxt", "Nxs" });

                sb.Append(NSiteExist); sb.Append("\t");

                sb.Append(R138vs144.ToString()); sb.Append("\t");

                if (NGlycan.First().Struc != null)
                {
                    sb.Append(NGlycan.First().Struc);
                }
                sb.Append("\t");

                sb.Append("\t");

                sb.Append("\t");
                sb.Append("\t");

                 sb.Append("\t");

                sb.Append(SiteSpeciLocalInfo(ModSitePairProbDict));
            }
            return sb.ToString();
        }
        public static Dictionary<string, string> MatchedIonDataDictionary(List<MatchedFragmentIon> matchedFragmentIons)
        {
            Dictionary<string, string> s = new Dictionary<string, string>();
            PsmTsvWriter.AddMatchedIonsData(s, matchedFragmentIons);
            return s;
        }


        /// <summary>
        /// Of routes the spectrum scores equally, those meeting the cleavage conditions inside the peptide: a glycan where a
        /// cut needs one, none where it forbids one (<see cref="DigestionProduct.GetCleavageConditions"/>). All of them when
        /// none meets them, when the peptide has no condition inside it, or when its candidate peptides disagree.
        /// </summary>
        public static List<Route> RoutesMeetingCleavageConditions(List<Route> routes, IEnumerable<DigestionProduct> peptides, DigestionAgent agent)
        {
            var conditions = CleavageConditionsInside(peptides, agent);
            if (conditions is null)
            {
                return routes;
            }
            var kept = routes.Where(route => MeetsCleavageConditions(route, conditions)).ToList();
            return kept.Count > 0 ? kept : routes;
        }

        /// <summary>
        /// The cleavage conditions inside the peptide as two-based site keys, with whether each forbids a glycan; null when
        /// there are none or the candidate peptides disagree.
        /// </summary>
        public static List<(int Key, bool IsForbidden)> CleavageConditionsInside(IEnumerable<DigestionProduct> peptides, DigestionAgent agent)
        {
            var conditions = peptides.Select(p => CleavageConditions(p, agent)
                    .Where(c => c.OneBasedResidue >= p.OneBasedStartResidue && c.OneBasedResidue <= p.OneBasedEndResidue)
                    .Select(c => (Key: c.OneBasedResidue - p.OneBasedStartResidue + 2, c.Requirement.IsForbidden))
                    .OrderBy(c => c.Key).ToList())
                .ToList();
            return conditions.Count == 0 || conditions[0].Count == 0 || conditions.Any(c => !c.SequenceEqual(conditions[0])) ? null : conditions[0];
        }

        /// <summary>
        /// What the cuts at the peptide's ends say about O-glycans, for the rule and its report alike. A glycan forbidden on a
        /// residue other than S or T, which cannot carry one, is left out: every placement meets it, so it is no reason for two
        /// candidates to disagree, and no call could be against it.
        /// </summary>
        public static IEnumerable<(int OneBasedResidue, CleavageRequirement Requirement)> CleavageConditions(DigestionProduct peptide, DigestionAgent agent) =>
            peptide.GetCleavageConditions(agent, InitiatorMethionineRetained(peptide))
                .Where(c => !c.Requirement.IsForbidden || peptide.Parent.BaseSequence[c.OneBasedResidue - 1] is 'S' or 'T');

        /// <summary>True when the peptide was digested keeping the initiator Met, so a peptide starting after it was cut there.</summary>
        private static bool InitiatorMethionineRetained(DigestionProduct peptide) =>
            peptide is PeptideWithSetModifications { DigestionParams: DigestionParams { InitiatorMethionineBehavior: InitiatorMethionineBehavior.Retain } };

        public static bool MeetsCleavageConditions(Route route, List<(int Key, bool IsForbidden)> conditions) =>
            conditions.All(c => route.ModSitePairs.Any(pair => pair.SiteIndex == c.Key) != c.IsForbidden);

        /// <summary>
        /// Two function included: 
        /// (1) Analysis all pair, and evaluate any site is occured in all cases, if yes set a true on that. If not, set a false.
        /// (2) Classify the localization level base on the localization.
        /// </summary>
        /// <param name="OGlycanBoxLocalization"> all case of the pair </param>
        /// <param name="localizationLevel"> level 1 to level 3 </param>
        /// <returns> A tuple, represent the pair and its confidience ex. [3,5,ture] means glycan 5 located on glycosite 3, and very confidience </returns>
        public static List<ModSitePair> GetLocalizedGlycan(List<Route> allLocalizationsRoutes, out LocalizationLevel localizationLevel)
        {
            List<ModSitePair> localizedMod = new List<ModSitePair>();
            int totalRoutesCount = allLocalizationsRoutes.Count;
            //This is a more efficient way to count the mod-site pair of all routes.
            var modSiteSeenCount = allLocalizationsRoutes
                .SelectMany(p => p.ModSitePairs)
                .GroupBy(p => p)
                .ToDictionary(g => g.Key, g => g.Count());

            localizationLevel = LocalizationLevel.Level3;
            if (totalRoutesCount == 1) // we just have one hypothesis(route), no other possibility
            {
                localizationLevel = LocalizationLevel.Level1;
            }
            else if (totalRoutesCount > 1)
            {
                if (modSiteSeenCount.Values.Any(p => p == totalRoutesCount)) //If anyone of the glycan-site pair is localized in all the cases, then the localization level is 2.
                {
                    localizationLevel = LocalizationLevel.Level2;
                }
                else
                {
                    localizationLevel = LocalizationLevel.Level3;
                }
            }

            // Update the pairs and their confidence, then add the confident pairs to the localizedMod list.
            foreach (var seenMod in modSiteSeenCount)
            {
                if (seenMod.Value == totalRoutesCount) // Try to fine the glycan-site pair that always localized in all the cases. 
                {
                    seenMod.Key.Confident = true; //If yes, then confident will be set as ture.
                }
                localizedMod.Add(seenMod.Key); //Otherwise, default is false.
            }

            return localizedMod;
        }

        /// <summary>
        /// convert the Route information into the string format.
        /// </summary>
        /// <param name="OGlycanBoxLocalization"> Route collection ex. [(9,4),(8,4),(7,4)...], ModBoxId = 7 </param>
        /// <returns> string {@7[8-4]}{@7[7-4]}{@7[6-4]} means three case, glycan 4 located on glycosite 6,  glycan 4 located on glycosite 7, glycan 4 located on glycosite 8 </returns>
        public static string AllLocalizationInfo(List<Route> OGlycanBoxLocalization)
        {
            string local = "";

            if (OGlycanBoxLocalization == null || OGlycanBoxLocalization.Count == 0)
            {
                return local;
            }
            //Some GSP have a lot paths, in which case only output first 10 paths and the total number of the paths.
            int maxOutputPath = 10;
            if (OGlycanBoxLocalization.Count <= maxOutputPath)
            {
                maxOutputPath = OGlycanBoxLocalization.Count;
            }

            int i = 0;
            while (i < maxOutputPath)
            {
                var ogl = OGlycanBoxLocalization[i];
                local += "{@" + ogl.ModBoxId.ToString() + "[";
                var g = string.Join(",", ogl.ModSitePairs.Select(p => (p.SiteIndex - 1).ToString() + "-" + p.ModId.ToString())); //why we have to -1 here?
                local += g + "]}";
                i++;
            }

            if (OGlycanBoxLocalization.Count > maxOutputPath)
            {
                local += "... In Total:" + OGlycanBoxLocalization.Count.ToString() + " Paths";
            }

            return local;
        }

        /// <summary>
        /// Just for the case at Level1 and Level1b.
        /// </summary>
        /// <param name="siteSpeciLocalProb"></param>
        /// <param name="localizationGraph"></param>
        /// <param name="route"></param>
        /// <param name="localizedGlycan"></param>
        /// <param name="localizationLevel"></param>
        /// <returns> level 1 or level 1b</returns>
        public static LocalizationLevel CorrectLocalizationLevel(Dictionary<ModSitePair, double> siteSpeciLocalProb, LocalizationGraph localizationGraph, Route route, List<ModSitePair> localizedGlycan, LocalizationLevel localizationLevel)
        {
            if (siteSpeciLocalProb == null 
                || localizationLevel!=LocalizationLevel.Level1)
            {
                return localizationLevel;
            }

            if (localizationGraph.ModPos.Count == 1 && localizationGraph.TotalScore == 0)
            {
                return LocalizationLevel.Level1b;
            }

            // For Level1 : All modSitePair in the localizedGlycan should have a MS2 spectrum and a probability > 0.75.
            for (int i = 0; i < localizedGlycan.Count; i++)
            {
                var modSitePair = localizedGlycan[i];
                
                if (modSitePair.Probability < 0.75)
                {
                    return LocalizationLevel.Level1b;
                }

                if (!route.ModSitePairs[i].HasMs2Spectrum) // if the peak is not exist.
                {
                    return LocalizationLevel.Level1b;
                }
            }


            return localizationLevel;

        }
        /// <summary>
        /// Output the special localization information. String store in Local_peptide and Local_protein. ex. [9,H2N2A1F1,0.589] means glycan H2N2A1F1 located on glycosite 9 with 0.589 probability.
        /// </summary>
        /// <param name="siteSpeciLocalProb"> site : (glycan, probility)[] ex. site2 : [(glycan1, 5%), (glycan2, 5%), (glycan3, 90%)] </param>
        /// <param name="localizedGlycan"> [(6,4,false),(7,4,false),(7,2,true)], glycosite,glycan,confidience respectively </param>
        /// <param name="OneBasedStartResidueInProtein"></param>
        /// <param name="local"></param>
        /// <param name="local_protein"></param>
        public static void LocalizedSiteSpeciLocalInfo(Dictionary<ModSitePair, double> siteSpeciLocalProb, List<ModSitePair> localizedGlycan, int? OneBasedStartResidueInProtein, ref string local_peptide, ref string local_protein)
        {
            if (siteSpeciLocalProb == null)
            {
                return;
            }

            foreach (var glycositePair in localizedGlycan.Where(p => p.Confident)) // get the most confidient glycosite-glycan pair, loc is a pair of glycosite and glycan. Item 1 is glycosite, Item 2 is glycanId.
            {
                var site_glycanProb = glycositePair.Probability; // get the probability of the specfic glycan on the specific site.
                var peptide_site = glycositePair.SiteIndex - 1;
                string glycanString = glycositePair.ModId >=0 ? GlycanBox.GlobalOGlycans[glycositePair.ModId].Composition : GlycanBox.GlobalNGlycans[glycositePair.ModId].Composition;
                local_peptide += "[" + peptide_site + "," + glycanString + "," + site_glycanProb.ToString("0.000") + "]";

                var protein_site = OneBasedStartResidueInProtein.HasValue ? OneBasedStartResidueInProtein.Value + glycositePair.SiteIndex - 2 : -1;
                local_protein += "[" + protein_site + "," + glycanString + "," + site_glycanProb.ToString("0.000") + "]";
            }

        }

        /// <summary>
        /// Generate the site specific localization information.
        /// </summary>
        /// <param name="siteSpeciLocalProb"></param>
        /// <returns> Site specific localization information. ex. {1[1,0.2][2,0.8]} means glycan 1 and 2 are located on glycosite 1 and 2 with 20% and 80% probability. </returns>
        public static string SiteSpeciLocalInfo(Dictionary<ModSitePair, double> modSitePairProbDict)
        {
            string local = "";

            if (modSitePairProbDict == null)
            {
                return local;
            }

            // iterate all modSitePair in specific site.
            foreach (var sitep in modSitePairProbDict.Keys.GroupBy(p=>p.SiteIndex).OrderBy(p=>p.Key))
            {
                var site_1 = sitep.Key - 1;
                local += "{@" + site_1;
                foreach (var s in sitep)
                {
                    local += "[" + s.ModId + "," + s.Probability.ToString("0.000") + "]";
                }
                local += "}";
            }

            return local;
        }
    }
}