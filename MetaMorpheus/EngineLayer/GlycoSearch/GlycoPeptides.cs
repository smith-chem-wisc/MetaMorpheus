using MassSpectrometry;
using Proteomics;
using Omics.Digestion;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Linq;
using Chemistry;
using Omics.Modifications;

namespace EngineLayer.GlycoSearch
{
    public static class GlycoPeptides 
    {
        /// <summary>
        /// Generate a list of isotopic intesitry of the oxonium ions
        /// </summary>
        /// <param name="theScan"> The MS2 Scan</param>
        /// <param name="massDiffAcceptor"></param>
        /// <returns> int[], The intensity list </returns>
        public static double[] ScanOxoniumIonFilter(Ms2ScanWithSpecificMass theScan, MassDiffAcceptor massDiffAcceptor)
        {
            int[] allOxoniumIons = Glycan.AllOxoniumIonsIncludingCustoms;
            double[] oxoniumIonsintensities = new double[allOxoniumIons.Length];

            for (int i = 0; i < allOxoniumIons.Length; i++)
            {
                var oxoMass = ((double)allOxoniumIons[i] / 1E5).ToMass(1);
                var envelope = theScan.GetClosestExperimentalIsotopicEnvelope(oxoMass);
                if (massDiffAcceptor.Accepts(envelope.MonoisotopicMass, oxoMass) >= 0)
                {
                    oxoniumIonsintensities[i] = envelope.TotalIntensity;
                }

            }

            return oxoniumIonsintensities;
        }

        #region N-Glyco related functions

        public static Dictionary<int, double> ScanGetTrimannosylCore(List<MatchedFragmentIon> matchedFragmentIons, Glycan glycan)
        {
            Dictionary<int, double> cores = new Dictionary<int, double>();

            foreach (var fragment in matchedFragmentIons.Where(p => p.NeutralTheoreticalProduct.ProductType == ProductType.M))
            {
                if (Glycan.TrimannosylCores.ContainsKey((int)((double)glycan.Mass / 1E5 - fragment.NeutralTheoreticalProduct.NeutralLoss)))
                {
                    var pair = Glycan.TrimannosylCores.Where(p => p.Key == (int)((double)glycan.Mass / 1E5 - fragment.NeutralTheoreticalProduct.NeutralLoss)).FirstOrDefault();
                    if (!cores.ContainsKey(pair.Key))
                    {
                        cores.Add(pair.Key, pair.Value);
                    }
                }

            }
            return cores;
        }

        public static bool ScanTrimannosylCoreFilter(List<MatchedFragmentIon> matchedFragmentIons, Glycan glycan)
        {
            Dictionary<int, double> cores = ScanGetTrimannosylCore(matchedFragmentIons, glycan);
            if (cores.Count > 2)
            {
                return true;
            }
            else if (cores.Keys.Contains(83) && cores.Keys.Contains(203))
            {
                return true;
            }
            return false;
        }

        /// <summary>
        /// The conservative fallback for <see cref="ScanTrimannosylCoreFilter"/>, for a candidate it rejects. A glycopeptide's Y ions
        /// carry most of its mass, so they are heavy and often multiply charged; the fragment deconvolution can leave such a peak
        /// outside any envelope, where it is taken as 1+ and never matches. This looks for the filter's two base cores directly in
        /// the scan's peaks: Y* (peptide + 83.038, a cross-ring fragment of the innermost GlcNAc) and Y1 (peptide + 203.079, the
        /// innermost GlcNAc), each at any charge from 1 to the precursor charge (or the product deconvolution's maximum charge, if lower),
        /// within the product tolerance. Both must be present; a base core already matched counts. Only this pair is looked for, the
        /// strictest the filter accepts, so no other core combination is let through this way.
        /// At least one Y ion must also have matched the usual way: a candidate with none has no glycan score, so it would not be
        /// reported as an N-glycopeptide, yet it could still win the scan from one that is. Such a candidate is never let through.
        /// Positive mode only, as is glyco search.
        /// </summary>
        /// <param name="peptideMass"> The peptide's monoisotopic mass without the glycan (the mass of Y0). </param>
        /// <param name="maxFragmentCharge"> The highest fragment charge the search allows (the product deconvolution's maximum). </param>
        public static bool BaseCoresInRawPeaks(Ms2ScanWithSpecificMass scan, double peptideMass, List<MatchedFragmentIon> matchedFragmentIons, Glycan glycan,
            MzLibUtil.Tolerance productTolerance, int maxFragmentCharge)
        {
            if (!matchedFragmentIons.Any(p => p.NeutralTheoreticalProduct.ProductType == ProductType.M))
            {
                return false; // no matched Y ion: no glycan score
            }
            Dictionary<int, double> matchedCores = ScanGetTrimannosylCore(matchedFragmentIons, glycan);
            return (matchedCores.ContainsKey(83) || PeakAtAnyCharge(scan, peptideMass + Glycan.TrimannosylCores[83], productTolerance, maxFragmentCharge))
                && (matchedCores.ContainsKey(203) || PeakAtAnyCharge(scan, peptideMass + Glycan.TrimannosylCores[203], productTolerance, maxFragmentCharge));
        }

        /// <summary>
        /// Whether the scan has a peak at the m/z of <paramref name="neutralMass"/> at any charge from 1 up to the precursor charge or
        /// <paramref name="maxFragmentCharge"/>, whichever is lower: a fragment cannot carry more charge than its precursor, and the
        /// search's own fragment charge limit is respected. The tolerance applies to the mass, as for every fragment match, so its
        /// m/z window shrinks with the charge. Positive mode only: a negative precursor or fragment charge finds nothing.
        /// </summary>
        internal static bool PeakAtAnyCharge(Ms2ScanWithSpecificMass scan, double neutralMass, MzLibUtil.Tolerance tolerance, int maxFragmentCharge)
        {
            MzSpectrum spectrum = scan.TheScan.MassSpectrum;
            if (spectrum.Size == 0 || scan.PrecursorCharge <= 0 || maxFragmentCharge <= 0)
            {
                return false;
            }
            // The maximum charge to check is the lower of the precursor's charge and the search's fragment charge limit.
            int maxCharge = Math.Min(scan.PrecursorCharge, maxFragmentCharge);
            double minimumMass = tolerance.GetMinimumValue(neutralMass);
            double maximumMass = tolerance.GetMaximumValue(neutralMass);
            for (int charge = 1; charge <= maxCharge; charge++)
            {
                int? closest = spectrum.GetClosestPeakIndex(neutralMass.ToMz(charge));
                if (closest is int index)
                {
                    double mass = spectrum.XArray[index].ToMass(charge);
                    if (mass >= minimumMass && mass <= maximumMass)
                    {
                        return true;
                    }
                }
            }
            return false;
        }

        public static List<Product> GetGlycanYIons(double precursorMass, Glycan glycan)
        {
            List<Product> YIons = new List<Product>();
            YIons.Add(new Product(ProductType.M, FragmentationTerminus.Both, precursorMass - (double)glycan.Mass / 1E5, 0, 0, (double)glycan.Mass/1E5)); //Y0 ion. Glycan totally loss.
            foreach (var ion in glycan.Ions)
            {
                Product product = new Product(ProductType.M, FragmentationTerminus.Both, precursorMass - (double)ion.LossIonMass / 1E5, 0, 0, (double)ion.LossIonMass/1E5);
                YIons.Add(product);
            }
            return YIons;
        }

        public static List<Product> GetGlycanYIons(PeptideWithSetModifications peptide, Glycan glycan)
        {
            double possiblePeptideMass = peptide.MonoisotopicMass;
            List<Product> YIons = new List<Product>();
            YIons.Add(new Product(ProductType.M, FragmentationTerminus.Both, possiblePeptideMass + (double)glycan.Mass/1E5, 0, 0, (double)glycan.Mass/1E5));
            foreach (var ion in glycan.Ions)
            {
                Product product = new Product(ProductType.M, FragmentationTerminus.Both, possiblePeptideMass + (double)glycan.Mass/1E5, 0, 0, (double)ion.LossIonMass/1E5);
                YIons.Add(product);
            }
            return YIons;
        }

        public static Tuple<int, double, double>[] MatchBestGlycan(Ms2ScanWithSpecificMass theScan, Glycan[] glycans, CommonParameters commonParameters)
        {
            Tuple<int, double, double>[] tuples = new Tuple<int, double, double>[glycans.Length]; //Tuple<id, Yion matched score, glycan mass> 
            //TO DO: Parallel this?
            for (int i = 0; i < glycans.Length; i++)
            {
                if (theScan.PrecursorMass - (double)glycans[i].Mass/1E5 < 350) //Filter large glycans
                {
                    continue;
                }
                List<Product> YIons = GetGlycanYIons(theScan.PrecursorMass, glycans[i]);
                List<MatchedFragmentIon> matchedFragmentIons = MetaMorpheusEngine.MatchFragmentIons(theScan, YIons, commonParameters);
                if (ScanTrimannosylCoreFilter(matchedFragmentIons, glycans[i]))
                {
                    var score = MetaMorpheusEngine.CalculatePeptideScore(theScan.TheScan, matchedFragmentIons);
                    tuples[i] = new Tuple<int, double, double>(i, score, (double)glycans[i].Mass/1E5);
                }
            }

            return tuples;
        }

        public static int BinarySearchGetIndex(double[] massArray, double targetMass)
        {
            var iD = Array.BinarySearch(massArray, targetMass);
            if (iD < 0) { iD = ~iD; }
            else
            {
                while (iD - 1 >= 0 && massArray[iD-1] >= targetMass - 0.00000001)
                {
                    iD--;
                }
            }
            return iD;
        }

        public static double CalculateGlycoPeptideScore(MsDataScan thisScan, List<MatchedFragmentIon> matchedFragmentIons, double maximumMassThatFragmentIonScoreIsDoubled)
        {
            double score = 0;

            foreach (var fragment in matchedFragmentIons)
            {
                if (fragment.NeutralTheoreticalProduct.ProductType != ProductType.M && fragment.NeutralTheoreticalProduct.ProductType != ProductType.D)
                {
                    double fragmentScore = 1 + (fragment.Intensity / thisScan.TotalIonCurrent);
                    score += fragmentScore;

                    if (fragment.NeutralTheoreticalProduct.NeutralMass <= maximumMassThatFragmentIonScoreIsDoubled)
                    {
                        score += fragmentScore;
                    }
                }
            }

            return score;
        }

        public static PeptideWithSetModifications GenerateGlycopeptide(int position, PeptideWithSetModifications peptide, Glycan glycan)
        {
            Dictionary<int, Modification> testMods = new Dictionary<int, Modification> { { position, glycan } };

            if (!peptide.AllModsOneIsNterminus.Keys.Contains(position))
            {
                foreach (var mod in peptide.AllModsOneIsNterminus)
                {
                    testMods.Add(mod.Key, mod.Value);
                }
            }

            var testPeptide = new PeptideWithSetModifications(peptide.Protein, peptide.DigestionParams, peptide.OneBasedStartResidue,
                peptide.OneBasedEndResidue, peptide.CleavageSpecificityForFdrCategory, peptide.PeptideDescription, peptide.MissedCleavages, testMods, peptide.NumFixedMods);
            
            return testPeptide;

        }

        #endregion

        #region O-Glyco related functions

        public static bool DissociationTypeContainETD(DissociationType dissociationType, List<ProductType> customIons)
        {
            if (dissociationType == DissociationType.ETD || dissociationType == DissociationType.EThcD)
            {
                return true;
            }

            if (dissociationType == DissociationType.Custom ) //Use the fragment type to determine the dissociation type.
            {
                if (customIons.Contains(ProductType.zDot) || customIons.Contains(ProductType.c))
                {
                    return true;
                } 
            }

            return false;
        }

        //TO THINK: filter reasonable fragments here. The final solution is to change mzLib.Proteomics.PeptideWithSetModifications.Fragment

        /// <summary>
        /// Get the theoretical fragments of the peptide with the glycan modification. With different dissociation type, the fragment ions are different.
        /// </summary>
        /// <param name="dissociationType"></param>
        /// <param name="customIons"></param>
        /// <param name="peptide"></param>
        /// <param name="modPeptide"></param>
        /// <returns> product[], Fragments list</returns>
        public static List<Product> OGlyGetTheoreticalFragments(DissociationType dissociationType, List<ProductType> customIons, PeptideWithSetModifications peptide, PeptideWithSetModifications modPeptide)
        {
            List<Product> theoreticalProducts = new List<Product>();        
            HashSet<double> masses = new HashSet<double>();

            List<Product> products = new List<Product>();
            if (dissociationType == DissociationType.HCD || dissociationType == DissociationType.CID)  
            {
                List<Product> diag = new List<Product>();
                modPeptide.Fragment(dissociationType, FragmentationTerminus.Both, diag);
                peptide.Fragment(dissociationType, FragmentationTerminus.Both, products);
                products = products.Concat(diag.Where(p => p.ProductType != ProductType.b && p.ProductType != ProductType.y)).ToList();
            }
            else if(dissociationType == DissociationType.ETD)
            {
                modPeptide.Fragment(dissociationType, FragmentationTerminus.Both, products);
            }
            else if(dissociationType == DissociationType.EThcD)
            {
                List<Product> diag = new List<Product>();
                modPeptide.Fragment(DissociationType.HCD, FragmentationTerminus.Both, diag);
                peptide.Fragment(DissociationType.HCD, FragmentationTerminus.Both, products);
                products = products.Concat(diag.Where(p => p.ProductType != ProductType.b && p.ProductType != ProductType.y)).ToList();


                List<Product> etdProducts = new List<Product>();
                modPeptide.Fragment(DissociationType.ETD, FragmentationTerminus.Both, etdProducts);
                products = products.Concat(etdProducts.Where(p => p.ProductType != ProductType.y)).ToList();
            }
            else if (dissociationType == DissociationType.Custom)
            {
                List<Product> diag = new List<Product>();
                modPeptide.Fragment(DissociationType.HCD, FragmentationTerminus.Both, diag);

                List<Product> hcdProducts = new List<Product>();
                peptide.Fragment(DissociationType.HCD, FragmentationTerminus.Both, hcdProducts);

                List<Product> etdProducts = new List<Product>();
                modPeptide.Fragment(DissociationType.ETD, FragmentationTerminus.Both, etdProducts);

                products = products.Concat(diag.Where(p => p.ProductType != ProductType.b && p.ProductType != ProductType.y)).ToList();
                foreach (var pt in customIons)
                {
                    products = products.Concat(hcdProducts.Where(p => p.ProductType == pt)).ToList();
                    products = products.Concat(etdProducts.Where(p => p.ProductType != ProductType.y && p.ProductType == pt)).ToList();
                }

            }

            foreach (var fragment in products) //this part just for the unique fragment ions. (filter the fragment with the same neturalMass)
            {
                if (!masses.Contains(fragment.NeutralMass))
                {
                    masses.Add(fragment.NeutralMass);
                    theoreticalProducts.Add(fragment);
                }           
            }

            return theoreticalProducts;
        }

        
        /// <summary>
        /// Generate the theroertical glycan modified peptide. With the glycanBox, modPos, and the peptide.
        /// </summary>
        /// <param name="theModPositions"></param>
        /// <param name="peptide"></param>
        /// <param name="glycanBox"></param>
        /// <returns> A modfiied peptide.</returns>
        public static PeptideWithSetModifications OGlyGetTheoreticalPeptide(int[] theModPositions, PeptideWithSetModifications peptide, GlycanBox glycanBox)
        {
            Modification[] modifications = new Modification[glycanBox.NumberOfMods];
            for (int i = 0; i < glycanBox.NumberOfMods; i++)
            {
                modifications[i] = GlycanBox.GlobalOGlycans[glycanBox.ModIds.ElementAt(i)]; // transfer the glycanBox information to a new list.
            }

            Dictionary<int, Modification> testMods = new Dictionary<int, Modification>();
            foreach (var mod in peptide.AllModsOneIsNterminus)
            {
                testMods.Add(mod.Key, mod.Value);   // transfer the AllMod information to a new list.
            }

            for (int i = 0; i < theModPositions.Count(); i++)
            {
                testMods.Add(theModPositions.ElementAt(i), modifications[i]);  //combine the glycanBox information to the AllMod list
            }

            var testPeptide = new PeptideWithSetModifications(peptide.Protein, peptide.DigestionParams, peptide.OneBasedStartResidue,
                peptide.OneBasedEndResidue, peptide.CleavageSpecificityForFdrCategory, peptide.PeptideDescription, peptide.MissedCleavages, testMods, peptide.NumFixedMods);

            return testPeptide;
        }

        /// <summary>
        /// The internal sites <paramref name="agent"/> could have cut, given the O-glycans <paramref name="route"/> places: a
        /// site counts when a motif cutting there finds every glycan it requires and none it forbids (OpeRATOR needs one at
        /// P1', StcE at P2; IMPa forbids one at P1). A residue outside the peptide is taken to carry a required glycan if it is
        /// S or T, and never a forbidden one. A site without conditions (trypsin's K|) always counts.
        /// </summary>
        public static int MissedCleavagesGivenGlycans(PeptideWithSetModifications peptide, Route route, DigestionAgent agent)
        {
            string sequence = peptide.Parent.BaseSequence;
            int start = peptide.OneBasedStartResidue, end = peptide.OneBasedEndResidue;
            var glycosylated = route.ModSitePairs.Select(pair => start + pair.SiteIndex - 2).ToHashSet();

            bool Met(CleavageRequirement requirement, int cut)
            {
                int residue = requirement.ConstrainedResidue(cut);
                bool carries = residue >= start && residue <= end
                    ? glycosylated.Contains(residue)
                    : !requirement.IsForbidden && residue >= 1 && residue <= sequence.Length && sequence[residue - 1] is 'S' or 'T';
                return carries != requirement.IsForbidden;
            }

            int missed = 0;
            for (int cut = start; cut < end; cut++)
            {
                if (agent.MotifsCuttingAfter(sequence, cut).Any(motif => motif.CleavageRequirements.All(requirement => Met(requirement, cut))))
                {
                    missed++;
                }
            }
            return missed;
        }

        /// <summary>
        /// Generate the theroertical glycan modified peptide. With the route the peptide. Because the route contains the glycanBox and modPos information.
        /// </summary>
        /// <param name="theModPositions"></param>
        /// <param name="peptide"></param>
        /// <param name="missedCleavages">The count to give the glycopeptide; null keeps the naked peptide's.</param>
        /// <returns> A modfiied peptide </returns>
        public static PeptideWithSetModifications OGlyGetTheoreticalPeptide(Route theModPositions, PeptideWithSetModifications peptide, int? missedCleavages = null)
        {
            Modification[] modifications = new Modification[theModPositions.ModSitePairs.Count];
            for (int i = 0; i < theModPositions.ModSitePairs.Count; i++)
            {
                modifications[i] = theModPositions.ModSitePairs[i].ModId >=0 ? GlycanBox.GlobalOGlycans[theModPositions.ModSitePairs[i].ModId] : GlycanBox.GlobalNGlycans[theModPositions.ModSitePairs[i].ModId];
            }

            Dictionary<int, Modification> testMods = new Dictionary<int, Modification>();
            foreach (var mod in peptide.AllModsOneIsNterminus)
            {
                testMods.Add(mod.Key, mod.Value);
            }

            for (int i = 0; i < theModPositions.ModSitePairs.Count; i++)
            {
                testMods.Add(theModPositions.ModSitePairs[i].SiteIndex, modifications[i]);
            }

            var testPeptide = new PeptideWithSetModifications(peptide.Protein, peptide.DigestionParams, peptide.OneBasedStartResidue,
                peptide.OneBasedEndResidue, peptide.CleavageSpecificityForFdrCategory, peptide.PeptideDescription, missedCleavages ?? peptide.MissedCleavages, testMods, peptide.NumFixedMods);

            return testPeptide;
        }

        //Should be revised for easier understanding.
        /// <summary>
        /// Generate all possible glycosite for the glycan set. Supposed we will put the glycan on the glycosite in sequence.
        /// </summary>
        /// <param name="allModPos"> Ex. [3,5,2,7]</param>
        /// <param name="glycanBoxId"> Ex. [2,2,3] means id2 + id2 + id3 </param>
        /// <returns> A glycosite set collection. Ex. ([2,5,7],[3,5,7]...), each one list means the glcosites for glycanBox. 
        /// [2,5,7] means we will put the glycan on position 2, 5, 7. </returns>
        /// </returns>
        public static List<int[]> GetPermutations(List<int> allModPos, int[] glycanBoxId)
        {
            var length = glycanBoxId.Length;
            var indexes = Enumerable.Range(0, length).ToArray();  // just the index for the glycanBoxId to keep the order.
            int[] orderGlycan = new int[length];

            List<int[]> permutateModPositions = new List<int[]>(); //The list to store all possible permutation localization.

            var combinations = Glycan.GetKCombs(allModPos, length); //Get all possible combinations of the mod sites. ex. four site[1,2,3,4], length:3 -> combination [1,2,3], [1,2,4], [1,3,4], [2,3,4]
        
            foreach (var com in combinations)
            {
                var permutation = Glycan.GetPermutations(com, length);

                HashSet<string> keys = new HashSet<string>();

                foreach (var per in permutation)
                {
                    Array.Sort(indexes);

                    var orderedPer = per.ToArray();
                    Array.Sort(orderedPer, indexes);
                                                         
                    for (int i = 0; i < length; i++)
                    {
                        orderGlycan[i] = glycanBoxId[indexes[i]];
                    }
                    var key = string.Join(",", orderGlycan.Select(p => p.ToString()));
                    if (!keys.Contains(key)) //Remove the duplicate permutation localization.
                    {
                        keys.Add(key);
                        permutateModPositions.Add(per.ToArray());
                    }
                }
            }

            return permutateModPositions;
        }


        /// <summary>
        /// Generate the fragment list with the specific childBox located on specific modPos. At here, the ModInd is the index for modPos. Not used in the current version.
        /// </summary>
        /// <param name="products"></param>
        /// <param name="modPoses"> ModPos list </param>
        /// <param name="modInd"> Specific ModPos, index in ModPos</param>
        /// <param name="OGlycanBox"> Whole glycanBox</param>
        /// <param name="localOGlycanBox">Partial glycanBox, at here is the childBox</param>
        /// <returns></returns>
        public static List<double> GetLocalFragment(List<Product> products, int[] modPoses, int modInd, ModBox OGlycanBox, ModBox localOGlycanBox)
        {
            List<double> newFragments = new List<double>();
            var local_c_fragments = products.Where(p => p.ProductType == ProductType.c && p.AminoAcidPosition >= modPoses[modInd] - 1 && p.AminoAcidPosition < modPoses[modInd + 1] - 1).ToList();

            foreach (var c in local_c_fragments)
            {
                var newMass = c.NeutralMass + localOGlycanBox.Mass;
                newFragments.Add(newMass);
            }

            var local_z_fragments = products.Where(p => p.ProductType == ProductType.zDot && p.AminoAcidPosition >= modPoses[modInd] && p.AminoAcidPosition < modPoses[modInd + 1]).ToList();

            foreach (var z in local_z_fragments)
            {
                var newMass = z.NeutralMass + (OGlycanBox.Mass - localOGlycanBox.Mass);
                newFragments.Add(newMass);
            }

            return newFragments;
        }

        /// <summary>
        /// The unshifted c and zDot neutral masses between one glycosite and the next, in product order.
        /// </summary>
        public sealed class SiteFragmentMasses
        {
            public double[] C { get; init; }
            public double[] Z { get; init; }
        }

        /// <summary>
        /// For each site index but the last, the fragments <see cref="GetLocalFragment"/> selects for that site, before any glycan
        /// mass is added. They depend only on the peptide's products and glycosites, so one array serves every glycan box tried
        /// against the peptide.
        /// </summary>
        public static SiteFragmentMasses[] GetSiteFragmentMasses(List<Product> products, int[] modPoses)
        {
            var sites = new SiteFragmentMasses[modPoses.Length];
            for (int modInd = 0; modInd < modPoses.Length - 1; modInd++)
            {
                sites[modInd] = new SiteFragmentMasses
                {
                    C = products.Where(p => p.ProductType == ProductType.c && p.AminoAcidPosition >= modPoses[modInd] - 1 && p.AminoAcidPosition < modPoses[modInd + 1] - 1).Select(p => p.NeutralMass).ToArray(),
                    Z = products.Where(p => p.ProductType == ProductType.zDot && p.AminoAcidPosition >= modPoses[modInd] && p.AminoAcidPosition < modPoses[modInd + 1]).Select(p => p.NeutralMass).ToArray(),
                };
            }
            return sites;
        }

        //Find FragmentMass for the fragments that doesn't contain localization Information. For example, "A|TAABBS|B", c1 and c7, z1 and z7, z8 ion don't contain localization information.
        public static List<double> GetUnlocalFragment(List<Product> products, int[] modPoses, ModBox OGlycanBox)
        {
            var mass = OGlycanBox.Mass;

            List<double> newFragments = new List<double>();
            var c_fragments = products.Where(p => p.ProductType == ProductType.c && p.AminoAcidPosition < modPoses.First() - 1).Select(p => p.NeutralMass);
            newFragments.AddRange(c_fragments);

            var c_fragments_shift = products.Where(p => p.ProductType == ProductType.c && p.AminoAcidPosition >= modPoses.Last() - 1).Select(p => p.NeutralMass);

            foreach (var c in c_fragments_shift)
            {
                var newMass = c + mass;
                newFragments.Add(newMass);
            }

            var z_fragments = products.Where(p => p.ProductType == ProductType.zDot && p.AminoAcidPosition > modPoses.Last() - 1).Select(p => p.NeutralMass);
            newFragments.AddRange(z_fragments);

            var z_fragments_shift = products.Where(p => p.ProductType == ProductType.zDot && p.AminoAcidPosition < modPoses.First() - 1).Select(p => p.NeutralMass);

            foreach (var z in z_fragments_shift)
            {
                var newMass = z + mass;
                newFragments.Add(newMass);
            }

            return newFragments;
        }


        /// <summary>
        /// Use the oxonium ions to determine the glycan type.
        /// </summary>
        /// <param name="oxoniumIonsintensities"> From the Scan </param>
        /// <param name="glycanBox"> The glycanBox to be tested </param>
        /// <param name="customOxoniumThreshold"> Threshold for the custom-monosaccharide ions only; see <see cref="CustomOxoniumFilter"/>. </param>
        /// <returns >True : The Oglycan pass the filter, False : The OGl</returns>
        public static bool DiagonsticFilter(double[] oxoniumIonsintensities, GlycanBox glycanBox,
            double customOxoniumThreshold = DefaultCustomOxoniumThreshold)
        {
            double HexNAc_diagnostic = oxoniumIonsintensities[OxoniumIonReservedIndices.R138];
            double NeuAc_diagnostic1 = oxoniumIonsintensities[OxoniumIonReservedIndices.NeuAc274];
            double NeuAc_diagnostic2 = oxoniumIonsintensities[OxoniumIonReservedIndices.NeuAc292];
            double HexNAcPlusHex_diagnostic = oxoniumIonsintensities[OxoniumIonReservedIndices.HexHexNAc366];

            //If a glycopeptide spectrum does not have 292.1027 or 274.0921, then remove all glycans that have sialic acids from the search.
            if (NeuAc_diagnostic1 / HexNAc_diagnostic > BuiltInOxoniumThreshold && NeuAc_diagnostic2 / HexNAc_diagnostic > BuiltInOxoniumThreshold)
            {
                if (glycanBox.Kind[2] == 0 )
                {
                    return false;
                }
            }

            if(NeuAc_diagnostic1 / HexNAc_diagnostic < BuiltInOxoniumThreshold && NeuAc_diagnostic2 / HexNAc_diagnostic < BuiltInOxoniumThreshold)
            {
                if (glycanBox.Kind[2] != 0)
                {
                    return false;
                }
            }

            //If a spectrum has 366.1395, remove glycans that do not have HexNAc(1)Hex(1) or more. Here use the total glycan of glycanBox to calculate. 
            else if (HexNAcPlusHex_diagnostic / HexNAc_diagnostic > BuiltInOxoniumThreshold)
            {
                if (glycanBox.Kind[0] < 1 && glycanBox.Kind[1] < 1)
                {
                    return false;
                }
            }

            //Other rules:
            //A spectrum needs to have 204.0867 to be considered as a glycopeptide.
            //Ratio of 138.055 to 144.0655 can seperate O/N glycan.
            // use some other oxonium ions to determine the glycan type.
            return CustomOxoniumFilter(oxoniumIonsintensities, glycanBox.Kind, customOxoniumThreshold);
        }

        /// <summary>
        /// Relative-intensity threshold the built-in NeuAc (274/292) and HexNAc(1)Hex(1) (366) rules use: the ion
        /// must clear this fraction of the HexNAc 138.055 diagnostic ion to count as observed. Fixed, not user-set.
        /// </summary>
        internal const double BuiltInOxoniumThreshold = 0.02;

        /// <summary>
        /// Default for the user-set threshold of the custom-monosaccharide diagnostic ions (MonosaccharidesCustom.tsv),
        /// the same 0.02 the built-in rules use.
        /// </summary>
        public const double DefaultCustomOxoniumThreshold = 0.02;

        /// <summary>
        /// A custom-oxonium threshold is a fraction of the 138.055 ion: finite and within [0, 1] (0% to 100%).
        /// </summary>
        public static bool IsValidCustomOxoniumThreshold(double threshold)
        {
            return threshold >= 0 && threshold <= 1;
        }

        /// <summary>
        /// Parses a custom-oxonium threshold typed by the user, e.g. "0.02". Accepts invariant-culture decimals only, so
        /// "2%", "0,02" and other symbols are rejected rather than misread.
        /// </summary>
        /// <param name="error"> Why the text was rejected, for showing to the user; null on success. </param>
        public static bool TryParseCustomOxoniumThreshold(string text, out double threshold, out string error)
        {
            if (!double.TryParse(text?.Trim(), System.Globalization.NumberStyles.AllowDecimalPoint | System.Globalization.NumberStyles.AllowLeadingSign,
                    System.Globalization.CultureInfo.InvariantCulture, out threshold)
                || !double.IsFinite(threshold)) // TryParse accepts "NaN" and "Infinity" whatever the NumberStyles
            {
                error = $"The custom oxonium ion threshold \"{text}\" is not a number. Enter a decimal fraction between 0 and 1, e.g. 0.02 for 2%.";
                return false;
            }
            if (threshold < 0)
            {
                error = $"The custom oxonium ion threshold cannot be negative ({text}). Enter a value between 0 and 1.";
                return false;
            }
            if (threshold > 1)
            {
                error = $"The custom oxonium ion threshold cannot be above 1 (100%) ({text}). Enter a fraction, e.g. 0.02 for 2%.";
                return false;
            }
            error = null;
            return true;
        }

        /// <summary>
        /// Presence test for an oxonium ion, on the same footing as the built-in rules: the ion counts
        /// as observed only when its intensity exceeds <paramref name="relativeIntensityThreshold"/>
        /// of the HexNAc 138.055 diagnostic ion. A bare "intensity &gt; 0" test would let a single noise
        /// peak at the ion's m/z reject every candidate lacking the linked monosaccharide, since
        /// ScanOxoniumIonFilter records an intensity for any envelope inside the product tolerance.
        /// A missing 138.055 reference is reported as "not observed" rather than dividing by zero, which
        /// diverges from the built-in comparisons -- they see +Infinity there and call the ion observed.
        /// Neither verdict is neutral under the strict rule, so callers applying it must not use this
        /// result when the reference is absent; <see cref="CustomOxoniumFilter"/> skips the custom branch
        /// in that case rather than letting either answer become a rejection.
        /// </summary>
        internal static bool CheckOxoniumPresence(double[] oxoniumIonsintensities, int index, double hexNAcReferenceIntensity,
            double relativeIntensityThreshold = DefaultCustomOxoniumThreshold)
        {
            if (hexNAcReferenceIntensity <= 0)
            {
                return false;
            }
            return oxoniumIonsintensities[index] / hexNAcReferenceIntensity > relativeIntensityThreshold;
        }

        /// <summary>
        /// Strict custom-oxonium rule: accept only when the ion's observed state matches the candidate's
        /// possession of the linked monosaccharide. A mismatch in either direction rejects.
        /// </summary>
        internal static bool ApplyStrictMonoFilter(bool hasSignal, bool hasMono)
        {
            return hasSignal == hasMono;
        }

        /// <summary>
        /// Strict custom-oxonium filter, for a glycan box (O and N+O search, via <see cref="DiagonsticFilter"/>) or a single
        /// N-glycan (N search). Reuses the per-monosaccharide diagnostic ions registered from MonosaccharidesCustom.tsv
        /// (column 4). Each custom ion was probed into oxoniumIonsintensities at the offset after the built-ins, in
        /// Glycan.CustomOxoniumIons order.
        /// </summary>
        /// <remarks>
        /// Strict semantics: a custom ion observed while its monosaccharide is absent from the candidate -- or its
        /// monosaccharide present while the ion is absent -- rejects the candidate. "Observed" is the same
        /// relative-intensity test the built-in rules use (above the customOxoniumThreshold fraction of the
        /// HexNAc 138.055 ion; user-set, default 0.02), not bare presence, so one noise peak at a custom ion's m/z cannot wipe out a scan. A
        /// spectrum with no 138.055 reference at all has no basis for either verdict and the strict rule is skipped.
        /// Custom ions that duplicate a built-in oxonium m/z are rejected at registration in
        /// Glycan.RegisterCustomMonosaccharide. Gated on HasCustomOxoniumIons so the default (no customs) path is unchanged.
        /// </remarks>
        /// <param name="oxoniumIonsintensities"> From <see cref="ScanOxoniumIonFilter"/>. </param>
        /// <param name="kind"> The candidate's summed composition: a glycan box's Kind, or one glycan's Kind. </param>
        /// <param name="customOxoniumThreshold"> Fraction of the 138.055 ion a custom ion must exceed to count as observed. </param>
        /// <returns> True when every custom ion's observed state matches the candidate's possession of its monosaccharide. </returns>
        public static bool CustomOxoniumFilter(double[] oxoniumIonsintensities, byte[] kind,
            double customOxoniumThreshold = DefaultCustomOxoniumThreshold)
        {
            if (!Glycan.HasCustomOxoniumIons)
            {
                return true;
            }

            var customOxoniumIons = Glycan.CustomOxoniumIons;
            int builtInCount = Glycan.AllOxoniumIons.Length;
            int requiredIntensitySlots = builtInCount + customOxoniumIons.Count;
            if (oxoniumIonsintensities.Length < requiredIntensitySlots)
            {
                // Not a data condition: the only producer of this array sizes it from the same
                // Glycan.AllOxoniumIonsIncludingCustoms this loop indexes into. Reading a missing
                // slot as "absent" would make the strict rule reject every candidate carrying a
                // custom monosaccharide, silently emptying the results, so fail loudly instead.
                throw new ArgumentException(
                    $"Oxonium intensity array has {oxoniumIonsintensities.Length} slots but {requiredIntensitySlots} are required " +
                    $"({builtInCount} built-in + {customOxoniumIons.Count} custom). It must be produced by " +
                    $"{nameof(ScanOxoniumIonFilter)} after the custom monosaccharides were registered.",
                    nameof(oxoniumIonsintensities));
            }
            // The relative-intensity test divides by the 138.055 HexNAc ion. With no 138.055 in the
            // spectrum there is no denominator and so no evidence either way, and under the strict
            // rule "no evidence" must mean "say nothing" rather than "not observed": hasSignal ==
            // hasMono makes an unobserved ion a rejection for every candidate that carries the
            // monosaccharide. Skipping is the neutral outcome. This is reachable, not theoretical --
            // 138.055 is a secondary fragment of 204.087 and is favoured at higher collision energy,
            // so a low-energy HCD spectrum with a strong 204 and no 138 is ordinary.
            double hexNAcReference = oxoniumIonsintensities[OxoniumIonReservedIndices.R138];
            bool hexNAcReferenceObserved = hexNAcReference > 0;

            for (int j = 0; j < customOxoniumIons.Count; j++)
            {
                int kindIndex = customOxoniumIons[j].KindIndex;
                if (kindIndex >= kind.Length)
                {
                    throw new ArgumentException(
                        $"Glycan Kind[] has {kind.Length} slots but custom monosaccharide index {kindIndex} was registered. " +
                        $"Kind[] must be sized to {nameof(Glycan)}.{nameof(Glycan.KindCapacity)}.",
                        nameof(kind));
                }

                if (!hexNAcReferenceObserved)
                {
                    continue;
                }

                bool hasSignal = CheckOxoniumPresence(oxoniumIonsintensities, builtInCount + j, hexNAcReference, customOxoniumThreshold);
                bool hasMono = kind[kindIndex] >= 1;
                if (!ApplyStrictMonoFilter(hasSignal, hasMono))
                {
                    return false;
                }
            }

            return true;
        }

        #endregion
    }
}
