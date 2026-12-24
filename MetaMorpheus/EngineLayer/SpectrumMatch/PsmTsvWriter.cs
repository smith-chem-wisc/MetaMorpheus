using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;
using Chemistry;
using Omics;
using Omics.BioPolymer;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using Readers.ProForma;
using Transcriptomics.Digestion;

namespace EngineLayer
{
    public static class PsmTsvWriter
    {
        internal const double ToleranceForDoubleResolutionF5 = 1e-6;
        internal const double ToleranceForDoubleResolutionF2 = 1e-3;

        /// <summary>
        /// Resolve Methods()
        /// if all 'values' are the same this returns the one value otherwise you get a separated list of all values in their original order.
        /// for example:
        /// Notches 1,1,1,1 returns as 1
        /// Notches 1,0,1,0 returns as 1|0|1|0
        /// </summary>
        /// <summary>
        /// True when the sequence holds exactly one element, the usual case for a match (one hypothesis), which is then in
        /// <paramref name="only"/>. Otherwise false, with every element in <paramref name="list"/>, in order, as ToList()
        /// gives them. Each element is computed once either way, in the same order ToList() computes them.
        /// The Resolve methods answer one element directly with what their general case returns for it, without the list.
        /// </summary>
        private static bool IsSingle<T>(IEnumerable<T> enumerable, out T only, out List<T> list)
        {
            ArgumentNullException.ThrowIfNull(enumerable, "source"); // what ToList() throws
            using IEnumerator<T> e = enumerable.GetEnumerator();
            if (!e.MoveNext())
            {
                only = default;
                list = new List<T>();
                return false;
            }
            T first = e.Current;
            if (!e.MoveNext())
            {
                only = first;
                list = null;
                return true;
            }
            list = new List<T> { first, e.Current };
            while (e.MoveNext())
            {
                list.Add(e.Current);
            }
            only = default;
            return false;
        }

        internal static (string ResolvedString, ChemicalFormula ResolvedValue) Resolve(IEnumerable<IEnumerable<Modification>> enumerable)
        {
            bool single = IsSingle(enumerable, out var onlyMods, out var list);
            ChemicalFormula firstChemFormula = new ChemicalFormula();
            foreach (var firstMods in single ? onlyMods : list[0])
            {
                if (firstMods == null || firstMods.ChemicalFormula == null)
                {
                    return ("unknown", null);
                }
                firstChemFormula.Add(firstMods.ChemicalFormula);
            }

            // one element: the loop below would build the same formula again, find it equal, and return this
            if (single)
            {
                return (firstChemFormula.Formula, firstChemFormula);
            }

            bool equals = true;
            List<ChemicalFormula> formulas = new List<ChemicalFormula>();
            foreach (var anEnum in list)
            {
                ChemicalFormula fhere = new ChemicalFormula();
                foreach (var mod in anEnum)
                {
                    if (mod == null || mod.ChemicalFormula == null)
                    {
                        return ("unknown", null);
                    }
                    fhere.Add(mod.ChemicalFormula);
                }
                if (!firstChemFormula.Equals(fhere))
                {
                    equals = false;
                }
                formulas.Add(fhere);
            }
            if (!equals)
            {
                var returnString = GlobalVariables.CheckLengthOfOutput(string.Join("|", formulas.Select(b => b.Formula)));
                return (returnString, null);
            }
            else
            {
                return (firstChemFormula.Formula, firstChemFormula);
            }
        }

        internal static (string ResolvedString, Dictionary<string, int> ResolvedValue) Resolve(IEnumerable<Dictionary<int, Modification>> enumerable)
        {
            if (IsSingle(enumerable, out var onlyDict, out var list))
            {
                // what the general case returns for one dictionary: it is always equal to itself
                return (string.Join(" ", onlyDict.Values.Select(c => c.IdWithMotif).OrderBy(c => c)),
                    onlyDict.Values.OrderBy(b => b.IdWithMotif).GroupBy(b => b.IdWithMotif).ToDictionary(b => b.Key, b => b.Count()));
            }
            Dictionary<string, int> firstDict = list[0].Values.OrderBy(b => b.IdWithMotif).GroupBy(b => b.IdWithMotif).ToDictionary(b => b.Key, b => b.Count());

            bool equals = true;
            foreach (var dict in list)
            {
                Dictionary<string, int> okTest = dict.Values.OrderBy(b => b.IdWithMotif).GroupBy(b => b.IdWithMotif).ToDictionary(b => b.Key, b => b.Count());
                if (!firstDict.SequenceEqual(okTest))
                {
                    equals = false;
                    break;
                }
            }
            if (!equals)
            {
                var returnString = string.Join("|", list.Select(b => string.Join(" ", b.Values.Select(c => c.IdWithMotif).OrderBy(c => c))));
                returnString = GlobalVariables.CheckLengthOfOutput(returnString);
                return (returnString, null);
            }
            else
            {
                return (string.Join(" ", list[0].Values.Select(c => c.IdWithMotif).OrderBy(c => c)), firstDict);
            }
        }

        internal static (string ResolvedString, double? ResolvedValue) Resolve(IEnumerable<double> enumerable)
        {
            if (IsSingle(enumerable, out double only, out var list))
            {
                // the general case with min = max = average = the value; for -0.0, whose average is +0.0, both take the
                // integer branch and write "0"
                if (only - only < ToleranceForDoubleResolutionF5)
                {
                    if (!(Math.Abs(only - Math.Round(only)) < ToleranceForDoubleResolutionF2))
                        return (only.ToString("F5", CultureInfo.InvariantCulture), only);

                    int onlyInt = (int)Math.Round(only);
                    return (onlyInt.ToString(CultureInfo.InvariantCulture), onlyInt);
                }
                return (GlobalVariables.CheckLengthOfOutput(only.ToString("F5", CultureInfo.InvariantCulture)), null);
            }
            double min = list.Min();
            double max = list.Max();
            double avg = list.Average();

            // If all values are within tolerance, check if all are integers
            if (max - min < ToleranceForDoubleResolutionF5)
            {
                bool allInts = list.All(x => Math.Abs(x - Math.Round(x)) < ToleranceForDoubleResolutionF2);
                if (!allInts)
                    return (avg.ToString("F5", CultureInfo.InvariantCulture), avg);

                int intVal = (int)Math.Round(avg);
                return (intVal.ToString(CultureInfo.InvariantCulture), intVal);
            }

            var returnString = GlobalVariables.CheckLengthOfOutput(string.Join("|", list.Select(b => b.ToString("F5", CultureInfo.InvariantCulture))));
            return (returnString, null);
        }

        internal static (string ResolvedString, int? ResolvedValue) Resolve(IEnumerable<int> enumerable)
        {
            if (IsSingle(enumerable, out int only, out var list))
            {
                return (only.ToString(CultureInfo.InvariantCulture), only);
            }
            var first = list[0];
            if (list.All(b => first.Equals(b)))
            {
                return (first.ToString(CultureInfo.InvariantCulture), first);
            }
            else
            {
                var returnString = GlobalVariables.CheckLengthOfOutput(string.Join("|", list.Select(b => b.ToString(CultureInfo.InvariantCulture))));
                return (returnString, null);
            }
        }

        internal static (string ResolvedString, string ResolvedValue) Resolve(IEnumerable<string> enumerable)
        {
            if (IsSingle(enumerable, out string only, out var list))
            {
                return (only, only); // also for a single null: all null, so the first non-null, null
            }
            string first = list.FirstOrDefault(b => b != null);
            // Only first if list is either all null or all equal to the first
            if (list.All(b => b == null) || list.All(b => first.Equals(b)))
            {
                return (first, first);
            }
            else
            {
                var returnString = GlobalVariables.CheckLengthOfOutput(string.Join("|", list));
                return (returnString, null);
            }
        }

        internal static (string ResolvedString, string ResolvedValue) Resolve(IEnumerable<string> enumerable, string ambiguousIfNull)
        {
            if (IsSingle(enumerable, out string only, out var list))
            {
                return (only, only);
            }
            string first = list.FirstOrDefault(b => b != null);
            // Only first if list is either all null or all equal to the first
            if (list.All(b => b == null) || list.All(b => first.Equals(b)))
            {
                return (first, first);
            }
            // use only distinct names if all of the base sequences are the same
            else if (ambiguousIfNull != null)
            {
                var returnString = GlobalVariables.CheckLengthOfOutput(string.Join("|", list.Distinct()));
                return (returnString, null);
            }
            else
            {
                var returnString = GlobalVariables.CheckLengthOfOutput(string.Join("|", list));
                return (returnString, null);
            }
        }

        internal static void AddBasicMatchData(Dictionary<string, string> s, SpectralMatch psm, bool includeOneOverK0Column = false, bool includeCollisionalEnergyColumn = false)
        {
            s[SpectrumMatchFromTsvHeader.FileName] = psm == null ? " " : Path.GetFileNameWithoutExtension(psm.FullFilePath);
            s[SpectrumMatchFromTsvHeader.Ms2ScanNumber] = psm == null ? " " : psm.ScanNumber.ToString(CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.Ms2ScanRetentionTime] = psm == null ? " " : psm.ScanRetentionTime.ToString("F5", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.NumExperimentalPeaks] = psm == null ? " " : psm.ScanExperimentalPeaks.ToString("F5", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.TotalIonCurrent] = psm == null ? " " : psm.TotalIonCurrent.ToString("F5", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.PrecursorScanNum] = psm == null ? " " : psm.PrecursorScanNumber.HasValue ? psm.PrecursorScanNumber.Value.ToString(CultureInfo.InvariantCulture) : "unknown";
            s[SpectrumMatchFromTsvHeader.PrecursorCharge] = psm == null ? " " : psm.ScanPrecursorCharge.ToString("F5", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.PrecursorIntensity] = psm == null ? " " : psm.PrecursorScanIntensity.ToString("F5", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.PrecursorMz] = psm == null ? " " : psm.ScanPrecursorMonoisotopicPeakMz.ToString("F5", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.PrecursorMass] = psm == null ? " " : psm.ScanPrecursorMass.ToString("F5", CultureInfo.InvariantCulture);
            if ( includeOneOverK0Column) // This information is only written if one or more spectra have a K0 value, otherwise it is not included in the output
                s[SpectrumMatchFromTsvHeader.OneOverK0] = psm == null ? " " : psm.ScanOneOverK0.HasValue ? psm.ScanOneOverK0.Value.ToString("F5", CultureInfo.InvariantCulture) : "N/A";
            if (includeCollisionalEnergyColumn) // This information is only written if one or more spectra have collisional energy, otherwise it is not included in the output
                s[SpectrumMatchFromTsvHeader.CollisionEnergy] = psm == null ? " " : psm.CollisionalEnergy.HasValue ? psm.CollisionalEnergy.Value.ToString("F2", CultureInfo.InvariantCulture) : "N/A";
            s[SpectrumMatchFromTsvHeader.Score] = psm == null ? " " : psm.Score.ToString("F3", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.DeltaScore] = psm == null ? " " : psm.DeltaScore.ToString("F3", CultureInfo.InvariantCulture);
            s[SpectrumMatchFromTsvHeader.Notch] = psm == null ? " " : Resolve(psm.BestMatchingBioPolymersWithSetMods.Select(p => p.Notch / MassDiffAcceptor.NotchScalar)).ResolvedString;
        }

        internal static void AddPeptideSequenceData(Dictionary<string, string> s, SpectralMatch sm, IReadOnlyDictionary<string, int> ModsToWritePruned, bool includeMostAbundantColumn = false)
        {
            bool pepWithModsIsNull = sm == null || sm.BestMatchingBioPolymersWithSetMods == null || !sm.BestMatchingBioPolymersWithSetMods.Any();

            List<IBioPolymerWithSetMods> pepsWithMods = pepWithModsIsNull ? null : sm.BestMatchingBioPolymersWithSetMods.Select(p => p.SpecificBioPolymer).ToList();

            s[SpectrumMatchFromTsvHeader.BaseSequence] = pepWithModsIsNull ? " " : sm.BaseSequence ?? Resolve(pepWithModsIsNull ? null : pepsWithMods.Select(b => b.BaseSequence)).ResolvedString;
            s[SpectrumMatchFromTsvHeader.FullSequence] = pepWithModsIsNull ? " " : sm.FullSequence != null ? sm.FullSequence : Resolve(pepWithModsIsNull ? null : pepsWithMods.Select(b => b.FullSequence)).ResolvedString;
            // ProForma 2.0 string, top-down only, immediately after Full Sequence. Gated on the run's
            // analyte type so the header (sm == null) and the data rows include/exclude the column together.
            if (GlobalVariables.AnalyteType == AnalyteType.Proteoform)
                s[SpectrumMatchFromTsvHeader.ProForma] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.ToProFormaString())).ResolvedString;
            s[SpectrumMatchFromTsvHeader.EssentialSequence] = pepWithModsIsNull ? " " : sm.EssentialSequence != null ? sm.EssentialSequence : Resolve(pepWithModsIsNull ? null : pepsWithMods.Select(b => b.EssentialSequence(ModsToWritePruned))).ResolvedString;
            // 5'- and 3'-termini are oligo-only columns
            if (GlobalVariables.AnalyteType == AnalyteType.Oligo)
            {
                s[SpectrumMatchFromTsvHeader.FivePrimeTerminus] = pepWithModsIsNull ? " " :
                    Resolve(pepsWithMods.Select(b => (b as OligoWithSetMods)?.FivePrimeTerminus?.ThisChemicalFormula?.Formula)).ResolvedString;
                s[SpectrumMatchFromTsvHeader.ThreePrimeTerminus] = pepWithModsIsNull ? " " :
                    Resolve(pepsWithMods.Select(b => (b as OligoWithSetMods)?.ThreePrimeTerminus?.ThisChemicalFormula?.Formula)).ResolvedString;
            }
            // Distinct genes, as before: the classifier counts '|'-separated genes
            string classifierGeneString = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(GeneString), sm.FullSequence).ResolvedString;
            s[SpectrumMatchFromTsvHeader.AmbiguityLevel] = ProteoformLevelClassifier.ClassifyPrSM(s[SpectrumMatchFromTsvHeader.FullSequence], classifierGeneString);
            s[SpectrumMatchFromTsvHeader.SpectrumMatchCount] = pepWithModsIsNull ? " " : sm.PsmCount.ToString();
            s[SpectrumMatchFromTsvHeader.Mods] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.AllModsOneIsNterminus)).ResolvedString;
            s[SpectrumMatchFromTsvHeader.ModsChemicalFormulas] = pepWithModsIsNull ? " " :
                Resolve(pepsWithMods.Select(p => p.AllModsOneIsNterminus.Select(v => v.Value))).ResolvedString;
            s[SpectrumMatchFromTsvHeader.ModsCombinedChemicalFormula] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.AllModsOneIsNterminus.Select(c => c.Value as Modification))).ResolvedString;
            s[SpectrumMatchFromTsvHeader.NumVariableMods] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.NumVariableMods)).ResolvedString;
            s[SpectrumMatchFromTsvHeader.MissedCleavages] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.MissedCleavages.ToString(CultureInfo.InvariantCulture))).ResolvedString;
            s[SpectrumMatchFromTsvHeader.MonoisotopicMass] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.MonoisotopicMass)).ResolvedString;
            s[SpectrumMatchFromTsvHeader.MassDiffDa] = pepWithModsIsNull ? " " : Resolve(sm.PrecursorMassErrorDa).ResolvedString;
            s[SpectrumMatchFromTsvHeader.MassDiffPpm] = pepWithModsIsNull ? " " : Resolve(sm.PrecursorMassErrorPpm).ResolvedString;
            if (includeMostAbundantColumn)
            {
                // The observed apex mass itself (0 when no envelope was resolved), a precursor observation that
                // does not depend on the peptide hypothesis — reported alongside the error so the reader sees both
                // the value the search matched on and its ppm deviation from the candidate's theoretical apex.
                s[SpectrumMatchFromTsvHeader.PrecursorMostAbundantMass] = sm == null ? " " : sm.ScanPrecursorMostAbundantMass.ToString("F5", CultureInfo.InvariantCulture);
                s[SpectrumMatchFromTsvHeader.MostAbundantMassDiffPpm] = pepWithModsIsNull || sm.MostAbundantMassErrorPpm == null ? " " : Resolve(sm.MostAbundantMassErrorPpm).ResolvedString;
            }
            var protein = pepWithModsIsNull ? (Accession: " ", Residues: " ", Name: " ", Gene: " ", Organism: " ") : ResolveProteinColumns(sm, pepsWithMods);
            s[SpectrumMatchFromTsvHeader.Accession] = protein.Accession;
            s[SpectrumMatchFromTsvHeader.Name] = protein.Name;
            s[SpectrumMatchFromTsvHeader.GeneName] = protein.Gene;
            s[SpectrumMatchFromTsvHeader.OrganismName] = protein.Organism;

            if (sm is PeptideSpectralMatch psm || sm is null && GlobalVariables.AnalyteType != AnalyteType.Oligo)
            {
                s[SpectrumMatchFromTsvHeader.IdentifiedSequenceVariations] = pepWithModsIsNull ? " " :
               Resolve(pepsWithMods.Select(p => p as PeptideWithSetModifications)
                   .Select(b => string.Join(", ", b.Protein.AppliedSequenceVariations
                   .Where(av => b.IntersectsAndIdentifiesVariation(av).identifies)
                   .Select(av => b.SequenceVariantString(av, b.IntersectsAndIdentifiesVariation(av).intersects))))).ResolvedString;
                s[SpectrumMatchFromTsvHeader.SpliceSites] = pepWithModsIsNull ? " " :
                    Resolve(pepsWithMods.Select(p => p as PeptideWithSetModifications)
                        .Select(b => string.Join(", ", b.Protein.SpliceSites
                        .Where(d => Includes(b, d))
                        .Select(d => $"{d.OneBasedBeginPosition.ToString()}-{d.OneBasedEndPosition.ToString()}")))).ResolvedString;
            }

            s[SpectrumMatchFromTsvHeader.Contaminant] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.Parent.IsContaminant ? "Y" : "N")).ResolvedString;
            s[SpectrumMatchFromTsvHeader.Decoy] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.Parent.IsDecoy ? "Y" : "N")).ResolvedString;
            s[SpectrumMatchFromTsvHeader.Description] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.Description)).ResolvedString;
            s[SpectrumMatchFromTsvHeader.StartAndEndResiduesInFullSequence] = protein.Residues;
            s[SpectrumMatchFromTsvHeader.PreviousResidue] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.PreviousResidue.ToString())).ResolvedString;
            s[SpectrumMatchFromTsvHeader.NextResidue] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => b.NextResidue.ToString())).ResolvedString;

            string theoreticalsSearched = " ";
            s[SpectrumMatchFromTsvHeader.TheoreticalsSearched] = theoreticalsSearched;
            s[SpectrumMatchFromTsvHeader.DecoyContaminantTarget] = pepWithModsIsNull ? " " : Resolve(pepsWithMods.Select(b => DecoyContaminantTargetLabel.For(b.Parent))).ResolvedString;
        }

        private static string GeneString(IBioPolymerWithSetMods b) =>
            string.Join(", ", b.Parent.GeneNames.Select(d => $"{d.Item1}:{d.Item2}"));

        /// <summary>
        /// Accession, Start and End Residues, Name, Gene and Organism, written from one entry list so that readers
        /// pairing them by position (mzLib SpectrumMatchFromTsv) attribute each value to its own protein.
        /// </summary>
        internal static (string Accession, string Residues, string Name, string Gene, string Organism) ResolveProteinColumns(
            SpectralMatch sm, List<IBioPolymerWithSetMods> pepsWithMods)
        {
            static string Range(IBioPolymerWithSetMods b) =>
                $"[{b.OneBasedStartResidue.ToString(CultureInfo.InvariantCulture)} to {b.OneBasedEndResidue.ToString(CultureInfo.InvariantCulture)}]";

            if (sm.FullSequence != null && sm.Accession == null)
            {
                // One entry per (accession, range) when ranges differ, else per accession
                var entries = pepsWithMods.DistinctBy(b => (b.Parent.Accession, Range(b))).ToList();
                bool rangesDiffer = entries.Select(Range).Distinct().Count() > 1;
                if (!rangesDiffer)
                    entries = pepsWithMods.DistinctBy(b => b.Parent.Accession).ToList();

                // A single value when all entries agree (mzLib falls back to the first), otherwise one per entry
                static string PerEntry(List<IBioPolymerWithSetMods> entries, Func<IBioPolymerWithSetMods, string> value)
                {
                    var values = entries.Select(value).ToList();
                    return values.All(v => v == values[0]) ? values[0] : GlobalVariables.CheckLengthOfOutput(string.Join("|", values));
                }

                return (GlobalVariables.CheckLengthOfOutput(string.Join("|", entries.Select(b => b.Parent.Accession))),
                    rangesDiffer ? GlobalVariables.CheckLengthOfOutput(string.Join("|", entries.Select(Range))) : Range(entries[0]),
                    PerEntry(entries, b => b.Parent.FullName),
                    PerEntry(entries, GeneString),
                    PerEntry(entries, b => b.Parent.Organism)?.Trim() ?? " ");
            }

            return (sm.Accession ?? Resolve(pepsWithMods.Select(b => b.Parent.Accession), sm.FullSequence).ResolvedString,
                Resolve(pepsWithMods.Select(Range), sm.FullSequence).ResolvedString,
                Resolve(pepsWithMods.Select(b => b.Parent.FullName), sm.FullSequence).ResolvedString,
                Resolve(pepsWithMods.Select(GeneString), sm.FullSequence).ResolvedString,
                Resolve(pepsWithMods.Select(b => b.Parent.Organism)).ResolvedString?.Trim() ?? " ");
        }

        /// <summary>
        /// Determines whether a peptide includes a splice site
        /// </summary>
        /// <param name="pep"></param>
        /// <param name="site"></param>
        /// <returns></returns>
        private static bool Includes(PeptideWithSetModifications pep, SpliceSite site)
        {
            return pep.OneBasedStartResidue <= site.OneBasedBeginPosition && pep.OneBasedEndResidue >= site.OneBasedEndPosition;
        }

        internal static void AddMatchedIonsData(Dictionary<string, string> s, List<MatchedFragmentIon> matchedIons)
        {
            if (matchedIons == null)
            {
                s[SpectrumMatchFromTsvHeader.MatchedIonSeries] = " ";
                s[SpectrumMatchFromTsvHeader.MatchedIonMzRatios] = " ";
                s[SpectrumMatchFromTsvHeader.MatchedIonMassDiffDa] = " ";
                s[SpectrumMatchFromTsvHeader.MatchedIonMassDiffPpm] = " ";
                s[SpectrumMatchFromTsvHeader.MatchedIonIntensities] = " ";
                s[SpectrumMatchFromTsvHeader.MatchedIonCounts] = " ";
                return;
            }

            // Sized for the ions up front, so a long row (top-down PSMs carry hundreds of ions) is built in one buffer
            // instead of a chain of growing chunks
            StringBuilder seriesStringBuilder = new StringBuilder(16 + matchedIons.Count * 12);
            StringBuilder mzStringBuilder = new StringBuilder(16 + matchedIons.Count * 28);
            StringBuilder fragmentDaErrorStringBuilder = new StringBuilder(16 + matchedIons.Count * 24);
            StringBuilder fragmentPpmErrorStringBuilder = new StringBuilder(16 + matchedIons.Count * 20);
            StringBuilder fragmentIntensityStringBuilder = new StringBuilder(16 + matchedIons.Count * 24);

            // using ", " instead of "," improves human readability
            const string delimiter = ", ";

            var matchedIonsGroupedByProductType = matchedIons.GroupBy(x => new { x.NeutralTheoreticalProduct.ProductType, x.NeutralTheoreticalProduct.SecondaryProductType }).ToList();

            foreach (var productType in matchedIonsGroupedByProductType)
            {
                var products = productType.OrderBy(p => p.NeutralTheoreticalProduct.FragmentNumber)
                    .ToList();

                seriesStringBuilder.Append('[');
                mzStringBuilder.Append('[');
                fragmentDaErrorStringBuilder.Append('[');
                fragmentPpmErrorStringBuilder.Append('[');
                fragmentIntensityStringBuilder.Append('[');

                for (int i = 0; i < products.Count; i++)
                {
                    MatchedFragmentIon ion = products[i];

                    double massError = ion.Mz.ToMass(ion.Charge) - ion.NeutralTheoreticalProduct.NeutralMass;
                    double ppmMassError = massError / ion.NeutralTheoreticalProduct.NeutralMass * 1e6;

                    string ionLabel = ion.Annotation;

                    // Each value is formatted straight into its builder, with the current culture exactly as
                    // ToString("F5") would, instead of through a formatted string and a concatenated one per value

                    // append ion label
                    seriesStringBuilder.Append(ionLabel);

                    // append experimental m/z
                    mzStringBuilder.Append($"{ionLabel}:{ion.Mz:F5}");

                    // append absolute mass error
                    fragmentDaErrorStringBuilder.Append($"{ionLabel}:{massError:F5}");

                    // append ppm mass error
                    fragmentPpmErrorStringBuilder.Append($"{ionLabel}:{ppmMassError:F2}");

                    // append fragment ion intensity
                    fragmentIntensityStringBuilder.Append($"{ionLabel}:{ion.Intensity:F0}");

                    // append delimiter ", "
                    if (i < products.Count - 1)
                    {
                        seriesStringBuilder.Append(delimiter);
                        mzStringBuilder.Append(delimiter);
                        fragmentDaErrorStringBuilder.Append(delimiter);
                        fragmentPpmErrorStringBuilder.Append(delimiter);
                        fragmentIntensityStringBuilder.Append(delimiter);
                    }
                }

                // append product type delimiter
                seriesStringBuilder.Append("];");
                mzStringBuilder.Append("];");
                fragmentDaErrorStringBuilder.Append("];");
                fragmentPpmErrorStringBuilder.Append("];");
                fragmentIntensityStringBuilder.Append("];");
            }

            // save ion series strings to output dictionary
            s[SpectrumMatchFromTsvHeader.MatchedIonSeries] = ToStringTrimmingSemicolons(seriesStringBuilder);
            s[SpectrumMatchFromTsvHeader.MatchedIonMzRatios] = ToStringTrimmingSemicolons(mzStringBuilder);
            s[SpectrumMatchFromTsvHeader.MatchedIonMassDiffDa] = ToStringTrimmingSemicolons(fragmentDaErrorStringBuilder);
            s[SpectrumMatchFromTsvHeader.MatchedIonMassDiffPpm] = ToStringTrimmingSemicolons(fragmentPpmErrorStringBuilder);
            s[SpectrumMatchFromTsvHeader.MatchedIonIntensities] = ToStringTrimmingSemicolons(fragmentIntensityStringBuilder);

            // number of matched ions
            s[SpectrumMatchFromTsvHeader.MatchedIonCounts] = matchedIons.Count.ToString();
        }

        /// <summary>
        /// The builder's text without its trailing semicolons: what ToString().TrimEnd(';') returns, without building the
        /// untrimmed string first.
        /// </summary>
        private static string ToStringTrimmingSemicolons(StringBuilder builder)
        {
            int length = builder.Length;
            while (length > 0 && builder[length - 1] == ';')
            {
                length--;
            }
            return builder.ToString(0, length);
        }

        /// <summary>
        /// The notch FDR columns of a match (cumulative target, cumulative decoy and q-value at its notch), as every match writer reports
        /// them. A match whose tied hypotheses sit at different notches, never resolved by disambiguation, has no single notch value
        /// (QValueNotch above 1), so it reports its best surviving hypothesis's; " " when no hypothesis has one.
        /// </summary>
        internal static (string CumulativeTargetNotch, string CumulativeDecoyNotch, string QValueNotch) NotchFdrColumns(SpectralMatch peptide, FdrAnalysis.FdrInfo fdrInfo, bool writePeptideLevelFdr)
        {
            // ambiguous notch, has never been resolved by our disambiguation, so take the best of the notches for the fdr columns.
            if (peptide.Notch == null && fdrInfo.QValueNotch > 1)
            {
                var min = peptide.BestMatchingBioPolymersWithSetMods.MinBy(b => writePeptideLevelFdr ? b.PeptideQValueNotch : b.QValueNotch);

                if (min != null && (writePeptideLevelFdr ? min.PeptideQValueNotch : min.QValueNotch).HasValue)
                {
                    return ((writePeptideLevelFdr ? min.PeptideCumulativeTargetNotch : min.CumulativeTargetNotch)!.Value.ToString("F6", CultureInfo.InvariantCulture),
                            (writePeptideLevelFdr ? min.PeptideCumulativeDecoyNotch : min.CumulativeDecoyNotch)!.Value.ToString("F6", CultureInfo.InvariantCulture),
                            (writePeptideLevelFdr ? min.PeptideQValueNotch : min.QValueNotch)!.Value.ToString("F6", CultureInfo.InvariantCulture));
                }
                return (" ", " ", " ");
            }

            return (fdrInfo.CumulativeTargetNotch.ToString("F6", CultureInfo.InvariantCulture),
                    fdrInfo.CumulativeDecoyNotch.ToString("F6", CultureInfo.InvariantCulture),
                    fdrInfo.QValueNotch.ToString("F6", CultureInfo.InvariantCulture));
        }

        internal static void AddMatchScoreData(Dictionary<string, string> s, SpectralMatch peptide, bool writePeptideLevelFdr = false)
        {
            string spectralAngle = peptide == null ? " " : peptide.SpectralAngle.ToString("F4");
            string localizedScores = " ";
            string improvementPossible = " ";
            if (peptide != null && peptide.LocalizedScores != null)
            {
                localizedScores = GlobalVariables.CheckLengthOfOutput("[" + string.Join(",", peptide.LocalizedScores.Select(b => b.ToString("F3", CultureInfo.InvariantCulture))) + "]");
                improvementPossible = (peptide.LocalizedScores.Max() - peptide.Score).ToString("F3", CultureInfo.InvariantCulture);
            }
            s[SpectrumMatchFromTsvHeader.SpectralAngle] = spectralAngle;
            s[SpectrumMatchFromTsvHeader.LocalizedScores] = localizedScores;
            s[SpectrumMatchFromTsvHeader.ImprovementPossible] = improvementPossible;

            string cumulativeTarget = " ";
            string cumulativeDecoy = " ";
            string qValue = " ";
            string cumulativeTargetNotch = " ";
            string cumulativeDecoyNotch = " ";
            string qValueNotch = " ";
            string PEP = " ";
            string PEP_Qvalue = " ";

            var fdrInfo = peptide?.GetFdrInfo(writePeptideLevelFdr) ?? null;
            if (peptide != null && fdrInfo != null)
            {
                cumulativeTarget = fdrInfo.CumulativeTarget.ToString(CultureInfo.InvariantCulture);
                cumulativeDecoy = fdrInfo.CumulativeDecoy.ToString(CultureInfo.InvariantCulture);
                qValue = fdrInfo.QValue.ToString("F6", CultureInfo.InvariantCulture);
                // The estimated PEP where there is one; the classifier's value otherwise (PEP not trained, or no decoys).
                PEP = (fdrInfo.EstimatedPep ?? fdrInfo.PEP).ToString();
                PEP_Qvalue = fdrInfo.PEP_QValue.ToString();

                (cumulativeTargetNotch, cumulativeDecoyNotch, qValueNotch) = NotchFdrColumns(peptide, fdrInfo, writePeptideLevelFdr);
            }

            s[SpectrumMatchFromTsvHeader.CumulativeTarget] = cumulativeTarget;
            s[SpectrumMatchFromTsvHeader.CumulativeDecoy] = cumulativeDecoy;
            s[SpectrumMatchFromTsvHeader.QValue] = qValue;
            s[SpectrumMatchFromTsvHeader.CumulativeTargetNotch] = cumulativeTargetNotch;
            s[SpectrumMatchFromTsvHeader.CumulativeDecoyNotch] = cumulativeDecoyNotch;
            s[SpectrumMatchFromTsvHeader.QValueNotch] = qValueNotch;
            s[SpectrumMatchFromTsvHeader.PEP] = PEP;
            s[SpectrumMatchFromTsvHeader.PEP_QValue] = PEP_Qvalue;
        }
    }
}
