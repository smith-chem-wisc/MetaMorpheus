using System;
using System.Collections.Generic;
using System.Linq;
using EngineLayer.Gptmd;
using Omics;
using Omics.Fragmentation;
using Omics.Modifications;

namespace EngineLayer
{
    public class GptmdParameters
    {
        /// <summary>
        /// The default modifications for a G-PTM-D search can be altered here by adding to b.Modification.Type.Equals("  NAME OF MODS TO ADD TO DEFAULT ")
        /// </summary>
        public GptmdParameters()
        {
            GptmdFilters = new();
            ListOfModsGptmd = GlobalVariables.AllModsKnown.Where(b =>
                b.ModificationType.Equals("Common Artifact")
                || b.ModificationType.Equals("Common Biological")
                || b.ModificationType.Equals("Metal") 
                //|| b.ModificationType.Equals("Less Common")
            ).Select(b => (b.ModificationType, b.IdWithMotif)).ToList();
        }

        public List<(string, string)> ListOfModsGptmd { get; set; }
        public List<IGptmdFilter> GptmdFilters { get; set; } 

        /// <summary>
        /// Limits a filter to some modifications: the key is the filter's type name, as GptmdFilters writes it, and the
        /// value names the modifications as ListOfModsGptmd does (type, IdWithMotif). A limited filter passes every
        /// other modification, except one that would be written in place of a better-scoring one the filter rejected.
        /// A filter not named here, or named with no modifications, judges every modification.
        /// Names are compared ignoring case; GetFilterLimitWarnings says which names change nothing.
        /// </summary>
        public Dictionary<string, List<(string, string)>> GptmdFilterModifications { get; set; } = new();

        /// <summary>
        /// GptmdFilters as the engine applies them, each limited to the modifications GptmdFilterModifications names for it.
        /// </summary>
        public List<IGptmdFilter> GetFiltersAsApplied() => GptmdFilters
            .Select(filter => LimitOf(IGptmdFilter.GetFilterTypeName(filter)) is { Count: > 0 } modifications
                ? new LimitedToModifications(filter, modifications)
                : filter)
            .ToList();

        /// <summary>
        /// What in GptmdFilterModifications changes nothing, one sentence each: a limit on a filter this task does not turn on,
        /// and a named modification that none of the modifications tried has. Either one is a typo the run would otherwise
        /// pass over in silence, and a mistyped modification leaves its filter judging nothing, as if it were off.
        /// With AddAlternativeSitesForDatabaseMods, the database's own name for a modification tried (UniProt's
        /// 4-hydroxyproline on P for Hydroxylation on P) is judged too, so it is not reported.
        /// </summary>
        public List<string> GetFilterLimitWarnings(IEnumerable<Modification> modificationsTried)
        {
            var modsTried = modificationsTried.ToList();
            var tried = modsTried.Select(mod => ModificationKey(mod.ModificationType, mod.IdWithMotif)).ToHashSet(StringComparer.OrdinalIgnoreCase);
            if (AddAlternativeSitesForDatabaseMods)
            {
                tried.UnionWith(GlobalVariables.AllModsKnown.Concat(GlobalVariables.AllRnaModsKnown)
                    .Where(known => modsTried.Any(mod => GptmdEngine.IsSameChemistry(mod, known)))
                    .Select(known => ModificationKey(known.ModificationType, known.IdWithMotif)));
            }
            var turnedOn = GptmdFilters.Select(IGptmdFilter.GetFilterTypeName).ToList();
            var warnings = new List<string>();
            foreach (var (filterName, modifications) in GptmdFilterModifications.Where(limit => limit.Value.Count > 0))
            {
                if (!turnedOn.Contains(filterName, StringComparer.OrdinalIgnoreCase))
                {
                    warnings.Add($"The GPTMD filter limit for {filterName} changes nothing: this task does not turn that filter on. " +
                        $"Filters turned on: {(turnedOn.Count > 0 ? string.Join(", ", turnedOn) : "none")}.");
                    continue;
                }
                warnings.AddRange(modifications.Where(mod => !tried.Contains(ModificationKey(mod.Item1, mod.Item2))).Select(mod =>
                    $"The GPTMD filter limit for {filterName} names {mod.Item2} ({mod.Item1}), which is not among the modifications this task tries, " +
                    "so the filter judges nothing by that name. Names must match the task's GPTMD modifications (case is ignored)."));
            }
            return warnings;
        }

        // the modifications named for a filter, whatever the case of its name
        private List<(string, string)> LimitOf(string filterName) => GptmdFilterModifications
            .Where(limit => string.Equals(limit.Key, filterName, StringComparison.OrdinalIgnoreCase))
            .SelectMany(limit => limit.Value)
            .ToList();

        // a tab cannot be in either name: the task file separates them with tabs
        private static string ModificationKey(string type, string idWithMotif) => type + "\t" + idWithMotif;

        public bool WriteDecoys { get; set; } = true;

        /// <summary>
        /// Also try each modification the database put on an identified peptide (a UniProt phosphosite, say) at the
        /// peptide's other residues, and add the sites that score at least as well: on the same amino acid, a tie is
        /// enough; on another, the spectrum must prefer it. The database's own site is kept. Off by default, and
        /// off for any task file that does not name it. On a phospho-enriched set (PXD026608, 12 rat heart files) it
        /// added 1.6% more sites and 0.06% to the database's size.
        /// </summary>
        public bool AddAlternativeSitesForDatabaseMods { get; set; }

        private sealed class LimitedToModifications(IGptmdFilter filter, List<(string, string)> modifications) : IGptmdFilter
        {
            private readonly HashSet<string> Modifications = modifications.Select(mod => ModificationKey(mod.Item1, mod.Item2)).ToHashSet(StringComparer.OrdinalIgnoreCase);

            public bool Judges(Modification modification) => Modifications.Contains(ModificationKey(modification.ModificationType, modification.IdWithMotif));

            public bool Passes(IBioPolymerWithSetMods candidatePeptide, SpectralMatch psm, double newScore, double originalScore,
                List<MatchedFragmentIon> matchedIons, int peptideOneBasedModSite, int peptideLength, Modification modAttemptingToAdd) =>
                !Judges(modAttemptingToAdd)
                || filter.Passes(candidatePeptide, psm, newScore, originalScore, matchedIons, peptideOneBasedModSite, peptideLength, modAttemptingToAdd);
        }
    }
}
