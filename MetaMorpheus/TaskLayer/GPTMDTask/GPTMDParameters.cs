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
        /// other modification. A filter not named here, or named with no modifications, judges every modification.
        /// </summary>
        public Dictionary<string, List<(string, string)>> GptmdFilterModifications { get; set; } = new();

        /// <summary>
        /// GptmdFilters as the engine applies them, each limited to the modifications GptmdFilterModifications names for it.
        /// </summary>
        public List<IGptmdFilter> GetFiltersAsApplied() => GptmdFilters
            .Select(filter => GptmdFilterModifications.TryGetValue(IGptmdFilter.GetFilterTypeName(filter), out var modifications) && modifications.Count > 0
                ? new LimitedToModifications(filter, modifications)
                : filter)
            .ToList();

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
            private readonly HashSet<(string, string)> Modifications = modifications.ToHashSet();

            public bool Passes(IBioPolymerWithSetMods candidatePeptide, SpectralMatch psm, double newScore, double originalScore,
                List<MatchedFragmentIon> matchedIons, int peptideOneBasedModSite, int peptideLength, Modification modAttemptingToAdd) =>
                !Modifications.Contains((modAttemptingToAdd.ModificationType, modAttemptingToAdd.IdWithMotif))
                || filter.Passes(candidatePeptide, psm, newScore, originalScore, matchedIons, peptideOneBasedModSite, peptideLength, modAttemptingToAdd);
        }
    }
}