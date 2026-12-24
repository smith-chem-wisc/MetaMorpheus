using Chemistry;
using EngineLayer.NonSpecificEnzymeSearch;
using NUnit.Framework;
using Omics.Digestion;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;
using System.Linq;

namespace Test
{
    [TestFixture]
    public static class NonSpecificTerminalModMotifTests
    {
        private static Modification CTerminalMod(string id, string motif)
        {
            ModificationMotif.TryGetMotif(motif, out var target);
            return new Modification(_originalId: id, _modificationType: "Test", _target: target,
                _locationRestriction: "Peptide C-terminal.", _chemicalFormula: ChemicalFormula.ParseFormula("O1"));
        }

        [Test]
        public static void OnlySingleResidueMotifsArePlacedInsideASingleNPeptide()
        {
            var residue = CTerminalMod("ResidueMod", "K");
            var any = CTerminalMod("AnyResidueMod", "X");
            var context = CTerminalMod("ContextMod", "Nxs");
            var mods = new List<Modification> { residue, any, context };

            var digestionParams = new DigestionParams("singleN", minPeptideLength: 1, fragmentationTerminus: FragmentationTerminus.N);
            var protein = new Protein("PEPKNASPEPK", "P1");
            var peptide = new PeptideWithSetModifications(protein, digestionParams, 1, protein.Length, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            var placed = NonSpecificEnzymeSearchEngine.GetTerminalModPositions(peptide, digestionParams, mods)
                .SelectMany(p => p.Value).Distinct().ToList();
            Assert.That(placed, Is.EquivalentTo(new[] { residue }));

            var flagged = NonSpecificEnzymeSearchEngine.GetVariableTerminalModsWithUnmatchableMotif(FragmentationTerminus.N, mods);
            Assert.That(flagged, Is.EquivalentTo(new[] { any, context }));
        }
    }
}
