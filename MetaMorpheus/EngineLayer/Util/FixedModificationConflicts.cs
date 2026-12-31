using Omics.Modifications;
using System;
using System.Collections.Generic;
using System.Linq;

namespace EngineLayer
{
    /// <summary>
    /// Finds fixed modifications that compete for the same place. Digestion gives each residue and each terminus one
    /// fixed modification, so when two fit, one of them is silently left out.
    /// </summary>
    public static class FixedModificationConflicts
    {
        /// <summary>
        /// One message for each fixed modification that loses its place to another; empty when all of them can be applied.
        /// </summary>
        /// <param name="fixedModifications">In the order they are given to digestion, which uses the last one that fits a residue or a terminus.</param>
        /// <remarks>
        /// A protein terminus and a peptide terminus are not compared: digestion prefers the protein's on purpose.
        /// Modifications of equal mass are not reported, because the search is the same whichever is used.
        /// </remarks>
        public static List<string> Describe(IEnumerable<Modification> fixedModifications)
        {
            var mods = fixedModifications.ToList();
            var messages = new List<string>();
            for (int i = 0; i < mods.Count; i++)
            {
                Modification mod = mods[i];
                var rivals = mods.Skip(i + 1).Where(m => HaveTheSameKindOfPlace(m, mod)).ToList();
                for (int j = 0; j < rivals.Count; j++)
                {
                    Modification winner = rivals[j];
                    string motif = SharedMotif(mod.Target.Motif, winner.Target.Motif);
                    // the winner is settled before its mass is compared: a still later one that fits everywhere these two do is used instead
                    if (motif == null
                        || rivals.Skip(j + 1).Any(later => SharedMotif(motif, later.Target.Motif) == motif)
                        || winner.MonoisotopicMass - mod.MonoisotopicMass is not (< -0.001 or > 0.001))
                    {
                        continue;
                    }

                    // a still later one that fits only some of these places is used there instead, as its own message says
                    var takenByLaterOnes = rivals.Skip(j + 1).Select(later => SharedMotif(motif, later.Target.Motif)).Where(shared => shared != null).Distinct().ToList();
                    string exceptAt = takenByLaterOnes.Count > 0 ? ", except at " + string.Join(" and ", takenByLaterOnes) : "";

                    bool anywhere = mod.LocationRestriction == "Anywhere.";
                    string place = anywhere ? motif : $"{motif} ({mod.LocationRestriction.TrimEnd('.')})";
                    string carrier = anywhere ? "residue" : "terminus";
                    messages.Add($"Fixed modification {Name(mod)} will not be applied to {place}. {Name(winner)} will be used there instead{exceptAt}, because a {carrier} can carry only one fixed modification. Remove the one your sample does not have or, if a {carrier} carries both, replace them with one custom modification of their combined mass.");
                }
            }
            return messages;
        }

        /// <summary>
        /// The fixed modifications that can be applied somewhere, for describing a search: one is left out when a later one with the
        /// same kind of place fits everywhere it fits, as two on C do.
        /// </summary>
        /// <param name="fixedModifications">In the order they are given to digestion, which uses the last one that fits a residue or a terminus.</param>
        /// <remarks>One of a protein terminus and one of a peptide terminus are both kept: each is used on some peptides.</remarks>
        public static List<Modification> WithoutNeverApplied(IEnumerable<Modification> fixedModifications)
        {
            var mods = fixedModifications.ToList();
            return mods.Where((mod, i) => !mods.Skip(i + 1).Any(later => HaveTheSameKindOfPlace(later, mod)
                    && SharedMotif(mod.Target.Motif, later.Target.Motif) == mod.Target.Motif)).ToList();
        }

        /// <summary>
        /// Whether digestion puts both on a residue, or both on the same terminus. A protease's own modification, such as CNBr's
        /// homoserine lactone, has the location restriction of a terminus but goes on the residue at the cut, beside one of the terminus.
        /// </summary>
        private static bool HaveTheSameKindOfPlace(Modification first, Modification second) =>
            first.LocationRestriction == second.LocationRestriction
            && (first.ModificationType == "Protease") == (second.ModificationType == "Protease");

        private static string Name(Modification mod) => $"{mod.IdWithMotif} ({mod.ModificationType})";

        /// <summary>
        /// The motif of the places where both motifs fit, lined up on the modified residue (the only capital letter):
        /// X and C give C, N and Nxs give Nxs. Null when they never fit the same place, as for Nxs and Nxt.
        /// </summary>
        private static string SharedMotif(string first, string second)
        {
            int firstSite = first.IndexOf(first.First(char.IsUpper));
            int secondSite = second.IndexOf(second.First(char.IsUpper));
            int site = Math.Max(firstSite, secondSite);
            int length = site + Math.Max(first.Length - firstSite, second.Length - secondSite);

            string shared = "";
            for (int i = 0; i < length; i++)
            {
                char a = LetterAt(first, i - site + firstSite);
                char b = LetterAt(second, i - site + secondSite);
                if (b == 'X' || a == b || Residues(b).Contains(a))
                {
                    shared += i == site ? a : char.ToLowerInvariant(a);
                }
                else if (a == 'X' || Residues(a).Contains(b))
                {
                    shared += i == site ? b : char.ToLowerInvariant(b);
                }
                else
                {
                    return null;
                }
            }
            return shared;
        }

        /// <summary>The motif's letter in upper case, or X (any residue) beyond its ends.</summary>
        private static char LetterAt(string motif, int index) => index >= 0 && index < motif.Length ? char.ToUpperInvariant(motif[index]) : 'X';

        /// <summary>The residues an ambiguous motif letter stands for, as mzLib's ModificationLocalization.ModFits reads it.</summary>
        private static string Residues(char motifLetter) => motifLetter switch
        {
            'B' => "DN",
            'J' => "IL",
            'Z' => "EQ",
            _ => ""
        };
    }
}
