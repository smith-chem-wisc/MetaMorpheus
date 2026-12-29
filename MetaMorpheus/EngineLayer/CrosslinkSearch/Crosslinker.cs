using System;
using System.Collections.Generic;
using System.IO;
using MassSpectrometry;
using System.Globalization;
using Omics.Modifications;
using Proteomics;

namespace EngineLayer
{
    public class Crosslinker
    {
        /// <summary>
        /// Do not use this constructor for anything. It exists so that the .toml can be read.
        /// </summary>
        public Crosslinker()
        {

        }

        public Crosslinker(string crosslinkerModSites, string crosslinkerModSites2, string crosslinkerName, bool cleavable, string dissociationTypes, double totalMass,
            double cleaveMassShort, double cleaveMassLong, double loopMass, double deadendMassH2O, double deadendMassNH2, double deadendMassTris)
        {
            CrosslinkerModSites = crosslinkerModSites;
            CrosslinkerModSites2 = crosslinkerModSites2;
            CrosslinkerName = crosslinkerName;
            Cleavable = cleavable;
            CleaveDissociationTypes = GetCleaveDissociationTypes(dissociationTypes);
            TotalMass = totalMass;
            CleaveMassShort = cleaveMassShort;
            CleaveMassLong = cleaveMassLong;
            LoopMass = loopMass;
            DeadendMassH2O = deadendMassH2O;
            DeadendMassNH2 = deadendMassNH2;
            DeadendMassTris = deadendMassTris;
        }

        public string CrosslinkerModSites { get; set; }
        public string CrosslinkerModSites2 { get; set; }
        public string CrosslinkerName { get; set; }
        public bool Cleavable { get; set; }
        public List<DissociationType> CleaveDissociationTypes { get; set; }
        public double TotalMass { get; set; }
        public double CleaveMassShort { get; set; }
        public double CleaveMassLong { get; set; }
        public double LoopMass { get; set; }
        public double DeadendMassH2O { get; set; }
        public double DeadendMassNH2 { get; set; }
        public double DeadendMassTris { get; set; }

        /// <summary>
        /// Whether this crosslinker is cleaved by the given dissociation type. LowCID counts as CID: the
        /// crosslinker does not know the resolution of the scan it is being fragmented in, so a crosslinker
        /// declared CID-cleavable is also cleaved in a low-resolution CID scan such as an MS3 child scan.
        /// </summary>
        public bool IsCleavedBy(DissociationType dissociationType)
        {
            if (!Cleavable)
            {
                return false;
            }

            return CleaveDissociationTypes.Contains(dissociationType)
                || (dissociationType == DissociationType.LowCID && CleaveDissociationTypes.Contains(DissociationType.CID));
        }

        private List<DissociationType> GetCleaveDissociationTypes(string cleaveDissociationTypesInString)
        {
            List<DissociationType> cleaveDissociationTypes = new List<DissociationType>();
            foreach (var x in cleaveDissociationTypesInString.Split('|'))
            {
                // ToString writes "EThcD" and "LowCID" but the GUI upper-cases its input, so the two
                // sources disagree on case and a case-sensitive match silently drops entries (#2716)
                switch (x.Trim().ToUpperInvariant())
                {
                    // empty or whitespace-only field, e.g. the trailing "" in "CID|HCD|"
                    case "":
                        break;
                    case "CID":
                        cleaveDissociationTypes.Add(DissociationType.CID);
                        break;
                    case "HCD":
                        cleaveDissociationTypes.Add(DissociationType.HCD);
                        break;
                    case "ETD":
                        cleaveDissociationTypes.Add(DissociationType.ETD);
                        break;
                    case "ETHCD":
                        cleaveDissociationTypes.Add(DissociationType.EThcD);
                        break;
                    case "LOWCID":
                        cleaveDissociationTypes.Add(DissociationType.LowCID);
                        break;
                    default:
                        break;
                }
            }
            return cleaveDissociationTypes;
        }

        /// <summary>
        /// Columns in a crosslinker tsv row: Name, CrosslinkAminoAcid, CrosslinkerAminoAcid2, Cleavable,
        /// DissociationType, CrosslinkerTotalMass, CrosslinkerShortMass, CrosslinkerLongMass, QuenchMassH2O,
        /// QuenchMassNH2, QuenchMassTris.
        /// </summary>
        private const int ExpectedColumnCount = 11;

        /// <summary>
        /// How the header row starts. Matched by content rather than by position, because a hand-edited
        /// file may carry notes above it -- and may have no header row at all.
        /// </summary>
        private const string HeaderPrefix = "Name\t";

        public static IEnumerable<Crosslinker> LoadCrosslinkers(string CrosslinkerLocation)
        {
            using (StreamReader crosslinkers = new StreamReader(CrosslinkerLocation))
            {
                int lineCount = 0;
                bool headerSeen = false;

                while (crosslinkers.Peek() != -1)
                {
                    lineCount++;
                    string line = crosslinkers.ReadLine();

                    // CustomCrosslinkers.tsv is edited by hand, so a blank line or a '#' note in it is a
                    // thing that happens. Both used to reach ParseCrosslinkerFromString and come back as
                    // an unhandled IndexOutOfRangeException during startup, before any window opened.
                    if (string.IsNullOrWhiteSpace(line) || line.TrimStart().StartsWith("#", StringComparison.Ordinal))
                    {
                        continue;
                    }

                    // The header is the first line that is not blank or a note AND looks like the header,
                    // wherever it lands. Counting it by position let a note above it push the header into
                    // the data rows; consuming the first line unconditionally instead silently ate the
                    // first crosslinker of a hand-written file that has no header row at all.
                    if (!headerSeen && line.TrimStart().StartsWith(HeaderPrefix, StringComparison.Ordinal))
                    {
                        headerSeen = true;
                        continue;
                    }

                    if (line.Split('\t').Length < ExpectedColumnCount)
                    {
                        throw new MetaMorpheusException($"Line {lineCount} of {Path.GetFileName(CrosslinkerLocation)} has "
                            + $"{line.Split('\t').Length} tab-separated column(s); {ExpectedColumnCount} are required. The line was: {line}");
                    }

                    yield return ParseCrosslinkerFromString(line, CrosslinkerLocation, lineCount);
                }
            }
        }

        /// <summary>
        /// <see cref="ParseCrosslinkerFromString(string)"/>, with a malformed row reported as a
        /// <see cref="MetaMorpheusException"/> naming the file, the line number and the line -- the failure
        /// contract the other custom-file readers follow. Without it, a header this loader does not
        /// recognise, or a row with a non-numeric mass, reaches double.Parse and comes back as a raw
        /// FormatException out of SetUpGlobalVariables, before any window opens.
        /// </summary>
        private static Crosslinker ParseCrosslinkerFromString(string line, string path, int lineNumber)
        {
            try
            {
                return ParseCrosslinkerFromString(line);
            }
            catch (Exception e) when (!(e is MetaMorpheusException))
            {
                throw new MetaMorpheusException($"Line {lineNumber} of {Path.GetFileName(path)} could not be read "
                    + $"as a crosslinker: {e.Message} The line was: {line}", e);
            }
        }

        public static Crosslinker ParseCrosslinkerFromString(string line)
        {
            var split = line.Split('\t');
            // Crosslinkers.tsv writes T/F but ToString(true) writes the bool's own True/False, so a
            // custom crosslinker saved as uncleavable reloaded as cleavable. Anything else is rejected
            // rather than guessed; LoadCrosslinkers reports it with the file and line.
            bool cleavable = split[3].Trim().ToUpperInvariant() switch
            {
                "T" or "TRUE" => true,
                "F" or "FALSE" => false,
                _ => throw new FormatException($"The Cleavable column is \"{split[3]}\"; expected T, F, True or False.")
            };

            Crosslinker crosslinker = new Crosslinker(
                crosslinkerName: split[0],
                crosslinkerModSites: split[1],
                crosslinkerModSites2: split[2],
                cleavable: cleavable,
                dissociationTypes: split[4],
                totalMass: double.Parse(split[5], CultureInfo.InvariantCulture),
                cleaveMassShort: double.Parse(split[6], CultureInfo.InvariantCulture),
                cleaveMassLong: double.Parse(split[7], CultureInfo.InvariantCulture),
                loopMass: double.Parse(split[5], CultureInfo.InvariantCulture),
                deadendMassH2O: double.Parse(split[8], CultureInfo.InvariantCulture),
                deadendMassNH2: double.Parse(split[9], CultureInfo.InvariantCulture),
                deadendMassTris: double.Parse(split[10], CultureInfo.InvariantCulture));

            return crosslinker;
        }

        /// <summary>
        /// Deadend and loop crosslink are changed to a type of modification and searched as a modified peptide.
        /// </summary>
        /// <param name="crosslinker"></param>
        public static void GenerateCrosslinkModifications(Crosslinker crosslinker, out Modification TrisDeadEnd, out Modification H2ODeadEnd, out Modification NH2DeadEnd, out Modification Loop)
        {
            ModificationMotif.TryGetMotif("X", out var motif);
            TrisDeadEnd = new Modification(_originalId: "Tris Dead End", _modificationType: "Crosslink", _locationRestriction: "Anywhere.", _target: motif, _monoisotopicMass: crosslinker.DeadendMassTris);
            H2ODeadEnd = new Modification(_originalId: "H2O Dead End", _modificationType: "Crosslink", _locationRestriction: "Anywhere.", _target: motif, _monoisotopicMass: crosslinker.DeadendMassH2O);
            NH2DeadEnd = new Modification(_originalId: "NH2 Dead End", _modificationType: "Crosslink", _locationRestriction: "Anywhere.", _target: motif, _monoisotopicMass: crosslinker.DeadendMassNH2);
            Loop = new Modification(_originalId: "Loop", _modificationType: "Crosslink", _locationRestriction: "Anywhere.", _target: motif, _monoisotopicMass: crosslinker.LoopMass);
        }

        public override string ToString()
        {
            return CrosslinkerName;
        }

        public static string DissociationTypes2String(List<DissociationType> dissociationTypes)
        {
            string x = "";
            foreach (var d in dissociationTypes)
            {
                x += d.ToString() + "|";
            }
            return x;
        }

        public string ToString(bool writeCrosslinker)
        {
            if (writeCrosslinker)
            {
                return (CrosslinkerName + "\t" + CrosslinkerModSites + "\t" + CrosslinkerModSites2 + "\t" + Cleavable + "\t" + DissociationTypes2String(CleaveDissociationTypes) + "\t" + TotalMass + "\t" + CleaveMassShort + "\t"
                    + CleaveMassLong + "\t" + DeadendMassH2O + "\t" + DeadendMassNH2 + "\t" + DeadendMassTris);
            }
            else
            {
                return CrosslinkerName;
            }
        }

        public override bool Equals(object obj)
        {
            var a = obj as Crosslinker;
            return a != null
                && (a.CrosslinkerName == null && CrosslinkerName == null || a.CrosslinkerName.Equals(CrosslinkerName));
        }

        public override int GetHashCode()
        {
            return (CrosslinkerName ?? "").GetHashCode();
        }
    }
}