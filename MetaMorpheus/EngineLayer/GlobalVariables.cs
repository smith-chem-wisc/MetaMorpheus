global using obo = Omics.Modifications.IO.obo;
using Chemistry;
using Easy.Common.Extensions;
using EngineLayer.GlycoSearch;
using MassSpectrometry;
using Nett;
using Omics.Modifications;
using Proteomics.AminoAcidPolymer;
using Transcriptomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Runtime.InteropServices;
using System.Text;
using Omics.Modifications.IO;
using TopDownProteomics;
using Transcriptomics.Digestion;
using UsefulProteomicsDatabases;
using System.Security.Cryptography;

namespace EngineLayer
{
    public static class GlobalVariables
    {
        public static string DecoyIdentifier { get; set; } = "DECOY";
        // for now, these are only used for error-checking in the command-line version.
        // compressed versions of the protein databases (e.g., .xml.gz) are also supported
        public static List<string> AcceptedDatabaseFormats { get; private set; }
        public static List<string> AcceptedSpectraFormats { get; private set; }

        private static List<Modification> _AllModsKnown;
        private static List<Modification> _AllRnaModsKnown;
        private static HashSet<string> _AllModTypesKnown;
        private static HashSet<string> _AllRnaModTypesKnown;
        private static List<Crosslinker> _KnownCrosslinkers;
        public static List<Modification> ProteaseMods = new List<Modification>();

        /// <summary>
        /// Files in the Mods folder that LoadModifications must skip. glyco.txt is turned into Glycan
        /// objects by LoadTxtGlycan; RnaCustomModifications.txt is read into the separate RNA collection
        /// by LoadRnaModifications; and RnaMods.txt is not read from disk at all -- the mzLib package
        /// ships it into this folder as part of one opt-in group, but LoadRnaModifications takes the RNA
        /// mods from mzLib's embedded copy instead, so reading the file here would double them into the
        /// protein collection.
        /// Matched by whole file name rather than by substring. The folder's contents now arrive from the
        /// mzLib package rather than from this repository, so a file added upstream -- or a user's own
        /// "MyGlycoScratch.txt" dropped in beside them -- must not be skipped silently on the strength of
        /// containing "glyco" or "rna" somewhere in its name.
        /// </summary>
        private static readonly HashSet<string> ModFilesLoadedElsewhere = new(StringComparer.OrdinalIgnoreCase)
        {
            "glyco.txt",
            "RnaMods.txt",
            "RnaCustomModifications.txt",
        };


        //Characters that aren't amino acids, but are reserved for special uses (motifs, delimiters, mods, etc)
        private static char[] _InvalidAminoAcids;

        // this affects output labels, etc. and can be changed to "Proteoform" for top-down searches
        public static AnalyteType AnalyteType;

        public static List<string> ErrorsReadingMods;

        /// <summary>
        /// Non-fatal things the user should know about, such as a custom protease that collided with a
        /// built-in. Each front end routes these to its own output, as it does for the engine and task
        /// warnings; subscribe before <see cref="SetUpGlobalVariables"/> to hear the ones raised at startup.
        /// </summary>
        public static event EventHandler<StringEventArgs> WarnHandler;

        // mzLib keeps these as private constants, so the names are repeated rather than referenced.
        // They are the shipped files whose banner and header row seed the custom counterparts.
        private const string EmbeddedProteasesResourceName = "Proteomics.ProteolyticDigestion.proteases.tsv";
        private const string EmbeddedRnasesResourceName = "Transcriptomics.Digestion.rnases.tsv";

        /// <summary>Template seeded into the user's OGlycan_Custom.gdb. Embedded in EngineLayer.</summary>
        private const string EmbeddedCustomOGlycanResourceName = "EngineLayer.Glycan_Mods.OGlycan_Custom.gdb";

        /// <summary>Template seeded into the user's NGlycan_Custom.gdb. Embedded in EngineLayer.</summary>
        private const string EmbeddedCustomNGlycanResourceName = "EngineLayer.Glycan_Mods.NGlycan_Custom.gdb";

        /// <summary>Template seeded into Mods\CustomModifications.txt and Mods\RnaCustomModifications.txt.</summary>
        /// <remarks>
        /// The first line is the title CustomModWindow writes when it creates the file itself, so the GUI's
        /// append path and this template agree. The rest are '#' banner lines, which the modification format
        /// treats as comments -- see the shipped Mods.txt, which opens the same way.
        /// </remarks>
        private static string CustomModificationsTemplate(string analyte) =>
            "Custom Modifications" + Environment.NewLine +
            "################################## " + analyte + " modifications you add are stored here." + Environment.NewLine +
            "################################## Modifications added through the GUI are appended below this banner." + Environment.NewLine +
            "################################## One entry per modification, terminated by a line containing only //" + Environment.NewLine +
            "##################################   ID   <name>            the modification's name" + Environment.NewLine +
            "##################################   TG   <residues>        target, e.g. S or T or Y" + Environment.NewLine +
            "##################################   PP   <location>        Anywhere. / N-terminal. / C-terminal. / Peptide N-terminal. / Peptide C-terminal." + Environment.NewLine +
            "##################################   CF   <formula>         chemical formula, e.g. H1 N1 O2" + Environment.NewLine +
            "##################################   MM   <mass>            monoisotopic mass, if no formula is given" + Environment.NewLine +
            "##################################   MT   <type>            the group it is listed under" + Environment.NewLine +
            "################################## See Mods.txt in this folder for worked examples." + Environment.NewLine;

        // File locations
        public static string DataDir { get; private set; }
        public static string UserSpecifiedDataDir { get; set; }
        public static string CustomProteasePath => Path.Combine(DataDir, "proteases_custom.tsv");
        public static string CustomRnasePath => Path.Combine(DataDir, "rnase_custom.tsv");
        public static string CustomMonosaccharidePath => Path.Combine(DataDir, "MonosaccharidesCustom.tsv");
        /// <summary>
        /// The user's own O-glycan database, offered in the GlycoSearch task beside the shipped ones.
        /// </summary>
        /// <remarks>
        /// At the DataDir root rather than under Glycan_Mods\OGlycan\, for the same reason
        /// MonosaccharidesCustom.tsv is: Product.wxs gives Glycan_Mods and both of its subfolders a
        /// &lt;RemoveFolder On="both"/&gt;, so the installer owns those folders and a user's file in one of
        /// them is not somewhere we should be putting it. The cost is that it is not picked up by the
        /// directory sweep in LoadGlycans and has to be added to OGlycanDatabasePaths by name.
        /// </remarks>
        public static string CustomOGlycanDatabasePath => Path.Combine(DataDir, "OGlycan_Custom.gdb");

        /// <summary>
        /// The user's own N-glycan database, offered in the GlycoSearch task beside the shipped ones.
        /// At the DataDir root for the same reason as <see cref="CustomOGlycanDatabasePath"/>.
        /// </summary>
        public static string CustomNGlycanDatabasePath => Path.Combine(DataDir, "NGlycan_Custom.gdb");

        public static bool StopLoops { get; set; }
        public static string MetaMorpheusVersion { get; private set; }
        public static GlobalSettings GlobalSettings { get; set; }
        public static IEnumerable<Modification> UnimodDeserialized { get; private set; }
        public static IEnumerable<Modification> UniprotDeseralized { get; private set; }
        public static IEnumerable<Modification> AllModsKnown { get { return _AllModsKnown.AsEnumerable(); } }
        public static IEnumerable<Modification> AllRnaModsKnown { get { return _AllRnaModsKnown.AsEnumerable(); } }
        public static IEnumerable<string> AllModTypesKnown { get { return _AllModTypesKnown.AsEnumerable(); } }
        public static IEnumerable<string> AllRnaModTypesKnown { get { return _AllRnaModTypesKnown.AsEnumerable(); } }
        public static Dictionary<string, Modification> AllModsKnownDictionary { get; private set; }
        public static Dictionary<string, Modification> AllRnaModsKnownDictionary { get; private set; }
        public static Dictionary<string, string> AvailableUniProtProteomes { get; private set; }
        public static Dictionary<string, DissociationType> AllSupportedDissociationTypes { get; private set; }
        public static List<string> SeparationTypes { get; private set; }
        public static string ExperimentalDesignFileName { get; private set; }
        public static string TmtExperimentalDesignFileName { get; private set; }
        public static IEnumerable<Crosslinker> Crosslinkers { get { return _KnownCrosslinkers.AsEnumerable(); } }
        public static IEnumerable<char> InvalidAminoAcids { get { return _InvalidAminoAcids.AsEnumerable(); } }
        public static List<string> OGlycanDatabasePaths { get; private set; }
        public static List<string> NGlycanDatabasePaths { get; private set; }

        /// <summary>
        /// The O-glycans of every database in <see cref="OGlycanDatabasePaths"/>, keyed by file name and
        /// ordered by mass.
        /// </summary>
        /// <remarks>
        /// <see cref="AllModsKnown"/> also holds every glycan, but flattens all databases together and so
        /// cannot say which file a glycan came from. The task window groups its glycan tree by database, so
        /// it needs the provenance this keeps. Keyed by file name -- not full path -- because that is what
        /// the task parameters persist and what the database combo boxes already display.
        ///
        /// Loaded with ToGenerateIons:false, exactly like the AllModsKnown population below, so these are
        /// for DISPLAY ONLY: their Ions are null, which also makes Glycan.Equals throw on them. The search
        /// re-loads its glycans with ions; see GlycoSearchEngine.
        /// </remarks>
        public static Dictionary<string, List<Glycan>> OGlycansByDatabase { get; private set; }

        /// <summary>
        /// The N-glycans of every database in <see cref="NGlycanDatabasePaths"/>, keyed by file name and
        /// ordered by mass. Display-only, for the same reasons as <see cref="OGlycansByDatabase"/>.
        /// </summary>
        public static Dictionary<string, List<Glycan>> NGlycansByDatabase { get; private set; }

        public static void SetUpGlobalVariables()
        {
            AcceptedDatabaseFormats = new List<string> { ".fasta", ".fa", ".xml", ".msp", ".msl" };
            // ".d" is the Bruker acquisition folder; the rest of the Bruker entries are the inner files a user may hand
            // us instead, which BrukerDataDirectory redirects to their parent ".d". Keep this list lower-case: every
            // consumer calls ToLowerInvariant() before Contains().
            AcceptedSpectraFormats = new List<string> { ".raw", ".mzml", ".mgf", ".msalign", ".baf", ".tdf", ".tdf_bin", ".tsf", ".tsf_bin", ".d" };
            AnalyteType = AnalyteType.Peptide;
            _InvalidAminoAcids = new char[] { 'X', 'B', 'J', 'Z', ':', '|', ';', '[', ']', '{', '}', '(', ')', '+', '-' };
            ExperimentalDesignFileName = "ExperimentalDesign.tsv";
            TmtExperimentalDesignFileName = "TmtDesign.txt";
            SeparationTypes = new List<string> { { "HPLC" }, { "CZE" } };

            SetMetaMorpheusVersion();
            SetUpDataDirectory();
            LoadCrosslinkers();
            LoadModifications();
            LoadRnaModifications();
            LoadGlycans();
            LoadCustomAminoAcids();
            LoadCustomNucleotides();
            SetUpGlobalSettings();
            LoadDissociationTypes();
            LoadAvailableProteomes();
            LoadDigestionAgents();
        }

        public static void AddMods(IEnumerable<Modification> modifications, bool modsAreFromTheTopOfProteinXml, bool isRna = false)
        {
            var allMods = isRna ? _AllRnaModsKnown : _AllModsKnown;
            var modTypes = isRna ? _AllRnaModTypesKnown : _AllModTypesKnown;

            foreach (var mod in modifications)
            {
                if (string.IsNullOrEmpty(mod.ModificationType) || string.IsNullOrEmpty(mod.IdWithMotif))
                {
                    ErrorsReadingMods.Add(mod.ToString() + Environment.NewLine + " has null or empty modification type");
                    continue;
                }
                if (allMods.Any(b => b.IdWithMotif.Equals(mod.IdWithMotif) && b.ModificationType.Equals(mod.ModificationType) && !b.Equals(mod)))
                {
                    if (modsAreFromTheTopOfProteinXml)
                    {
                        allMods.RemoveAll(p => p.IdWithMotif.Equals(mod.IdWithMotif) && p.ModificationType.Equals(mod.ModificationType) && !p.Equals(mod));
                        allMods.Add(mod);
                        modTypes.Add(mod.ModificationType);
                    }
                    else
                    {
                        ErrorsReadingMods.Add("Modification id and type are equal, but some fields are not! " +
                            "The following mod was not read in: " + Environment.NewLine + mod.ToString());
                    }
                    continue;
                }
                if (allMods.Any(b => b.IdWithMotif.Equals(mod.IdWithMotif) && b.ModificationType.Equals(mod.ModificationType)))
                {
                    // same ID, same mod type, and same mod properties; continue and don't output an error message
                    // this could result from reading in an XML database with mods annotated at the top
                    // that are already loaded in MetaMorpheus
                    continue;
                }
                if (allMods.Any(m => m.IdWithMotif == mod.IdWithMotif))
                {
                    // same ID but different mod types. This can happen if the user names a mod the same as a UniProt mod
                    // this is problematic because if a mod is annotated in the database, all we have to go on is an ID ("description" tag).
                    // so we don't know which mod to use, causing unnecessary ambiguity
                    if (modsAreFromTheTopOfProteinXml)
                    {
                        allMods.RemoveAll(p => p.IdWithMotif.Equals(mod.IdWithMotif) && !p.Equals(mod));
                        allMods.Add(mod);
                        modTypes.Add(mod.ModificationType);
                    }
                    else if (!mod.ModificationType.Equals("Unimod") && !mod.ModificationType.Equals("Modomics"))
                    {
                        ErrorsReadingMods.Add("Duplicate mod IDs! Skipping " + mod.ModificationType + ":" + mod.IdWithMotif);
                    }
                    continue;
                }

                // no errors! add the mod
                allMods.Add(mod);
                modTypes.Add(mod.ModificationType);
            }
        }

        public static void AddCrosslinkers(IEnumerable<Crosslinker> crosslinkers)
        {
            foreach (var linker in crosslinkers)
            {
                _KnownCrosslinkers.Add(linker);
            }
        }

        public static string CheckLengthOfOutput(string psmString)
        {
            if (psmString.Length > 32000 && GlobalSettings.WriteExcelCompatibleTSVs)
            {
                return "Output too long for Excel";
            }
            else
            {
                return psmString;
            }
        }

        public static void LoadCustomAminoAcids()
        {
            //read in all the amino acids (they already exist in mzlib, but there might be synthetic amino acids that need to be included)
            string aminoAcidPath = Path.Combine(DataDir, @"CustomAminoAcids", @"CustomAminoAcids.txt");
            if (File.Exists(aminoAcidPath)) //if it already exists
            {
                string[] aminoAcidLines = File.ReadAllLines(aminoAcidPath);
                List<Residue> residuesToAdd = new List<Residue>();
                for (int i = 1; i < aminoAcidLines.Length; i++)
                {

                    string[] line = aminoAcidLines[i].Split('\t').ToArray(); //tsv Name, one letter, monoisotopic, chemical formula
                    if (line.Length >= 4) //check something is there (not a blank line)
                    {
                        if (string.IsNullOrWhiteSpace(line[0]) || string.IsNullOrWhiteSpace(line[1]) ||
                            ContainsTabOrNewline(line[0]) || ContainsTabOrNewline(line[1]))
                        {
                            continue;
                        }

                        char letter = line[1][0];
                        if (!IsValidResidueLetter(letter) || InvalidAminoAcids.Contains(letter))
                        {
                            throw new MetaMorpheusException("Error while reading 'CustomAminoAcids.txt'. Line " + (i + 1).ToString() + " contains an invalid amino acid. (Ex: " + string.Join(", ", InvalidAminoAcids.Select(x => x.ToString())) + ")");
                        }
                        try
                        {
                            ChemicalFormula formula = ChemicalFormula.ParseFormula(line[3]);

                            //if it doesn't already exist or it does exist but has a different mass, add the entry
                            if (!(Residue.TryGetResidue(letter, out Residue residue))
                                || !(formula.Formula.Equals(residue.ThisChemicalFormula.Formula)))
                            {
                                residuesToAdd.Add(new Residue(line[0], letter, line[1], formula, ModificationSites.Any));
                            }
                        }
                        catch
                        {
                            throw new MetaMorpheusException("Error while reading 'CustomAminoAcids.txt'. Line " + (i + 1).ToString() + " was not in the correct format.");
                        }
                    }
                }
                Residue.AddNewResiduesToDictionary(residuesToAdd);
            }
            else //create it so that it can be manipulated
            {
                WriteAminoAcidsFile();
            }
        }

        public static void WriteAminoAcidsFile()
        {
            string directory = Path.Combine(DataDir, @"CustomAminoAcids");
            if (!Directory.Exists(directory))
            {
                Directory.CreateDirectory(directory);
            }
            string aminoAcidPath = Path.Combine(DataDir, @"CustomAminoAcids", @"CustomAminoAcids.txt");
            List<string> linesToWrite = new List<string> { "Name\tOneLetterAbbr.\tMonoisotopicMass\tChemicalFormula" };
            for (char letter = 'A'; letter <= 'Z'; letter++) //just the basic residues
            {
                if (Residue.TryGetResidue(letter, out Residue residue))
                {
                    linesToWrite.Add(residue.Name + '\t' + residue.Letter.ToString() + '\t' + residue.MonoisotopicMass.ToString() + '\t' + residue.ThisChemicalFormula.Formula);
                }
            }
            File.WriteAllLines(aminoAcidPath, linesToWrite.ToArray());
        }

        public static void LoadCustomNucleotides()
        {
            string nucleotidePath = Path.Combine(DataDir, "CustomNucleotides", "CustomNucleotides.txt");
            if (!File.Exists(nucleotidePath))
            {
                WriteNucleotidesFile();
                return;
            }

            string[] nucleotideLines = File.ReadAllLines(nucleotidePath);
            for (int i = 1; i < nucleotideLines.Length; i++)
            {
                string[] line = nucleotideLines[i].Split('\t');
                if (line.Length != 4 || string.IsNullOrWhiteSpace(nucleotideLines[i]) ||
                    line[1].Length != 1)
                    continue;

                try
                {
                    char letter = line[1][0];
                    if (!TryValidateCustomNucleotide(line[0], letter, line[2], out _))
                        continue;

                    ChemicalFormula formula = ChemicalFormula.ParseFormula(line[3]);

                    bool letterExists = Nucleotide.TryGetResidue(letter, out Nucleotide existingByLetter);
                    bool symbolExists = Nucleotide.TryGetResidue(line[2], out Nucleotide existingBySymbol);
                    bool nameExists = Nucleotide.TryGetResidue(line[0], out Nucleotide existingByName);

                    if (letterExists || symbolExists || nameExists)
                    {
                        continue;
                    }

                    Nucleotide.AddResidue(line[0], letter, line[2], formula);
                }
                catch (Exception)
                {
                    // Keep a malformed persisted row from preventing the application from starting.
                    continue;
                }
            }
        }

        public static void WriteNucleotidesFile()
        {
            string directory = Path.Combine(DataDir, "CustomNucleotides");
            if (!Directory.Exists(directory))
                Directory.CreateDirectory(directory);

            string nucleotidePath = Path.Combine(directory, "CustomNucleotides.txt");
            List<string> linesToWrite = new List<string>
            {
                "Name\tOneLetterAbbr.\tSymbol\tBaseChemicalFormula"
            };

            foreach (Nucleotide nucleotide in GetDefaultRnaNucleotides())
            {
                linesToWrite.Add($"{nucleotide.Name}\t{nucleotide.Letter}\t{nucleotide.Symbol}\t{nucleotide.BaseChemicalFormula.Formula}");
            }

            File.WriteAllLines(nucleotidePath, linesToWrite);
        }

        public static bool TryValidateCustomNucleotide(string name, char letter, string symbol, out string validationMessage)
        {
            if (string.IsNullOrWhiteSpace(name) || ContainsTabOrNewline(name))
            {
                validationMessage = "A nucleotide name without tab or newline characters is required.";
                return false;
            }

            if (!IsValidResidueLetter(letter) || IsReservedNucleotideCharacter(letter))
            {
                validationMessage = $"The nucleotide character '{letter}' is reserved and cannot be assigned.";
                return false;
            }

            if (string.IsNullOrWhiteSpace(symbol) || ContainsTabOrNewline(symbol))
            {
                validationMessage = "A nucleotide symbol without tab or newline characters is required.";
                return false;
            }

            string letterText = letter.ToString();
            if (name.Equals(symbol, StringComparison.Ordinal) || name.Equals(letterText, StringComparison.Ordinal) ||
                symbol.Equals(letterText, StringComparison.Ordinal))
            {
                validationMessage = "The nucleotide name, letter, and symbol must be distinct.";
                return false;
            }

            validationMessage = string.Empty;
            return true;
        }

        public static bool ContainsTabOrNewline(string value)
        {
            return value.IndexOfAny(new[] { '\t', '\r', '\n' }) >= 0;
        }

        private static bool IsValidResidueLetter(char letter)
        {
            return letter <= 'z' && !char.IsControl(letter) && !char.IsWhiteSpace(letter);
        }

        private static bool IsReservedNucleotideCharacter(char letter)
        {
            return new[] { ':', '|', ';', '[', ']', '{', '}', '(', ')', '+', '-' }.Contains(letter);
        }

        private static IEnumerable<Nucleotide> GetDefaultRnaNucleotides()
        {
            return new[]
            {
                Nucleotide.AdenineBase,
                Nucleotide.CytosineBase,
                Nucleotide.GuanineBase,
                Nucleotide.UracilBase,
                Nucleotide.InosineBase,
                Nucleotide.PseudoUracilBase
            };
        }

        // Does the same thing as Process.Start() except it works on .NET Core
        public static void StartProcess(string path, bool useNotepadToOpenToml = false)
        {
            var p = new Process();

            p.StartInfo = new ProcessStartInfo()
            {
                UseShellExecute = true,
                FileName = path
            };

            if (useNotepadToOpenToml && Path.GetExtension(path).ToLowerInvariant() == ".toml" && RuntimeInformation.IsOSPlatform(OSPlatform.Windows))
            {
                p.StartInfo.FileName = "notepad.exe";
                p.StartInfo.Arguments = path;
            }

            p.Start();
        }

        public static void CopyFilesRecursively(DirectoryInfo source, DirectoryInfo target)
        {
            CopyFilesRecursively(source, target, Path.TrimEndingDirectorySeparator(Path.GetFullPath(target.FullName)));
        }

        private static void CopyFilesRecursively(DirectoryInfo source, DirectoryInfo target, string rootTarget)
        {
            //https://stackoverflow.com/questions/58744/copy-the-entire-contents-of-a-directory-in-c-sharp
            foreach (DirectoryInfo dir in source.GetDirectories())
            {
                // A target inside the source would otherwise be copied into itself until the path is too long.
                if (string.Equals(Path.TrimEndingDirectorySeparator(dir.FullName), rootTarget, StringComparison.OrdinalIgnoreCase))
                {
                    continue;
                }
                CopyFilesRecursively(dir, target.CreateSubdirectory(dir.Name), rootTarget);
            }
            // Existing files are left alone, so seeding a partly populated folder keeps what the user put there.
            foreach (FileInfo file in source.GetFiles())
            {
                string destination = Path.Combine(target.FullName, file.Name);
                if (!File.Exists(destination))
                {
                    file.CopyTo(destination);
                }
            }
        }

        /// <summary>
        /// Gets the file extension, with the option to keep .gz appended for compressed files
        /// </summary>
        public static string GetFileExtension(string fileWithExtension, bool getUncompressedExtension = true)
        {
            string extension = string.Empty;
            StringBuilder sb = new StringBuilder();

            for (int i = fileWithExtension.Length - 1; i >= 0; i--)
            {
                char c = fileWithExtension[i];

                sb.Append(c);

                if (c == '.')
                {
                    extension = new string(sb.ToString().Reverse().ToArray());

                    if (!extension.ToLowerInvariant().EndsWith("gz") || extension.Count(p => p == '.') >= 2)
                    {
                        break;
                    }
                }
            }

            if (getUncompressedExtension && extension.ToLowerInvariant().EndsWith("gz"))
            {
                int indexOfGz = extension.ToLowerInvariant().IndexOf("gz");

                for (int i = indexOfGz; i >= 0; i--)
                {
                    if (extension[i] == '.')
                    {
                        extension = extension.Substring(0, i);
                        break;
                    }
                }
            }

            return extension;
        }

        public static string GetFilenameWithoutExtension(string path)
        {
            Path.GetFileNameWithoutExtension("");
            var filename = Path.GetFileName(path);
            string extension = GetFileExtension(filename, getUncompressedExtension: false);

            if (extension == string.Empty)
            {
                return filename;
            }

            return filename.Replace(extension, string.Empty);
        }

        private static void SetMetaMorpheusVersion()
        {
            // get version of this MetaMorpheus instance
            MetaMorpheusVersion = typeof(GlobalVariables).Assembly.GetName().Version.ToString();

            if (MetaMorpheusVersion.Equals("1.0.0.0"))
            {
#if DEBUG
                MetaMorpheusVersion = "Not a release version. DEBUG.";
#else
                MetaMorpheusVersion = "Not a release version.";
#endif
            }
            else
            {
                // as of 0.0.277, AppVeyor appends the build number
                // this is intentional; it's to avoid conflicting AppVeyor build numbers
                // trim the build number off the version number for displaying/checking versions, etc
                var foundIndexes = new List<int>();
                for (int i = 0; i < MetaMorpheusVersion.Length; i++)
                {
                    if (MetaMorpheusVersion[i] == '.')
                    {
                        foundIndexes.Add(i);
                    }
                }
                MetaMorpheusVersion = MetaMorpheusVersion.Substring(0, foundIndexes.Last());
            }
        }

        private static void SetUpDataDirectory()
        {
            // get data directory
            var pathToProgramFiles = Environment.GetFolderPath(Environment.SpecialFolder.ProgramFiles);
            if (!String.IsNullOrWhiteSpace(pathToProgramFiles) && AppDomain.CurrentDomain.BaseDirectory.Contains(pathToProgramFiles)
                && !AppDomain.CurrentDomain.BaseDirectory.Contains("Jenkins"))
            {
                DataDir = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "MetaMorpheus");
            }
            else
            {
                DataDir = AppDomain.CurrentDomain.BaseDirectory;
            }

            if (UserSpecifiedDataDir != null)
            {
                // Seed on Data/, not the folder itself: a mounted volume or scheduler-made directory already exists (#2839).
                if (!Directory.Exists(Path.Combine(UserSpecifiedDataDir, "Data")))
                {
                    CopyFilesRecursively(new DirectoryInfo(DataDir), new DirectoryInfo(UserSpecifiedDataDir));
                }

                DataDir = UserSpecifiedDataDir;
            }
        }

        private static void LoadCrosslinkers()
        {
            _KnownCrosslinkers = new List<Crosslinker>();

            // load default crosslinkers
            string crosslinkerLocation = Path.Combine(DataDir, @"Data", @"Crosslinkers.tsv");
            AddCrosslinkers(Crosslinker.LoadCrosslinkers(crosslinkerLocation));

            // load custom crosslinkers
            string customCrosslinkerLocation = Path.Combine(DataDir, @"Data", @"CustomCrosslinkers.tsv");

            // The shipped Crosslinkers.tsv has no banner, so this seeds its header row alone.
            CustomDataFile.EnsureExists(customCrosslinkerLocation,
                () => CustomDataFile.BannerAndHeaderFromFile(crosslinkerLocation, "Name\t"),
                "custom crosslinker");

            if (File.Exists(customCrosslinkerLocation))
            {
                AddCrosslinkers(Crosslinker.LoadCrosslinkers(customCrosslinkerLocation));
            }
        }

        // A custom data directory made before this table shipped won't have it; mzLib embeds the same file.
        private static Dictionary<string, int> LoadPsiModFormalCharges(string path)
        {
            if (File.Exists(path))
            {
                return ModificationLoader.ReadFormalChargesDictionary(path);
            }

            return ReadEmbeddedPsiModFormalCharges(typeof(Mods).Assembly, path);
        }

        /// <summary>
        /// Reads the PSI-MOD formal-charge table embedded in <paramref name="assembly"/>, which is mzLib's
        /// Omics assembly in production. The assembly is a parameter so a test can pass one without the table.
        /// </summary>
        internal static Dictionary<string, int> ReadEmbeddedPsiModFormalCharges(System.Reflection.Assembly assembly, string path)
        {
            using var stream = assembly.GetManifestResourceStream($"{assembly.GetName().Name}.Resources.PsiModFormalCharges.tsv")
                ?? throw new MetaMorpheusException($"PSI-MOD formal charge table not found at {path} or in mzLib");
            using var reader = new StreamReader(stream);
            return ModificationLoader.ReadFormalChargesDictionary(reader);
        }

        private static void LoadModifications()
        {
            _AllModsKnown = new List<Modification>();
            _AllModTypesKnown = new HashSet<string>();
            ErrorsReadingMods = new List<string>();
            AllModsKnownDictionary = new Dictionary<string, Modification>();

            UnimodDeserialized = Loaders.LoadUnimod(Path.Combine(DataDir, @"Data", @"unimod.xml")).ToList();
            var formalChargesDictionary = LoadPsiModFormalCharges(Path.Combine(DataDir, @"Data", @"PsiModFormalCharges.tsv"));
            UniprotDeseralized = Loaders.LoadUniprot(Path.Combine(DataDir, @"Data", @"ptmlist.txt"), formalChargesDictionary).ToList();

            // Seeded before the sweep below picks it up. The template is a title line plus a '#' banner,
            // so it contributes no modifications until the user or the GUI adds one.
            CustomDataFile.EnsureExists(Path.Combine(DataDir, @"Mods", "CustomModifications.txt"),
                () => CustomModificationsTemplate("Protein"), "custom modification");

            foreach (var modFile in Directory.GetFiles(Path.Combine(DataDir, @"Mods")))
            {
                if (ModFilesLoadedElsewhere.Contains(Path.GetFileName(modFile))
                    || modFile.EndsWith(CustomDataFile.PartialFileExtension, StringComparison.OrdinalIgnoreCase))
                {
                    continue;
                }
                AddMods(ModificationLoader.ReadModsFromFile(modFile, out var errorMods), false);
            }

            // Cleavage modifications live with proteases.tsv in mzLib; this is the only
            // place they reach AllModsKnown.
            ProteaseMods = ProteaseDictionary.LoadEmbeddedProteaseMods();
            AddMods(ProteaseMods, false);

            AddMods(UniprotDeseralized.OfType<Modification>(), false);
            AddMods(UnimodDeserialized.OfType<Modification>(), false);
            
            foreach (Modification mod in AllModsKnown)
            {
                if (!AllModsKnownDictionary.ContainsKey(mod.IdWithMotif))
                {
                    AllModsKnownDictionary.Add(mod.IdWithMotif, mod);
                }
                // no error thrown if multiple mods with this ID are present - just pick one
            }
        }

        private static void LoadRnaModifications()
        {
            _AllRnaModsKnown = new List<Modification>();
            _AllRnaModTypesKnown = new HashSet<string>();
            AllRnaModsKnownDictionary = new Dictionary<string, Modification>();

            // The RNA modifications come from mzLib's embedded copy, the same one this branch already
            // takes the protease cleavage mods from. That keeps a single source of truth with
            // Omics.dll while preserving the property #2752 established when it made these an
            // embedded resource here: they are carried in an assembly, so no installer, repair or
            // upgrade can leave them missing. A file in Mods\ could.
            AddMods(Mods.MetaMorpheusRnaModifications, false, true);
            AddMods(Mods.ModomicsRnaModifications, false, true);

            var customModsPath = Path.Combine(DataDir, @"Mods", "RnaCustomModifications.txt");
            CustomDataFile.EnsureExists(customModsPath,
                () => CustomModificationsTemplate("RNA"), "custom RNA modification");
            if (File.Exists(customModsPath))
            {
                AddMods(ModificationLoader.ReadModsFromFile(customModsPath, out var errorMods), false, true);
            }

            // populate mod types and dictionary
            _AllRnaModsKnown.Select(mod => mod.ModificationType)
                .Distinct()
                .ForEach(type => _AllRnaModTypesKnown.Add(type));

            AllRnaModsKnownDictionary = _AllRnaModsKnown.Where(p => p.OriginalId != "").ToDictionary(p => $"{p.IdWithMotif}");
        }

        private static void LoadGlycans()
        {
            // Custom monosaccharides must be registered FIRST so any custom tokens are recognized
            // by the glycan-database parsers below. EnsureCustomMonosaccharideFileExists seeds the
            // file (from the embedded template, or a carried-over legacy copy) if it's missing, so
            // LoadCustomMonosaccharides always has a file to read here.
            GlycanDatabase.EnsureCustomMonosaccharideFileExists(CustomMonosaccharidePath);
            GlycanDatabase.LoadCustomMonosaccharides(CustomMonosaccharidePath);

            // Seed the user's own database before anything reads it. It is header-less and its template is
            // all comment lines, so a freshly seeded file contributes no glycans and the two steps below are
            // independent of it. See CustomDataFile for the recipe every custom file follows.
            CustomDataFile.EnsureExists(CustomOGlycanDatabasePath,
                () => CustomDataFile.EmbeddedText(typeof(GlobalVariables).Assembly, EmbeddedCustomOGlycanResourceName),
                "custom O-glycan database");

            CustomDataFile.EnsureExists(CustomNGlycanDatabasePath,
                () => CustomDataFile.EmbeddedText(typeof(GlobalVariables).Assembly, EmbeddedCustomNGlycanResourceName),
                "custom N-glycan database");

            OGlycanDatabasePaths = new List<string>();
            NGlycanDatabasePaths = new List<string>();

            foreach (var glycanFile in Directory.GetFiles(Path.Combine(DataDir, @"Glycan_Mods", @"OGlycan")))
            {
                OGlycanDatabasePaths.Add(glycanFile);
            }

            // Added by name because it deliberately does not live in the swept folder -- see
            // CustomOGlycanDatabasePath. A failed seeding does not get this far: EnsureExists throws and
            // startup stops, as it does for every custom file. The guard is the same File.Exists check the
            // other custom files make, and only matters if the file is gone again by the time we get here.
            if (File.Exists(CustomOGlycanDatabasePath))
            {
                OGlycanDatabasePaths.Add(CustomOGlycanDatabasePath);
            }

            foreach (var glycanFile in Directory.GetFiles(Path.Combine(DataDir, @"Glycan_Mods", @"NGlycan")))
            {
                NGlycanDatabasePaths.Add(glycanFile);
            }

            if (File.Exists(CustomNGlycanDatabasePath))
            {
                NGlycanDatabasePaths.Add(CustomNGlycanDatabasePath);
            }

            //Add Glycan mod into AllModsKnownDictionary, currently this is for MetaDraw.
            //The reason why not include Glycan into modification database is for users to apply their own database.
            OGlycansByDatabase = new Dictionary<string, List<Glycan>>();
            NGlycansByDatabase = new Dictionary<string, List<Glycan>>();

            // Read through LoadGlycansOrWarn rather than LoadGlycan directly: this runs inside
            // SetUpGlobalVariables, so a typo in a user's own database would otherwise stop MetaMorpheus
            // opening -- and with it the only window that could fix the file. One path at a time, so each
            // database's glycans are recorded under it; a database that cannot be read is recorded empty.
            foreach (var path in OGlycanDatabasePaths)
            {
                var oGlycans = GlycanDatabase.LoadGlycansOrWarn(new[] { path }, true, Warn);
                // Recorded per database, because the flattening below loses which file each glycan came from.
                // Enumerate the LOADED OBJECTS, not the file's lines: a structure-format database can yield
                // several Glycan objects from one line (Glycan.Struct2Glycan).
                OGlycansByDatabase[Path.GetFileName(path)] = oGlycans.OrderBy(g => g.Mass).ToList();
                foreach (var glycan in oGlycans)
                {
                    if (!AllModsKnownDictionary.ContainsKey(glycan.IdWithMotif))
                    {
                        AllModsKnownDictionary.Add(glycan.IdWithMotif, glycan);
                    }
                    _AllModsKnown.Add(glycan);
                }
            }
            foreach (var path in NGlycanDatabasePaths)
            {
                var nGlycans = GlycanDatabase.LoadGlycansOrWarn(new[] { path }, false, Warn);
                NGlycansByDatabase[Path.GetFileName(path)] = nGlycans.OrderBy(g => g.Mass).ToList();
                foreach (var glycan in nGlycans)
                {
                    if (!AllModsKnownDictionary.ContainsKey(glycan.IdWithMotif))
                    {
                        AllModsKnownDictionary.Add(glycan.IdWithMotif, glycan);
                    }
                    _AllModsKnown.Add(glycan);
                }
            }
            LoadTxtGlycan();
        }

        private static void LoadDissociationTypes()
        {
            // set up dissociation types
            AllSupportedDissociationTypes = new Dictionary<string, DissociationType> {
                { DissociationType.CID.ToString(), DissociationType.CID },
                { DissociationType.ECD.ToString(), DissociationType.ECD },
                { DissociationType.ETD.ToString(), DissociationType.ETD },
                { DissociationType.HCD.ToString(), DissociationType.HCD },
                { DissociationType.EThcD.ToString(), DissociationType.EThcD },
                { DissociationType.Custom.ToString(), DissociationType.Custom },
                { DissociationType.LowCID.ToString(), DissociationType.LowCID},

                // allow reading from scan header (autodetect dissociation type)
                { DissociationType.Autodetect.ToString(), DissociationType.Autodetect}
            };
        }

        /// <summary>
        /// Loads the catalogue of UniProt proteomes offered by the "Download UniProt Database" window.
        /// </summary>
        /// <remarks>
        /// The catalogue is a convenience, not a prerequisite: MetaMorpheus searches perfectly well without
        /// it, so failing to read it must never stop the program starting. It is normally shipped beside the
        /// executable, but <see cref="DataDir"/> can resolve elsewhere — to %LOCALAPPDATA%\MetaMorpheus for a
        /// Program Files install, or to a data directory the user has already created and passed with
        /// --mmsettings — and in those cases
        /// the file may simply not be there. This method is called from <see cref="SetUpGlobalVariables"/>,
        /// which runs in the MainWindow constructor and in Program.Main outside any try/catch, so an escaping
        /// exception is an unhandled crash at launch rather than a degraded feature.
        /// <para>
        /// The failure is reported through <see cref="WarnHandler"/>, not the console: the GUI has no
        /// console, and the CLI's handler honours -v none. Both front ends subscribe before startup.
        /// </para>
        /// <para>
        /// An empty dictionary is the safe degraded value, not null: DownloadUniProtDatabaseWindow enumerates
        /// this property and calls FirstOrDefault on it without a null check, so a null here has always been
        /// a latent NullReferenceException the moment that window is opened.
        /// </para>
        /// </remarks>
        private static void LoadAvailableProteomes()
        {
            string proteomeListPath = Path.Combine(DataDir, @"Proteomes", @"availableUniProtProteomes.txt.gz");

            try
            {
                // mzLib reports a missing or unreadable catalogue by exception and never returns null
                // (smith-chem-wisc/mzLib#1126, first released in 1.0.584).
                AvailableUniProtProteomes = ProteinDbRetriever.UniprotProteomesList(proteomeListPath);
            }
            catch (Exception e)
            {
                // Deliberately broad: every way reading a local file can fail — absent, wrong extension,
                // truncated, locked, unreadable — has the same consequence for this optional catalogue, and
                // none of them is worth refusing to start over.
                AvailableUniProtProteomes = new Dictionary<string, string>();

                Warn($"Could not read the list of available UniProt proteomes from '{proteomeListPath}'. " +
                     $"Downloading a proteome by name will be unavailable. {e.Message}");
            }
        }
        private static void SetUpGlobalSettings()
        {
            // save/load settings
            string settingsPath = Path.Combine(DataDir, @"settings.toml");
            if (!File.Exists(settingsPath) && !new DirectoryInfo(DataDir).Attributes.HasFlag(FileAttributes.ReadOnly))
            {
                Toml.WriteFile<GlobalSettings>(new GlobalSettings(), settingsPath);
            }

            if (File.Exists(settingsPath))
            {
                GlobalSettings = Toml.ReadFile<GlobalSettings>(settingsPath);
            }
        }

        /// <summary>
        /// Convert glyco.txt into Glycan objects and add them to AllModsKnown.
        /// </summary>
        private static void LoadTxtGlycan()
        {
            string glycoFile = Path.Combine(DataDir, @"Mods", "glyco.txt");
            var glycoMods = ModificationLoader.ReadModsFromFile(glycoFile, out var errorMods);
            foreach (var glycoMod in glycoMods)
            {
                byte[] kind = GlycoModComposition(glycoMod.OriginalId, glycoFile);

                if (kind == null || kind.Sum(p => p) == 0)
                {
                    _AllModsKnown.Add(glycoMod);
                    continue;
                }

                Glycan glycan;
                if (glycoMod.ModificationType == "N-linked glycosylation")
                {
                    glycan = new Glycan(kind, glycoMod.Target.ToString(), GlycanType.N_glycan);
                    glycan.Ions = GlycanDatabase.OGlycanCompositionCombinationChildIons(kind);
                }
                else
                {
                    glycan = new Glycan(kind, glycoMod.Target.ToString(), GlycanType.O_glycan);
                    glycan.Ions = GlycanDatabase.OGlycanCompositionCombinationChildIons(kind);
                }
                _AllModsKnown.Add(glycan);
            }
        }

        /// <summary>
        /// The composition a glyco.txt modification ID names, or null when it names none. An ID with no '('
        /// -- Hex, dHex, Galactosyl on N-term -- names a single residue, not a composition, and is kept as an
        /// ordinary modification. One that has a '(' but is not a composition is kept the same way, but said:
        /// this runs at startup, outside any try, so it must not throw, and it must not quietly become a
        /// different glycan either. The ID is cut the way a glycan database line is (GlycanDatabase.CompositionPart),
        /// so text after the last ')' -- HexNAc(1)Hex(1) on S -- is ignored, as the old String2Kind ignored it,
        /// and said, as the database loader says it.
        /// </summary>
        internal static byte[] GlycoModComposition(string originalId, string glycoFile)
        {
            if (originalId.IndexOf('(') < 0)
            {
                return null;
            }

            string composition = GlycanDatabase.CompositionPart(originalId, out string ignored);
            byte[] kind;
            try
            {
                kind = GlycanDatabase.ParseComposition(composition);
            }
            catch (FormatException ex)
            {
                Warn($"The glyco modification '{originalId}' in {glycoFile} is not a glycan composition, so it is " +
                    $"kept as an ordinary modification. {ex.Message}");
                return null;
            }

            if (ignored != null)
            {
                Warn($"Read the glyco modification '{originalId}' in {glycoFile} as the glycan \"{composition}\", " +
                    $"ignoring \"{ignored}\" after it. If that was meant to be part of the glycan, fix the ID: " +
                    "a composition is a name and a count repeated, e.g. HexNAc(2)Hex(5)NeuAc(1).");
            }
            return kind;
        }

        private static void LoadDigestionAgents()
        {
            // Seed first, then load: the template is header-only, so a freshly seeded file contributes
            // nothing and the two steps are independent. See CustomDataFile for the recipe every custom
            // file follows.
            SeedCustomProteaseFile();

            CustomDataFile.EnsureExists(CustomRnasePath,
                () => CustomDataFile.BannerAndHeaderFrom(typeof(RnaseDictionary).Assembly,
                    EmbeddedRnasesResourceName, "Name\t"),
                "custom rnase");

            if (File.Exists(CustomProteasePath))
            {
                try
                {
                    var result = ProteaseDictionary.LoadAndMergeCustomProteases(CustomProteasePath, ProteaseMods);
                    ReportSkippedCustomEntries(result.Skipped, "protease", CustomProteasePath);
                }
                catch (Exception e)
                {
                    throw new MetaMorpheusException($"Error loading custom proteases with error message: {e.Message}", e);
                }
            }

            if (File.Exists(CustomRnasePath))
            {
                try
                {
                    var result = RnaseDictionary.LoadAndMergeCustomRnases(CustomRnasePath);
                    ReportSkippedCustomEntries(result.Skipped, "rnase", CustomRnasePath);
                }
                catch (Exception e)
                {
                    throw new MetaMorpheusException($"Error loading custom rnases with error message: {e.Message}", e);
                }
            }
        }

        private static void SeedCustomProteaseFile()
        {
            CustomDataFile.EnsureExists(CustomProteasePath,
                () => CustomDataFile.BannerAndHeaderFrom(typeof(ProteaseDictionary).Assembly,
                    EmbeddedProteasesResourceName, "Name\t"),
                "custom protease");
        }

        /// <summary>
        /// Adds a fully specific protease to the user's custom file and to this session.
        /// </summary>
        /// <remarks>
        /// mzLib reads the new file before it replaces the user's, because one row it cannot read makes
        /// <see cref="LoadDigestionAgents"/> throw at every later startup. On any failure the file and the
        /// session are left as they were.
        /// </remarks>
        /// <param name="cleavageModification">The IdWithMotif of one of <see cref="ProteaseMods"/>, or empty.</param>
        /// <exception cref="MetaMorpheusException">The protease was not added.</exception>
        public static void AddCustomProtease(string name, string motif, string psiMsAccession, string psiMsName, string cleavageModification)
        {
            string candidatePath = CustomProteasePath + ".tmp";
            IReadOnlyList<string> added = Array.Empty<string>();
            try
            {
                SeedCustomProteaseFile();

                // The user's bytes are kept as they are, and a hand-edited file may not end in a line break.
                byte[] existing = File.ReadAllBytes(CustomProteasePath);
                string lineBreak = existing.Length == 0 || existing[^1] == '\n' ? "" : Environment.NewLine;
                string row = string.Join("\t", name, motif, "full", psiMsAccession, psiMsName, cleavageModification);
                File.WriteAllBytes(candidatePath, existing);
                File.AppendAllText(candidatePath, lineBreak + row + Environment.NewLine);

                added = ProteaseDictionary.LoadAndMergeCustomProteases(candidatePath, ProteaseMods).Added;
                if (!added.Contains(name))
                {
                    throw new MetaMorpheusException($"a protease named '{name}' is already loaded.");
                }
                File.Move(candidatePath, CustomProteasePath, overwrite: true);
            }
            catch (Exception e)
            {
                foreach (string addedName in added)
                {
                    ProteaseDictionary.Dictionary.Remove(addedName);
                }
                File.Delete(candidatePath);
                throw new MetaMorpheusException($"Could not add the protease to {CustomProteasePath}: {e.Message}", e);
            }
        }

        /// <summary>
        /// mzLib refuses to let a custom digestion agent shadow one already loaded, and reports the
        /// collision through <c>CustomDigestionAgentLoadResult.Skipped</c> rather than throwing, specifically
        /// so the caller can tell the user. Nothing consumed that before, so a user who named a custom
        /// protease "trypsin" got silence and a protease that was not theirs.
        /// </summary>
        /// <remarks>
        /// The message deliberately does not say a BUILT-IN owns the name. mzLib documents <c>Skipped</c> as
        /// three cases it "intentionally" does not distinguish: the name is in the embedded resource, it was
        /// loaded by an earlier call, or an earlier file in the same batch added it. Production reaches only
        /// the first -- <see cref="SetUpGlobalVariables"/> runs once per process and passes one file -- but a
        /// second run in the same process merges into mzLib's static dictionary again, and every one of the
        /// user's own entries comes back skipped. Naming the cause would then be wrong, and the test suite is
        /// exactly where that happens.
        /// </remarks>
        private static void ReportSkippedCustomEntries(IReadOnlyList<string> skipped, string kind, string path)
        {
            if (skipped == null || skipped.Count == 0)
            {
                return;
            }

            Warn($"{skipped.Count} custom {kind}(s) in {Path.GetFileName(path)} were ignored because the "
                + $"name was already taken: {string.Join(", ", skipped.Select(p => "'" + p + "'"))}. The "
                + $"definition already loaded is kept and the custom one discarded. Rename them in {path} "
                + $"if you meant to define your own.");
        }

        private static void Warn(string v)
        {
            WarnHandler?.Invoke(null, new StringEventArgs(v, null));
        }
    }
}
