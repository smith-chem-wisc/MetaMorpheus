using EngineLayer;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using SdrfSearchDesign = Readers.SdrfSearchDesign;
using SdrfSearchDesignOptions = Readers.SdrfSearchDesignOptions;
using MzLibIsobaricMassTag = Omics.Modifications.IsobaricMassTag;

namespace TaskLayer
{
    /// <summary>
    /// What the user stated about an SDRF's design, outside the SDRF: the condition (columns, one condition, or files
    /// whose factor nobody stated as their own condition) and where each file's plex is written. The command line fills
    /// it from its --sdrf... switches. A grouping left empty here is the one stated when MetaMorpheus last wrote the
    /// design, kept in its <see cref="SdrfDesignMarker"/>, or else every factor value column; <see cref="EveryFactorValueColumn"/>
    /// states that default, so that a kept grouping is not used again.
    /// </summary>
    public sealed record SdrfDesignStatements
    {
        public IReadOnlyList<string> ConditionColumns { get; init; } = Array.Empty<string>();
        public string SingleCondition { get; init; }
        public bool UnknownFactorIsOwnCondition { get; init; }

        /// <summary>
        /// The condition is every factor value column, stated, with no <see cref="ConditionColumns"/> or <see cref="SingleCondition"/>.
        /// SDRF GROUPING in the GUI always states a grouping; the command line has no switch for this one.
        /// </summary>
        public bool EveryFactorValueColumn { get; init; }
        public string PlexColumn { get; init; }
        public string PlexPattern { get; init; }
        public string SinglePlex { get; init; }

        internal bool StatesGrouping =>
            EveryFactorValueColumn || ConditionColumns.Any() || SingleCondition != null || UnknownFactorIsOwnCondition;
    }

    /// <summary>
    /// How a front end names the ways to state a grouping, for the lines <see cref="SdrfAutomaticDesign.Resolve"/> writes:
    /// the command line names its switches, the GUI its own controls.
    /// </summary>
    public sealed record SdrfDesignWording
    {
        /// <summary>Lines added after mzLib's report, saying how to answer a refusal it names (may return empty).</summary>
        public Func<SdrfSearchDesign, string> ReportHint { get; init; } = _ => string.Empty;

        /// <summary>
        /// The end of the line saying a grouping stated for an earlier run is used again: how to state another, or go back
        /// to every factor value column.
        /// </summary>
        public string HowToStateAnotherGrouping { get; init; } =
            "To make it again from every factor value column, delete the design file.";
    }

    /// <summary>
    /// The SDRF beside a run's spectra files, for that run only. The runner (<see cref="EverythingRunnerEngine"/>) hands it
    /// to every search task as <see cref="MetaMorpheusTask.RunSdrf"/>, as it hands them
    /// <see cref="MetaMorpheusTask.AcquiredSpectraFiles"/>: it is never written to a task file, and the task's own settings
    /// stay as the user saved them. A task's own <see cref="SearchParameters.InputSdrfPath"/> still wins.
    /// </summary>
    /// <param name="SdrfPath">The SDRF, as a full path.</param>
    /// <param name="Provenance">
    /// The line results.txt carries when the run's experimental design was written from this SDRF (which SDRF, by sha256,
    /// and how the condition was built); null when it was not.
    /// </param>
    public sealed record SdrfForRun(string SdrfPath, string Provenance)
    {
        /// <summary>The input SDRF a search reads: the task's own when it names one, else the run's SDRF (or null).</summary>
        public static string InputSdrfPathFor(SearchParameters searchParameters, SdrfForRun runSdrf) =>
            !string.IsNullOrWhiteSpace(searchParameters?.InputSdrfPath) ? searchParameters.InputSdrfPath : runSdrf?.SdrfPath;

        /// <summary>
        /// Whether a search writes its own SDRF: when the task asks for it, and whenever the run has an SDRF beside its
        /// spectra files (QuantProject, ruled 2026-11-07).
        /// </summary>
        public static bool WritesSdrfFor(SearchParameters searchParameters, SdrfForRun runSdrf) =>
            searchParameters?.WriteSdrf == true || runSdrf != null;
    }

    /// <summary>What <see cref="SdrfAutomaticDesign.Resolve"/> did, and what a front end has to tell the user.</summary>
    public sealed class SdrfDesignOutcome
    {
        internal SdrfDesignOutcome(List<string> messages, string refusal, string sdrfPath, string designPath,
            string provenance = null, bool stopsTheRun = false)
        {
            Messages = messages;
            Refusal = refusal;
            SdrfPath = sdrfPath;
            DesignPath = designPath;
            RunSdrf = sdrfPath == null ? null : new SdrfForRun(sdrfPath, provenance);
            StopsTheRun = stopsTheRun;
        }

        /// <summary>The lines to show, in order (nothing when no SDRF is beside the spectra files).</summary>
        public IReadOnlyList<string> Messages { get; }

        /// <summary>
        /// Why no design could be made from the SDRF, when one should have been; null otherwise. A front end handles it as
        /// a design file it cannot read: stop when normalizing, otherwise ask whether to continue without a design; and
        /// stop whatever the normalization when <see cref="StopsTheRun"/> is set.
        /// </summary>
        public string Refusal { get; }

        /// <summary>
        /// True when the run must stop whether or not it normalizes: a design MetaMorpheus wrote from the SDRF before no
        /// longer fits and could not be removed, so a run that went on "without a design" would still read it and quantify
        /// with it (Alexander-Sol's review of #2980). A front end then neither continues nor asks. Set only with a
        /// <see cref="Refusal"/>.
        /// </summary>
        public bool StopsTheRun { get; }

        /// <summary>The SDRF beside the spectra files, as a full path; null when there is none (or several).</summary>
        public string SdrfPath { get; }

        /// <summary>The design written from the SDRF; null when none was.</summary>
        public string DesignPath { get; }

        /// <summary>
        /// The SDRF for the run, which a front end passes to <see cref="EverythingRunnerEngine"/>; null when there is none
        /// (or several). Given even when no design was made from it, so the search's own SDRF still copies its samples.
        /// </summary>
        public SdrfForRun RunSdrf { get; }

        /// <summary>
        /// Whether a run may start, in the words of <see cref="ExperimentalDesignCheck"/>, so the GUI's Run button handles
        /// a refusal as it handles a design file it cannot read: with no <see cref="Refusal"/>, go on; with
        /// <see cref="StopsTheRun"/> or normalization asked for, stop; otherwise ask whether to continue without a design.
        /// </summary>
        public ExperimentalDesignVerdict VerdictFor(bool normalizationRequested) =>
            Refusal == null ? ExperimentalDesignVerdict.Proceed
            : StopsTheRun || normalizationRequested ? ExperimentalDesignVerdict.Refuse
            : ExperimentalDesignVerdict.AskToContinueWithoutDesign;
    }

    /// <summary>
    /// The automatic design (QuantProject gap AUTODESIGN, ruled 2026-11-07, 2026-11-11 and 2026-11-13): when an SDRF is
    /// beside the spectra files (in the first spectra file's folder, named by <see cref="IsSdrfFileName"/>), the run's
    /// experimental design is made from it, and the search's own SDRF is filled from it. With no SDRF there nothing
    /// changes. Shared by the command line and the GUI, which only show the <see cref="SdrfDesignOutcome"/>; it runs before
    /// the run's design check, which then reads the design written here exactly as it reads one the user wrote.
    ///
    /// <list type="bullet">
    /// <item>The SDRF is returned for the run (<see cref="SdrfDesignOutcome.RunSdrf"/>); the front end passes it to the
    /// runner, which hands it to every search task for that run only, so the search's own SDRF is written and carries
    /// every sample fact the input has. The tasks themselves are never changed. A task that names a different SDRF of its
    /// own keeps it, and a line says so.</item>
    /// <item>The design is read with mzLib's SdrfSearchDesign, for exactly the spectra files given. Its condition comes
    /// from <see cref="SdrfDesignStatements"/> when they state one, else from the grouping stated when MetaMorpheus last
    /// wrote this design (kept in its marker, and said when used), else from every factor value column. The kit is the
    /// search tasks' multiplex label; the plex is read from a stated column, pattern or single plex, else from the SDRF's
    /// <see cref="DefaultPlexColumn"/>.</item>
    /// <item>The design is written beside the first spectra file with a <see cref="SdrfDesignMarker"/> holding its and
    /// the SDRF's sha256 (QP-S41). A design already there that the marker shows MetaMorpheus wrote, unedited, is written
    /// again for this run's files; any other design there is the user's, is used as is and never touched, and a line says
    /// the SDRF was not read for it.</item>
    /// <item>A design that cannot be made (refused, unreadable, two SDRFs, search tasks of different kits, or a design or
    /// marker that cannot be written) is returned as a <see cref="SdrfDesignOutcome.Refusal"/>. Nothing is written then,
    /// and a design MetaMorpheus wrote before, which no longer fits, is removed with its marker; a grouping the marker kept
    /// goes with it, and a line says so. When that design cannot be removed, the run stops whatever its normalization
    /// (<see cref="SdrfDesignOutcome.StopsTheRun"/>), because going on would quantify with it. The SDRF is never
    /// edited.</item>
    /// <item>Two SDRFs are never chosen between, but they are refused only where a design would be made from one: a search
    /// that quantifies nothing, and a design that is the user's, go on as with no SDRF.</item>
    /// </list>
    /// </summary>
    public static class SdrfAutomaticDesign
    {
        /// <summary>The ending every SDRF file name carries (the SDRF-Proteomics specification's).</summary>
        public const string SdrfFileEnding = ".sdrf.tsv";

        /// <summary>
        /// A file named just this is an SDRF too (QuantProject, ruled 2026-11-13). It lacks the dot
        /// <see cref="SdrfFileEnding"/> starts with, and it is the name a person most often gives one, so missing it would
        /// make no design and say nothing.
        /// </summary>
        public const string SdrfBareFileName = "sdrf.tsv";

        /// <summary>
        /// TMT16 has no multiplex label of its own in MetaMorpheus: its channels are TMT18's first sixteen, so the file is
        /// one a TMT18 run reads as is. Said, so the search is not set to a label that is not there.
        /// </summary>
        public const string Tmt16Note = "TMT16 is searched in MetaMorpheus with its TMT18 multiplex label (TMTpro, the same reagent). "
            + "This design is read as is by such a run; channels 134C and 135N stay empty.";

        /// <summary>
        /// The column a TMT SDRF's plex is read from when no plex source is stated (QuantProject, ruled 2026-11-13): the
        /// column PXReprise writes in every TMT SDRF it drafts. A fixed column name is the SDRF stating the plex, not
        /// MetaMorpheus guessing it; a stated column, file-name pattern or single plex wins over it.
        /// </summary>
        public const string DefaultPlexColumn = "comment[plex]";

        /// <summary>
        /// The SDRF's own spelling of <see cref="DefaultPlexColumn"/> (case ignored), or null when it has no such column or
        /// cannot be read (the SDRF reader then says why).
        /// </summary>
        public static string DefaultPlexColumnIn(string sdrfPath) =>
            HeaderOf(sdrfPath).FirstOrDefault(c => string.Equals(c, DefaultPlexColumn, StringComparison.OrdinalIgnoreCase));

        /// <summary>
        /// Where a TMT design's plex is read: the stated column, pattern or single plex when one is stated, otherwise the
        /// SDRF's <see cref="DefaultPlexColumn"/> when it has one, otherwise nothing (mzLib then refuses, naming what is
        /// missing; <see cref="DefaultPlexNote"/> adds that comment[plex] was looked for).
        /// </summary>
        public static (string Column, string Pattern, string SinglePlex) PlexSource(string sdrfPath, string column, string pattern,
            string singlePlex) =>
            PlexIsStated(column, pattern, singlePlex)
                ? (column, pattern, singlePlex)
                : (DefaultPlexColumnIn(sdrfPath), null, null);

        /// <summary>True when the user stated where the plex is read: a column, a file-name pattern or a single plex.</summary>
        public static bool PlexIsStated(string column, string pattern, string singlePlex) =>
            column != null || pattern != null || singlePlex != null;

        /// <summary>
        /// A line saying where an isobaric design's plex came from when the user stated none (empty otherwise). mzLib's report
        /// calls any plex column it is given "declared", so without this line a plex MetaMorpheus chose reads as the user's.
        /// When the SDRF has no comment[plex], mzLib refuses (no plex source was declared), and the line says comment[plex]
        /// was looked for; otherwise it says comment[plex] was read.
        /// </summary>
        public static string DefaultPlexNote(SdrfSearchDesign design, bool isobaric, bool plexStated)
        {
            if (!isobaric || plexStated)
                return string.Empty;
            return design.Refusals.Any(r => r.StartsWith("No plex source was declared", StringComparison.Ordinal))
                ? $"The SDRF has no {DefaultPlexColumn} column, which MetaMorpheus reads for the plex when none is named."
                    + Environment.NewLine
                : $"No plex source was named, so MetaMorpheus read the plex from the SDRF's {DefaultPlexColumn} column."
                    + Environment.NewLine;
        }

        /// <summary>
        /// True for a file the automatic design reads as an SDRF: a name ending <see cref="SdrfFileEnding"/>, or exactly
        /// <see cref="SdrfBareFileName"/>. Case is ignored.
        /// </summary>
        public static bool IsSdrfFileName(string path)
        {
            string name = Path.GetFileName(path);
            // macOS leaves an AppleDouble file named ._<name> beside a file it copies to some drives and shares; it is
            // metadata, not an SDRF (pcruzparri's review of #2980).
            if (name.StartsWith("._", StringComparison.Ordinal))
                return false;
            return name.EndsWith(SdrfFileEnding, StringComparison.OrdinalIgnoreCase)
                || string.Equals(name, SdrfBareFileName, StringComparison.OrdinalIgnoreCase);
        }

        /// <summary>
        /// True for a file the GUI recognises when it is dropped, though it adds nothing to the run itself: an SDRF, an
        /// experimental design file, or the marker. Each is read from the spectra files' folder, never from where it was
        /// dropped (QuantProject, ruled 2026-11-13).
        /// </summary>
        public static bool IsDesignOrSdrfFile(string path)
        {
            string name = Path.GetFileName(path);
            return IsSdrfFileName(path)
                || string.Equals(name, GlobalVariables.ExperimentalDesignFileName, StringComparison.OrdinalIgnoreCase)
                || string.Equals(name, GlobalVariables.TmtExperimentalDesignFileName, StringComparison.OrdinalIgnoreCase)
                || string.Equals(name, SdrfDesignMarker.FileName, StringComparison.OrdinalIgnoreCase);
        }

        /// <summary>
        /// The line to show for a dropped SDRF or design file that is not in <paramref name="designDirectory"/>, and so is
        /// not used; null when it is there.
        /// </summary>
        /// <param name="path">The dropped file.</param>
        /// <param name="designDirectory">The first checked spectra file's folder; null when no spectra file is checked.</param>
        public static string NoteForDroppedFile(string path, string designDirectory)
        {
            string folder = Path.GetDirectoryName(Path.GetFullPath(path));
            if (designDirectory != null && string.Equals(folder, Path.TrimEndingDirectorySeparator(Path.GetFullPath(designDirectory)),
                    StringComparison.OrdinalIgnoreCase))
            {
                return null;
            }
            return $"{Path.GetFileName(path)} is not used: SDRF and experimental design files are read from the folder of the first "
                + "spectra file" + (designDirectory != null ? $" ({designDirectory}), and it is in {folder}." : ", and no spectra file is checked.");
        }

        /// <summary>
        /// The SDRF's factor value columns, each by the name inside its brackets (<c>genotype</c> for
        /// <c>factor value[genotype]</c>), in the SDRF's order: the names a grouping states, as the command line's
        /// --sdrfCondition does (mzLib's SdrfSearchDesign reads <c>genotype</c> as <c>factor value[genotype]</c>). Empty when
        /// the SDRF has none or cannot be read.
        /// </summary>
        public static IReadOnlyList<string> FactorValueColumnsIn(string sdrfPath)
        {
            const string prefix = Readers.SdrfLabelFreeDesign.FactorValuePrefix;
            return HeaderOf(sdrfPath)
                .Where(c => c.StartsWith(prefix, StringComparison.OrdinalIgnoreCase) && c.EndsWith(']') && c.Length > prefix.Length + 1)
                .Select(c => c.Substring(prefix.Length, c.Length - prefix.Length - 1))
                .Distinct(StringComparer.Ordinal)
                .ToList();
        }

        /// <summary>
        /// The kit an SDRF's channel labels name, for the GUI when spectra files are added and no search task need be loaded
        /// yet (QuantProject, ruled 2026-11-13): every <c>comment[label]</c> cell a label-free sample is label-free (true,
        /// <paramref name="tag"/> null); otherwise the kit with the fewest channels that holds every label, as mzLib's label
        /// table reads them (TMT10's <c>TMT131</c> and TMT11's <c>TMT131N</c> are told apart there). False, with the reason,
        /// when the SDRF has no label column, mixes label-free and labelled rows, or names labels no one kit holds. A run
        /// makes the design again with its search task's own label.
        /// </summary>
        public static bool GuessIsobaricKit(string sdrfPath, out MzLibIsobaricMassTag tag, out string undecided)
        {
            tag = null;
            undecided = null;
            const string labelColumn = Readers.SdrfLabelFreeDesign.LabelColumn;
            const string labelFree = "label free sample"; // the SDRF-Proteomics term, as mzLib's label-free reader reads it

            List<string> labels;
            try
            {
                var lines = File.ReadLines(sdrfPath).Where(l => l.Length > 0).ToList();
                var header = lines.Count == 0 ? Array.Empty<string>() : lines[0].TrimStart((char)0xFEFF).Split('\t');
                int column = Array.FindIndex(header, h => string.Equals(h.Trim(), labelColumn, StringComparison.OrdinalIgnoreCase));
                if (column < 0)
                {
                    undecided = $"The SDRF {sdrfPath} has no {labelColumn} column, so its kit cannot be told.";
                    return false;
                }
                labels = lines.Skip(1).Select(l => l.Split('\t')).Where(cells => cells.Length > column)
                    .Select(cells => cells[column].Trim()).Where(c => c.Length > 0)
                    .Distinct(StringComparer.OrdinalIgnoreCase).ToList();
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
                undecided = $"The SDRF {sdrfPath} cannot be read: {e.Message}";
                return false;
            }

            int labelFreeCount = labels.Count(l => l.IndexOf(labelFree, StringComparison.OrdinalIgnoreCase) >= 0);
            if (labels.Count > 0 && labelFreeCount == labels.Count)
            {
                return true;
            }
            if (labelFreeCount > 0 || labels.Count == 0)
            {
                undecided = $"The SDRF {sdrfPath} " + (labels.Count == 0 ? "names no labels" : "mixes label-free and labelled rows")
                    + ", so its kit cannot be told.";
                return false;
            }

            var kit = Enum.GetValues<Omics.Modifications.IsobaricMassTagType>()
                .OrderBy(k => MzLibIsobaricMassTag.GetReporterIonLabels(k).Count)
                .Cast<Omics.Modifications.IsobaricMassTagType?>()
                .FirstOrDefault(k => labels.All(l => Readers.SdrfIsobaricLabels.TryGetChannel(k.Value, l, out _)));
            if (kit == null || !MzLibIsobaricMassTag.TryGetIsobaricMassTag(kit.Value, out tag))
            {
                undecided = $"No isobaric kit holds every label the SDRF {sdrfPath} names ({string.Join(", ", labels)}), so its kit cannot be told.";
                tag = null;
                return false;
            }
            return true;
        }

        /// <summary>The SDRF's header cells, trimmed; empty when it cannot be read (the SDRF reader then says why).</summary>
        private static string[] HeaderOf(string sdrfPath)
        {
            try
            {
                return (File.ReadLines(sdrfPath).FirstOrDefault() ?? string.Empty).TrimStart((char)0xFEFF).Split('\t')
                    .Select(c => c.Trim()).ToArray();
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
            {
                return Array.Empty<string>();
            }
        }

        /// <summary>
        /// Makes the run's design from the SDRF beside the spectra files, when there is one (see the class summary), and says
        /// what it did. Changes only the design files beside the spectra; never the search tasks or the SDRF.
        /// </summary>
        /// <param name="designDirectory">The folder of the first spectra file, where a run reads its design.</param>
        /// <param name="spectraFilePaths">Full paths of the spectra files this run will search.</param>
        /// <param name="searchTasks">The run's search tasks, by name; the design serves them all.</param>
        /// <param name="stated">What the user stated outside the SDRF and the tasks (the command line's switches).</param>
        /// <param name="wording">How the front end names the ways to state a grouping.</param>
        public static SdrfDesignOutcome Resolve(string designDirectory, List<string> spectraFilePaths,
            IReadOnlyList<(string Name, SearchTask Task)> searchTasks, SdrfDesignStatements stated, SdrfDesignWording wording)
        {
            stated ??= new SdrfDesignStatements();
            wording ??= new SdrfDesignWording();
            var messages = new List<string>();

            if (searchTasks.Count == 0)
            {
                return new SdrfDesignOutcome(messages, null, null, null);
            }

            var sdrfs = SdrfFilesIn(designDirectory);
            if (sdrfs.Count == 0)
            {
                return new SdrfDesignOutcome(messages, null, null, null);
            }

            // Which SDRF, when a folder holds several, is not ruled (QuantProject, 2026-11-07): one is kept per group of
            // files. So none is guessed, and none goes to the search; they are refused below only where a design would be
            // made from one (pcruzparri's review of #2980).
            string sdrf = sdrfs.Count == 1 ? Path.GetFullPath(sdrfs[0]) : null;
            string several = Several(sdrfs);
            if (sdrf != null)
            {
                NoteSdrfForSearchTasks(sdrf, searchTasks, messages);
            }

            // A search that quantifies nothing reads no design; the kit is read from the tasks that quantify.
            var quantifying = searchTasks
                .Where(t => t.Task.SearchParameters.DoLabelFreeQuantification || t.Task.SearchParameters.DoMultiplexQuantification)
                .ToList();
            if (quantifying.Count == 0)
            {
                if (several != null)
                {
                    messages.Add(several + ", so neither is given to the search.");
                }
                return new SdrfDesignOutcome(messages, null, sdrf, null);
            }

            if (!TryFindOurDesign(designDirectory, sdrf, sdrfs.Count, messages, out string existing, out var ourMarker))
            {
                return new SdrfDesignOutcome(messages, null, sdrf, null);
            }
            string removeOurs = ourMarker != null ? existing : null;

            if (several != null)
            {
                return RefuseSeveral(messages, several, removeOurs, designDirectory, ourMarker);
            }

            var grouping = ReadGrouping(stated, ourMarker, wording, messages);

            var kits = quantifying
                .Select(t => t.Task.SearchParameters.DoMultiplexQuantification ? t.Task.SearchParameters.MultiplexModId ?? string.Empty : null)
                .Distinct()
                .ToList();
            if (kits.Count > 1)
            {
                return Refuse(messages,
                    "The search tasks quantify differently (" + string.Join(", ", quantifying.Select(t => t.Name + ": "
                        + (t.Task.SearchParameters.DoMultiplexQuantification ? t.Task.SearchParameters.MultiplexModId : "label-free")))
                    + "), and one experimental design cannot serve them all, so none was made from the SDRF.",
                    null, sdrf, removeOurs, designDirectory, ourMarker);
            }

            MzLibIsobaricMassTag tag = null;
            if (kits[0] != null && !MzLibIsobaricMassTag.TryGetIsobaricMassTag(kits[0], GlobalVariables.AllModsKnown, out tag))
            {
                return Refuse(messages,
                    $"The search's multiplex label '{kits[0]}' is not an isobaric kit mzLib knows, so the SDRF's channels cannot be read.",
                    null, sdrf, removeOurs, designDirectory, ourMarker);
            }

            return MakeDesign(designDirectory, spectraFilePaths, sdrf, tag, grouping, stated, wording, existing, ourMarker, messages);
        }

        /// <summary>
        /// The GUI's automatic design (QuantProject, ruled 2026-11-13): when spectra files are added, before any search task
        /// need be loaded, and when the user states a grouping for it (the GUI's SDRF GROUPING). The SDRF, design and marker
        /// rules are <see cref="Resolve"/>'s; the kit is guessed from the SDRF's channel labels (<see cref="GuessIsobaricKit"/>),
        /// and Run makes the design again with the search tasks' own label. A design that cannot be made is a
        /// <see cref="SdrfDesignOutcome.Refusal"/> for the GUI to show; a kit that cannot be guessed leaves the design to Run.
        /// </summary>
        /// <param name="designDirectory">The folder of the first checked spectra file, where a run reads its design.</param>
        /// <param name="spectraFilePaths">Full paths of the checked spectra files.</param>
        /// <param name="stated">The grouping the user states now; empty or null keeps the one kept with the design, if any.</param>
        /// <param name="wording">How the front end names the ways to state a grouping.</param>
        public static SdrfDesignOutcome ResolveOnAddingFiles(string designDirectory, List<string> spectraFilePaths,
            SdrfDesignStatements stated, SdrfDesignWording wording)
        {
            stated ??= new SdrfDesignStatements();
            wording ??= new SdrfDesignWording();
            var messages = new List<string>();

            var sdrfs = spectraFilePaths.Count == 0 ? new List<string>() : SdrfFilesIn(designDirectory);
            if (sdrfs.Count == 0)
            {
                return new SdrfDesignOutcome(messages, null, null, null);
            }

            string sdrf = sdrfs.Count == 1 ? Path.GetFullPath(sdrfs[0]) : null;
            if (!TryFindOurDesign(designDirectory, sdrf, sdrfs.Count, messages, out string existing, out var ourMarker))
            {
                return new SdrfDesignOutcome(messages, null, sdrf, null);
            }

            string several = Several(sdrfs);
            if (several != null)
            {
                return RefuseSeveral(messages, several, ourMarker != null ? existing : null, designDirectory, ourMarker);
            }

            if (!GuessIsobaricKit(sdrf, out var tag, out string undecided))
            {
                messages.Add(undecided + " The experimental design is made from the SDRF at Run, with the search tasks' multiplex label."
                    + (stated.StatesGrouping ? " The grouping stated now is not kept: it is kept with a design, and none was written." : string.Empty));
                return new SdrfDesignOutcome(messages, null, sdrf, null);
            }

            var grouping = ReadGrouping(stated, ourMarker, wording, messages);
            return MakeDesign(designDirectory, spectraFilePaths, sdrf, tag, grouping, stated, wording, existing, ourMarker, messages);
        }

        /// <summary>
        /// The SDRF whose design the user can group (the GUI's SDRF GROUPING): the one SDRF beside the spectra files, with the
        /// grouping kept with the design MetaMorpheus last wrote from it, unedited (<paramref name="kept"/>, null when none).
        /// False, saying why, when there is no SDRF there, there are several, or the design there is the user's, so the SDRF
        /// is not read for it.
        /// </summary>
        public static bool TryFindSdrfToGroup(string designDirectory, out string sdrf, out SdrfDesignMarker kept, out string whyNot)
        {
            sdrf = null;
            kept = null;
            var sdrfs = SdrfFilesIn(designDirectory);
            if (sdrfs.Count != 1)
            {
                whyNot = sdrfs.Count == 0
                    ? $"No SDRF is beside the first checked spectra file (in {designDirectory}), so no experimental design is made from one."
                    : Several(sdrfs) + ", so no experimental design is made from one. Keep beside the spectra files only the SDRF that describes them.";
                return false;
            }

            var messages = new List<string>();
            if (!TryFindOurDesign(designDirectory, Path.GetFullPath(sdrfs[0]), 1, messages, out _, out kept))
            {
                whyNot = messages.Count > 0
                    ? messages[0] + " Delete it to make the design from the SDRF."
                    : $"Both {GlobalVariables.ExperimentalDesignFileName} and {GlobalVariables.TmtExperimentalDesignFileName} are beside "
                        + "the spectra files, and a run refuses both; delete the one that does not describe them.";
                return false;
            }
            sdrf = Path.GetFullPath(sdrfs[0]);
            whyNot = null;
            return true;
        }

        /// <summary>The SDRFs in <paramref name="designDirectory"/> (<see cref="IsSdrfFileName"/>), by name.</summary>
        private static List<string> SdrfFilesIn(string designDirectory) =>
            Directory.GetFiles(designDirectory).Where(IsSdrfFileName).OrderBy(f => f, StringComparer.OrdinalIgnoreCase).ToList();

        /// <summary>The start of the line saying the folder holds several SDRFs; null with one.</summary>
        private static string Several(List<string> sdrfs) => sdrfs.Count < 2
            ? null
            : $"{sdrfs.Count} SDRF files are beside the spectra files ({string.Join(", ", sdrfs.Select(Path.GetFileName))}), "
                + "and MetaMorpheus does not choose between them";

        /// <summary>Several SDRFs where a design would be made from one: refused, never chosen between.</summary>
        private static SdrfDesignOutcome RefuseSeveral(List<string> messages, string several, string removeOurs, string designDirectory,
            SdrfDesignMarker ourMarker) =>
            Refuse(messages, several + ", so no experimental design was made from an SDRF. Keep beside the spectra files "
                + "only the SDRF that describes them.", null, null, removeOurs, designDirectory, ourMarker);

        /// <summary>
        /// The design already beside the spectra files. True when one may be made from the SDRF: none is there, or the one
        /// there is MetaMorpheus's and unedited (<paramref name="ourMarker"/> is then its marker). False when both kinds are
        /// there (the design check stops the run, and neither is ours to choose between), or when the design is the user's,
        /// which is used as is: a line says the SDRF is not read for it.
        /// </summary>
        private static bool TryFindOurDesign(string designDirectory, string sdrf, int sdrfCount, List<string> messages,
            out string existing, out SdrfDesignMarker ourMarker)
        {
            var present = new[] { GlobalVariables.ExperimentalDesignFileName, GlobalVariables.TmtExperimentalDesignFileName }
                .Select(name => Path.Combine(designDirectory, name))
                .Where(File.Exists)
                .ToList();
            existing = present.Count == 1 ? present[0] : null;
            ourMarker = null;
            if (present.Count > 1)
            {
                return false;
            }

            var marker = SdrfDesignMarker.ReadFrom(designDirectory);
            bool ours = existing != null && marker != null
                && string.Equals(marker.DesignFileName, Path.GetFileName(existing), StringComparison.Ordinal)
                && marker.DescribesUneditedDesignIn(designDirectory);
            if (existing != null && !ours)
            {
                messages.Add($"{Path.GetFileName(existing)} is beside the spectra files and was not written by MetaMorpheus from an SDRF, "
                    + "or was edited since, so it is the design; "
                    + (sdrf != null ? $"the SDRF beside it ({sdrf}) is not read for the design." : $"the {sdrfCount} SDRF files beside it are not read."));
                return false;
            }
            ourMarker = ours ? marker : null;
            return true;
        }

        /// <summary>
        /// Reads the design from the SDRF for <paramref name="spectraFilePaths"/>, with <paramref name="tag"/>'s channels and
        /// <paramref name="grouping"/>'s condition, and writes it beside the spectra with its marker, or refuses (see the class
        /// summary). Shared by <see cref="Resolve"/> and <see cref="ResolveOnAddingFiles"/>.
        /// </summary>
        /// <param name="existing">The design already beside the spectra files, or null.</param>
        /// <param name="ourMarker">Its marker when MetaMorpheus wrote it and nobody edited it since; null otherwise.</param>
        private static SdrfDesignOutcome MakeDesign(string designDirectory, List<string> spectraFilePaths, string sdrf,
            MzLibIsobaricMassTag tag, SdrfGrouping grouping, SdrfDesignStatements stated, SdrfDesignWording wording, string existing,
            SdrfDesignMarker ourMarker, List<string> messages)
        {
            bool ours = ourMarker != null;
            string removeOurs = ours ? existing : null;
            var plex = tag != null
                ? PlexSource(sdrf, stated.PlexColumn, stated.PlexPattern, stated.SinglePlex)
                : (stated.PlexColumn, stated.PlexPattern, stated.SinglePlex);
            var options = new SdrfSearchDesignOptions
            {
                Tag = tag,
                PlexColumn = plex.Item1,
                PlexFileNamePattern = plex.Item2,
                SinglePlex = plex.Item3,
                ConditionColumns = grouping.Columns,
                SingleCondition = grouping.SingleCondition,
                UnknownFactorIsOwnCondition = grouping.UnknownIsOwnCondition,
            };
            var design = SdrfSearchDesign.Read(sdrf, spectraFilePaths, options);
            string report = design.Report()
                + DefaultPlexNote(design, tag != null, PlexIsStated(stated.PlexColumn, stated.PlexPattern, stated.SinglePlex))
                + wording.ReportHint(design);

            if (!design.IsValid)
            {
                return Refuse(messages,
                    $"An SDRF is beside the spectra files ({sdrf}), but no experimental design could be made from it, for the reasons above.",
                    report, sdrf, removeOurs, designDirectory, ourMarker);
            }

            string designPath = Path.Combine(designDirectory,
                tag != null ? GlobalVariables.TmtExperimentalDesignFileName : GlobalVariables.ExperimentalDesignFileName);
            SdrfDesignMarker newMarker;
            try
            {
                if (existing != null && existing != designPath)
                {
                    File.Delete(existing); // ours, unedited, and of the other kind: the search's label changed
                }
                design.WriteDesign(designPath);

                newMarker = new SdrfDesignMarker(Path.GetFileName(designPath), SdrfDesignMarker.ContentSha256Of(designPath), sdrf,
                    SdrfDesignMarker.Sha256Of(sdrf), DescribeCondition(design, grouping),
                    grouping.Columns, grouping.SingleCondition, grouping.UnknownIsOwnCondition);
                newMarker.WriteTo(designDirectory);
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
                // A spectra folder or design MetaMorpheus cannot write: refused like any design it cannot make, never a crash
                // (pcruzparri's review of #2980). Each file here is MetaMorpheus's: the user's design returned above.
                messages.Add(report.TrimEnd());
                messages.AddRange(RemoveOurs(new[] { designPath, existing }, designDirectory, out bool designLeft));
                return new SdrfDesignOutcome(messages,
                    $"An SDRF is beside the spectra files ({sdrf}), but the experimental design made from it could not be written there: "
                    + e.Message, sdrf, null, stopsTheRun: designLeft);
            }

            messages.Add(report.TrimEnd());
            if (tag?.TagType == Omics.Modifications.IsobaricMassTagType.TMT16)
            {
                messages.Add(Tmt16Note);
            }
            messages.Add($"Wrote {designPath} from the SDRF {sdrf}" + (ours ? ", again for this run's spectra files." : "."));
            return new SdrfDesignOutcome(messages, null, sdrf, designPath, newMarker.Describe());
        }

        /// <summary>
        /// A design that could not be made from the SDRF. A design MetaMorpheus wrote from the SDRF before, unedited, is
        /// removed with its marker first: it no longer fits, and the run must not quantify with it. When it cannot be
        /// removed, the run stops (<see cref="SdrfDesignOutcome.StopsTheRun"/>).
        /// </summary>
        private static SdrfDesignOutcome Refuse(List<string> messages, string why, string report, string sdrf, string removeOurs,
            string designDirectory, SdrfDesignMarker ourMarker)
        {
            if (report != null)
            {
                messages.Add(report.TrimEnd());
            }
            bool designLeft = false;
            if (removeOurs != null)
            {
                var notRemoved = RemoveOurs(new[] { removeOurs }, designDirectory, out designLeft);
                if (notRemoved.Count == 0)
                {
                    // The marker was the only place a stated grouping was kept, so the next run will not use it again unless
                    // it is stated again (pcruzparri's review of #2980).
                    messages.Add($"{removeOurs} was removed: MetaMorpheus wrote it from the SDRF before, and it no longer fits."
                        + (ourMarker?.StatesGrouping == true
                            ? $" The grouping kept with it ({DescribeGrouping(new SdrfGrouping(ourMarker.ConditionColumns.ToList(), ourMarker.SingleCondition, ourMarker.UnknownFactorIsOwnCondition))}) "
                                + "went with its marker; state it again for the next run."
                            : string.Empty));
                }
                else
                {
                    messages.AddRange(notRemoved);
                }
            }
            return new SdrfDesignOutcome(messages, why, sdrf, null, stopsTheRun: designLeft);
        }

        /// <summary>
        /// Removes designs MetaMorpheus wrote beside the spectra, then their marker, and returns a line for each file that
        /// could not be removed (empty when all are gone). The marker goes only once every design has: a design left
        /// without its marker would be taken for the user's by the next run and used as is, while with it the next run
        /// knows the design is MetaMorpheus's and makes it again or refuses again.
        /// </summary>
        /// <param name="designLeft">
        /// True when a design is still there. A run that went on would read it as its design and quantify with it, so the
        /// run stops (Alexander-Sol's review of #2980). A marker left without its design does not stop it: nothing reads one.
        /// </param>
        private static List<string> RemoveOurs(IEnumerable<string> designs, string designDirectory, out bool designLeft)
        {
            var notRemoved = designs
                .Where(p => p != null)
                .Distinct(StringComparer.OrdinalIgnoreCase)
                .Select(TryDelete)
                .Where(problem => problem != null)
                .Select(problem => problem + " A run that went on would read it as the design and quantify with it, so the run "
                    + "stops; remove it by hand.")
                .ToList();
            designLeft = notRemoved.Count > 0;
            if (!designLeft)
            {
                string markerProblem = TryDelete(SdrfDesignMarker.PathIn(designDirectory));
                if (markerProblem != null)
                {
                    notRemoved.Add(markerProblem);
                }
            }
            return notRemoved;
        }

        /// <summary>
        /// Deletes a file MetaMorpheus wrote beside the spectra (a file already gone is fine): null when it is gone, otherwise
        /// the line saying it could not be removed, and why.
        /// </summary>
        private static string TryDelete(string path)
        {
            try
            {
                File.Delete(path);
                return null;
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
                return $"{path} could not be removed: {e.Message}";
            }
        }

        /// <summary>The grouping the user states for a design made from an SDRF: the columns, one condition, or neither.</summary>
        private sealed record SdrfGrouping(List<string> Columns, string SingleCondition, bool UnknownIsOwnCondition);

        /// <summary>
        /// The grouping for the design: the one stated now (the command line's switches) when there is one; otherwise the one
        /// stated when MetaMorpheus last wrote this design, kept in its <paramref name="ourMarker"/> (a line says it is used
        /// again, and how to state another); otherwise every factor value column. One design serves the whole run, so the
        /// grouping belongs with the design, never with a search task (nbollis's review of #2980).
        /// </summary>
        /// <param name="ourMarker">The marker of a design MetaMorpheus wrote and nobody edited since; null otherwise.</param>
        private static SdrfGrouping ReadGrouping(SdrfDesignStatements stated, SdrfDesignMarker ourMarker, SdrfDesignWording wording,
            List<string> messages)
        {
            if (stated.StatesGrouping)
            {
                return new SdrfGrouping(stated.ConditionColumns.ToList(), stated.SingleCondition, stated.UnknownFactorIsOwnCondition);
            }

            if (ourMarker?.StatesGrouping == true)
            {
                var kept = new SdrfGrouping(ourMarker.ConditionColumns.ToList(), ourMarker.SingleCondition, ourMarker.UnknownFactorIsOwnCondition);
                messages.Add($"The grouping stated when MetaMorpheus last wrote {ourMarker.DesignFileName} from the SDRF is used again "
                    + $"({DescribeGrouping(kept)}), as {SdrfDesignMarker.FileName} records it. {wording.HowToStateAnotherGrouping}");
                return kept;
            }

            return new SdrfGrouping(new List<string>(), null, false);
        }

        private static string DescribeGrouping(SdrfGrouping g) =>
            (g.SingleCondition != null ? $"one condition, '{g.SingleCondition}'"
                : g.Columns.Count > 0 ? "columns " + string.Join(", ", g.Columns) : "every factor value column")
            + (g.UnknownIsOwnCondition ? ", unknown factors their own condition" : string.Empty);

        /// <summary>How the condition of a design was built, for its marker and results.txt: read or stated.</summary>
        private static string DescribeCondition(SdrfSearchDesign design, SdrfGrouping grouping)
        {
            string single = design.LabelFree?.SingleCondition ?? design.Isobaric?.SingleCondition;
            var columns = design.LabelFree?.ConditionColumns ?? design.Isobaric?.ConditionColumns ?? Array.Empty<string>();
            string text = single != null
                ? $"one condition, '{single}', stated by the user"
                : (grouping.Columns.Count > 0 ? "the column(s) the user named, " : "every factor value column, ") + string.Join(" + ", columns);
            return grouping.UnknownIsOwnCondition
                ? text + "; files whose factor nobody stated are a condition of their own, as stated by the user"
                : text;
        }

        /// <summary>
        /// Says what the SDRF beside the spectra files does to each search task in this run, which the runner hands it to
        /// (<see cref="SdrfForRun"/>): the search's own SDRF is written whether or not the task asked for it (QuantProject,
        /// ruled 2026-11-07), and a task naming another SDRF of its own keeps it. The tasks are not changed.
        /// </summary>
        private static void NoteSdrfForSearchTasks(string sdrf, IReadOnlyList<(string Name, SearchTask Task)> searchTasks,
            List<string> messages)
        {
            foreach (var (name, task) in searchTasks)
            {
                string own = task.SearchParameters.InputSdrfPath;
                if (!string.IsNullOrWhiteSpace(own)
                    && !string.Equals(Path.GetFullPath(own.Trim()), sdrf, StringComparison.OrdinalIgnoreCase))
                {
                    messages.Add($"{name} names its own InputSdrfPath ({Path.GetFullPath(own.Trim())}), not the SDRF beside the spectra "
                        + $"files ({sdrf}); the search's SDRF copies its samples from the task's own.");
                }

                if (!task.SearchParameters.WriteSdrf)
                {
                    messages.Add($"{name} writes the search's own SDRF, because an SDRF is beside the spectra files.");
                }
            }
        }
    }
}
