using Omics.Digestion;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using TaskLayer;

namespace GuiFunctions.Util;

/// <summary>
/// What a task window loads and saves for <see cref="DigestionParams.SearchModeType"/> and
/// <see cref="DigestionParams.FragmentationTerminus"/>, and which protease it shows.
/// </summary>
/// <remarks>
/// <para>Those two settings together decide whether digestion returns peptides or seeds. Full gives fully specific
/// peptides; Semi with terminus Both gives semi-specific peptides; Semi or None with terminus N or C gives seeds that only
/// the non-specific search engine can use. See <c>DigestionParams.SearchModeType</c> in mzLib for the full table.</para>
/// <para>Windows that build a <see cref="DigestionParams"/> without passing them reset every task to Full and Both on
/// save, which silently turned a semi-specific task into a fully specific one. The Search window has its own semi- and
/// non-specific controls, but none for a semi-specific Classic or Modern search; see <see cref="ForSearchTypeChoice"/>.</para>
/// </remarks>
public static class TaskWindowSearchMode
{
    /// <summary>Whether a window with a semi-specific choice should show it checked for this loaded task.</summary>
    public static bool IsSemiSpecific(IDigestionParams loaded) => loaded?.SearchModeType == CleavageSpecificity.Semi;

    /// <summary>
    /// The search mode and terminus a window with a semi-specific choice (the Glyco window) saves. The terminus is always
    /// Both, which asks for peptides: searches other than the non-specific search cannot use seeds.
    /// </summary>
    public static (CleavageSpecificity SearchModeType, FragmentationTerminus Terminus) ForSemiSpecificChoice(bool semiSpecific) =>
        (semiSpecific ? CleavageSpecificity.Semi : CleavageSpecificity.Full, FragmentationTerminus.Both);

    /// <summary>
    /// The search mode and terminus a window without a semi-specific choice (crosslink, GPTMD, calibration) saves: exactly
    /// what the loaded task had, so that opening and saving a task never changes which peptides it searches. A new task,
    /// or one without protein digestion parameters, gets the defaults. A combination the task cannot use is refused when
    /// the task is run, with a message, rather than silently changed here.
    /// </summary>
    public static (CleavageSpecificity SearchModeType, FragmentationTerminus Terminus) Preserve(IDigestionParams loaded) =>
        loaded is DigestionParams digestionParams
            ? (digestionParams.SearchModeType, digestionParams.FragmentationTerminus)
            : (CleavageSpecificity.Full, FragmentationTerminus.Both);

    /// <summary>
    /// Whether a loaded Search task is a Classic or Modern search of semi-specific peptides, which the Search window has no
    /// control for. Its "Semi-Specific Search" button is the non-specific search engine, which saves Semi too, so the search
    /// mode alone does not tell the two apart.
    /// </summary>
    public static bool IsSemiSpecificClassicOrModern(SearchTask loaded) =>
        loaded.SearchParameters.SearchType != SearchType.NonSpecific && IsSemiSpecific(loaded.CommonParameters.DigestionParams);

    /// <summary>
    /// The search mode the Search window saves, given the one its search-type buttons stand for. Classic and Modern stand for
    /// Full, but a task that was loaded as a semi-specific Classic or Modern search stays semi-specific.
    /// </summary>
    /// <param name="shown">Semi or None for the window's semi- and non-specific searches, Full for Classic and Modern.</param>
    /// <param name="loadedSemiSpecific"><see cref="IsSemiSpecificClassicOrModern"/> for the task the window opened.</param>
    /// <param name="protease">The protease the window shows. Semi is kept only for one that cuts: mzLib applies Semi to any
    /// protease, so top-down with Semi would digest into truncated proteins.</param>
    public static CleavageSpecificity ForSearchTypeChoice(CleavageSpecificity shown, bool loadedSemiSpecific, DigestionAgent protease) =>
        shown == CleavageSpecificity.Full && loadedSemiSpecific && protease.CleavageSpecificity == CleavageSpecificity.Full
            ? CleavageSpecificity.Semi
            : shown;

    /// <summary>
    /// The search mode the file-specific settings window saves, which it has no control for: the one the file had, as long as
    /// the protease it came with is still the one being saved. Choosing another protease, or none, gives the file the task's
    /// search mode again (null).
    /// </summary>
    /// <param name="loaded">The search mode the window read from the file, or null when the file sets none.</param>
    /// <param name="loadedProtease">The protease the window read from the same file, or null when the file names none.</param>
    /// <param name="savedProtease">The protease being saved, or null when the window's protease box is not ticked.</param>
    public static CleavageSpecificity? ForFileSpecificSave(CleavageSpecificity? loaded, DigestionAgent loadedProtease, DigestionAgent savedProtease) =>
        Equals(loadedProtease, savedProtease) ? loaded : null;

    /// <summary>
    /// The protease a window shows and saves for a loaded task: the one the user chose. That is
    /// <see cref="DigestionParams.SpecificProtease"/>, because for a non-specific search <see cref="DigestionParams.Protease"/>
    /// is singleN or singleC.
    /// </summary>
    public static Protease ProteaseToShow(DigestionParams loaded) => loaded.SpecificProtease;

    /// <summary>
    /// The warning a window with a semi-specific choice (the Glyco window) shows for a loaded task it cannot show as it is,
    /// or null. Such a task asks for seeds, which only a hand-edited settings file can do; <see cref="ForSemiSpecificChoice"/>
    /// replaces that on save, so the user is told before saving rather than finding a different search afterwards.
    /// </summary>
    public static string ForSemiSpecificChoiceWarning(IDigestionParams loaded) =>
        DescribeSeedRequest(loaded) is { } described
            ? $"{described} Saving will change it to fully or semi-specific digestion at both termini, as set by \"Semi-specific digestion\"."
            : null;

    /// <summary>
    /// The warning a window without a semi-specific choice (crosslink, GPTMD, calibration) shows for a loaded task it cannot
    /// show as it is, or null. <see cref="Preserve"/> keeps the setting, so the task will be refused when run, and this
    /// window has no control that could change it.
    /// </summary>
    public static string PreserveWarning(IDigestionParams loaded) =>
        DescribeSeedRequest(loaded) is { } described
            ? $"{described} Saving keeps it, and the task will be refused when run. To search it, set SearchModeType Full, or Semi with FragmentationTerminus Both, in the task's settings file."
            : null;

    /// <summary>What a loaded task that asks for seeds asked for, and why this task cannot use it; null for any other task.</summary>
    private static string DescribeSeedRequest(IDigestionParams loaded) =>
        loaded is DigestionParams digestionParams && MetaMorpheusTask.AsksForSeeds(digestionParams)
            ? $"This task has SearchModeType {digestionParams.SearchModeType} with FragmentationTerminus {digestionParams.FragmentationTerminus}, " +
              "which gives seed peptides that only the non-specific search can use."
            : null;
}
