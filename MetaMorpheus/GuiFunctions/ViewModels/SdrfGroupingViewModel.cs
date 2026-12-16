using System;
using System.Collections.Generic;
using System.Collections.ObjectModel;
using System.Linq;
using EngineLayer;
using Readers;
using TaskLayer;

namespace GuiFunctions;

/// <summary>One factor value column of the SDRF, by the name inside its brackets, which can be part of the condition.</summary>
public class SdrfFactorColumnOption(string name, bool isChosen) : BaseViewModel
{
    private bool _isChosen = isChosen;

    public string Name { get; } = name;

    public bool IsChosen
    {
        get => _isChosen;
        set
        {
            _isChosen = value;
            OnPropertyChanged(nameof(IsChosen));
        }
    }
}

/// <summary>
/// The SDRF GROUPING window: how the condition of the experimental design made from the SDRF beside the spectra files is
/// built, the GUI's counterpart of the command line's --sdrfCondition, --sdrfSingleCondition and
/// --sdrfUnknownFactorIsCondition. Every factor value column (the default), the columns chosen, or one condition every
/// sample belongs to; and whether files whose factor nobody stated are a condition of their own. The design is made again
/// with it (<see cref="SdrfAutomaticDesign.ResolveOnAddingFiles"/>), and its marker keeps it for later runs, as it keeps a
/// grouping the command line states.
/// </summary>
public class SdrfGroupingViewModel : BaseViewModel
{
    private enum Grouping { EveryFactorColumn, ChosenColumns, OneCondition }

    private Grouping _grouping;
    private string _singleCondition;
    private bool _unknownFactorIsOwnCondition;

    /// <summary>
    /// How the GUI names the ways to state a grouping, for the lines <see cref="SdrfAutomaticDesign"/> writes: this window,
    /// and the plex, which only the command line can name.
    /// </summary>
    public static readonly SdrfDesignWording Wording = new()
    {
        ReportHint = HintFor,
        HowToStateAnotherGrouping = "Use SDRF GROUPING in the spectra files tab to state another, or to go back to every factor value column.",
    };

    public SdrfGroupingViewModel() : this(Array.Empty<string>(), null)
    {
    }

    /// <param name="factorColumns">The SDRF's factor value columns (<see cref="SdrfAutomaticDesign.FactorValueColumnsIn"/>).</param>
    /// <param name="kept">The marker of the design MetaMorpheus last wrote from the SDRF, unedited, whose grouping the window
    /// starts from; null for every factor value column.</param>
    public SdrfGroupingViewModel(IEnumerable<string> factorColumns, SdrfDesignMarker kept)
    {
        var chosen = kept?.ConditionColumns ?? Array.Empty<string>();
        FactorColumns = new ObservableCollection<SdrfFactorColumnOption>(
            factorColumns.Select(c => new SdrfFactorColumnOption(c, chosen.Contains(c, StringComparer.Ordinal))));
        _singleCondition = kept?.SingleCondition ?? string.Empty;
        _unknownFactorIsOwnCondition = kept?.UnknownFactorIsOwnCondition ?? false;
        _grouping = kept?.SingleCondition != null ? Grouping.OneCondition
            : chosen.Count > 0 ? Grouping.ChosenColumns
            : FactorColumns.Count == 0 ? Grouping.OneCondition // nothing else can be stated
            : Grouping.EveryFactorColumn;
    }

    /// <summary>
    /// The window for the SDRF beside the checked spectra files, or null, saying why, when there is no design to group
    /// (<see cref="SdrfAutomaticDesign.TryFindSdrfToGroup"/>).
    /// </summary>
    public static SdrfGroupingViewModel ForSpectraFolder(string designDirectory, out string whyNot) =>
        SdrfAutomaticDesign.TryFindSdrfToGroup(designDirectory, out string sdrf, out var kept, out whyNot)
            ? new SdrfGroupingViewModel(SdrfAutomaticDesign.FactorValueColumnsIn(sdrf), kept)
            : null;

    public ObservableCollection<SdrfFactorColumnOption> FactorColumns { get; }

    public bool HasFactorColumns => FactorColumns.Count > 0;

    public bool UsesEveryFactorColumn
    {
        get => _grouping == Grouping.EveryFactorColumn;
        set => SetGrouping(Grouping.EveryFactorColumn, value);
    }

    public bool UsesChosenColumns
    {
        get => _grouping == Grouping.ChosenColumns;
        set => SetGrouping(Grouping.ChosenColumns, value);
    }

    public bool UsesOneCondition
    {
        get => _grouping == Grouping.OneCondition;
        set => SetGrouping(Grouping.OneCondition, value);
    }

    /// <summary>The one condition every sample belongs to, when <see cref="UsesOneCondition"/>.</summary>
    public string SingleCondition
    {
        get => _singleCondition;
        set
        {
            _singleCondition = value;
            OnPropertyChanged(nameof(SingleCondition));
        }
    }

    /// <summary>
    /// Files whose factor value cell says nobody stated it (not available, not applicable, or blank) are a condition of their
    /// own, rather than refused. Meaningless with one condition, which every file belongs to.
    /// </summary>
    public bool UnknownFactorIsOwnCondition
    {
        get => _unknownFactorIsOwnCondition;
        set
        {
            _unknownFactorIsOwnCondition = value;
            OnPropertyChanged(nameof(UnknownFactorIsOwnCondition));
        }
    }

    /// <summary>Whether <see cref="UnknownFactorIsOwnCondition"/> can be stated: not with one condition.</summary>
    public bool UnknownFactorCanBeStated => !UsesOneCondition;

    /// <summary>
    /// The grouping as <see cref="SdrfAutomaticDesign.ResolveOnAddingFiles"/> reads it. The window always states one, the
    /// default included, so it replaces a grouping kept with the design.
    /// </summary>
    public SdrfDesignStatements Statements => new()
    {
        ConditionColumns = UsesChosenColumns ? FactorColumns.Where(c => c.IsChosen).Select(c => c.Name).ToList() : new List<string>(),
        SingleCondition = UsesOneCondition ? SingleCondition.Trim() : null,
        UnknownFactorIsOwnCondition = !UsesOneCondition && UnknownFactorIsOwnCondition,
        EveryFactorValueColumn = UsesEveryFactorColumn,
    };

    /// <summary>False, with the message to show, when the grouping cannot be stated as it is.</summary>
    public bool Validate(out string error)
    {
        error = _grouping switch
        {
            Grouping.ChosenColumns when !FactorColumns.Any(c => c.IsChosen) =>
                "Choose at least one factor value column, or use every one.",
            Grouping.OneCondition when string.IsNullOrWhiteSpace(SingleCondition) =>
                "Name the one condition every sample belongs to.",
            Grouping.EveryFactorColumn or Grouping.ChosenColumns when !HasFactorColumns =>
                "The SDRF has no factor value column, so name the one condition every sample belongs to.",
            _ => null,
        };
        return error == null;
    }

    private void SetGrouping(Grouping grouping, bool chosen)
    {
        if (!chosen || _grouping == grouping)
        {
            return;
        }
        _grouping = grouping;
        OnPropertyChanged(nameof(UsesEveryFactorColumn));
        OnPropertyChanged(nameof(UsesChosenColumns));
        OnPropertyChanged(nameof(UsesOneCondition));
        OnPropertyChanged(nameof(UnknownFactorCanBeStated));
    }

    /// <summary>
    /// Lines added after mzLib's report where a refusal can be answered in the GUI: a grouping, in this window; a plex, which
    /// the GUI reads only from comment[plex]. One line each, or nothing; only whether a line is written hangs on the report's
    /// words, as for the command line's switches.
    /// </summary>
    private static string HintFor(SdrfSearchDesign design)
    {
        var lines = new System.Text.StringBuilder();
        if (design.Refusals.Any(r => r.Contains("(" + nameof(SdrfSearchDesignOptions.SingleCondition) + ")")
                                     || r.Contains("(" + nameof(SdrfSearchDesignOptions.UnknownFactorIsOwnCondition) + ")")))
        {
            lines.AppendLine("In the GUI, a grouping is stated with SDRF GROUPING in the spectra files tab.");
        }
        if (design.Refusals.Any(r => r.StartsWith("No plex source was declared", StringComparison.Ordinal)))
        {
            lines.AppendLine($"The GUI reads the plex only from {SdrfAutomaticDesign.DefaultPlexColumn}: add that column to the SDRF, "
                + "or write the TMT design with SET TMT EXPERIMENTAL DESIGN.");
        }
        return lines.ToString();
    }
}
