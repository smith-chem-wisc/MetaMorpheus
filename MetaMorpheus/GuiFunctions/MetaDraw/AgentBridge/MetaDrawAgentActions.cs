using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using GuiFunctions;
using Readers;
using EngineLayer;
using EngineLayer.Util;

namespace GuiFunctions.MetaDraw.AgentBridge;

public sealed class AgentActionResult<T>
{
    public AgentStatusCode Status { get; init; }
    public string Message { get; init; } = string.Empty;
    public T Value { get; init; }
    public AgentFilterSnapshot Filter { get; init; }
    public AgentFileSnapshot File { get; init; }
    public AgentInstanceSnapshot State { get; init; }
}

/// <summary>
/// What a window reports after it loaded or unloaded files: a status, and any notices worth passing
/// to the caller (for example PSMs that were skipped because their spectra file is not loaded).
/// </summary>
public readonly record struct AgentLoadResult(AgentStatusCode Status, string Message = null)
{
    public static implicit operator AgentLoadResult(AgentStatusCode status) => new(status);
}

public sealed class MetaDrawAgentActions : IDisposable
{
    private const string NoAmbiguityFilter = "No Filter";
    private static readonly object ProcessLock = new();
    private static readonly List<MetaDrawAgentActions> Instances = new();
    private readonly MetaDrawLogic logic;
    private readonly Action<SpectrumMatchFromTsv, AgentTabId> render;
    private readonly Func<string, AgentStatusCode> loadFileDelegate;
    private readonly Func<string, AgentStatusCode> unloadFileDelegate;
    private readonly Action<string, string> queueFileDelegate;
    private readonly Func<IReadOnlyList<string>, CancellationToken, Task<AgentLoadResult>> loadFilesDelegate;
    private readonly Func<IReadOnlyList<string>, CancellationToken, Task<AgentLoadResult>> unloadFilesDelegate;
    private readonly Func<AgentTabId, bool> selectTabDelegate;
    private readonly Func<string, int, bool> selectDeconScanDelegate;
    private readonly Func<string, int, int, bool> selectChimeraGroupDelegate;
    private readonly Action refresh;
    private long revision;
    private readonly Dictionary<string, string> queued = new(PathComparer);
    private readonly Dictionary<string, string> loaded = new(PathComparer);
    private SelectedPsmIdentity selected;
    private bool disposed;
    private AgentTabId activeTab;

    private static StringComparer PathComparer => OperatingSystem.IsWindows() ? StringComparer.OrdinalIgnoreCase : StringComparer.Ordinal;

    public string InstanceId { get; }

    public static void AssociateSource(MetaDrawLogic logic, SpectrumMatchFromTsv psm, string sourcePath) =>
        logic.SpectralMatchSourcePaths[psm] = sourcePath;

    /// <summary>
    /// Decides whether a load succeeded by looking at what is loaded now, not at whether the loader
    /// had anything to say. The loader also returns notices, such as PSMs it skipped because their
    /// spectra file was not given; those are passed on as the message and do not make the load fail.
    /// </summary>
    public static AgentLoadResult EvaluateLoad(MetaDrawLogic logic, IEnumerable<string> requestedPaths, IEnumerable<string> loaderMessages)
    {
        if (logic == null) throw new ArgumentNullException(nameof(logic));
        string[] notices = loaderMessages?.Where(message => !string.IsNullOrWhiteSpace(message)).ToArray() ?? Array.Empty<string>();
        string[] notLoaded;
        lock (logic.ThreadLocker)
            notLoaded = (requestedPaths ?? Array.Empty<string>()).Select(Canonical).Where(path => !IsLoaded(logic, path, notices)).ToArray();

        string message = notices.Length == 0 ? null : string.Join(Environment.NewLine, notices);
        if (notLoaded.Length == 0)
            return new AgentLoadResult(AgentStatusCode.Ok, message);

        string failure = $"Not loaded: {string.Join(", ", notLoaded)}.";
        return new AgentLoadResult(AgentStatusCode.LoadFailed, message == null ? failure : failure + Environment.NewLine + message);
    }

    private static bool IsLoaded(MetaDrawLogic logic, string path, string[] notices) => InferKind(path) switch
    {
        "result" => logic.SpectralMatchSourcePaths.Values.Any(source => PathComparer.Equals(source, path)),
        "spectra" => logic.MsDataFiles.Keys.Contains(SpectraKey(path), StringComparer.OrdinalIgnoreCase),
        // Libraries are read as one set; the loader names the problem only in its message.
        "library" => logic.SpectralLibrary != null && !notices.Any(notice => notice.Contains("spectral library", StringComparison.OrdinalIgnoreCase)),
        _ => true
    };

    // The key MetaDrawDataLoader files a spectra file under: its name without the (possibly compound) extension.
    private static string SpectraKey(string path) => Path.GetFileName(path.Replace(GlobalVariables.GetFileExtension(path), string.Empty));

    public MetaDrawAgentActions(MetaDrawLogic logic, string instanceId, Action<SpectrumMatchFromTsv, AgentTabId> render = null,
        Func<string, AgentStatusCode> loadFile = null, Func<string, AgentStatusCode> unloadFile = null,
        Func<AgentTabId, bool> selectTab = null, Func<string, int, bool> selectDeconScan = null,
        Func<string, int, int, bool> selectChimeraGroup = null, Action refresh = null,
        Action<string, string> queueFiles = null,
        Func<IReadOnlyList<string>, CancellationToken, Task<AgentLoadResult>> loadFiles = null,
        Func<IReadOnlyList<string>, CancellationToken, Task<AgentLoadResult>> unloadFiles = null)
    {
        this.logic = logic ?? throw new ArgumentNullException(nameof(logic));
        InstanceId = instanceId ?? throw new ArgumentNullException(nameof(instanceId));
        this.render = render;
        loadFileDelegate = loadFile;
        unloadFileDelegate = unloadFile;
        selectTabDelegate = selectTab;
        selectDeconScanDelegate = selectDeconScan;
        selectChimeraGroupDelegate = selectChimeraGroup;
        this.refresh = refresh;
        queueFileDelegate = queueFiles;
        loadFilesDelegate = loadFiles;
        unloadFilesDelegate = unloadFiles;
        lock (ProcessLock) Instances.Add(this);
    }

    public SelectedPsmIdentity IdentityFor(SpectrumMatchFromTsv psm) => new()
    {
        ResultFilePath = logic.SpectralMatchSourcePaths[psm], FileName = psm.FileNameWithoutExtension,
        ScanNumber = psm.Ms2ScanNumber, FullSequence = psm.FullSequence, PrecursorCharge = psm.PrecursorCharge
    };

    public AgentActionResult<AgentFileSnapshot> QueueFile(string path, string kind = "result")
    {
        var canonical = Canonical(path);
        string normalizedKind = NormalizeKind(kind, canonical);
        var validation = ValidateFile(canonical, normalizedKind);
        if (validation != AgentStatusCode.Ok) return FileFailure(validation, canonical, normalizedKind);
        if (queued.TryGetValue(canonical, out var existingKind) && existingKind.Equals(normalizedKind, StringComparison.OrdinalIgnoreCase))
            return new() { Status = AgentStatusCode.Ok, File = FileSnapshot(canonical, normalizedKind, true, loaded.ContainsKey(canonical), null), State = GetState() };
        try
        {
            queueFileDelegate?.Invoke(canonical, normalizedKind);
            queued[canonical] = normalizedKind;
            return ChangedFile(canonical, normalizedKind, true, loaded.ContainsKey(canonical));
        }
        catch (Exception exception)
        {
            return FileFailure(AgentStatusCode.InvalidInput, canonical, normalizedKind, exception.Message);
        }
    }

    public AgentActionResult<AgentFileSnapshot[]> QueueFiles(IEnumerable<(string Path, string Kind)> entries)
    {
        var prepared = entries?.Select(entry => (Path: Canonical(entry.Path), Kind: NormalizeKind(entry.Kind, entry.Path))).ToArray() ?? Array.Empty<(string Path, string Kind)>();
        if (prepared.Length == 0)
            return new() { Status = AgentStatusCode.InvalidInput, Message = "At least one path is required." };
        foreach (var entry in prepared)
        {
            var validation = ValidateFile(entry.Path, entry.Kind);
            if (validation != AgentStatusCode.Ok)
                return BatchFailure(validation, $"Cannot add '{entry.Path}'.", prepared.Select(item => item.Path));
        }
        var files = prepared.Select(entry => QueueFile(entry.Path, entry.Kind).File).ToArray();
        return new() { Status = AgentStatusCode.Ok, Value = files, State = GetState() };
    }

    public AgentActionResult<AgentFileSnapshot> LoadFile(string path)
    {
        var canonical = Canonical(path);
        var kind = queued.TryGetValue(canonical, out var queuedKind) ? queuedKind : InferKind(canonical);
        var validation = ValidateFile(canonical, kind);
        if (validation != AgentStatusCode.Ok) return FileFailure(validation, canonical, kind);
        // Loading a file twice would add its PSMs twice and make every one of them ambiguous.
        if (loaded.ContainsKey(canonical))
            return new() { Status = AgentStatusCode.Ok, File = FileSnapshot(canonical, kind, true, true, null), State = GetState() };
        try
        {
            if (loadFileDelegate != null)
            {
                var delegated = loadFileDelegate(canonical);
                if (delegated != AgentStatusCode.Ok) return FileFailure(delegated, canonical, kind);
            }
            else if (IsResult(canonical))
            {
                var psms = SpectrumMatchTsvReader.ReadTsv(canonical, out _);
                foreach (var psm in psms)
                {
                    logic.AllSpectralMatches.Add(psm);
                    AssociateSource(logic, psm, canonical);
                }
                logic.FilterPsms();
            }
            loaded[canonical] = kind;
            queued[canonical] = kind;
            return ChangedFile(canonical, kind, true, true);
        }
        catch (Exception ex)
        {
            return new AgentActionResult<AgentFileSnapshot> { Status = AgentStatusCode.LoadFailed, Message = ex.Message, File = FileSnapshot(canonical, kind, queued.ContainsKey(canonical), false, ex.Message) };
        }
    }

    public async Task<AgentActionResult<AgentFileSnapshot[]>> LoadFilesAsync(IEnumerable<string> paths, CancellationToken cancellationToken = default)
    {
        var canonicals = paths?.Select(Canonical).Distinct(PathComparer).ToArray() ?? Array.Empty<string>();
        if (canonicals.Length == 0)
            return new() { Status = AgentStatusCode.InvalidInput, Message = "At least one file is required.", File = null };
        foreach (var path in canonicals)
        {
            if (!queued.TryGetValue(path, out var kind))
                return BatchFailure(AgentStatusCode.NotFound, $"File was not queued: {path}", canonicals);
            var validation = ValidateFile(path, kind);
            if (validation != AgentStatusCode.Ok)
                return BatchFailure(validation, $"Cannot load '{path}'.", canonicals);
        }

        var pending = canonicals.Where(path => !loaded.ContainsKey(path)).ToArray();
        if (pending.Length == 0)
            return new() { Status = AgentStatusCode.Ok, Value = canonicals.Select(path => FileSnapshot(path, queued[path], true, true, null)).ToArray(), State = GetState() };

        try
        {
            AgentLoadResult outcome = loadFilesDelegate is null
                ? AgentStatusCode.Ok
                : await loadFilesDelegate(pending, cancellationToken).ConfigureAwait(false);
            if (outcome.Status != AgentStatusCode.Ok)
                return BatchFailure(outcome.Status, outcome.Message ?? "One or more files could not be loaded.", canonicals);
            foreach (var path in canonicals)
                loaded[path] = queued[path];
            revision++;
            return new() { Status = AgentStatusCode.Ok, Message = outcome.Message, Value = canonicals.Select(path => FileSnapshot(path, queued[path], true, true, null)).ToArray(), State = GetState() };
        }
        catch (OperationCanceledException) { throw; }
        catch (Exception exception)
        {
            return BatchFailure(AgentStatusCode.LoadFailed, exception.Message, canonicals);
        }
    }

    public AgentActionResult<AgentFileSnapshot> UnloadFile(string path)
    {
        var canonical = Canonical(path);
        if (!queued.ContainsKey(canonical) && !loaded.ContainsKey(canonical))
            return FileFailure(AgentStatusCode.NotFound, canonical, InferKind(canonical));
        var kind = queued.TryGetValue(canonical, out var queuedKind) ? queuedKind : loaded[canonical];
        if (unloadFileDelegate != null)
        {
            var delegated = unloadFileDelegate(canonical);
            if (delegated != AgentStatusCode.Ok) return FileFailure(delegated, canonical, kind);
        }
        loaded.Remove(canonical);
        queued.Remove(canonical);
        RemoveProvenance(canonical);
        logic.FilterPsms();
        return ChangedFile(canonical, kind, false, false);
    }

    public async Task<AgentActionResult<AgentFileSnapshot[]>> UnloadFilesAsync(IEnumerable<string> paths, CancellationToken cancellationToken = default)
    {
        var canonicals = paths?.Select(Canonical).Distinct(PathComparer).ToArray() ?? Array.Empty<string>();
        if (canonicals.Length == 0)
            return new() { Status = AgentStatusCode.InvalidInput, Message = "At least one file is required." };
        if (canonicals.Any(path => !queued.ContainsKey(path) && !loaded.ContainsKey(path)))
            return BatchFailure(AgentStatusCode.NotFound, "One or more files were not queued or loaded.", canonicals);
        string notices = null;
        if (unloadFilesDelegate is not null)
        {
            AgentLoadResult outcome = await unloadFilesDelegate(canonicals, cancellationToken).ConfigureAwait(false);
            if (outcome.Status != AgentStatusCode.Ok)
                return BatchFailure(outcome.Status, outcome.Message ?? "One or more files could not be unloaded.", canonicals);
            notices = outcome.Message;
        }
        foreach (var path in canonicals)
        {
            loaded.Remove(path);
            queued.Remove(path);
            RemoveProvenance(path);
        }
        logic.FilterPsms();
        revision++;
        return new() { Status = AgentStatusCode.Ok, Message = notices, Value = canonicals.Select(path => FileSnapshot(path, InferKind(path), false, false, null)).ToArray(), State = GetState() };
    }

    public AgentActionResult<SelectedPsmIdentity> TryDisplayPsm(SelectedPsmIdentity identity)
    {
        if (identity == null) return Failure(AgentStatusCode.InvalidInput, "Selection is required.");
        var source = Canonical(identity.ResultFilePath);
        var paths = logic.SpectralMatchSourcePaths;
        var candidates = logic.AllSpectralMatches.Where(psm => paths.TryGetValue(psm, out var psmSource) && PathComparer.Equals(psmSource, source)
            && string.Equals(psm.FileNameWithoutExtension, identity.FileName, StringComparison.OrdinalIgnoreCase)
            && psm.Ms2ScanNumber == identity.ScanNumber && psm.FullSequence == identity.FullSequence && psm.PrecursorCharge == identity.PrecursorCharge).ToList();
        if (candidates.Count == 0) return Failure(AgentStatusCode.NotFound, "No loaded PSM matched the exact identity.");
        if (candidates.Count > 1) return Failure(AgentStatusCode.Ambiguous, "More than one loaded PSM matched the exact identity.");
        var psm = candidates[0];
        if (!logic.FilteredListOfPsms.Contains(psm)) return Failure(AgentStatusCode.FilteredOut, "The matching PSM is filtered out.");
        try
        {
            render?.Invoke(psm, AgentTabId.PsmAnnotation);
        }
        catch (Exception exception) when (exception is not OperationCanceledException)
        {
            return Failure(AgentStatusCode.Internal, $"Could not render the requested PSM: {exception.Message}");
        }
        selected = IdentityFor(psm);
        activeTab = AgentTabId.PsmAnnotation;
        revision++;
        return new AgentActionResult<SelectedPsmIdentity> { Status = AgentStatusCode.Ok, Value = selected, State = GetState() };
    }

    public AgentActionResult<AgentFilterSnapshot> SetFilters(AgentFilterSnapshot filters)
    {
        if (filters == null) return Failure<AgentFilterSnapshot>(AgentStatusCode.InvalidInput, "Filters are required.");
        if (double.IsNaN(filters.MaxQValue) || double.IsInfinity(filters.MaxQValue) || filters.MaxQValue < 0 || filters.MaxQValue > 1)
            return Failure<AgentFilterSnapshot>(AgentStatusCode.InvalidInput, "Max q-value must be finite and between 0 and 1.");
        MetaDrawAgentActions[] instances;
        lock (ProcessLock)
        {
            MetaDrawSettings.QValueFilter = filters.MaxQValue;
            MetaDrawSettings.ShowDecoys = filters.IncludeDecoys;
            MetaDrawSettings.ShowContaminants = filters.IncludeContaminants;
            // MetaDraw's ambiguity filter is a level ("No Filter", "1", "2A" ...), which a bool cannot
            // hold. Change it only when the caller asks for the other state, so sending back what
            // get_filters reported never replaces a level the user chose in the settings window.
            bool includesAmbiguous = MetaDrawSettings.AmbiguityFilter == NoAmbiguityFilter;
            if (filters.IncludeAmbiguous != includesAmbiguous)
                MetaDrawSettings.AmbiguityFilter = filters.IncludeAmbiguous ? NoAmbiguityFilter : "1";
            instances = Instances.ToArray();
            foreach (var instance in instances)
                instance.revision++;
        }

        // Refresh callbacks may enqueue or perform WPF work. Never hold the process lock
        // while invoking them: a second window can otherwise wait on this lock while its
        // dispatcher is waiting for the first window's refresh to finish.
        foreach (var instance in instances)
        {
            if (instance.refresh is null)
                instance.logic.FilterPsms();
            else
                instance.refresh();
        }
        return new AgentActionResult<AgentFilterSnapshot> { Status = AgentStatusCode.Ok, Filter = SnapshotFilters() };
    }

    public AgentActionResult<AgentFilterSnapshot> GetFilters() => new() { Status = AgentStatusCode.Ok, Filter = SnapshotFilters(), State = GetState() };

    public AgentActionResult<AgentTabId> SelectTab(AgentTabId tab)
    {
        if (!Enum.IsDefined(tab)) return Failure<AgentTabId>(AgentStatusCode.InvalidInput, "Unknown MetaDraw tab.");
        if (selectTabDelegate == null) return Failure<AgentTabId>(AgentStatusCode.Unsupported, "Tab selection is not connected.");
        if (!selectTabDelegate(tab)) return Failure<AgentTabId>(AgentStatusCode.NotFound, "Tab could not be selected.");
        activeTab = tab;
        revision++;
        return new() { Status = AgentStatusCode.Ok, Value = tab, State = GetState() };
    }

    public AgentActionResult<string> SelectDeconScan(string spectraFile, int scanNumber)
    {
        if (string.IsNullOrWhiteSpace(spectraFile) || scanNumber < 1) return Failure<string>(AgentStatusCode.InvalidInput, "A spectra file and positive scan number are required.");
        if (selectDeconScanDelegate == null) return Failure<string>(AgentStatusCode.Unsupported, "Deconvolution selection is not connected.");
        if (!selectDeconScanDelegate(spectraFile, scanNumber)) return Failure<string>(AgentStatusCode.NotFound, "Deconvolution scan could not be selected.");
        revision++;
        return new() { Status = AgentStatusCode.Ok, Value = spectraFile, State = GetState() };
    }

    public AgentActionResult<string> SelectChimeraGroup(string spectraFile, int ms1Scan, int ms2Scan)
    {
        if (string.IsNullOrWhiteSpace(spectraFile) || ms1Scan < 1 || ms2Scan < 1) return Failure<string>(AgentStatusCode.InvalidInput, "A spectra file and positive scan numbers are required.");
        if (selectChimeraGroupDelegate == null) return Failure<string>(AgentStatusCode.Unsupported, "Chimera selection is not connected.");
        if (!selectChimeraGroupDelegate(spectraFile, ms1Scan, ms2Scan)) return Failure<string>(AgentStatusCode.NotFound, "Chimera group could not be selected.");
        revision++;
        return new() { Status = AgentStatusCode.Ok, Value = spectraFile, State = GetState() };
    }

    public AgentInstanceSnapshot GetState() => new()
    {
        InstanceId = InstanceId,
        ProcessId = Environment.ProcessId,
        QueuedFiles = queued.Keys.ToArray(),
        LoadedFiles = loaded.Keys.ToArray(),
        Files = queued.Keys.Union(loaded.Keys, PathComparer).Select(path => FileSnapshot(path, queued.TryGetValue(path, out var kind) ? kind : loaded[path], queued.ContainsKey(path), loaded.ContainsKey(path), null)).ToArray(),
        Filters = SnapshotFilters(),
        Selected = selected,
        ActiveTab = activeTab,
        StateRevision = revision
    };

    public void Dispose()
    {
        lock (ProcessLock)
        {
            if (!disposed)
            {
                Instances.Remove(this);
                disposed = true;
            }
        }
    }

    private AgentActionResult<AgentFileSnapshot> ChangedFile(string path, string kind, bool isQueued, bool isLoaded) { revision++; return new() { Status = AgentStatusCode.Ok, File = FileSnapshot(path, kind, isQueued, isLoaded, null), State = GetState() }; }
    private static AgentFileSnapshot FileSnapshot(string path, string kind, bool queued, bool loaded, string error) => new() { Path = path, Kind = kind, IsQueued = queued, IsLoaded = loaded, Error = error };
    private static AgentActionResult<AgentFileSnapshot> FileFailure(AgentStatusCode status, string path, string kind, string message = null) => new() { Status = status, Message = message ?? status.ToString(), File = FileSnapshot(path, kind, false, false, message ?? status.ToString()) };
    private static AgentActionResult<AgentFileSnapshot[]> BatchFailure(AgentStatusCode status, string message, IEnumerable<string> paths) => new() { Status = status, Message = message, Value = paths.Select(path => FileSnapshot(path, InferKind(path), false, false, message)).ToArray() };
    private static AgentStatusCode ValidateFile(string path, string kind) => !PathExists(path, kind) ? AgentStatusCode.NotFound : IsSupportedPath(path, kind) ? AgentStatusCode.Ok : AgentStatusCode.InvalidInput;
    private static bool PathExists(string path, string kind) => File.Exists(path) || (kind.Equals("spectra", StringComparison.OrdinalIgnoreCase) && Directory.Exists(path) && BrukerDataDirectory.IsDotDPath(path));
    private static bool IsSupportedPath(string path, string kind) => kind.Equals("result", StringComparison.OrdinalIgnoreCase)
        ? IsResult(path) : kind.Equals("spectra", StringComparison.OrdinalIgnoreCase)
            ? GlobalVariables.AcceptedSpectraFormats.Contains(Path.GetExtension(path), StringComparer.OrdinalIgnoreCase)
            : kind.Equals("library", StringComparison.OrdinalIgnoreCase)
                ? new[] { ".msp", ".msl" }.Contains(Path.GetExtension(path), StringComparer.OrdinalIgnoreCase)
                : kind.Equals("prose", StringComparison.OrdinalIgnoreCase) && Path.GetExtension(path).Equals(".txt", StringComparison.OrdinalIgnoreCase) && path.Contains("AutoGeneratedManuscriptProse", StringComparison.OrdinalIgnoreCase);
    private static bool IsResult(string path) => path.EndsWith(".psmtsv", StringComparison.OrdinalIgnoreCase) || path.EndsWith(".osmtsv", StringComparison.OrdinalIgnoreCase) || path.EndsWith(".tsv", StringComparison.OrdinalIgnoreCase);
    private static string Canonical(string path) => Path.GetFullPath(path);
    private static string NormalizeKind(string kind, string path) => string.IsNullOrWhiteSpace(kind) || kind.Equals("auto", StringComparison.OrdinalIgnoreCase) ? InferKind(path) : kind.ToLowerInvariant();
    /// <summary>The kind of file a path names, judged by its extension: result, library, prose or spectra.</summary>
    public static string InferKind(string path) => IsResult(path) ? "result" : new[] { ".msp", ".msl" }.Contains(Path.GetExtension(path), StringComparer.OrdinalIgnoreCase) ? "library" : Path.GetExtension(path).Equals(".txt", StringComparison.OrdinalIgnoreCase) ? "prose" : "spectra";
    private void RemoveProvenance(string path)
    {
        var paths = logic.SpectralMatchSourcePaths;
        foreach (var psm in paths.Where(p => PathComparer.Equals(p.Value, path)).Select(p => p.Key).ToList())
        {
            paths.Remove(psm);
            logic.AllSpectralMatches.Remove(psm);
        }
    }
    // Read from MetaDrawSettings every time: the settings window changes these too.
    private static AgentFilterSnapshot SnapshotFilters() => new()
    {
        MaxQValue = MetaDrawSettings.QValueFilter, IncludeDecoys = MetaDrawSettings.ShowDecoys, IncludeContaminants = MetaDrawSettings.ShowContaminants,
        IncludeAmbiguous = MetaDrawSettings.AmbiguityFilter == NoAmbiguityFilter, AmbiguityFilter = MetaDrawSettings.AmbiguityFilter, Scope = "process"
    };
    private static AgentActionResult<T> Failure<T>(AgentStatusCode status, string message) => new() { Status = status, Message = message };
    private AgentActionResult<SelectedPsmIdentity> Failure(AgentStatusCode status, string message) => Failure<SelectedPsmIdentity>(status, message);
}
