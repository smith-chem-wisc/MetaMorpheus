using GuiFunctions.MetaDraw.AgentBridge;
using GuiFunctions;
using GuiFunctions.MetaDraw;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using System.Windows.Threading;
using Readers.InternalResults;
using Readers;

namespace MetaMorpheusGUI;

public partial class MetaDraw
{
    private MetaDrawAgentActions agentActions;
    private MetaDrawPipeServer agentPipeServer;
    private readonly SemaphoreSlim agentMutationGate = new(1, 1);
    private bool agentBridgeDisposed;
    private bool suppressAgentGridSelectionEvent;
    private SpectrumMatchFromTsv agentRenderedPsm;

    private void InitializeAgentBridge()
    {
        if (agentPipeServer != null)
            return;

        // The bridge is an optional extra. Whatever stops it from starting (a profile folder that
        // cannot be written, a pipe that cannot be created) must not take the window down with it,
        // and from MainWindow that would be the whole application.
        try
        {
            StartAgentBridge();
        }
        catch (Exception exception)
        {
            ReleaseFailedAgentBridge(exception);
        }
    }

    private void StartAgentBridge()
    {
        agentActions = new MetaDrawAgentActions(
            MetaDrawLogic,
            Guid.NewGuid().ToString("D"),
            render: (psm, tab) => SelectPsmForAgent(psm),
            loadFile: path => { AddFile(path); return AgentStatusCode.Ok; },
            unloadFile: UnloadResultFileForAgent,
            selectTab: SelectTabForAgent,
            selectDeconScan: SelectDeconScanForAgent,
            selectChimeraGroup: SelectChimeraGroupForAgent,
            refresh: RefreshForAgent,
            queueFiles: (path, _) => AddFile(path),
            loadFiles: LoadQueuedFilesForAgent,
            unloadFiles: UnloadFilesForAgent);

        agentPipeServer = new MetaDrawPipeServer(
            DispatchAgentRequestAsync,
            instanceId: agentActions.InstanceId,
            title: Title);
        if (!agentPipeServer.TryStart(out Exception failure))
            ReleaseFailedAgentBridge(failure);
    }

    private void ReleaseFailedAgentBridge(Exception failure)
    {
        // The window works without the bridge, but 'metadraw list' will not show it. Say which
        // window that is and why, for whoever goes looking.
        System.Diagnostics.Trace.TraceWarning(
            $"MetaDraw (process {Environment.ProcessId}, agent instance {agentActions?.InstanceId ?? "not assigned"}) " +
            $"is running without its agent bridge, so agents cannot see this window. " +
            $"{failure.GetType().Name}: {failure.Message}");
        MetaDrawPipeServer server = agentPipeServer;
        agentPipeServer = null;
        agentActions?.Dispose();
        agentActions = null;
        if (server is not null)
            _ = server.DisposeAsync();
    }

    /// <summary>
    /// Stops the bridge when the window closes. Before this returns, new requests are refused, the
    /// window is gone from the registry and its pipe is cancelled. Only the wait for sessions that
    /// were still open carries on afterwards, and nothing depends on it.
    /// </summary>
    private void StopAgentBridge()
    {
        if (agentBridgeDisposed)
            return;

        agentBridgeDisposed = true;
        _ = StopAgentBridgeAsync();
    }

    private async Task StopAgentBridgeAsync()
    {
        try
        {
            agentActions?.Dispose();
            if (agentPipeServer is not null)
                await agentPipeServer.DisposeAsync();
        }
        catch (Exception exception)
        {
            // Nobody waits for this task. An exception left in it must not surface later as an
            // unhandled one, which from MainWindow would end the whole application.
            System.Diagnostics.Trace.TraceWarning($"The MetaDraw agent bridge did not stop cleanly: {exception.Message}");
        }
    }

    private async Task<AgentReply> DispatchAgentRequestAsync(AgentRequest request, CancellationToken cancellationToken)
    {
        try
        {
            var operation = Dispatcher.InvokeAsync(
                () => DispatchAgentRequestOnUiAsync(request, cancellationToken),
                DispatcherPriority.Normal);
            // Do not cancel the DispatcherOperation itself when the pipe client times out.
            // A started UI mutation must finish and release the per-window gate; cancellation
            // only stops waiting for its reply.
            return await (await operation).WaitAsync(cancellationToken);
        }
        catch (OperationCanceledException)
        {
            return ErrorReply(request.Id, AgentStatusCode.Cancelled, "The MetaDraw operation was canceled.");
        }
        catch (InvalidOperationException exception) when (agentBridgeDisposed || Dispatcher.HasShutdownStarted || Dispatcher.HasShutdownFinished)
        {
            return ErrorReply(request.Id, AgentStatusCode.Cancelled, exception.Message);
        }
    }

    private async Task<AgentReply> DispatchAgentRequestOnUiAsync(AgentRequest request, CancellationToken cancellationToken)
    {
        cancellationToken.ThrowIfCancellationRequested();
        if (agentBridgeDisposed)
            return ErrorReply(request.Id, AgentStatusCode.Cancelled, "The MetaDraw window is closed.");

        bool mutating = request.Method is "queue_file" or "add_files" or "load_file" or "load_files" or "unload_file" or "unload_files" or "try_display_psm"
            or "set_filters" or "select_tab" or "select_decon_scan" or "select_chimera_group";
        bool mutationGateHeld = false;

        try
        {
            if (mutating)
            {
                await agentMutationGate.WaitAsync(cancellationToken);
                mutationGateHeld = true;
            }
            cancellationToken.ThrowIfCancellationRequested();
            AgentActionResult<object> result;
            switch (request.Method)
            {
                case "get_state":
                    return SuccessReply(request, agentActions.GetState());
                case "queue_file":
                    result = AsObject(agentActions.QueueFile(RequiredPath(request), OptionalKind(request)));
                    break;
                case "add_files":
                    result = AsObject(QueueAgentFiles(request));
                    break;
                case "load_file":
                    result = AsObject(await LoadAgentFilesAsync(new[] { RequiredPath(request) }, cancellationToken));
                    break;
                case "load_files":
                    result = AsObject(await LoadAgentFilesAsync(RequestedPaths(request), cancellationToken));
                    break;
                case "unload_file":
                    result = AsObject(await agentActions.UnloadFilesAsync(new[] { RequiredPath(request) }, cancellationToken));
                    break;
                case "unload_files":
                    result = AsObject(await agentActions.UnloadFilesAsync(RequestedPaths(request), cancellationToken));
                    break;
                case "try_display_psm":
                    result = AsObject(agentActions.TryDisplayPsm(request.Args.Deserialize<SelectedPsmIdentity>()));
                    break;
                case "set_filters":
                    result = AsObject(agentActions.SetFilters(request.Args.Deserialize<AgentFilterSnapshot>()));
                    break;
                case "get_filters":
                    result = AsObject(agentActions.GetFilters());
                    break;
                case "select_tab":
                    result = AsObject(agentActions.SelectTab(request.Args.GetProperty("tab").Deserialize<AgentTabId>()));
                    break;
                case "select_decon_scan":
                    result = AsObject(agentActions.SelectDeconScan(
                        request.Args.GetProperty("spectraFile").GetString(), request.Args.GetProperty("scanNumber").GetInt32()));
                    break;
                case "select_chimera_group":
                    result = AsObject(agentActions.SelectChimeraGroup(
                        request.Args.GetProperty("spectraFile").GetString(), request.Args.GetProperty("ms1Scan").GetInt32(),
                        request.Args.GetProperty("ms2Scan").GetInt32()));
                    break;
                default:
                    return ErrorReply(request.Id, AgentStatusCode.Unsupported, $"Unsupported MetaDraw method '{request.Method}'.");
            }

            return result.Status == AgentStatusCode.Ok
                ? SuccessReply(request, CompactResult(result))
                : ErrorReply(request.Id, result.Status, result.Message);
        }
        catch (Exception exception) when (exception is KeyNotFoundException or FormatException or InvalidOperationException or JsonException or ArgumentException)
        {
            return ErrorReply(request.Id, AgentStatusCode.InvalidInput, exception.Message);
        }
        finally
        {
            if (mutationGateHeld)
                agentMutationGate.Release();

            // The window closed while this request was running. Anything the request opened after
            // the window released its files would stay open for as long as MetaMorpheus runs.
            if (mutating && agentBridgeDisposed)
                MetaDrawLogic.CleanUpResources();
        }
    }

    private async Task<List<string>> LoadFilesCoreAsync(bool loadSpectraFiles)
    {
        try
        {
            propertyView.Clear();
            dataGridScanNums.IsEnabled = false;
            ToggleButtonsEnabled(false);
            var loader = new MetaDrawDataLoader(MetaDrawLogic);
            var errors = await loader.LoadAllAsync(loadSpectraFiles, true, true, ChimeraAnalysisTabViewModel,
                BioPolymerTabViewModel, DeconExplorationViewModel, FragmentationReanalysisViewModel);
            UpdateProFormaColumnVisibility();
            PsmStatPlotFiles.Clear();
            foreach (var item in MetaDrawLogic.SpectralMatchesGroupedByFile)
                PsmStatPlotFiles.Add(item.Key);
            return errors;
        }
        finally
        {
            dataGridScanNums.IsEnabled = true;
            ToggleButtonsEnabled(true);
        }
    }

    private AgentActionResult<AgentFileSnapshot[]> QueueAgentFiles(AgentRequest request)
    {
        var paths = RequestedPaths(request);
        if (paths.Length == 0)
            return new() { Status = AgentStatusCode.InvalidInput, Message = "At least one path is required." };
        return agentActions.QueueFiles(paths.Select(path => (path, MetaDrawAgentActions.InferKind(path))));
    }

    private async Task<AgentActionResult<AgentFileSnapshot[]>> LoadAgentFilesAsync(string[] paths, CancellationToken cancellationToken)
    {
        foreach (var path in paths)
        {
            if (agentActions.GetState().Files.All(file => !string.Equals(file.Path, Path.GetFullPath(path), StringComparison.OrdinalIgnoreCase)))
            {
                var queued = agentActions.QueueFile(path, MetaDrawAgentActions.InferKind(path));
                if (queued.Status != AgentStatusCode.Ok)
                    return new() { Status = queued.Status, Message = queued.Message, Value = new[] { queued.File }, State = queued.State };
            }
        }
        return await agentActions.LoadFilesAsync(paths, cancellationToken);
    }

    private async Task<AgentLoadResult> LoadQueuedFilesForAgent(IReadOnlyList<string> paths, CancellationToken cancellationToken)
    {
        // The loader reads every queued file again and replaces what was loaded. Its messages
        // include notices (PSMs skipped for want of their spectra file), so success is decided
        // by whether the requested files are loaded now.
        var messages = await LoadFilesCoreAsync(true);
        return MetaDrawAgentActions.EvaluateLoad(MetaDrawLogic, paths, messages);
    }

    private async Task<AgentLoadResult> UnloadFilesForAgent(IReadOnlyList<string> paths, CancellationToken cancellationToken)
    {
        List<string> messages = new();
        var remainingSpectra = MetaDrawLogic.SpectraFilePaths.Where(path => !paths.Contains(Path.GetFullPath(path), StringComparer.OrdinalIgnoreCase)).ToArray();
        var remainingResults = MetaDrawLogic.SpectralMatchResultFilePaths.Where(path => !paths.Contains(Path.GetFullPath(path), StringComparer.OrdinalIgnoreCase)).ToArray();
        var remainingLibraries = MetaDrawLogic.SpectralLibraryPaths.Where(path => !paths.Contains(Path.GetFullPath(path), StringComparer.OrdinalIgnoreCase)).ToArray();
        MetaDrawLogic.CleanUpResources();
        foreach (var path in remainingSpectra.Concat(remainingResults).Concat(remainingLibraries))
            AddFile(path);
        MetaDrawLogic.CleanUpCurrentlyDisplayedPlots();
        ClearPresentationArea();
        if (remainingSpectra.Length + remainingResults.Length + remainingLibraries.Length > 0)
            messages = await LoadFilesCoreAsync(true);
        if (dataGridScanNums.SelectedItem is SpectrumMatchFromTsv selected && !MetaDrawLogic.FilteredListOfPsms.Contains(selected))
        {
            dataGridScanNums.SelectedIndex = -1;
            ClearPresentationArea();
        }
        // The files are gone from the window either way; what the reload of the rest had to say
        // (PSMs that lost their spectra file, for example) goes back as the message.
        return MetaDrawAgentActions.EvaluateLoad(MetaDrawLogic, Array.Empty<string>(), messages);
    }

    private static AgentActionResult<object> AsObject<T>(AgentActionResult<T> result) => new()
    {
        Status = result.Status, Message = result.Message, Value = result.Value, Filter = result.Filter, File = result.File, State = result.State
    };

    private static object CompactResult(AgentActionResult<object> result) => new
    {
        status = result.Status, message = result.Message, value = result.Value, file = result.File, filter = result.Filter,
        state = result.State
    };

    private static AgentReply SuccessReply(AgentRequest request, object value) => new()
    {
        Id = request.Id, Ok = true, Result = JsonSerializer.SerializeToElement(value)
    };

    private static AgentReply ErrorReply(string id, AgentStatusCode code, string message) => new()
    {
        Id = id, Ok = false, Error = AgentError.Create(code, message ?? code.ToString()), Result = JsonSerializer.SerializeToElement(new { status = code })
    };

    private static string RequiredPath(AgentRequest request) => request.Args.GetProperty("path").GetString();
    private static string OptionalKind(AgentRequest request) => request.Args.TryGetProperty("kind", out var kind) ? kind.GetString() : "result";
    private static string[] RequestedPaths(AgentRequest request)
    {
        if (request.Args.TryGetProperty("paths", out var paths) && paths.ValueKind == JsonValueKind.Array)
            return paths.EnumerateArray().Select(path => path.GetString()).Where(path => !string.IsNullOrWhiteSpace(path)).ToArray();
        if (request.Args.TryGetProperty("path", out var path))
            return new[] { path.GetString() };
        return Array.Empty<string>();
    }

    private AgentStatusCode UnloadResultFileForAgent(string path)
    {
        MetaDrawLogic.SpectralMatchResultFilePaths.Remove(path);
        MetaDrawLogic.SpectralMatchesGroupedByFile.Remove(Path.GetFileName(path));
        return AgentStatusCode.Ok;
    }

    private void SelectPsmForAgent(SpectrumMatchFromTsv psm)
    {
        suppressAgentGridSelectionEvent = true;
        var previous = agentRenderedPsm;
        agentRenderedPsm = psm;
        try
        {
            SelectTabForAgent(AgentTabId.PsmAnnotation);

            // Row highlighting is best-effort; the requested PSM is already resolved and
            // must render even when the grid cannot adopt it as SelectedItem.
            try
            {
                // By item, not by position: the grid shows a view the user can sort or search,
                // so a position in the filtered list is not a row in the grid.
                if (MetaDrawLogic.FilteredListOfPsms.Contains(psm))
                {
                    dataGridScanNums.SelectedItem = psm;
                    dataGridScanNums.ScrollIntoView(psm);
                }
            }
            catch (InvalidOperationException)
            {
            }

            // The interactive renderer can show modal errors; a pipe caller cannot dismiss them.
            // The window is the sender on purpose: RenderPsm reads a plain object as "an option was
            // picked in the ambiguous-sequence dropdown" and would draw whatever that dropdown still
            // holds from an earlier PSM. With any other sender an ambiguous PSM gets its own options.
            RenderPsm(psm, this, interactive: false);
        }
        catch
        {
            agentRenderedPsm = previous;
            throw;
        }
        finally
        {
            suppressAgentGridSelectionEvent = false;
        }
    }

    private bool SelectTabForAgent(AgentTabId tab)
    {
        if (tab is AgentTabId.ChildScan or AgentTabId.ParentChildScan or AgentTabId.SequenceCoverage)
        {
            MetaDrawTabControl.SelectedIndex = tab switch { AgentTabId.ChildScan => 0, AgentTabId.ParentChildScan => 1, _ => 2 };
            MainTabControl.SelectedIndex = 0;
        }
        else
        {
            MainTabControl.SelectedIndex = tab switch { AgentTabId.PsmAnnotation => 0, AgentTabId.DataVisualization => 1, AgentTabId.ProteinCoverage => 2, AgentTabId.ChimeraAnalysis => 3, AgentTabId.DeconvolutionExploration => 4, _ => -1 };
        }
        return MainTabControl.SelectedIndex >= 0;
    }

    private bool SelectDeconScanForAgent(string spectraFile, int scanNumber)
    {
        var file = MetaDrawLogic.MsDataFiles.FirstOrDefault(f => string.Equals(f.Key, Path.GetFileNameWithoutExtension(spectraFile), StringComparison.OrdinalIgnoreCase)).Value;
        var scan = file?.GetAllScansList().FirstOrDefault(s => s.OneBasedScanNumber == scanNumber);
        if (file is null || scan is null) return false;
        DeconExplorationViewModel.SelectedMsDataFile = file;
        DeconExplorationViewModel.SelectedMsDataScan = scan;
        MainTabControl.SelectedIndex = 4;
        return true;
    }

    private bool SelectChimeraGroupForAgent(string spectraFile, int ms1Scan, int ms2Scan)
    {
        var group = ChimeraAnalysisTabViewModel.ChimeraGroupViewModels.FirstOrDefault(g =>
            string.Equals(g.FileNameWithoutExtension, Path.GetFileNameWithoutExtension(spectraFile), StringComparison.OrdinalIgnoreCase)
            && g.Ms1Scan.OneBasedScanNumber == ms1Scan && g.Ms2Scan.OneBasedScanNumber == ms2Scan);
        if (group is null) return false;
        ChimeraAnalysisTabViewModel.SelectedChimeraGroup = group;
        MainTabControl.SelectedIndex = 3;
        return true;
    }

    private void RefreshForAgent()
    {
        if (Dispatcher.HasShutdownStarted || Dispatcher.HasShutdownFinished)
            return;

        void Refresh() => RefreshPlotsAfterSettingsChange(this, new MetaDrawSettingsChangedEventArgs { FilterChanged = true });
        // Always post, including when already on this dispatcher. Filter refresh touches
        // shared/static state and can synchronously reselect/render; doing it inline from
        // the pipe mutation can block the dispatcher and its follow-up state reads.
        _ = Dispatcher.InvokeAsync(Refresh, DispatcherPriority.Normal);
    }
}
