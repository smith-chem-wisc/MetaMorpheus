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
        _ = agentPipeServer.StartAsync();
    }

    private async Task DisposeAgentBridgeAsync()
    {
        if (agentBridgeDisposed)
            return;

        agentBridgeDisposed = true;
        agentActions?.Dispose();
        if (agentPipeServer is not null)
            await agentPipeServer.DisposeAsync();
        agentMutationGate.Dispose();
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
        return agentActions.QueueFiles(paths.Select(path => (path, InferKind(path))));
    }

    private async Task<AgentActionResult<AgentFileSnapshot[]>> LoadAgentFilesAsync(string[] paths, CancellationToken cancellationToken)
    {
        foreach (var path in paths)
        {
            if (agentActions.GetState().Files.All(file => !string.Equals(file.Path, Path.GetFullPath(path), StringComparison.OrdinalIgnoreCase)))
            {
                var queued = agentActions.QueueFile(path, InferKind(path));
                if (queued.Status != AgentStatusCode.Ok)
                    return new() { Status = queued.Status, Message = queued.Message, Value = new[] { queued.File }, State = queued.State };
            }
        }
        return await agentActions.LoadFilesAsync(paths, cancellationToken);
    }

    private async Task<AgentStatusCode> LoadQueuedFilesForAgent(IReadOnlyList<string> paths, CancellationToken cancellationToken)
    {
        var errors = await LoadFilesCoreAsync(true);
        return errors.Count == 0 ? AgentStatusCode.Ok : AgentStatusCode.LoadFailed;
    }

    private async Task<AgentStatusCode> UnloadFilesForAgent(IReadOnlyList<string> paths, CancellationToken cancellationToken)
    {
        var remainingSpectra = MetaDrawLogic.SpectraFilePaths.Where(path => !paths.Contains(Path.GetFullPath(path), StringComparer.OrdinalIgnoreCase)).ToArray();
        var remainingResults = MetaDrawLogic.SpectralMatchResultFilePaths.Where(path => !paths.Contains(Path.GetFullPath(path), StringComparer.OrdinalIgnoreCase)).ToArray();
        var remainingLibraries = MetaDrawLogic.SpectralLibraryPaths.Where(path => !paths.Contains(Path.GetFullPath(path), StringComparer.OrdinalIgnoreCase)).ToArray();
        MetaDrawLogic.CleanUpResources();
        foreach (var path in remainingSpectra.Concat(remainingResults).Concat(remainingLibraries))
            AddFile(path);
        MetaDrawLogic.CleanUpCurrentlyDisplayedPlots();
        ClearPresentationArea();
        if (remainingSpectra.Length + remainingResults.Length + remainingLibraries.Length > 0)
        {
            var errors = await LoadFilesCoreAsync(true);
            if (errors.Count > 0)
                return AgentStatusCode.LoadFailed;
        }
        if (dataGridScanNums.SelectedItem is SpectrumMatchFromTsv selected && !MetaDrawLogic.FilteredListOfPsms.Contains(selected))
        {
            dataGridScanNums.SelectedIndex = -1;
            ClearPresentationArea();
        }
        return AgentStatusCode.Ok;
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
    private static string InferKind(string path) => path.EndsWith(".psmtsv", StringComparison.OrdinalIgnoreCase) || path.EndsWith(".tsv", StringComparison.OrdinalIgnoreCase) ? "result" : path.EndsWith(".msp", StringComparison.OrdinalIgnoreCase) || path.EndsWith(".msl", StringComparison.OrdinalIgnoreCase) ? "library" : path.EndsWith(".txt", StringComparison.OrdinalIgnoreCase) ? "prose" : "spectra";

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
                int index = MetaDrawLogic.FilteredListOfPsms.IndexOf(psm);
                if (index >= 0)
                {
                    dataGridScanNums.SelectedIndex = index;
                    dataGridScanNums.ScrollIntoView(psm);
                }
            }
            catch (InvalidOperationException)
            {
            }

            // The interactive renderer can show modal errors; a pipe caller cannot dismiss them.
            RenderPsm(psm, new object(), interactive: false);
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
