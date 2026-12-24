using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using ModelContextProtocol.Protocol;
using ModelContextProtocol.Server;

namespace MetaDrawAgentMcp;

public enum MetaDrawTab
{
    PsmAnnotation,
    DataVisualization,
    ProteinCoverage,
    ChimeraAnalysis,
    DeconvolutionExploration,
    ChildScan,
    ParentChildScan,
    SequenceCoverage
}

[McpServerToolType]
public sealed class MetaDrawTools
{
    private const string StateMethod = "get_state";
    private static readonly JsonElement EmptyArgs = JsonSerializer.SerializeToElement(new { });
    private static readonly JsonSerializerOptions SerializerOptions = new()
    {
        PropertyNamingPolicy = JsonNamingPolicy.CamelCase
    };

    private readonly IMetaDrawAgentClient _client;

    public MetaDrawTools(IMetaDrawAgentClient client)
    {
        _client = client ?? throw new ArgumentNullException(nameof(client));
    }

    [McpServerTool(Name = "list_instances", ReadOnly = true, OpenWorld = false)]
    [Description("Lists live MetaDraw windows with their local endpoint metadata and a bounded state snapshot. A stale window is listed without a fabricated state.")]
    public async Task<CallToolResult> ListInstancesAsync(CancellationToken cancellationToken)
    {
        IReadOnlyList<AgentInstanceEndpoint> endpoints;
        try
        {
            endpoints = await _client.ListInstancesAsync(cancellationToken).ConfigureAwait(false);
        }
        catch (OperationCanceledException)
        {
            throw;
        }
        catch (Exception exception)
        {
            return CreateError(null, AgentPipeErrorCode.Internal, exception.Message);
        }

        var instances = new List<Dictionary<string, object>>();
        foreach (AgentInstanceEndpoint endpoint in endpoints ?? Array.Empty<AgentInstanceEndpoint>())
        {
            cancellationToken.ThrowIfCancellationRequested();

            Dictionary<string, object> state = null;
            Dictionary<string, object> stateError = null;
            try
            {
                AgentPipeReply reply = await _client
                    .SendAsync(endpoint.InstanceId, StateMethod, EmptyArgs, cancellationToken)
                    .ConfigureAwait(false);

                if (TryGetSuccess(reply, out AgentPipeError error)
                    && TryGetObject(reply.Result, out JsonElement stateElement))
                {
                    state = CompactState(stateElement, endpoint.Title);
                }
                else
                {
                    stateError = ErrorPayload(reply, error.Message, "The state snapshot is unavailable.");
                }
            }
            catch (OperationCanceledException)
            {
                throw;
            }
            catch (Exception exception)
            {
                stateError = new Dictionary<string, object>
                {
                    ["code"] = AgentPipeErrorCode.Internal.ToString(),
                    ["message"] = exception.Message
                };
            }

            var instance = new Dictionary<string, object>
            {
                ["instanceId"] = endpoint.InstanceId,
                ["title"] = endpoint.Title,
                ["processId"] = endpoint.ProcessId,
                ["pipeName"] = endpoint.PipeName,
                ["protocolVersion"] = endpoint.ProtocolVersion,
                ["processStartTimeUtc"] = endpoint.ProcessStartTimeUtc,
                ["state"] = state
            };

            if (stateError != null)
                instance["stateError"] = stateError;

            instances.Add(instance);
        }

        return CreateSuccess(null, new Dictionary<string, object> { ["instances"] = instances });
    }

    [McpServerTool(Name = "get_state", ReadOnly = true, OpenWorld = false)]
    [Description("Returns the requested MetaDraw window's title, queued and loaded paths, active tab, selected PSM identity, process filters and state revision.")]
    public async Task<CallToolResult> GetStateAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        IReadOnlyList<AgentInstanceEndpoint> endpoints;
        try
        {
            endpoints = await _client.ListInstancesAsync(cancellationToken).ConfigureAwait(false);
        }
        catch (OperationCanceledException)
        {
            throw;
        }
        catch (Exception exception)
        {
            return CreateError(instanceId, AgentPipeErrorCode.Internal, exception.Message);
        }

        AgentInstanceEndpoint endpoint = endpoints?.FirstOrDefault(
            candidate => InstanceIdsEqual(candidate.InstanceId, instanceId));
        if (endpoint == null)
        {
            return CreateError(
                instanceId,
                AgentPipeErrorCode.StaleInstance,
                $"No live MetaDraw instance with id '{instanceId}' is registered.");
        }

        AgentPipeReply reply = await SendAsync(instanceId, StateMethod, EmptyArgs, cancellationToken).ConfigureAwait(false);
        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message);

        if (!TryGetObject(reply.Result, out JsonElement state))
            return CreateError(instanceId, AgentPipeErrorCode.Internal, "The endpoint returned no state object.");

        var payload = new Dictionary<string, object>
        {
            ["title"] = endpoint.Title,
            ["state"] = CompactState(state, endpoint.Title)
        };
        AddRevision(payload, state);
        return CreateSuccess(instanceId, payload);
    }

    [McpServerTool(Name = "add_files", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Queues existing local spectra, result, library or prose files in the requested MetaDraw window. The whole batch is validated before forwarding.")]
    public async Task<CallToolResult> AddFilesAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        [Description("Existing local file paths or Bruker .d directories to queue.")] string[] paths,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        validation = ValidatePaths(paths, requireExisting: true, out string[] canonicalPaths);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        AgentPipeReply reply = await SendAsync(
                instanceId,
                "add_files",
                JsonSerializer.SerializeToElement(new { paths = canonicalPaths }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        return CreateBatchResult(instanceId, reply);
    }

    [McpServerTool(Name = "load_files", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Loads queued files in the requested MetaDraw window. When paths are omitted, the queued paths are read from get_state and forwarded explicitly; no files are added.")]
    public async Task<CallToolResult> LoadFilesAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        [Description("Optional queued paths to load. Omit to load every queued path.")] string[] paths = null,
        CancellationToken cancellationToken = default)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        string[] canonicalPaths;
        if (paths == null || paths.Length == 0)
        {
            AgentPipeReply stateReply = await SendAsync(instanceId, StateMethod, EmptyArgs, cancellationToken).ConfigureAwait(false);
            if (!TryGetSuccess(stateReply, out AgentPipeError stateError))
                return CreateError(instanceId, stateError.Code, stateError.Message);

            if (!TryGetObject(stateReply.Result, out JsonElement state))
                return CreateError(instanceId, AgentPipeErrorCode.Internal, "The endpoint returned no state object.");

            string[] queuedPaths = ReadStringArray(state, "queuedFiles");
            if (queuedPaths.Length == 0)
                return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "No queued files to load. Call add_files first.");

            validation = ValidatePaths(queuedPaths, requireExisting: true, out canonicalPaths);
            if (validation != null)
                return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);
        }
        else
        {
            validation = ValidatePaths(paths, requireExisting: true, out canonicalPaths);
            if (validation != null)
                return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);
        }

        AgentPipeReply reply = await SendAsync(
                instanceId,
                "load_files",
                JsonSerializer.SerializeToElement(new { paths = canonicalPaths }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        return CreateBatchResult(instanceId, reply);
    }

    [McpServerTool(Name = "unload_files", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Unloads the requested paths from the MetaDraw window without deleting any source file.")]
    public async Task<CallToolResult> UnloadFilesAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        [Description("Queued or loaded paths to unload.")] string[] paths,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        validation = ValidatePaths(paths, requireExisting: false, out string[] canonicalPaths);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        AgentPipeReply reply = await SendAsync(
                instanceId,
                "unload_files",
                JsonSerializer.SerializeToElement(new { paths = canonicalPaths }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        return CreateBatchResult(instanceId, reply);
    }

    [McpServerTool(Name = "try_display_psm", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Selects exactly one loaded PSM by source result path, file name, scan, sequence and charge. The response reports the selected identity from the subsequent state snapshot and never returns a PSM collection.")]
    public async Task<CallToolResult> TryDisplayPsmAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        [Description("Existing source result TSV path.")] string resultFilePath,
        [Description("Result file name without extension, as recorded by MetaDraw.")] string fileName,
        [Description("One-based MS2 scan number.")] int scanNumber,
        [Description("Full sequence including modifications.")] string fullSequence,
        [Description("Precursor charge.")] int precursorCharge,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        validation = ValidatePaths(new[] { resultFilePath }, requireExisting: true, out string[] canonicalPaths);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        if (string.IsNullOrWhiteSpace(fileName)
            || fileName.IndexOfAny(Path.GetInvalidFileNameChars()) >= 0
            || !string.Equals(Path.GetFileName(fileName), fileName, StringComparison.Ordinal))
        {
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "A valid result file name without a directory is required.");
        }

        if (scanNumber < 1)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "A positive MS2 scan number is required.");

        if (string.IsNullOrWhiteSpace(fullSequence))
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "A full sequence is required.");

        if (precursorCharge < 1)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "A positive precursor charge is required.");

        AgentPipeReply reply = await SendAsync(
                instanceId,
                "try_display_psm",
                JsonSerializer.SerializeToElement(new
                {
                    resultFilePath = canonicalPaths[0],
                    fileName,
                    scanNumber,
                    fullSequence,
                    precursorCharge
                }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message);

        AgentPipeReply stateReply = await SendAsync(instanceId, StateMethod, EmptyArgs, cancellationToken).ConfigureAwait(false);
        if (!TryGetSuccess(stateReply, out AgentPipeError stateError))
            return CreateError(instanceId, stateError.Code, stateError.Message);

        if (!TryGetObject(stateReply.Result, out JsonElement state))
            return CreateError(instanceId, AgentPipeErrorCode.Internal, "The endpoint returned no state object.");

        Dictionary<string, object> selected = ReadSelected(state);
        if (selected == null || string.IsNullOrWhiteSpace(selected["resultFilePath"] as string))
            return CreateError(instanceId, AgentPipeErrorCode.Internal, "The state snapshot did not include a selected PSM source path.");

        var payload = new Dictionary<string, object>
        {
            ["activeTab"] = ReadString(state, "activeTab"),
            ["selected"] = selected
        };
        AddRevision(payload, state);
        return CreateSuccess(instanceId, payload);
    }

    [McpServerTool(Name = "select_tab", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Selects a currently defined MetaDraw tab in the requested window.")]
    public async Task<CallToolResult> SelectTabAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        [Description("One of the currently defined MetaDraw tab names.")] string tab,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        if (!TryParseTab(tab, out MetaDrawTab parsedTab))
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "Unknown MetaDraw tab.");

        string canonicalTab = parsedTab.ToString();
        AgentPipeReply reply = await SendAsync(
                instanceId,
                "select_tab",
                JsonSerializer.SerializeToElement(new { tab = canonicalTab }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message);

        var payload = new Dictionary<string, object> { ["tab"] = canonicalTab };
        AddRevision(payload, reply.Result);
        return CreateSuccess(instanceId, payload);
    }

    [McpServerTool(Name = "select_decon_scan", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Selects one deconvolution scan by spectra file and one-based scan number in the requested window.")]
    public async Task<CallToolResult> SelectDeconScanAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        [Description("Existing spectra file path or Bruker .d directory.")] string spectraFile,
        [Description("One-based scan number.")] int scanNumber,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        validation = ValidatePaths(new[] { spectraFile }, requireExisting: true, out string[] canonicalPaths);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        if (scanNumber < 1)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "A positive scan number is required.");

        AgentPipeReply reply = await SendAsync(
                instanceId,
                "select_decon_scan",
                JsonSerializer.SerializeToElement(new { spectraFile = canonicalPaths[0], scanNumber }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message);

        var payload = new Dictionary<string, object>
        {
            ["spectraFile"] = canonicalPaths[0],
            ["scanNumber"] = scanNumber
        };
        AddRevision(payload, reply.Result);
        return CreateSuccess(instanceId, payload);
    }

    [McpServerTool(Name = "select_chimera_group", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Selects one chimera group by spectra file, MS1 scan and MS2 scan in the requested window.")]
    public async Task<CallToolResult> SelectChimeraGroupAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        [Description("Existing spectra file path or Bruker .d directory.")] string spectraFile,
        [Description("One-based MS1 scan number.")] int ms1Scan,
        [Description("One-based MS2 scan number.")] int ms2Scan,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        validation = ValidatePaths(new[] { spectraFile }, requireExisting: true, out string[] canonicalPaths);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        if (ms1Scan < 1 || ms2Scan < 1)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "Positive MS1 and MS2 scan numbers are required.");

        AgentPipeReply reply = await SendAsync(
                instanceId,
                "select_chimera_group",
                JsonSerializer.SerializeToElement(new { spectraFile = canonicalPaths[0], ms1Scan, ms2Scan }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message);

        var payload = new Dictionary<string, object>
        {
            ["spectraFile"] = canonicalPaths[0],
            ["ms1Scan"] = ms1Scan,
            ["ms2Scan"] = ms2Scan
        };
        AddRevision(payload, reply.Result);
        return CreateSuccess(instanceId, payload);
    }

    [McpServerTool(Name = "get_filters", ReadOnly = true, OpenWorld = false)]
    [Description("Returns the process-global MetaDraw filter snapshot and the requested window's state revision.")]
    public async Task<CallToolResult> GetFiltersAsync(
        [Description("Dashed GUID of the MetaDraw window.")] string instanceId,
        CancellationToken cancellationToken)
    {
        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation);

        AgentPipeReply reply = await SendAsync(instanceId, "get_filters", EmptyArgs, cancellationToken).ConfigureAwait(false);
        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message);

        if (!TryGetProperty(reply.Result, "filter", out JsonElement filter) || filter.ValueKind != JsonValueKind.Object)
            return CreateError(instanceId, AgentPipeErrorCode.Internal, "The endpoint returned no filter snapshot.");

        var payload = new Dictionary<string, object>
        {
            ["filter"] = ReadFilters(filter)
        };
        AddRevision(payload, reply.Result);
        return CreateSuccess(instanceId, payload);
    }

    [McpServerTool(Name = "set_filters", ReadOnly = false, Destructive = false, OpenWorld = false)]
    [Description("Sets the process-global MetaDraw filters. Because MetaDrawSettings is static, every live window in the same process is affected; the response lists those instance ids, reports whether that list is complete, and warns about the process-wide scope.")]
    public async Task<CallToolResult> SetFiltersAsync(
        [Description("Dashed GUID of the MetaDraw window that receives the request.")] string instanceId,
        [Description("Maximum q-value between 0 and 1.")] double maxQValue,
        [Description("Include decoy PSMs.")] bool includeDecoys,
        [Description("Include contaminant PSMs.")] bool includeContaminants,
        [Description("Include ambiguous PSMs.")] bool includeAmbiguous,
        CancellationToken cancellationToken)
    {
        var extra = new Dictionary<string, object>
        {
            ["processGlobalWarning"] = true,
            ["affectedInstanceIds"] = Array.Empty<string>(),
            ["affectedInstancesComplete"] = false
        };

        string validation = ValidateInstanceId(instanceId);
        if (validation != null)
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, validation, extra);

        if (!IsValidQValue(maxQValue))
            return CreateError(instanceId, AgentPipeErrorCode.InvalidInput, "Max q-value must be finite and between 0 and 1.", extra);

        AgentPipeReply reply = await SendAsync(
                instanceId,
                "set_filters",
                JsonSerializer.SerializeToElement(new
                {
                    maxQValue,
                    includeDecoys,
                    includeContaminants,
                    includeAmbiguous,
                    scope = "process"
                }, SerializerOptions),
                cancellationToken)
            .ConfigureAwait(false);

        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message, extra);

        if (!TryGetProperty(reply.Result, "filter", out JsonElement filter) || filter.ValueKind != JsonValueKind.Object)
        {
            extra["mutationApplied"] = true;
            return CreateError(instanceId, AgentPipeErrorCode.Internal, "The endpoint returned no filter snapshot.", extra);
        }

        AgentPipeReply stateReply = await SendAsync(instanceId, StateMethod, EmptyArgs, cancellationToken).ConfigureAwait(false);
        if (!TryGetSuccess(stateReply, out AgentPipeError stateError))
        {
            extra["mutationApplied"] = true;
            return CreateError(instanceId, stateError.Code, stateError.Message, extra);
        }

        if (!TryGetObject(stateReply.Result, out JsonElement state))
        {
            extra["mutationApplied"] = true;
            return CreateError(instanceId, AgentPipeErrorCode.Internal, "The endpoint returned no state object.", extra);
        }

        var payload = new Dictionary<string, object>
        {
            ["processGlobalWarning"] = true,
            ["filter"] = ReadFilters(filter)
        };
        AddRevision(payload, state);

        int? processId = ReadInt32(state, "processId");
        (string[] affectedIds, bool affectedComplete) = await DiscoverAffectedInstancesAsync(
                instanceId,
                processId,
                cancellationToken)
            .ConfigureAwait(false);

        payload["affectedInstanceIds"] = affectedIds;
        payload["affectedInstancesComplete"] = affectedComplete;

        // The affected list always names the target; echo that spelling so one window has one id in the payload.
        return CreateSuccess(affectedIds.First(id => InstanceIdsEqual(id, instanceId)), payload);
    }

    private async Task<(string[] Ids, bool Complete)> DiscoverAffectedInstancesAsync(
        string targetInstanceId,
        int? processId,
        CancellationToken cancellationToken)
    {
        IReadOnlyList<AgentInstanceEndpoint> endpoints;
        try
        {
            endpoints = await _client.ListInstancesAsync(cancellationToken).ConfigureAwait(false);
        }
        catch (OperationCanceledException)
        {
            throw;
        }
        catch
        {
            return (new[] { targetInstanceId }, false);
        }

        if (endpoints == null)
            return (new[] { targetInstanceId }, false);

        var affected = new List<string>();
        int? effectiveProcessId = processId;
        AgentInstanceEndpoint target = endpoints.FirstOrDefault(
            endpoint => InstanceIdsEqual(endpoint.InstanceId, targetInstanceId));
        effectiveProcessId ??= target?.ProcessId;

        if (effectiveProcessId.HasValue)
        {
            affected.AddRange(endpoints
                .Where(endpoint => endpoint.ProcessId == effectiveProcessId.Value)
                .Select(endpoint => endpoint.InstanceId));
        }

        if (!affected.Any(id => InstanceIdsEqual(id, targetInstanceId)))
            affected.Insert(0, targetInstanceId);

        return (affected.Distinct(StringComparer.OrdinalIgnoreCase).ToArray(), effectiveProcessId.HasValue);
    }

    private async Task<AgentPipeReply> SendAsync(
        string instanceId,
        string method,
        JsonElement args,
        CancellationToken cancellationToken)
    {
        try
        {
            return await _client.SendAsync(instanceId, method, args, cancellationToken).ConfigureAwait(false);
        }
        catch (OperationCanceledException)
        {
            throw;
        }
        catch (Exception exception)
        {
            return new AgentPipeReply
            {
                Version = AgentPipeProtocol.Version1,
                Ok = false,
                Error = AgentPipeError.Create(AgentPipeErrorCode.Internal, exception.Message)
            };
        }
    }

    private static CallToolResult CreateBatchResult(string instanceId, AgentPipeReply reply)
    {
        if (!TryGetSuccess(reply, out AgentPipeError error))
            return CreateError(instanceId, error.Code, error.Message);

        var payload = new Dictionary<string, object>();
        if (TryGetProperty(reply.Result, "value", out JsonElement value) && value.ValueKind != JsonValueKind.Null)
            payload["files"] = ReadFiles(value);
        else if (TryGetProperty(reply.Result, "file", out JsonElement file) && file.ValueKind != JsonValueKind.Null)
            payload["files"] = ReadFiles(file);

        AddRevision(payload, reply.Result);
        return CreateSuccess(instanceId, payload);
    }

    private static Dictionary<string, object> CompactState(JsonElement state, string title = null)
    {
        var compact = new Dictionary<string, object>
        {
            ["title"] = string.IsNullOrWhiteSpace(title) ? ReadString(state, "title") : title,
            ["queuedFiles"] = ReadStringArray(state, "queuedFiles"),
            ["loadedFiles"] = ReadStringArray(state, "loadedFiles"),
            ["activeTab"] = ReadString(state, "activeTab"),
            ["selected"] = ReadSelected(state),
            ["filters"] = ReadFiltersFromState(state)
        };

        AddRevision(compact, state);
        return compact;
    }

    private static Dictionary<string, object> ReadSelected(JsonElement state)
    {
        if (!TryGetProperty(state, "selected", out JsonElement selected) || selected.ValueKind != JsonValueKind.Object)
            return null;

        return new Dictionary<string, object>
        {
            ["resultFilePath"] = ReadString(selected, "resultFilePath"),
            ["fileName"] = ReadString(selected, "fileName"),
            ["scanNumber"] = ReadInt32(selected, "scanNumber"),
            ["fullSequence"] = ReadString(selected, "fullSequence"),
            ["precursorCharge"] = ReadInt32(selected, "precursorCharge")
        };
    }

    private static Dictionary<string, object> ReadFiltersFromState(JsonElement state)
    {
        return TryGetProperty(state, "filters", out JsonElement filters) && filters.ValueKind == JsonValueKind.Object
            ? ReadFilters(filters)
            : null;
    }

    private static Dictionary<string, object> ReadFilters(JsonElement filters)
    {
        return new Dictionary<string, object>
        {
            ["maxQValue"] = ReadDouble(filters, "maxQValue"),
            ["includeDecoys"] = ReadBool(filters, "includeDecoys"),
            ["includeContaminants"] = ReadBool(filters, "includeContaminants"),
            ["includeAmbiguous"] = ReadBool(filters, "includeAmbiguous"),
            ["ambiguityFilter"] = ReadString(filters, "ambiguityFilter"),
            ["scope"] = ReadString(filters, "scope")
        };
    }

    private static List<Dictionary<string, object>> ReadFiles(JsonElement value)
    {
        var files = new List<Dictionary<string, object>>();
        if (value.ValueKind == JsonValueKind.Array)
        {
            foreach (JsonElement item in value.EnumerateArray())
            {
                Dictionary<string, object> file = ReadFile(item);
                if (file != null)
                    files.Add(file);
            }
        }
        else
        {
            Dictionary<string, object> file = ReadFile(value);
            if (file != null)
                files.Add(file);
        }

        return files;
    }

    private static Dictionary<string, object> ReadFile(JsonElement file)
    {
        if (file.ValueKind != JsonValueKind.Object)
            return null;

        return new Dictionary<string, object>
        {
            ["path"] = ReadString(file, "path"),
            ["kind"] = ReadString(file, "kind"),
            ["isQueued"] = ReadBool(file, "isQueued"),
            ["isLoaded"] = ReadBool(file, "isLoaded"),
            ["error"] = ReadString(file, "error")
        };
    }

    private static void AddRevision(Dictionary<string, object> payload, JsonElement root)
    {
        if (TryGetProperty(root, "state", out JsonElement state) && ReadInt64(state, "stateRevision") is long nestedRevision)
            payload["stateRevision"] = nestedRevision;
        else if (ReadInt64(root, "stateRevision") is long revision)
            payload["stateRevision"] = revision;
    }

    private static bool TryGetSuccess(AgentPipeReply reply, out AgentPipeError error)
    {
        if (reply == null)
        {
            error = AgentPipeError.Create(AgentPipeErrorCode.Internal, "The endpoint returned no reply.");
            return false;
        }

        if (reply.Ok)
        {
            error = AgentPipeError.Ok();
            return true;
        }

        error = reply.Error ?? AgentPipeError.Create(
            AgentPipeErrorCode.Internal,
            "The endpoint returned an error without a status.");
        return false;
    }

    private static Dictionary<string, object> ErrorPayload(
        AgentPipeReply reply,
        string fallbackMessage,
        string defaultMessage)
    {
        AgentPipeErrorCode code = reply?.Error?.Code ?? AgentPipeErrorCode.Internal;
        string message = reply?.Error?.Message;
        if (string.IsNullOrWhiteSpace(message))
            message = string.IsNullOrWhiteSpace(fallbackMessage) ? defaultMessage : fallbackMessage;

        return new Dictionary<string, object>
        {
            ["code"] = code.ToString(),
            ["message"] = message
        };
    }

    private static CallToolResult CreateSuccess(string instanceId, Dictionary<string, object> payload)
    {
        payload["status"] = AgentPipeErrorCode.Ok.ToString();
        payload["message"] = string.Empty;
        if (!string.IsNullOrWhiteSpace(instanceId))
            payload["instanceId"] = instanceId;

        return Create(payload, isError: false);
    }

    private static CallToolResult CreateError(
        string instanceId,
        AgentPipeErrorCode code,
        string message,
        Dictionary<string, object> extra = null)
    {
        // An error result never reports success, even if the endpoint sent a failure coded Ok.
        if (code == AgentPipeErrorCode.Ok)
            code = AgentPipeErrorCode.Internal;

        Dictionary<string, object> payload = extra ?? new Dictionary<string, object>();
        payload["status"] = code.ToString();
        payload["message"] = string.IsNullOrWhiteSpace(message) ? code.ToString() : message;
        if (!string.IsNullOrWhiteSpace(instanceId))
            payload["instanceId"] = instanceId;

        return Create(payload, isError: true);
    }

    private static CallToolResult Create(Dictionary<string, object> payload, bool isError)
    {
        JsonElement structured = JsonSerializer.SerializeToElement(payload, SerializerOptions);
        return new CallToolResult
        {
            Content = new List<ContentBlock>
            {
                new TextContentBlock { Text = structured.GetRawText() }
            },
            StructuredContent = structured,
            IsError = isError ? true : null
        };
    }

    private static string ValidateInstanceId(string instanceId)
    {
        if (string.IsNullOrWhiteSpace(instanceId))
            return "An instanceId is required.";

        return instanceId.Length > 128 ? "The instanceId is too long." : null;
    }

    private static string ValidatePaths(string[] paths, bool requireExisting, out string[] canonicalPaths)
    {
        canonicalPaths = Array.Empty<string>();
        if (paths == null || paths.Length == 0)
            return "At least one path is required.";

        var validated = new List<string>();
        foreach (string path in paths)
        {
            if (string.IsNullOrWhiteSpace(path))
                return "Paths cannot be empty.";

            string canonical;
            try
            {
                canonical = Path.GetFullPath(path);
            }
            catch (Exception exception) when (exception is ArgumentException or NotSupportedException or PathTooLongException)
            {
                return $"Invalid path '{path}': {exception.Message}";
            }

            if (requireExisting && !PathExists(canonical))
                return $"Path does not exist: {canonical}";

            if (Directory.Exists(canonical) && !canonical.EndsWith(".d", StringComparison.OrdinalIgnoreCase))
                return $"Unsupported directory path: {canonical}";

            validated.Add(canonical);
        }

        canonicalPaths = validated.ToArray();
        return null;
    }

    private static bool PathExists(string path)
    {
        return File.Exists(path)
            || (Directory.Exists(path) && path.EndsWith(".d", StringComparison.OrdinalIgnoreCase));
    }

    private static bool IsValidQValue(double maxQValue)
    {
        return !double.IsNaN(maxQValue)
            && !double.IsInfinity(maxQValue)
            && maxQValue >= 0
            && maxQValue <= 1;
    }

    private static bool TryParseTab(string tab, out MetaDrawTab parsedTab)
    {
        parsedTab = default;
        if (string.IsNullOrWhiteSpace(tab))
            return false;

        foreach (string name in Enum.GetNames<MetaDrawTab>())
        {
            if (string.Equals(name, tab, StringComparison.OrdinalIgnoreCase))
            {
                parsedTab = Enum.Parse<MetaDrawTab>(name);
                return true;
            }
        }

        return false;
    }

    private static bool InstanceIdsEqual(string left, string right)
    {
        return string.Equals(NormalizeInstanceId(left), NormalizeInstanceId(right), StringComparison.OrdinalIgnoreCase);
    }

    private static string NormalizeInstanceId(string instanceId)
    {
        return Guid.TryParse(instanceId, out Guid parsed) ? parsed.ToString("D") : instanceId ?? string.Empty;
    }

    private static bool TryGetProperty(JsonElement element, string propertyName, out JsonElement value)
    {
        if (element.ValueKind == JsonValueKind.Object && element.TryGetProperty(propertyName, out value))
            return true;

        value = default;
        return false;
    }

    private static bool TryGetObject(JsonElement element, out JsonElement value)
    {
        if (element.ValueKind == JsonValueKind.Object)
        {
            value = element;
            return true;
        }

        value = default;
        return false;
    }

    private static string[] ReadStringArray(JsonElement element, string propertyName)
    {
        if (!TryGetProperty(element, propertyName, out JsonElement value) || value.ValueKind != JsonValueKind.Array)
            return Array.Empty<string>();

        return value.EnumerateArray()
            .Where(item => item.ValueKind == JsonValueKind.String)
            .Select(item => item.GetString())
            .Where(item => !string.IsNullOrWhiteSpace(item))
            .ToArray();
    }

    private static string ReadString(JsonElement element, string propertyName)
    {
        return TryGetProperty(element, propertyName, out JsonElement value) && value.ValueKind == JsonValueKind.String
            ? value.GetString()
            : null;
    }

    private static int? ReadInt32(JsonElement element, string propertyName)
    {
        return TryGetProperty(element, propertyName, out JsonElement value)
            && value.ValueKind == JsonValueKind.Number
            && value.TryGetInt32(out int parsed)
            ? parsed
            : null;
    }

    private static long? ReadInt64(JsonElement element, string propertyName)
    {
        return TryGetProperty(element, propertyName, out JsonElement value)
            && value.ValueKind == JsonValueKind.Number
            && value.TryGetInt64(out long parsed)
            ? parsed
            : null;
    }

    private static double? ReadDouble(JsonElement element, string propertyName)
    {
        return TryGetProperty(element, propertyName, out JsonElement value)
            && value.ValueKind == JsonValueKind.Number
            && value.TryGetDouble(out double parsed)
            ? parsed
            : null;
    }

    private static bool? ReadBool(JsonElement element, string propertyName)
    {
        if (!TryGetProperty(element, propertyName, out JsonElement value))
            return null;

        return value.ValueKind switch
        {
            JsonValueKind.True => true,
            JsonValueKind.False => false,
            _ => null
        };
    }
}
