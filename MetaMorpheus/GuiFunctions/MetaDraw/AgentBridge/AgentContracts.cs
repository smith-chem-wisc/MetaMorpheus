using System;
using System.Text.Json;
using System.Text.Json.Serialization;

namespace GuiFunctions.MetaDraw.AgentBridge;

public static class AgentProtocol
{
    public const int Version1 = 1;
    public const int MaxFrameBytes = 1024 * 1024;

    public static AgentError ValidateFrameLength(int length)
    {
        return length > 0 && length <= MaxFrameBytes
            ? AgentError.Ok()
            : AgentError.Create(AgentStatusCode.InvalidInput, "Frame length must be between 1 and 1048576 bytes.");
    }

    public static AgentError ValidateRequest(AgentRequest request)
    {
        if (request == null)
            return AgentError.Create(AgentStatusCode.InvalidInput, "Request is required.");
        if (request.Version != Version1)
            return AgentError.Create(AgentStatusCode.Unsupported, $"Protocol version {request.Version} is not supported.");
        if (string.IsNullOrWhiteSpace(request.Id))
            return AgentError.Create(AgentStatusCode.InvalidInput, "Request id is required.");
        if (string.IsNullOrWhiteSpace(request.InstanceId))
            return AgentError.Create(AgentStatusCode.InvalidInput, "Instance id is required.");
        if (string.IsNullOrWhiteSpace(request.Method))
            return AgentError.Create(AgentStatusCode.InvalidInput, "Request method is required.");
        return AgentError.Ok();
    }

    public static AgentError TryParseRequest(byte[] payload, out AgentRequest request, out AgentError error)
    {
        request = null;
        error = ValidateFrameLength(payload?.Length ?? 0);
        if (!error.IsSuccess)
            return error;

        try
        {
            request = JsonSerializer.Deserialize<AgentRequest>(payload);
        }
        catch (JsonException exception)
        {
            error = AgentError.Create(AgentStatusCode.InvalidInput, $"Malformed JSON request: {exception.Message}");
            return error;
        }

        error = ValidateRequest(request);
        if (!error.IsSuccess)
            request = null;
        return error;
    }
}

[JsonConverter(typeof(JsonStringEnumConverter))]
public enum AgentStatusCode
{
    Ok,
    NotFound,
    StaleInstance,
    InvalidInput,
    Unsupported,
    Ambiguous,
    FilteredOut,
    LoadFailed,
    Cancelled,
    Timeout,
    Internal
}

[JsonConverter(typeof(JsonStringEnumConverter))]
public enum AgentTabId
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

public sealed class AgentRequest
{
    [JsonPropertyName("version")]
    public int Version { get; set; }
    [JsonPropertyName("id")]
    public string Id { get; set; }
    [JsonPropertyName("instanceId")]
    public string InstanceId { get; set; }
    [JsonPropertyName("method")]
    public string Method { get; set; }
    [JsonPropertyName("args")]
    public JsonElement Args { get; set; } = JsonSerializer.SerializeToElement<object>(null);
}

public sealed class AgentReply
{
    [JsonPropertyName("version")]
    public int Version { get; set; } = AgentProtocol.Version1;
    [JsonPropertyName("id")]
    public string Id { get; set; }
    [JsonPropertyName("ok")]
    public bool Ok { get; set; }
    [JsonPropertyName("result")]
    public JsonElement Result { get; set; }
    [JsonPropertyName("error")]
    public AgentError Error { get; set; }
}

public sealed class AgentError
{
    [JsonPropertyName("code")]
    public AgentStatusCode Code { get; set; }
    [JsonPropertyName("message")]
    public string Message { get; set; }

    [JsonIgnore]
    public bool IsSuccess => Code == AgentStatusCode.Ok;

    public static AgentError Ok() => new AgentError { Code = AgentStatusCode.Ok, Message = string.Empty };

    public static AgentError Create(AgentStatusCode code, string message) =>
        new AgentError { Code = code, Message = message };
}

public sealed class AgentFileSnapshot
{
    [JsonPropertyName("path")]
    public string Path { get; set; }
    [JsonPropertyName("kind")]
    public string Kind { get; set; }
    [JsonPropertyName("isQueued")]
    public bool IsQueued { get; set; }
    [JsonPropertyName("isLoaded")]
    public bool IsLoaded { get; set; }
    [JsonPropertyName("error")]
    public string Error { get; set; }
}

public sealed class SelectedPsmIdentity
{
    [JsonPropertyName("resultFilePath")]
    public string ResultFilePath { get; set; }
    [JsonPropertyName("fileName")]
    public string FileName { get; set; }
    [JsonPropertyName("scanNumber")]
    public int ScanNumber { get; set; }
    [JsonPropertyName("fullSequence")]
    public string FullSequence { get; set; }
    [JsonPropertyName("precursorCharge")]
    public int PrecursorCharge { get; set; }
}

public sealed class AgentFilterSnapshot
{
    [JsonPropertyName("maxQValue")]
    public double MaxQValue { get; set; }
    [JsonPropertyName("includeDecoys")]
    public bool IncludeDecoys { get; set; }
    [JsonPropertyName("includeContaminants")]
    public bool IncludeContaminants { get; set; }
    [JsonPropertyName("includeAmbiguous")]
    public bool IncludeAmbiguous { get; set; }
    [JsonPropertyName("scope")]
    public string Scope { get; set; } = "process";
}

public sealed class AgentInstanceSnapshot
{
    [JsonPropertyName("instanceId")]
    public string InstanceId { get; set; }
    [JsonPropertyName("processId")]
    public int ProcessId { get; set; }
    [JsonPropertyName("title")]
    public string Title { get; set; }
    [JsonPropertyName("queuedFiles")]
    public string[] QueuedFiles { get; set; } = Array.Empty<string>();
    [JsonPropertyName("loadedFiles")]
    public string[] LoadedFiles { get; set; } = Array.Empty<string>();
    [JsonPropertyName("files")]
    public AgentFileSnapshot[] Files { get; set; } = Array.Empty<AgentFileSnapshot>();
    [JsonPropertyName("activeTab")]
    public AgentTabId ActiveTab { get; set; }
    [JsonPropertyName("filters")]
    public AgentFilterSnapshot Filters { get; set; }
    [JsonPropertyName("selected")]
    public SelectedPsmIdentity Selected { get; set; }
    [JsonPropertyName("stateRevision")]
    public long StateRevision { get; set; }
}
