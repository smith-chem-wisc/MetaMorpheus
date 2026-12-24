using System;
using System.Linq;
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

[JsonConverter(typeof(AgentFilterSnapshotJsonConverter))]
public sealed class AgentFilterSnapshot
{
    [JsonPropertyName("maxQValue")]
    public double MaxQValue { get; set; }
    [JsonPropertyName("includeDecoys")]
    public bool IncludeDecoys { get; set; }
    [JsonPropertyName("includeContaminants")]
    public bool IncludeContaminants { get; set; }
    /// <summary>True when MetaDraw's ambiguity filter is "No Filter", so PSMs of every ambiguity level are shown.</summary>
    [JsonPropertyName("includeAmbiguous")]
    public bool IncludeAmbiguous { get; set; }
    /// <summary>
    /// The ambiguity level MetaDraw is filtering to ("No Filter", "1", "2A" ...). Reported by
    /// get_filters; set_filters takes <see cref="IncludeAmbiguous"/> and ignores this.
    /// </summary>
    [JsonPropertyName("ambiguityFilter")]
    public string AmbiguityFilter { get; set; }
    [JsonPropertyName("scope")]
    public string Scope { get; set; } = "process";
}

/// <summary>
/// Reads and writes <see cref="AgentFilterSnapshot"/> with the same JSON shape as before. Setting
/// filters replaces all four values at once, so a JSON object that leaves one out is rejected
/// here; read with the defaults it would silently turn that filter off (or set the q-value to 0).
/// </summary>
internal sealed class AgentFilterSnapshotJsonConverter : JsonConverter<AgentFilterSnapshot>
{
    private static readonly string[] RequiredFields = { "maxQValue", "includeDecoys", "includeContaminants", "includeAmbiguous" };

    public override AgentFilterSnapshot Read(ref Utf8JsonReader reader, Type typeToConvert, JsonSerializerOptions options)
    {
        using JsonDocument document = JsonDocument.ParseValue(ref reader);
        JsonElement filters = document.RootElement;
        string required = $"Required fields: {string.Join(", ", RequiredFields)}.";
        if (filters.ValueKind != JsonValueKind.Object)
            throw new JsonException($"Filters must be a JSON object. {required}");

        string[] missing = RequiredFields.Where(field => !filters.TryGetProperty(field, out _)).ToArray();
        if (missing.Length > 0)
            throw new JsonException($"Filters are missing required field(s): {string.Join(", ", missing)}. {required}");

        try
        {
            AgentFilterSnapshot snapshot = new AgentFilterSnapshot
            {
                MaxQValue = filters.GetProperty("maxQValue").GetDouble(),
                IncludeDecoys = filters.GetProperty("includeDecoys").GetBoolean(),
                IncludeContaminants = filters.GetProperty("includeContaminants").GetBoolean(),
                IncludeAmbiguous = filters.GetProperty("includeAmbiguous").GetBoolean()
            };
            if (filters.TryGetProperty("scope", out JsonElement scope))
                snapshot.Scope = scope.GetString();
            if (filters.TryGetProperty("ambiguityFilter", out JsonElement ambiguityFilter))
                snapshot.AmbiguityFilter = ambiguityFilter.GetString();
            return snapshot;
        }
        catch (InvalidOperationException exception)
        {
            throw new JsonException($"A filter field has the wrong JSON type: {exception.Message}", exception);
        }
    }

    public override void Write(Utf8JsonWriter writer, AgentFilterSnapshot value, JsonSerializerOptions options)
    {
        writer.WriteStartObject();
        writer.WriteNumber("maxQValue", value.MaxQValue);
        writer.WriteBoolean("includeDecoys", value.IncludeDecoys);
        writer.WriteBoolean("includeContaminants", value.IncludeContaminants);
        writer.WriteBoolean("includeAmbiguous", value.IncludeAmbiguous);
        if (value.AmbiguityFilter != null)
            writer.WriteString("ambiguityFilter", value.AmbiguityFilter);
        writer.WriteString("scope", value.Scope);
        writer.WriteEndObject();
    }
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
