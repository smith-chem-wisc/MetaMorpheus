using System;
using System.Buffers.Binary;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics;
using System.IO;
using System.IO.Pipes;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Serialization;
using System.Threading;
using System.Threading.Tasks;

namespace MetaDrawAgentMcp;

/// <summary>
/// Wire constants for the local MetaDraw named-pipe bridge. The MCP proxy never opens a
/// network listener: every operation goes through one pipe per MetaDraw window.
/// </summary>
public static class AgentPipeProtocol
{
    public const int Version1 = 1;
    public const int MaxFrameBytes = 1024 * 1024;
    public const string HandshakeMethod = "handshake";
}

[JsonConverter(typeof(JsonStringEnumConverter))]
public enum AgentPipeErrorCode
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

public sealed class AgentPipeError
{
    [JsonPropertyName("code")]
    public AgentPipeErrorCode Code { get; set; }

    [JsonPropertyName("message")]
    public string Message { get; set; }

    [JsonIgnore]
    public bool IsSuccess => Code == AgentPipeErrorCode.Ok;

    public static AgentPipeError Ok() => new AgentPipeError { Code = AgentPipeErrorCode.Ok, Message = string.Empty };

    public static AgentPipeError Create(AgentPipeErrorCode code, string message) =>
        new AgentPipeError { Code = code, Message = message };
}

public sealed class AgentPipeRequest
{
    [JsonPropertyName("version")]
    public int Version { get; set; } = AgentPipeProtocol.Version1;

    [JsonPropertyName("id")]
    public string Id { get; set; }

    [JsonPropertyName("instanceId")]
    public string InstanceId { get; set; }

    [JsonPropertyName("method")]
    public string Method { get; set; }

    [JsonPropertyName("args")]
    public JsonElement Args { get; set; }
}

public sealed class AgentPipeReply
{
    [JsonPropertyName("version")]
    public int Version { get; set; } = AgentPipeProtocol.Version1;

    [JsonPropertyName("id")]
    public string Id { get; set; }

    [JsonPropertyName("ok")]
    public bool Ok { get; set; }

    [JsonPropertyName("result")]
    public JsonElement Result { get; set; }

    [JsonPropertyName("error")]
    public AgentPipeError Error { get; set; }
}

public sealed class AgentInstanceEndpoint
{
    public string InstanceId { get; init; }

    public int ProcessId { get; init; }

    public DateTime ProcessStartTimeUtc { get; init; }

    public string PipeName { get; init; }

    public int ProtocolVersion { get; init; }

    public string RegistryFilePath { get; init; }

    public string Title { get; init; }
}

public sealed class AgentPipeProtocolException : Exception
{
    public AgentPipeProtocolException(AgentPipeErrorCode errorCode, string message)
        : base(message)
    {
        ErrorCode = errorCode;
    }

    public AgentPipeErrorCode ErrorCode { get; }
}

/// <summary>
/// Bounded framing shared by the proxy and test fixtures: 4-byte little-endian byte count
/// followed by one UTF-8 JSON document. Requests and replies are capped at 1 MiB.
/// </summary>
public static class AgentPipeFrame
{
    public static async Task WriteAsync(Stream stream, ReadOnlyMemory<byte> payload, CancellationToken cancellationToken)
    {
        if (stream == null)
            throw new ArgumentNullException(nameof(stream));

        if (payload.Length < 1 || payload.Length > AgentPipeProtocol.MaxFrameBytes)
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.InvalidInput,
                $"Frame length must be between 1 and {AgentPipeProtocol.MaxFrameBytes} bytes.");
        }

        var header = new byte[4];
        BinaryPrimitives.WriteInt32LittleEndian(header, payload.Length);

        await stream.WriteAsync(header, cancellationToken).ConfigureAwait(false);
        await stream.WriteAsync(payload, cancellationToken).ConfigureAwait(false);
        await stream.FlushAsync(cancellationToken).ConfigureAwait(false);
    }

    public static async Task<byte[]> ReadAsync(Stream stream, CancellationToken cancellationToken)
    {
        if (stream == null)
            throw new ArgumentNullException(nameof(stream));

        var header = new byte[4];
        if (!await TryReadExactlyAsync(stream, header, cancellationToken).ConfigureAwait(false))
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.StaleInstance,
                "Endpoint closed before sending a reply frame.");
        }

        var length = BinaryPrimitives.ReadInt32LittleEndian(header);
        if (length < 1 || length > AgentPipeProtocol.MaxFrameBytes)
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.InvalidInput,
                $"Frame length must be between 1 and {AgentPipeProtocol.MaxFrameBytes} bytes.");
        }

        var payload = new byte[length];
        if (!await TryReadExactlyAsync(stream, payload, cancellationToken).ConfigureAwait(false))
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.InvalidInput,
                "Reply frame was truncated.");
        }

        return payload;
    }

    private static async Task<bool> TryReadExactlyAsync(Stream stream, Memory<byte> buffer, CancellationToken cancellationToken)
    {
        var totalRead = 0;
        while (totalRead < buffer.Length)
        {
            var read = await stream.ReadAsync(buffer.Slice(totalRead), cancellationToken).ConfigureAwait(false);
            if (read == 0)
                return false;

            totalRead += read;
        }

        return true;
    }
}

public sealed class MetaDrawPipeClientOptions
{
    public static string DefaultRegistryDirectory { get; } = Path.Combine(
        Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
        "MetaMorpheus",
        "AgentDraw",
        "instances");

    /// <summary>
    /// Maximum allowed difference between the process start time reported by a live handshake
    /// and the start time recorded in the registry entry used to discover the endpoint.
    /// </summary>
    public static TimeSpan HandshakeProcessStartTimeTolerance { get; } = TimeSpan.FromSeconds(1);

    public string RegistryDirectory { get; set; } = DefaultRegistryDirectory;

    public string HandshakeMethod { get; set; } = AgentPipeProtocol.HandshakeMethod;

    public TimeSpan ConnectTimeout { get; set; } = TimeSpan.FromSeconds(10);

    public TimeSpan RequestTimeout { get; set; } = TimeSpan.FromSeconds(10);

    public TimeSpan LoadingTimeout { get; set; } = TimeSpan.FromSeconds(120);

    /// <summary>
    /// Validates that a registry PID still refers to the process recorded at registration time.
    /// Injected so tests do not depend on live process lifetimes.
    /// </summary>
    public Func<int, DateTime, bool> ProcessMatches { get; set; } = DefaultProcessMatches;

    public static bool DefaultProcessMatches(int processId, DateTime processStartTimeUtc)
    {
        if (processId <= 0 || processStartTimeUtc == default)
            return false;

        try
        {
            using var process = Process.GetProcessById(processId);
            if (process.HasExited)
                return false;

            var actualStartTime = process.StartTime.ToUniversalTime();
            return Math.Abs((actualStartTime - processStartTimeUtc.ToUniversalTime()).TotalSeconds) <= 2;
        }
        catch (ArgumentException)
        {
            return false;
        }
        catch (InvalidOperationException)
        {
            return false;
        }
        catch (Win32Exception)
        {
            return false;
        }
        catch (NotSupportedException)
        {
            return false;
        }
    }
}

public interface IAgentPipeConnector
{
    Task<Stream> ConnectAsync(string pipeName, TimeSpan timeout, CancellationToken cancellationToken);
}

/// <summary>
/// Narrow client seam used by the MCP tool surface. Tests substitute a deterministic fake
/// instead of opening a live MetaDraw window or named pipe.
/// </summary>
public interface IMetaDrawAgentClient
{
    Task<IReadOnlyList<AgentInstanceEndpoint>> ListInstancesAsync(CancellationToken cancellationToken = default);

    Task<AgentPipeReply> SendAsync(
        string instanceId,
        string method,
        JsonElement args,
        CancellationToken cancellationToken = default);
}

public sealed class NamedPipeAgentPipeConnector : IAgentPipeConnector
{
    public async Task<Stream> ConnectAsync(string pipeName, TimeSpan timeout, CancellationToken cancellationToken)
    {
        if (string.IsNullOrWhiteSpace(pipeName))
            throw new ArgumentException("Pipe name is required.", nameof(pipeName));

        var pipe = new NamedPipeClientStream(".", pipeName, PipeDirection.InOut, PipeOptions.Asynchronous);
        try
        {
            using var timeoutSource = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            if (timeout > TimeSpan.Zero && timeout != Timeout.InfiniteTimeSpan)
                timeoutSource.CancelAfter(timeout);

            try
            {
                await pipe.ConnectAsync(timeoutSource.Token).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (!cancellationToken.IsCancellationRequested)
            {
                throw new TimeoutException($"Timed out connecting to AgentDraw pipe '{pipeName}'.");
            }

            return pipe;
        }
        catch
        {
            pipe.Dispose();
            throw;
        }
    }
}

/// <summary>
/// Client for the local MetaDraw named-pipe bridge. Reads the per-user registry on every
/// operation, validates the recorded process and performs a handshake before sending the
/// requested method. It never caches registry data and never retries against another window.
/// </summary>
public sealed class MetaDrawPipeClient : IMetaDrawAgentClient
{
    private static readonly JsonElement EmptyArgs = JsonSerializer.SerializeToElement(new { });

    private readonly MetaDrawPipeClientOptions _options;
    private readonly IAgentPipeConnector _connector;

    public MetaDrawPipeClient()
        : this(new MetaDrawPipeClientOptions())
    {
    }

    public MetaDrawPipeClient(MetaDrawPipeClientOptions options)
        : this(options, new NamedPipeAgentPipeConnector())
    {
    }

    public MetaDrawPipeClient(MetaDrawPipeClientOptions options, IAgentPipeConnector connector)
    {
        _options = options ?? throw new ArgumentNullException(nameof(options));
        _connector = connector ?? throw new ArgumentNullException(nameof(connector));
        _options.ProcessMatches ??= MetaDrawPipeClientOptions.DefaultProcessMatches;
    }

    /// <summary>
    /// Enumerates registry entries, validates the recorded process, and keeps only entries
    /// whose live handshake reports the same instance and process identity.
    /// </summary>
    public async Task<IReadOnlyList<AgentInstanceEndpoint>> ListInstancesAsync(CancellationToken cancellationToken = default)
    {
        var liveInstances = new List<AgentInstanceEndpoint>();
        if (!Directory.Exists(_options.RegistryDirectory))
            return liveInstances;

        string[] registryFiles;
        try
        {
            registryFiles = Directory.GetFiles(_options.RegistryDirectory, "*.json", SearchOption.TopDirectoryOnly);
        }
        catch (IOException)
        {
            return liveInstances;
        }
        catch (UnauthorizedAccessException)
        {
            return liveInstances;
        }

        foreach (var registryFile in registryFiles.OrderBy(static file => file, StringComparer.OrdinalIgnoreCase))
        {
            cancellationToken.ThrowIfCancellationRequested();

            var endpoint = TryReadEndpoint(registryFile);
            if (endpoint == null)
                continue;

            if (!_options.ProcessMatches(endpoint.ProcessId, endpoint.ProcessStartTimeUtc))
                continue;

            Stream stream = null;
            try
            {
                stream = await _connector
                    .ConnectAsync(endpoint.PipeName, _options.ConnectTimeout, cancellationToken)
                    .ConfigureAwait(false);

                var handshake = await ExchangeAsync(
                        stream,
                        endpoint.InstanceId,
                        _options.HandshakeMethod,
                        EmptyArgs,
                        _options.RequestTimeout,
                        cancellationToken)
                    .ConfigureAwait(false);

                if (ValidateHandshake(handshake, endpoint).IsSuccess)
                    liveInstances.Add(endpoint);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                throw;
            }
            catch (Exception exception) when (IsExpectedTransportFailure(exception))
            {
                // An unreachable or stale registry entry is a discovery miss, not a fatal error.
            }
            finally
            {
                if (stream != null)
                    await stream.DisposeAsync().ConfigureAwait(false);
            }
        }

        return liveInstances;
    }

    public Task<AgentPipeReply> SendAsync(
        string instanceId,
        string method,
        JsonElement args,
        CancellationToken cancellationToken = default)
    {
        return SendAsync(instanceId, method, args, timeout: null, cancellationToken);
    }

    public Task<AgentPipeReply> SendAsync(
        string instanceId,
        string method,
        JsonElement args,
        TimeSpan timeout,
        CancellationToken cancellationToken = default)
    {
        return SendAsync(instanceId, method, args, (TimeSpan?)timeout, cancellationToken);
    }

    private async Task<AgentPipeReply> SendAsync(
        string instanceId,
        string method,
        JsonElement args,
        TimeSpan? timeout,
        CancellationToken cancellationToken)
    {
        if (!IsSafeInstanceId(instanceId))
            return ErrorReply(string.Empty, AgentPipeErrorCode.InvalidInput, "A valid instance id is required.");

        instanceId = NormalizeRegistryInstanceId(instanceId);

        if (string.IsNullOrWhiteSpace(method))
            return ErrorReply(string.Empty, AgentPipeErrorCode.InvalidInput, "A method name is required.");

        var request = CreateRequest(instanceId, method, args);
        byte[] requestPayload;
        try
        {
            requestPayload = SerializeRequest(request);
        }
        catch (AgentPipeProtocolException exception)
        {
            return ErrorReply(request.Id, exception.ErrorCode, exception.Message);
        }

        var endpoint = FindEndpoint(instanceId);
        if (endpoint == null)
        {
            return ErrorReply(
                request.Id,
                AgentPipeErrorCode.StaleInstance,
                $"No live MetaDraw instance with id '{instanceId}' is registered.");
        }

        Stream stream = null;
        try
        {
            try
            {
                stream = await _connector
                    .ConnectAsync(endpoint.PipeName, _options.ConnectTimeout, cancellationToken)
                    .ConfigureAwait(false);
            }
            catch (TimeoutException exception)
            {
                return ErrorReply(
                    request.Id,
                    AgentPipeErrorCode.StaleInstance,
                    $"Registered MetaDraw pipe '{endpoint.PipeName}' did not accept a connection: {exception.Message}");
            }
            catch (IOException exception)
            {
                return ErrorReply(
                    request.Id,
                    AgentPipeErrorCode.StaleInstance,
                    $"Registered MetaDraw pipe '{endpoint.PipeName}' is unavailable: {exception.Message}");
            }

            var handshake = await ExchangeAsync(
                    stream,
                    endpoint.InstanceId,
                    _options.HandshakeMethod,
                    EmptyArgs,
                    _options.RequestTimeout,
                    cancellationToken)
                .ConfigureAwait(false);

            var handshakeError = ValidateHandshake(handshake, endpoint);
            if (!handshakeError.IsSuccess)
                return ErrorReply(request.Id, handshakeError.Code, handshakeError.Message);

            var replyPayload = await ExchangeRawAsync(
                    stream,
                    endpoint.InstanceId,
                    method,
                    requestPayload,
                    timeout ?? GetTimeout(method),
                    cancellationToken)
                .ConfigureAwait(false);

            return ParseAndValidateReply(replyPayload, request);
        }
        catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
        {
            throw;
        }
        catch (TimeoutException exception)
        {
            return ErrorReply(request.Id, AgentPipeErrorCode.Timeout, exception.Message);
        }
        catch (AgentPipeProtocolException exception)
        {
            return ErrorReply(request.Id, exception.ErrorCode, exception.Message);
        }
        catch (JsonException exception)
        {
            return ErrorReply(
                request.Id,
                AgentPipeErrorCode.InvalidInput,
                $"Malformed JSON reply from MetaDraw instance '{instanceId}': {exception.Message}");
        }
        catch (Exception exception) when (IsExpectedTransportFailure(exception))
        {
            return ErrorReply(
                request.Id,
                AgentPipeErrorCode.StaleInstance,
                $"MetaDraw instance '{instanceId}' closed or rejected the connection: {exception.Message}");
        }
        finally
        {
            if (stream != null)
                await stream.DisposeAsync().ConfigureAwait(false);
        }
    }

    private AgentInstanceEndpoint FindEndpoint(string instanceId)
    {
        if (!Directory.Exists(_options.RegistryDirectory))
            return null;

        string normalizedInstanceId = NormalizeRegistryInstanceId(instanceId);
        var registryPath = Path.Combine(_options.RegistryDirectory, normalizedInstanceId + ".json");
        if (!File.Exists(registryPath))
            return null;

        var endpoint = TryReadEndpoint(registryPath);
        if (endpoint == null
            || !string.Equals(
                NormalizeRegistryInstanceId(endpoint.InstanceId),
                normalizedInstanceId,
                StringComparison.Ordinal))
        {
            return null;
        }

        return _options.ProcessMatches(endpoint.ProcessId, endpoint.ProcessStartTimeUtc)
            ? endpoint
            : null;
    }

    private AgentInstanceEndpoint TryReadEndpoint(string registryFilePath)
    {
        try
        {
            using var document = JsonDocument.Parse(File.ReadAllText(registryFilePath));
            if (document.RootElement.ValueKind != JsonValueKind.Object)
                return null;

            var root = document.RootElement;
            var instanceId = ReadString(root, "instanceId");
            var pipeName = ReadString(root, "pipeName") ?? ReadString(root, "pipe");
            var processId = ReadInt32(root, "processId") ?? ReadInt32(root, "pid") ?? 0;
            var processStartTimeUtc = ReadDateTime(root, "processStartTimeUtc")
                ?? ReadDateTime(root, "processStartTime")
                ?? default;
            var protocolVersion = ReadInt32(root, "protocolVersion")
                ?? ReadInt32(root, "version")
                ?? AgentPipeProtocol.Version1;

            if (!IsSafeInstanceId(instanceId) || string.IsNullOrWhiteSpace(pipeName) || processId <= 0)
                return null;

            if (processStartTimeUtc == default)
                return null;

            var registryFileName = Path.GetFileNameWithoutExtension(registryFilePath);
            if (!string.Equals(
                    NormalizeRegistryInstanceId(registryFileName),
                    NormalizeRegistryInstanceId(instanceId),
                    StringComparison.Ordinal))
            {
                return null;
            }

            if (protocolVersion != AgentPipeProtocol.Version1)
                return null;

            return new AgentInstanceEndpoint
            {
                InstanceId = instanceId,
                ProcessId = processId,
                ProcessStartTimeUtc = processStartTimeUtc,
                PipeName = pipeName,
                ProtocolVersion = protocolVersion,
                RegistryFilePath = registryFilePath,
                Title = ReadString(root, "title")
            };
        }
        catch (IOException)
        {
            return null;
        }
        catch (UnauthorizedAccessException)
        {
            return null;
        }
        catch (JsonException)
        {
            return null;
        }
        catch (ArgumentException)
        {
            return null;
        }
        catch (InvalidOperationException)
        {
            // A string that parses as JSON but cannot be decoded, such as a lone surrogate escape.
            return null;
        }
    }

    private async Task<AgentPipeReply> ExchangeAsync(
        Stream stream,
        string instanceId,
        string method,
        JsonElement args,
        TimeSpan timeout,
        CancellationToken cancellationToken)
    {
        var request = CreateRequest(instanceId, method, args);
        var payload = SerializeRequest(request);
        var replyPayload = await ExchangeRawAsync(stream, instanceId, method, payload, timeout, cancellationToken)
            .ConfigureAwait(false);

        return ParseAndValidateReply(replyPayload, request);
    }

    private static async Task<byte[]> ExchangeRawAsync(
        Stream stream,
        string instanceId,
        string method,
        byte[] payload,
        TimeSpan timeout,
        CancellationToken cancellationToken)
    {
        using var timeoutSource = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
        if (timeout > TimeSpan.Zero && timeout != Timeout.InfiniteTimeSpan)
            timeoutSource.CancelAfter(timeout);

        try
        {
            await AgentPipeFrame.WriteAsync(stream, payload, timeoutSource.Token).ConfigureAwait(false);
            return await AgentPipeFrame.ReadAsync(stream, timeoutSource.Token).ConfigureAwait(false);
        }
        catch (OperationCanceledException) when (!cancellationToken.IsCancellationRequested)
        {
            throw new TimeoutException(
                $"Timed out waiting for '{method}' from MetaDraw instance '{instanceId}'.");
        }
    }

    private static AgentPipeReply ParseAndValidateReply(byte[] payload, AgentPipeRequest request)
    {
        AgentPipeReply reply;
        try
        {
            reply = JsonSerializer.Deserialize<AgentPipeReply>(payload);
        }
        catch (JsonException exception)
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.InvalidInput,
                $"Malformed JSON reply: {exception.Message}");
        }

        if (reply == null)
            throw new AgentPipeProtocolException(AgentPipeErrorCode.InvalidInput, "Reply was empty.");

        if (reply.Version != AgentPipeProtocol.Version1)
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.Unsupported,
                $"Protocol version {reply.Version} is not supported.");
        }

        if (!string.Equals(reply.Id, request.Id, StringComparison.Ordinal))
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.StaleInstance,
                "Reply id did not match the request id; the endpoint may have been replaced.");
        }

        if (!reply.Ok && reply.Error == null)
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.Internal,
                "Endpoint returned a failure without an error status.");
        }

        return reply;
    }

    private static AgentPipeError ValidateHandshake(AgentPipeReply reply, AgentInstanceEndpoint endpoint)
    {
        if (reply == null)
            return AgentPipeError.Create(AgentPipeErrorCode.StaleInstance, "Endpoint returned no handshake reply.");

        if (!reply.Ok)
            return reply.Error ?? AgentPipeError.Create(AgentPipeErrorCode.StaleInstance, "Endpoint rejected the handshake.");

        if (reply.Result.ValueKind != JsonValueKind.Object)
        {
            return AgentPipeError.Create(
                AgentPipeErrorCode.StaleInstance,
                "Handshake reply did not include an instance identity.");
        }

        var handshakeInstanceId = ReadString(reply.Result, "instanceId");
        if (!string.Equals(handshakeInstanceId, endpoint.InstanceId, StringComparison.Ordinal))
        {
            return AgentPipeError.Create(
                AgentPipeErrorCode.StaleInstance,
                "Handshake instance id did not match the registry entry.");
        }

        var handshakeProcessId = ReadInt32(reply.Result, "processId");
        if (!handshakeProcessId.HasValue || handshakeProcessId.Value != endpoint.ProcessId)
        {
            return AgentPipeError.Create(
                AgentPipeErrorCode.StaleInstance,
                "Handshake process id did not match the registry entry.");
        }

        var handshakeProtocolVersion = ReadInt32(reply.Result, "protocolVersion");
        if (!handshakeProtocolVersion.HasValue
            || handshakeProtocolVersion.Value != AgentPipeProtocol.Version1
            || handshakeProtocolVersion.Value != endpoint.ProtocolVersion)
        {
            return AgentPipeError.Create(
                AgentPipeErrorCode.StaleInstance,
                "Handshake protocol version did not match the registry entry.");
        }

        var handshakeProcessStartTimeUtc = ReadDateTime(reply.Result, "processStartTimeUtc");
        if (!handshakeProcessStartTimeUtc.HasValue)
        {
            return AgentPipeError.Create(
                AgentPipeErrorCode.StaleInstance,
                "Handshake reply did not include a process start time.");
        }

        TimeSpan startTimeDifference = (
            handshakeProcessStartTimeUtc.Value.ToUniversalTime()
            - endpoint.ProcessStartTimeUtc.ToUniversalTime()).Duration();
        if (startTimeDifference > MetaDrawPipeClientOptions.HandshakeProcessStartTimeTolerance)
        {
            return AgentPipeError.Create(
                AgentPipeErrorCode.StaleInstance,
                "Handshake process start time did not match the registry entry.");
        }

        return AgentPipeError.Ok();
    }

    private static string NormalizeRegistryInstanceId(string instanceId)
    {
        return Guid.TryParse(instanceId, out Guid parsedInstanceId)
            ? parsedInstanceId.ToString("D")
            : instanceId;
    }

    private TimeSpan GetTimeout(string method)
    {
        return string.Equals(method, "load_files", StringComparison.Ordinal)
            || string.Equals(method, "try_display_psm", StringComparison.Ordinal)
            ? _options.LoadingTimeout
            : _options.RequestTimeout;
    }

    private static AgentPipeRequest CreateRequest(string instanceId, string method, JsonElement args)
    {
        return new AgentPipeRequest
        {
            Version = AgentPipeProtocol.Version1,
            Id = Guid.NewGuid().ToString("N"),
            InstanceId = instanceId,
            Method = method,
            Args = args.ValueKind == JsonValueKind.Undefined ? EmptyArgs : args
        };
    }

    private static byte[] SerializeRequest(AgentPipeRequest request)
    {
        var payload = JsonSerializer.SerializeToUtf8Bytes(request);
        if (payload.Length < 1 || payload.Length > AgentPipeProtocol.MaxFrameBytes)
        {
            throw new AgentPipeProtocolException(
                AgentPipeErrorCode.InvalidInput,
                $"Request frame length must be between 1 and {AgentPipeProtocol.MaxFrameBytes} bytes.");
        }

        return payload;
    }

    private static AgentPipeReply ErrorReply(string id, AgentPipeErrorCode code, string message)
    {
        return new AgentPipeReply
        {
            Version = AgentPipeProtocol.Version1,
            Id = id ?? string.Empty,
            Ok = false,
            Error = AgentPipeError.Create(code, message)
        };
    }

    private static bool IsSafeInstanceId(string instanceId)
    {
        if (string.IsNullOrWhiteSpace(instanceId) || instanceId.Length > 128)
            return false;

        if (string.Equals(instanceId, ".", StringComparison.Ordinal)
            || string.Equals(instanceId, "..", StringComparison.Ordinal))
        {
            return false;
        }

        foreach (var character in instanceId)
        {
            if (!(char.IsLetterOrDigit(character) || character == '-' || character == '_' || character == '.'))
                return false;
        }

        return true;
    }

    private static string ReadString(JsonElement element, string propertyName)
    {
        return element.ValueKind == JsonValueKind.Object
            && element.TryGetProperty(propertyName, out var value)
            && value.ValueKind == JsonValueKind.String
            ? value.GetString()
            : null;
    }

    private static int? ReadInt32(JsonElement element, string propertyName)
    {
        if (element.ValueKind != JsonValueKind.Object || !element.TryGetProperty(propertyName, out var value))
            return null;

        if (value.ValueKind == JsonValueKind.Number && value.TryGetInt32(out var number))
            return number;

        if (value.ValueKind == JsonValueKind.String && int.TryParse(value.GetString(), out number))
            return number;

        return null;
    }

    private static DateTime? ReadDateTime(JsonElement element, string propertyName)
    {
        if (element.ValueKind == JsonValueKind.Object
            && element.TryGetProperty(propertyName, out var value)
            && value.ValueKind == JsonValueKind.String
            && value.TryGetDateTime(out var parsed))
        {
            return parsed;
        }

        return null;
    }

    private static bool IsExpectedTransportFailure(Exception exception)
    {
        return exception is TimeoutException
            or IOException
            or UnauthorizedAccessException
            or NotSupportedException
            or Win32Exception
            or ObjectDisposedException
            or ArgumentException
            or AgentPipeProtocolException
            or JsonException;
    }
}
