using System;
using System.Buffers.Binary;
using System.Collections.Concurrent;
using System.Diagnostics;
using System.IO;
using System.IO.Pipes;
using System.Linq;
using System.Security.AccessControl;
using System.Security.Principal;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;

namespace GuiFunctions.MetaDraw.AgentBridge;

public delegate Task<AgentReply> AgentRequestDispatch(AgentRequest request, CancellationToken cancellationToken);

/// <summary>
/// Creates the server end of a named pipe. Injected so tests can substitute the transport without
/// constructing any window.
/// </summary>
public interface INamedPipeServerFactory
{
    NamedPipeServerStream Create(string pipeName, int maxServerInstances);
}

public static class MetaDrawPipeNames
{
    public const string Prefix = "MetaDraw.AgentBridge.";

    public static string Create(string instanceId) => Prefix + instanceId;
}

/// <summary>
/// Named pipe factory that grants full control only to the current Windows user. No network
/// endpoints are opened and no other user or anonymous principal is granted access.
/// </summary>
public sealed class CurrentUserNamedPipeServerFactory : INamedPipeServerFactory
{
    public NamedPipeServerStream Create(string pipeName, int maxServerInstances)
    {
        if (string.IsNullOrWhiteSpace(pipeName))
            throw new ArgumentException("A pipe name is required.", nameof(pipeName));

        return NamedPipeServerStreamAcl.Create(
            pipeName,
            PipeDirection.InOut,
            maxServerInstances,
            PipeTransmissionMode.Byte,
            PipeOptions.Asynchronous,
            inBufferSize: 0,
            outBufferSize: 0,
            pipeSecurity: CreateCurrentUserPipeSecurity());
    }

    public static PipeSecurity CreateCurrentUserPipeSecurity()
    {
        if (!OperatingSystem.IsWindows())
            throw new PlatformNotSupportedException("Named pipe ACLs require Windows.");

        using WindowsIdentity identity = WindowsIdentity.GetCurrent();
        if (identity.User == null)
            throw new InvalidOperationException("The current Windows identity has no user SID.");

        PipeSecurity security = new PipeSecurity();
        security.AddAccessRule(new PipeAccessRule(
            identity.User,
            PipeAccessRights.FullControl,
            AccessControlType.Allow));
        return security;
    }
}

/// <summary>
/// Per-window agent gateway. Each instance owns one named pipe and one registry entry; requests
/// are length-prefixed UTF-8 JSON v1 frames handled asynchronously on the thread pool. The
/// injected dispatch handler is the seam where the owning window marshals work to its Dispatcher.
/// <para>
/// If the server can no longer open a listener for the next client (the pipe factory fails), it
/// stops advertising itself: <see cref="IsRunning"/> becomes false and the registry entry is
/// removed, because no new client could connect. Sessions that are already connected keep
/// working. <see cref="StopAsync"/> still ends them and releases everything, after which
/// <see cref="StartAsync"/> can be called again.
/// </para>
/// </summary>
public sealed class MetaDrawPipeServer : IAsyncDisposable
{
    public const string HandshakeMethod = "handshake";
    private const int FrameHeaderLength = sizeof(int);
    private static readonly TimeSpan ShutdownGracePeriod = TimeSpan.FromSeconds(5);

    private readonly AgentRequestDispatch _dispatch;
    private readonly IMetaDrawInstanceRegistry _registry;
    private readonly INamedPipeServerFactory _pipeFactory;
    private readonly TimeSpan _requestTimeout;
    private readonly object _lifecycleSync = new();
    private readonly ConcurrentDictionary<long, Task> _sessions = new();
    private readonly ConcurrentDictionary<NamedPipeServerStream, byte> _sessionPipes = new();

    private CancellationTokenSource _serverCancellation;
    private Task _acceptLoop;
    private Task _disposeTask;
    private bool _running;
    private bool _accepting;
    private bool _disposed;
    private long _sessionSequence;

    public MetaDrawPipeServer(
        AgentRequestDispatch dispatch,
        IMetaDrawInstanceRegistry registry = null,
        INamedPipeServerFactory pipeFactory = null,
        string instanceId = null,
        string pipeName = null,
        string title = null,
        int? processId = null,
        DateTime? processStartTimeUtc = null,
        TimeSpan? requestTimeout = null)
    {
        _dispatch = dispatch ?? throw new ArgumentNullException(nameof(dispatch));
        _registry = registry ?? new MetaDrawInstanceRegistry();
        _pipeFactory = pipeFactory ?? new CurrentUserNamedPipeServerFactory();

        _requestTimeout = requestTimeout ?? TimeSpan.FromSeconds(30);
        if (_requestTimeout <= TimeSpan.Zero)
            throw new ArgumentOutOfRangeException(nameof(requestTimeout));

        if (string.IsNullOrWhiteSpace(instanceId))
        {
            InstanceId = Guid.NewGuid().ToString("D");
        }
        else
        {
            if (!Guid.TryParse(instanceId, out Guid parsedInstanceId))
                throw new ArgumentException("The instance id must be a GUID.", nameof(instanceId));

            InstanceId = parsedInstanceId.ToString("D");
        }

        PipeName = string.IsNullOrWhiteSpace(pipeName)
            ? MetaDrawPipeNames.Create(InstanceId)
            : pipeName;

        int resolvedProcessId = processId ?? Environment.ProcessId;
        if (resolvedProcessId <= 0)
            throw new ArgumentOutOfRangeException(nameof(processId));

        Entry = new MetaDrawInstanceEntry
        {
            InstanceId = InstanceId,
            PipeName = PipeName,
            ProcessId = resolvedProcessId,
            ProcessStartTimeUtc = processStartTimeUtc?.ToUniversalTime() ?? GetCurrentProcessStartTimeUtc(),
            ProtocolVersion = AgentProtocol.Version1,
            Title = title
        };
    }

    public string InstanceId { get; }

    public string PipeName { get; }

    public MetaDrawInstanceEntry Entry { get; }

    public TimeSpan RequestTimeout => _requestTimeout;

    public bool IsRunning
    {
        get
        {
            lock (_lifecycleSync)
                return _running && _accepting;
        }
    }

    public Task StartAsync(CancellationToken cancellationToken = default)
    {
        cancellationToken.ThrowIfCancellationRequested();

        lock (_lifecycleSync)
        {
            ObjectDisposedException.ThrowIf(_disposed, this);
            if (_running)
                return Task.CompletedTask;

            CancellationTokenSource serverCancellation = new CancellationTokenSource();
            NamedPipeServerStream initialPipe = null;

            try
            {
                initialPipe = _pipeFactory.Create(PipeName, NamedPipeServerStream.MaxAllowedServerInstances);
                _registry.Register(Entry);
            }
            catch
            {
                initialPipe?.Dispose();
                serverCancellation.Dispose();
                throw;
            }

            _serverCancellation = serverCancellation;
            _running = true;
            _accepting = true;
            _acceptLoop = AcceptLoopAsync(initialPipe, serverCancellation.Token);
            return Task.CompletedTask;
        }
    }

    public async Task StopAsync()
    {
        CancellationTokenSource serverCancellation;
        Task acceptLoop;

        lock (_lifecycleSync)
        {
            if (!_running)
                return;

            _running = false;
            serverCancellation = _serverCancellation;
            acceptLoop = _acceptLoop;
            _serverCancellation = null;
            _acceptLoop = null;
        }

        UnregisterEntry();

        try
        {
            serverCancellation.Cancel();
        }
        catch (ObjectDisposedException)
        {
        }

        // Disposing the connected session pipes is what unblocks pending reads on Windows.
        foreach (NamedPipeServerStream pipe in _sessionPipes.Keys)
        {
            try
            {
                pipe.Dispose();
            }
            catch (IOException)
            {
            }
        }

        await AwaitBoundedAsync(acceptLoop).ConfigureAwait(false);
        await AwaitBoundedAsync(Task.WhenAll(_sessions.Values.ToArray())).ConfigureAwait(false);
        serverCancellation.Dispose();
    }

    public ValueTask DisposeAsync()
    {
        lock (_lifecycleSync)
        {
            _disposed = true;
            _disposeTask ??= StopAsync();
            return new ValueTask(_disposeTask);
        }
    }

    /// <summary>
    /// Starts the server and reports a failure instead of throwing it. The bridge is an optional
    /// extra: a window that cannot open its pipe or write its registry entry (a read-only or full
    /// profile folder, for example) must still open and work without it.
    /// </summary>
    public bool TryStart(out Exception failure)
    {
        try
        {
            // StartAsync does its work before it returns; the task it returns is already complete.
            StartAsync().GetAwaiter().GetResult();
            failure = null;
            return true;
        }
        catch (Exception exception)
        {
            failure = exception;
            return false;
        }
    }

    private async Task AcceptLoopAsync(NamedPipeServerStream initialPipe, CancellationToken cancellationToken)
    {
        // The listener that is waiting for a client, or null while there is none. A pipe whose
        // client has connected belongs to its session and is never disposed from here.
        NamedPipeServerStream pipe = initialPipe;
        try
        {
            while (!cancellationToken.IsCancellationRequested)
            {
                try
                {
                    await pipe.WaitForConnectionAsync(cancellationToken).ConfigureAwait(false);
                }
                catch (IOException)
                {
                    // A client that connected and left before the wait began breaks only this
                    // listener. Open the replacement first so the pipe name never disappears.
                    NamedPipeServerStream replacement = _pipeFactory.Create(PipeName, NamedPipeServerStream.MaxAllowedServerInstances);
                    pipe.Dispose();
                    pipe = replacement;
                    continue;
                }

                TrackSession(pipe, cancellationToken);
                // Cleared before the factory runs: if it throws, the cleanup below must not
                // close the pipe that now belongs to the session.
                pipe = null;
                pipe = _pipeFactory.Create(PipeName, NamedPipeServerStream.MaxAllowedServerInstances);
            }
        }
        catch (OperationCanceledException)
        {
        }
        catch (IOException)
        {
        }
        catch (ObjectDisposedException)
        {
        }
        finally
        {
            pipe?.Dispose();
            StopAdvertisingUnlessStopped(cancellationToken);
        }
    }

    /// <summary>
    /// Runs when an accept loop ends. Unless <see cref="StopAsync"/> ended it, the loop could not
    /// keep a listener open, so the server stops reporting that it is running and removes its
    /// registry entry instead of advertising a window that no client can reach.
    /// </summary>
    private void StopAdvertisingUnlessStopped(CancellationToken acceptLoopToken)
    {
        lock (_lifecycleSync)
        {
            // StopAsync clears _serverCancellation before it cancels, so anything other than this
            // loop's own token means a stop, or a stop and a restart, already took over.
            if (_serverCancellation == null || _serverCancellation.Token != acceptLoopToken)
                return;

            _accepting = false;
            UnregisterEntry();
        }
    }

    private void TrackSession(NamedPipeServerStream pipe, CancellationToken cancellationToken)
    {
        long sessionId = Interlocked.Increment(ref _sessionSequence);
        _sessionPipes[pipe] = 0;

        Task session = RunTrackedSessionAsync(pipe, sessionId, cancellationToken);
        _sessions[sessionId] = session;
        if (session.IsCompleted)
        {
            _sessions.TryRemove(sessionId, out _);
            _sessionPipes.TryRemove(pipe, out _);
        }
    }

    private async Task RunTrackedSessionAsync(
        NamedPipeServerStream pipe,
        long sessionId,
        CancellationToken cancellationToken)
    {
        try
        {
            await HandleSessionAsync(pipe, cancellationToken).ConfigureAwait(false);
        }
        finally
        {
            _sessionPipes.TryRemove(pipe, out _);
            _sessions.TryRemove(sessionId, out _);
        }
    }

    private async Task HandleSessionAsync(NamedPipeServerStream pipe, CancellationToken cancellationToken)
    {
        try
        {
            using (pipe)
            {
                bool handshakeCompleted = false;

                while (pipe.IsConnected && !cancellationToken.IsCancellationRequested)
                {
                    byte[] payload;
                    try
                    {
                        payload = await ReadFrameAsync(pipe, cancellationToken).ConfigureAwait(false);
                    }
                    catch (AgentFrameException frameException)
                    {
                        await TryWriteReplyAsync(
                            pipe,
                            CreateErrorReply(null, frameException.Error),
                            cancellationToken).ConfigureAwait(false);
                        break;
                    }
                    catch (EndOfStreamException)
                    {
                        break;
                    }

                    if (payload == null)
                        break;

                    AgentRequest request;
                    try
                    {
                        request = JsonSerializer.Deserialize<AgentRequest>(payload);
                    }
                    catch (JsonException exception)
                    {
                        AgentError malformed = AgentError.Create(
                            AgentStatusCode.InvalidInput,
                            $"Malformed JSON request: {exception.Message}");
                        await TryWriteReplyAsync(pipe, CreateErrorReply(null, malformed), cancellationToken).ConfigureAwait(false);
                        // The frame was structurally readable but not a valid request; the stream is
                        // no longer trustworthy, so end this session.
                        break;
                    }

                    // Validate after deserializing so an unsupported version can still be correlated
                    // with the request id it supplied.
                    AgentError validation = AgentProtocol.ValidateRequest(request);
                    if (!validation.IsSuccess)
                    {
                        await TryWriteReplyAsync(
                            pipe,
                            CreateErrorReply(request?.Id, validation),
                            cancellationToken).ConfigureAwait(false);
                        break;
                    }

                    if (!string.Equals(request.InstanceId, InstanceId, StringComparison.Ordinal))
                    {
                        await TryWriteReplyAsync(
                            pipe,
                            CreateErrorReply(request.Id, AgentError.Create(
                                AgentStatusCode.StaleInstance,
                                $"Instance id '{request.InstanceId}' does not match this MetaDraw window.")),
                            cancellationToken).ConfigureAwait(false);
                        break;
                    }

                    if (!handshakeCompleted)
                    {
                        if (!string.Equals(request.Method, HandshakeMethod, StringComparison.Ordinal))
                        {
                            await TryWriteReplyAsync(
                                pipe,
                                CreateErrorReply(request.Id, AgentError.Create(
                                    AgentStatusCode.InvalidInput,
                                    "Handshake required before other methods.")),
                                cancellationToken).ConfigureAwait(false);
                            break;
                        }

                        handshakeCompleted = true;
                        if (!await TryWriteReplyAsync(pipe, CreateHandshakeReply(request), cancellationToken).ConfigureAwait(false))
                            break;
                        continue;
                    }

                    if (string.Equals(request.Method, HandshakeMethod, StringComparison.Ordinal))
                    {
                        if (!await TryWriteReplyAsync(pipe, CreateHandshakeReply(request), cancellationToken).ConfigureAwait(false))
                            break;
                        continue;
                    }

                    AgentReply reply = await DispatchAsync(request, cancellationToken).ConfigureAwait(false);
                    if (!await TryWriteReplyAsync(pipe, reply, cancellationToken).ConfigureAwait(false))
                        break;
                }
            }
        }
        catch (OperationCanceledException)
        {
        }
        catch (IOException)
        {
        }
        catch (ObjectDisposedException)
        {
        }
    }

    private async Task<AgentReply> DispatchAsync(AgentRequest request, CancellationToken serverCancellationToken)
    {
        using CancellationTokenSource requestCancellation =
            CancellationTokenSource.CreateLinkedTokenSource(serverCancellationToken);
        requestCancellation.CancelAfter(_requestTimeout);

        try
        {
            AgentReply reply = await _dispatch(request, requestCancellation.Token).ConfigureAwait(false);
            if (reply == null)
            {
                return CreateErrorReply(request.Id, AgentError.Create(
                    AgentStatusCode.Internal,
                    "The dispatch handler returned no reply."));
            }

            return NormalizeReply(reply, request.Id);
        }
        catch (OperationCanceledException)
        {
            if (serverCancellationToken.IsCancellationRequested)
            {
                return CreateErrorReply(request.Id, AgentError.Create(
                    AgentStatusCode.Cancelled,
                    "The request was cancelled because the MetaDraw window is shutting down."));
            }

            return CreateErrorReply(request.Id, AgentError.Create(
                AgentStatusCode.Timeout,
                $"The request timed out after {_requestTimeout.TotalMilliseconds:0} ms."));
        }
        catch (Exception exception)
        {
            return CreateErrorReply(request.Id, AgentError.Create(
                AgentStatusCode.Internal,
                $"The dispatch handler failed: {exception.Message}"));
        }
    }

    private static AgentReply NormalizeReply(AgentReply reply, string requestId)
    {
        return new AgentReply
        {
            Version = AgentProtocol.Version1,
            Id = requestId,
            Ok = reply.Ok,
            Result = NormalizeElement(reply.Result),
            Error = reply.Ok
                ? (reply.Error ?? AgentError.Ok())
                : (reply.Error ?? AgentError.Create(AgentStatusCode.Internal, "The dispatch handler failed without an error."))
        };
    }

    private AgentReply CreateHandshakeReply(AgentRequest request)
    {
        return new AgentReply
        {
            Version = AgentProtocol.Version1,
            Id = request.Id,
            Ok = true,
            Error = AgentError.Ok(),
            Result = JsonSerializer.SerializeToElement(new
            {
                instanceId = InstanceId,
                processId = Entry.ProcessId,
                processStartTimeUtc = Entry.ProcessStartTimeUtc,
                protocolVersion = AgentProtocol.Version1
            })
        };
    }

    private static AgentReply CreateErrorReply(string requestId, AgentError error)
    {
        return new AgentReply
        {
            Version = AgentProtocol.Version1,
            Id = requestId,
            Ok = false,
            Result = NormalizeElement(default),
            Error = error
        };
    }

    private static JsonElement NormalizeElement(JsonElement element)
    {
        return element.ValueKind == JsonValueKind.Undefined
            ? JsonSerializer.SerializeToElement<object>(null)
            : element;
    }

    private static async Task<byte[]> ReadFrameAsync(Stream stream, CancellationToken cancellationToken)
    {
        byte[] header = new byte[FrameHeaderLength];
        if (!await TryReadExactlyAsync(stream, header, cancellationToken).ConfigureAwait(false))
            return null;

        int length = BinaryPrimitives.ReadInt32LittleEndian(header);
        AgentError lengthError = AgentProtocol.ValidateFrameLength(length);
        if (!lengthError.IsSuccess)
            throw new AgentFrameException(lengthError);

        // Validate the declared length before allocating so a hostile frame cannot reserve GiBs.
        byte[] payload = new byte[length];
        await ReadExactlyAsync(stream, payload, cancellationToken).ConfigureAwait(false);
        return payload;
    }

    private static async Task ReadExactlyAsync(Stream stream, Memory<byte> buffer, CancellationToken cancellationToken)
    {
        if (!await TryReadExactlyAsync(stream, buffer, cancellationToken).ConfigureAwait(false))
            throw new EndOfStreamException("The stream ended before the frame payload was complete.");
    }

    private static async Task<bool> TryReadExactlyAsync(
        Stream stream,
        Memory<byte> buffer,
        CancellationToken cancellationToken)
    {
        int totalRead = 0;
        while (totalRead < buffer.Length)
        {
            int read = await stream.ReadAsync(buffer.Slice(totalRead), cancellationToken).ConfigureAwait(false);
            if (read <= 0)
            {
                if (totalRead == 0)
                    return false;
                throw new EndOfStreamException("The stream ended in the middle of a frame.");
            }

            totalRead += read;
        }

        return true;
    }

    private static async Task<bool> TryWriteReplyAsync(
        NamedPipeServerStream pipe,
        AgentReply reply,
        CancellationToken cancellationToken)
    {
        try
        {
            byte[] payload = SerializeReply(reply);
            byte[] header = new byte[FrameHeaderLength];
            BinaryPrimitives.WriteInt32LittleEndian(header, payload.Length);

            await pipe.WriteAsync(header, cancellationToken).ConfigureAwait(false);
            await pipe.WriteAsync(payload, cancellationToken).ConfigureAwait(false);
            await pipe.FlushAsync(cancellationToken).ConfigureAwait(false);
            return true;
        }
        catch (OperationCanceledException)
        {
            return false;
        }
        catch (IOException)
        {
            return false;
        }
        catch (ObjectDisposedException)
        {
            return false;
        }
    }

    private static byte[] SerializeReply(AgentReply reply)
    {
        byte[] payload = JsonSerializer.SerializeToUtf8Bytes(reply);
        if (payload.Length <= AgentProtocol.MaxFrameBytes)
            return payload;

        AgentReply fallback = CreateErrorReply(
            reply?.Id,
            AgentError.Create(AgentStatusCode.Internal, "The reply exceeds the maximum frame size."));
        return JsonSerializer.SerializeToUtf8Bytes(fallback);
    }

    private void UnregisterEntry()
    {
        try
        {
            _registry.Unregister(InstanceId);
        }
        catch (IOException)
        {
        }
        catch (UnauthorizedAccessException)
        {
        }
    }

    private static async Task AwaitBoundedAsync(Task task)
    {
        if (task == null)
            return;

        try
        {
            await task.WaitAsync(ShutdownGracePeriod).ConfigureAwait(false);
        }
        catch (Exception)
        {
            // Shutdown only waits here. A loop or session that timed out or already failed, with
            // whatever exception, must not stop the rest of the cleanup.
        }
    }

    private static DateTime GetCurrentProcessStartTimeUtc()
    {
        using Process process = Process.GetCurrentProcess();
        return process.StartTime.ToUniversalTime();
    }

    private sealed class AgentFrameException : Exception
    {
        public AgentFrameException(AgentError error)
            : base(error.Message)
        {
            Error = error;
        }

        public AgentError Error { get; }
    }
}
