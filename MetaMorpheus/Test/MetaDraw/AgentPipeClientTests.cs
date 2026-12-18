using System;
using System.Buffers.Binary;
using System.Collections.Generic;
using System.IO;
using System.IO.Pipes;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using MetaDrawAgentMcp;
using NUnit.Framework;

namespace Test.MetaDraw;

[TestFixture]
public class AgentPipeClientTests
{
    private static readonly DateTime RegistryProcessStartTimeUtc = new(2026, 1, 1, 0, 0, 0, DateTimeKind.Utc);

    private string _registryDirectory;
    private readonly List<TestPipeServer> _servers = new();

    [SetUp]
    public void SetUp()
    {
        _registryDirectory = Path.Combine(Path.GetTempPath(), "metadraw-agent-pipe-tests-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_registryDirectory);
    }

    [TearDown]
    public async Task TearDown()
    {
        var servers = _servers.ToArray();
        _servers.Clear();

        foreach (var server in servers)
        {
            await server.DisposeAsync();
        }

        try
        {
            Directory.Delete(_registryDirectory, true);
        }
        catch (IOException)
        {
        }
        catch (UnauthorizedAccessException)
        {
        }
    }

    [Test]
    public void DefaultRegistryDirectory_IsPerUserLocalAppData()
    {
        var expected = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "MetaMorpheus",
            "AgentDraw",
            "instances");

        Assert.That(MetaDrawPipeClientOptions.DefaultRegistryDirectory, Is.EqualTo(expected));
    }

    [Test]
    public async Task ListInstances_ProbesHandshakeAndReturnsOnlyMatchingLiveInstance()
    {
        const string expectedInstanceId = "instance-live";
        var pipeName = NewPipeName();
        string observedInstanceId = null;
        string observedMethod = null;

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var request = await ReadRequestAsync(stream, cancellationToken);
            observedInstanceId = request.InstanceId;
            observedMethod = request.Method;
            await WriteReplyAsync(stream, HandshakeReply(request), cancellationToken);
        });

        WriteRegistryEntry(expectedInstanceId, pipeName);
        WriteRegistryEntry("stale-process", NewPipeName(), processId: 9999);
        WriteRegistryEntry("dead-pipe", NewPipeName());
        File.WriteAllText(Path.Combine(_registryDirectory, "malformed.json"), "{ this is not json");

        var client = CreateClient(connectTimeout: TimeSpan.FromMilliseconds(250), processMatches: pid => pid == 1234);
        var instances = await client.ListInstancesAsync();

        Assert.That(instances, Has.Count.EqualTo(1));
        Assert.That(instances[0].InstanceId, Is.EqualTo(expectedInstanceId));
        Assert.That(instances[0].PipeName, Is.EqualTo(pipeName));
        Assert.That(observedInstanceId, Is.EqualTo(expectedInstanceId));
        Assert.That(observedMethod, Is.EqualTo(AgentPipeProtocol.HandshakeMethod));
    }

    [Test]
    public async Task ListInstances_IgnoresHandshakeInstanceMismatch()
    {
        const string registryInstanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var request = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(request, instanceId: "instance-b"), cancellationToken);
        });

        WriteRegistryEntry(registryInstanceId, pipeName);

        var instances = await CreateClient().ListInstancesAsync();

        Assert.That(instances, Is.Empty);
    }

    [Test]
    public async Task ListInstances_SkipsUnsupportedProtocolAndFileNameMismatchWithoutConnecting()
    {
        var pipeName = NewPipeName();
        var handlerConnected = false;

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            handlerConnected = true;
            var request = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(request), cancellationToken);
        });

        WriteRegistryEntry("instance-v2", pipeName, protocolVersion: 2);
        WriteRegistryEntry("instance-actual", NewPipeName(), fileName: "instance-other");

        var instances = await CreateClient().ListInstancesAsync();

        Assert.That(instances, Is.Empty);
        Assert.That(handlerConnected, Is.False);
    }

    [Test]
    public async Task SendAsync_CorrelatesResponseIdAndReturnsResult()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();
        string observedRequestId = null;

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake), cancellationToken);

            var request = await ReadRequestAsync(stream, cancellationToken);
            observedRequestId = request.Id;
            await WriteReplyAsync(stream, new AgentPipeReply
            {
                Version = AgentPipeProtocol.Version1,
                Id = request.Id,
                Ok = true,
                Result = JsonSerializer.SerializeToElement(new { stateRevision = 7L })
            }, cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.True);
        Assert.That(reply.Id, Is.Not.Empty);
        Assert.That(reply.Id, Is.EqualTo(observedRequestId));
        Assert.That(reply.Result.GetProperty("stateRevision").GetInt64(), Is.EqualTo(7));
    }

    [Test]
    public async Task SendAsync_TryDisplayPsmUsesLoadingTimeoutForSlowRender()
    {
        const string instanceId = "instance-slow-render";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake), cancellationToken);

            var request = await ReadRequestAsync(stream, cancellationToken);
            await Task.Delay(700, cancellationToken);
            await WriteReplyAsync(stream, new AgentPipeReply
            {
                Version = AgentPipeProtocol.Version1,
                Id = request.Id,
                Ok = true,
                Result = JsonSerializer.SerializeToElement(new { status = "Ok" })
            }, cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);
        var client = CreateClient(requestTimeout: TimeSpan.FromMilliseconds(500), loadingTimeout: TimeSpan.FromSeconds(1));

        var reply = await client.SendAsync(instanceId, "try_display_psm", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.True, reply.Error?.Message ?? "no error");
    }

    [Test]
    public async Task SendAsync_MismatchedResponseIdReturnsStaleInstance()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake), cancellationToken);

            var request = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, new AgentPipeReply
            {
                Version = AgentPipeProtocol.Version1,
                Id = request.Id + "-other",
                Ok = true,
                Result = JsonSerializer.SerializeToElement(new { })
            }, cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
    }

    [Test]
    public async Task SendAsync_MismatchedHandshakeInstanceReturnsStaleInstance()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake, instanceId: "instance-b"), cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
    }

    [Test]
    public async Task SendAsync_MismatchedHandshakeProcessStartTimeReturnsStaleInstance()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(
                stream,
                HandshakeReply(handshake, processStartTimeUtc: RegistryProcessStartTimeUtc.AddMilliseconds(1500)),
                cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
    }

    [Test]
    public async Task ListInstances_AcceptsHandshakeProcessStartTimeWithinOneSecond()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(
                stream,
                HandshakeReply(handshake, processStartTimeUtc: RegistryProcessStartTimeUtc.AddMilliseconds(900)),
                cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var instances = await CreateClient().ListInstancesAsync();

        Assert.That(instances, Has.Count.EqualTo(1));
        Assert.That(instances[0].InstanceId, Is.EqualTo(instanceId));
    }

    [Test]
    public async Task SendAsync_MismatchedHandshakeProtocolVersionReturnsStaleInstance()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake, protocolVersion: 2), cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
    }

    [Test]
    public async Task SendAsync_MissingHandshakeProcessStartTimeReturnsStaleInstance()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, new AgentPipeReply
            {
                Version = AgentPipeProtocol.Version1,
                Id = handshake.Id,
                Ok = true,
                Result = JsonSerializer.SerializeToElement(new
                {
                    instanceId = handshake.InstanceId,
                    processId = 1234,
                    protocolVersion = AgentPipeProtocol.Version1
                })
            }, cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
    }

    [Test]
    public async Task SendAsync_UnsupportedReplyVersionReturnsUnsupported()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake), cancellationToken);

            var request = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, new AgentPipeReply
            {
                Version = 999,
                Id = request.Id,
                Ok = true,
                Result = JsonSerializer.SerializeToElement(new { })
            }, cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.Unsupported));
    }

    [Test]
    public async Task SendAsync_InvalidFrameLengthReturnsInvalidInput()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake), cancellationToken);

            await ReadRequestAsync(stream, cancellationToken);
            await stream.WriteAsync(new byte[4], cancellationToken);
            await stream.FlushAsync(cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);

        var reply = await CreateClient().SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.InvalidInput));
    }

    [Test]
    public async Task SendAsync_TimesOutWithoutRetryingAnotherInstance()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();
        var connections = 0;

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            Interlocked.Increment(ref connections);
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake), cancellationToken);

            await ReadRequestAsync(stream, cancellationToken);
            await Task.Delay(Timeout.InfiniteTimeSpan, cancellationToken);
        });

        WriteRegistryEntry(instanceId, pipeName);
        WriteRegistryEntry("instance-b", NewPipeName());

        var client = CreateClient(requestTimeout: TimeSpan.FromMilliseconds(300));
        var reply = await client.SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.Timeout));
        Assert.That(connections, Is.EqualTo(1));
    }

    [Test]
    public async Task SendAsync_UnknownInstanceReturnsStaleInstanceWithoutConnecting()
    {
        var reply = await CreateClient().SendAsync("missing-instance", "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
    }

    [Test]
    public async Task SendAsync_OversizedRequestIsRejectedBeforeConnecting()
    {
        var oversizedArgs = JsonSerializer.SerializeToElement(new { payload = new string('x', AgentPipeProtocol.MaxFrameBytes) });

        var reply = await CreateClient().SendAsync("instance-a", "add_files", oversizedArgs);

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.InvalidInput));
    }

    [Test]
    public async Task SendAsync_ReadsRegistryFreshInsteadOfCachingDiscovery()
    {
        const string instanceId = "instance-a";
        var pipeName = NewPipeName();

        StartServer(pipeName, async (stream, cancellationToken) =>
        {
            var handshake = await ReadRequestAsync(stream, cancellationToken);
            await WriteReplyAsync(stream, HandshakeReply(handshake), cancellationToken);
        });

        var registryPath = WriteRegistryEntry(instanceId, pipeName);
        var client = CreateClient();

        var instances = await client.ListInstancesAsync();
        Assert.That(instances, Has.Count.EqualTo(1));

        File.Delete(registryPath);

        var reply = await client.SendAsync(instanceId, "get_state", JsonSerializer.SerializeToElement(new { }));

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
    }

    [Test]
    public void FrameRead_RejectsZeroLengthAndOversizedHeaders()
    {
        AssertFrameHeaderRejected(0);
        AssertFrameHeaderRejected(AgentPipeProtocol.MaxFrameBytes + 1);
    }

    [Test]
    public void FrameRead_RejectsTruncatedPayload()
    {
        var frame = new byte[5];
        BinaryPrimitives.WriteInt32LittleEndian(frame.AsSpan(0, 4), 4);
        frame[4] = (byte)'{';

        using var stream = new MemoryStream(frame);

        var exception = Assert.ThrowsAsync<AgentPipeProtocolException>(async () =>
            await AgentPipeFrame.ReadAsync(stream, CancellationToken.None));

        Assert.That(exception.ErrorCode, Is.EqualTo(AgentPipeErrorCode.InvalidInput));
    }

    [Test]
    public void FrameWrite_RejectsEmptyAndOversizedPayloads()
    {
        using var emptyStream = new MemoryStream();
        var emptyException = Assert.ThrowsAsync<AgentPipeProtocolException>(async () =>
            await AgentPipeFrame.WriteAsync(emptyStream, Array.Empty<byte>(), CancellationToken.None));
        Assert.That(emptyException.ErrorCode, Is.EqualTo(AgentPipeErrorCode.InvalidInput));

        using var oversizedStream = new MemoryStream();
        var oversizedException = Assert.ThrowsAsync<AgentPipeProtocolException>(async () =>
            await AgentPipeFrame.WriteAsync(oversizedStream, new byte[AgentPipeProtocol.MaxFrameBytes + 1], CancellationToken.None));
        Assert.That(oversizedException.ErrorCode, Is.EqualTo(AgentPipeErrorCode.InvalidInput));
    }

    private static void AssertFrameHeaderRejected(int length)
    {
        var frame = new byte[4];
        BinaryPrimitives.WriteInt32LittleEndian(frame, length);

        using var stream = new MemoryStream(frame);

        var exception = Assert.ThrowsAsync<AgentPipeProtocolException>(async () =>
            await AgentPipeFrame.ReadAsync(stream, CancellationToken.None));

        Assert.That(exception.ErrorCode, Is.EqualTo(AgentPipeErrorCode.InvalidInput));
    }

    private MetaDrawPipeClient CreateClient(
        TimeSpan? connectTimeout = null,
        TimeSpan? requestTimeout = null,
        TimeSpan? loadingTimeout = null,
        Func<int, bool> processMatches = null)
    {
        return new MetaDrawPipeClient(new MetaDrawPipeClientOptions
        {
            RegistryDirectory = _registryDirectory,
            ConnectTimeout = connectTimeout ?? TimeSpan.FromSeconds(2),
            RequestTimeout = requestTimeout ?? TimeSpan.FromSeconds(2),
            LoadingTimeout = loadingTimeout ?? TimeSpan.FromSeconds(2),
            ProcessMatches = processMatches == null
                ? (_, _) => true
                : (pid, _) => processMatches(pid)
        });
    }

    private string WriteRegistryEntry(
        string instanceId,
        string pipeName,
        int processId = 1234,
        string fileName = null,
        int protocolVersion = AgentPipeProtocol.Version1)
    {
        var entry = new
        {
            instanceId,
            processId,
            processStartTimeUtc = RegistryProcessStartTimeUtc,
            pipeName,
            protocolVersion
        };

        var path = Path.Combine(_registryDirectory, (fileName ?? instanceId) + ".json");
        File.WriteAllText(path, JsonSerializer.Serialize(entry));
        return path;
    }

    private void StartServer(string pipeName, Func<Stream, CancellationToken, Task> handler)
    {
        _servers.Add(new TestPipeServer(pipeName, handler));
    }

    private static string NewPipeName() => "metadraw-agent-test-" + Guid.NewGuid().ToString("N");

    private static async Task<AgentPipeRequest> ReadRequestAsync(Stream stream, CancellationToken cancellationToken)
    {
        var payload = await AgentPipeFrame.ReadAsync(stream, cancellationToken);
        return JsonSerializer.Deserialize<AgentPipeRequest>(payload);
    }

    private static Task WriteReplyAsync(Stream stream, AgentPipeReply reply, CancellationToken cancellationToken)
    {
        var payload = JsonSerializer.SerializeToUtf8Bytes(reply);
        return AgentPipeFrame.WriteAsync(stream, payload, cancellationToken);
    }

    private static AgentPipeReply HandshakeReply(
        AgentPipeRequest request,
        string instanceId = null,
        int processId = 1234,
        DateTime? processStartTimeUtc = null,
        int protocolVersion = AgentPipeProtocol.Version1)
    {
        return new AgentPipeReply
        {
            Version = AgentPipeProtocol.Version1,
            Id = request.Id,
            Ok = true,
            Result = JsonSerializer.SerializeToElement(new
            {
                instanceId = instanceId ?? request.InstanceId,
                processId,
                processStartTimeUtc = processStartTimeUtc ?? RegistryProcessStartTimeUtc,
                protocolVersion
            })
        };
    }

    private sealed class TestPipeServer : IAsyncDisposable
    {
        private readonly NamedPipeServerStream _server;
        private readonly CancellationTokenSource _cancellation = new();
        private readonly Task _runTask;

        public TestPipeServer(string pipeName, Func<Stream, CancellationToken, Task> handler)
        {
            _server = new NamedPipeServerStream(
                pipeName,
                PipeDirection.InOut,
                1,
                PipeTransmissionMode.Byte,
                PipeOptions.Asynchronous);
            _runTask = RunAsync(handler);
        }

        private async Task RunAsync(Func<Stream, CancellationToken, Task> handler)
        {
            try
            {
                await _server.WaitForConnectionAsync(_cancellation.Token);
                await handler(_server, _cancellation.Token);
            }
            catch (Exception)
            {
                // The client may close the pipe early when a test expects an error reply.
            }
        }

        public async ValueTask DisposeAsync()
        {
            try
            {
                _cancellation.Cancel();
            }
            catch (ObjectDisposedException)
            {
            }

            try
            {
                _server.Dispose();
            }
            catch (ObjectDisposedException)
            {
            }

            try
            {
                await _runTask.WaitAsync(TimeSpan.FromSeconds(5));
            }
            catch (TimeoutException)
            {
            }
            catch (Exception exception) when (exception is OperationCanceledException or ObjectDisposedException or IOException)
            {
            }

            _cancellation.Dispose();
        }
    }
}
