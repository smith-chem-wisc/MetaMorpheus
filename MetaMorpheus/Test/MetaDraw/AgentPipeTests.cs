using System;
using System.Buffers.Binary;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.IO.Pipes;
using System.Linq;
using System.Security.AccessControl;
using System.Security.Principal;
using System.Text;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using GuiFunctions.MetaDraw.AgentBridge;
using MetaDrawAgentMcp;
using NUnit.Framework;

namespace Test.MetaDraw;

[TestFixture]
[NonParallelizable]
public class AgentPipeTests
{
    private string _registryDirectory;

    [SetUp]
    public void SetUp()
    {
        _registryDirectory = Path.Combine(
            Path.GetTempPath(),
            "MetaDrawAgentPipeTests",
            Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_registryDirectory);
    }

    [TearDown]
    public void TearDown()
    {
        try
        {
            if (Directory.Exists(_registryDirectory))
                Directory.Delete(_registryDirectory, recursive: true);
        }
        catch (IOException)
        {
        }
        catch (UnauthorizedAccessException)
        {
        }
    }

    [Test]
    public async Task TwoServers_DispatchIndependentlyAndTrackRegistryEntries()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        string observedMethodA = null;
        string observedMethodB = null;

        MetaDrawPipeServer serverA = new MetaDrawPipeServer(
            (request, _) =>
            {
                observedMethodA = request.Method;
                return Task.FromResult(new AgentReply
                {
                    Version = 999,
                    Id = "handler-supplied-id",
                    Ok = true,
                    Result = JsonSerializer.SerializeToElement(new { source = "server-a" }),
                    Error = AgentError.Ok()
                });
            },
            registry);

        MetaDrawPipeServer serverB = new MetaDrawPipeServer(
            (request, _) =>
            {
                observedMethodB = request.Method;
                return Task.FromResult(new AgentReply
                {
                    Version = AgentProtocol.Version1,
                    Id = request.Id,
                    Ok = true,
                    Result = JsonSerializer.SerializeToElement(new { source = "server-b" }),
                    Error = AgentError.Ok()
                });
            },
            registry);

        await serverA.StartAsync();
        await serverB.StartAsync();

        try
        {
            Assert.That(serverA.InstanceId, Is.Not.EqualTo(serverB.InstanceId));
            Assert.That(Guid.TryParse(serverA.InstanceId, out _), Is.True);
            Assert.That(serverA.PipeName, Is.Not.EqualTo(serverB.PipeName));
            Assert.That(serverA.PipeName, Does.Contain(serverA.InstanceId));

            MetaDrawInstanceEntry[] entries = registry.ReadAll();
            Assert.That(entries, Has.Length.EqualTo(2));
            Assert.That(entries.Select(entry => entry.InstanceId),
                Is.EquivalentTo(new[] { serverA.InstanceId, serverB.InstanceId }));
            Assert.That(registry.ValidateProcessIdentity(serverA.Entry), Is.True);

            using (NamedPipeClientStream clientA = await ConnectAsync(serverA.PipeName))
            {
                AgentReply handshake = await HandshakeAsync(clientA, serverA.InstanceId);
                Assert.That(handshake.Ok, Is.True);

                await WriteRequestAsync(clientA, CreateRequest("ping-a", serverA.InstanceId, "ping"));
                AgentReply reply = await ReadReplyAsync(clientA);
                Assert.That(reply.Ok, Is.True);
                Assert.That(reply.Id, Is.EqualTo("ping-a"));
                Assert.That(reply.Version, Is.EqualTo(AgentProtocol.Version1));
                Assert.That(reply.Result.GetProperty("source").GetString(), Is.EqualTo("server-a"));
            }

            using (NamedPipeClientStream clientB = await ConnectAsync(serverB.PipeName))
            {
                AgentReply handshake = await HandshakeAsync(clientB, serverB.InstanceId);
                Assert.That(handshake.Ok, Is.True);

                await WriteRequestAsync(clientB, CreateRequest("ping-b", serverB.InstanceId, "ping"));
                AgentReply reply = await ReadReplyAsync(clientB);
                Assert.That(reply.Ok, Is.True);
                Assert.That(reply.Id, Is.EqualTo("ping-b"));
                Assert.That(reply.Result.GetProperty("source").GetString(), Is.EqualTo("server-b"));
            }

            await serverA.DisposeAsync();

            MetaDrawInstanceEntry[] remaining = registry.ReadAll();
            Assert.That(remaining, Has.Length.EqualTo(1));
            Assert.That(remaining[0].InstanceId, Is.EqualTo(serverB.InstanceId));

            using (NamedPipeClientStream clientB = await ConnectAsync(serverB.PipeName))
            {
                Assert.That((await HandshakeAsync(clientB, serverB.InstanceId)).Ok, Is.True);
            }

            await serverB.DisposeAsync();
            Assert.That(registry.ReadAll(), Is.Empty);
            Assert.That(observedMethodA, Is.EqualTo("ping"));
            Assert.That(observedMethodB, Is.EqualTo("ping"));
        }
        finally
        {
            await serverA.DisposeAsync();
            await serverB.DisposeAsync();
        }
    }

    [Test]
    public async Task ClientDiscoversServerThroughRegistryAndDispatchesRequest()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        string observedMethod = null;
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) =>
            {
                observedMethod = request.Method;
                return Task.FromResult(new AgentReply
                {
                    Version = AgentProtocol.Version1,
                    Id = request.Id,
                    Ok = true,
                    Result = JsonSerializer.SerializeToElement(new { stateRevision = 42L }),
                    Error = AgentError.Ok()
                });
            },
            registry);

        await server.StartAsync();

        try
        {
            string[] registryFiles = Directory.GetFiles(_registryDirectory, "*.json");
            Assert.That(registryFiles, Has.Length.EqualTo(1));
            Assert.That(Path.GetFileNameWithoutExtension(registryFiles[0]), Is.EqualTo(server.InstanceId));
            Assert.That(server.InstanceId, Does.Match("^[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{12}$"));

            MetaDrawPipeClient client = new MetaDrawPipeClient(new MetaDrawPipeClientOptions
            {
                RegistryDirectory = _registryDirectory,
                ConnectTimeout = TimeSpan.FromSeconds(5),
                RequestTimeout = TimeSpan.FromSeconds(5),
                LoadingTimeout = TimeSpan.FromSeconds(5)
            });

            IReadOnlyList<AgentInstanceEndpoint> instances = await client.ListInstancesAsync();
            Assert.That(instances, Has.Count.EqualTo(1));
            Assert.That(instances[0].InstanceId, Is.EqualTo(server.InstanceId));
            Assert.That(instances[0].PipeName, Is.EqualTo(server.PipeName));
            Assert.That(instances[0].ProcessId, Is.EqualTo(server.Entry.ProcessId));
            Assert.That(instances[0].RegistryFilePath, Is.EqualTo(registryFiles[0]));

            AgentPipeReply reply = await client.SendAsync(
                server.InstanceId,
                "get_state",
                JsonSerializer.SerializeToElement(new { }));

            Assert.That(reply.Ok, Is.True);
            Assert.That(reply.Result.GetProperty("stateRevision").GetInt64(), Is.EqualTo(42));
            Assert.That(observedMethod, Is.EqualTo("get_state"));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task ClientRejectsServerWhoseRegistryProcessStartTimeIsStale()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            processStartTimeUtc: DateTime.UtcNow.AddHours(-1));

        await server.StartAsync();

        try
        {
            MetaDrawPipeClient client = new MetaDrawPipeClient(new MetaDrawPipeClientOptions
            {
                RegistryDirectory = _registryDirectory,
                ConnectTimeout = TimeSpan.FromSeconds(5),
                RequestTimeout = TimeSpan.FromSeconds(5),
                LoadingTimeout = TimeSpan.FromSeconds(5)
            });

            Assert.That(await client.ListInstancesAsync(), Is.Empty);

            AgentPipeReply reply = await client.SendAsync(
                server.InstanceId,
                "get_state",
                JsonSerializer.SerializeToElement(new { }));

            Assert.That(reply.Ok, Is.False);
            Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task Handshake_RejectsMismatchedInstancesAndRequiresHandshakeBeforeDispatch()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        bool dispatchInvoked = false;
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) =>
            {
                dispatchInvoked = true;
                return Task.FromResult(CreateOkReply());
            },
            registry);

        await server.StartAsync();

        try
        {
            using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
            {
                await WriteRequestAsync(client, CreateRequest(
                    "handshake-stale",
                    Guid.NewGuid().ToString("D"),
                    MetaDrawPipeServer.HandshakeMethod));
                AgentReply reply = await ReadReplyAsync(client);

                Assert.That(reply.Id, Is.EqualTo("handshake-stale"));
                Assert.That(reply.Ok, Is.False);
                Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.StaleInstance));
            }

            using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
            {
                await WriteRequestAsync(client, CreateRequest("before-handshake", server.InstanceId, "get_state"));
                AgentReply reply = await ReadReplyAsync(client);

                Assert.That(reply.Id, Is.EqualTo("before-handshake"));
                Assert.That(reply.Ok, Is.False);
                Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.InvalidInput));
            }

            Assert.That(dispatchInvoked, Is.False);

            using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
            {
                AgentReply handshake = await HandshakeAsync(client, server.InstanceId, "handshake-ok");

                Assert.That(handshake.Ok, Is.True);
                Assert.That(handshake.Id, Is.EqualTo("handshake-ok"));
                Assert.That(handshake.Version, Is.EqualTo(AgentProtocol.Version1));

                JsonElement identity = handshake.Result;
                Assert.That(identity.GetProperty("instanceId").GetString(), Is.EqualTo(server.InstanceId));
                Assert.That(identity.GetProperty("processId").GetInt32(), Is.EqualTo(server.Entry.ProcessId));
                Assert.That(identity.GetProperty("protocolVersion").GetInt32(), Is.EqualTo(AgentProtocol.Version1));
                Assert.That(
                    DateTime.Parse(identity.GetProperty("processStartTimeUtc").GetString()!).ToUniversalTime(),
                    Is.EqualTo(server.Entry.ProcessStartTimeUtc).Within(TimeSpan.FromSeconds(1)));
            }

            using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
            {
                Assert.That((await HandshakeAsync(client, server.InstanceId, "handshake-two")).Ok, Is.True);

                AgentRequest unsupported = CreateRequest("unsupported-version", server.InstanceId, "get_state");
                unsupported.Version = 999;
                await WriteRequestAsync(client, unsupported);
                AgentReply reply = await ReadReplyAsync(client);

                Assert.That(reply.Id, Is.EqualTo("unsupported-version"));
                Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.Unsupported));
            }
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task MalformedAndOversizedFrames_AreRejectedWithoutAllocatingOrHanging()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry);

        await server.StartAsync();

        try
        {
            using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
            {
                await WriteFrameAsync(client, Encoding.UTF8.GetBytes("not-json"));
                AgentReply reply = await ReadReplyAsync(client);

                Assert.That(reply.Ok, Is.False);
                Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.InvalidInput));
                Assert.That(reply.Id, Is.Null.Or.Empty);
            }

            foreach (int invalidLength in new[] { AgentProtocol.MaxFrameBytes + 1, 0, -1, int.MaxValue })
            {
                using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
                await WriteRawHeaderAsync(client, invalidLength);
                AgentReply reply = await ReadReplyAsync(client);

                Assert.That(reply.Ok, Is.False);
                Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.InvalidInput));
                Assert.That(reply.Id, Is.Null.Or.Empty);
            }

            using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
            {
                Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);
            }
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task FrameTransport_HandlesPartialReadsAndWritesUpToTheOneMiBBound()
    {
        string observedBlobLength = null;
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) =>
            {
                observedBlobLength = request.Args.GetProperty("blob").GetString()!.Length.ToString();
                return Task.FromResult(CreateOkReply());
            },
            registry);

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);

            byte[] handshakePayload = JsonSerializer.SerializeToUtf8Bytes(
                CreateRequest("handshake-partial", server.InstanceId, MetaDrawPipeServer.HandshakeMethod));
            await WriteFrameAsync(client, handshakePayload, byteByByte: true);

            AgentReply handshake = await ReadReplyAsync(client);
            Assert.That(handshake.Ok, Is.True);
            Assert.That(handshake.Id, Is.EqualTo("handshake-partial"));

            AgentRequest largeRequest = CreateRequest(
                "large-frame",
                server.InstanceId,
                "echo_size",
                new { blob = new string('x', 1_000_000) });
            byte[] largePayload = JsonSerializer.SerializeToUtf8Bytes(largeRequest);
            Assert.That(largePayload.Length, Is.LessThanOrEqualTo(AgentProtocol.MaxFrameBytes));

            byte[] header = new byte[4];
            BinaryPrimitives.WriteInt32LittleEndian(header, largePayload.Length);
            await WriteChunkedAsync(client, header, chunkSize: 2);
            await WriteChunkedAsync(client, largePayload, chunkSize: 7919);

            AgentReply reply = await ReadReplyAsync(client);
            Assert.That(reply.Ok, Is.True);
            Assert.That(reply.Id, Is.EqualTo("large-frame"));
            Assert.That(observedBlobLength, Is.EqualTo("1000000"));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task SlowHandlers_TimeOutAndTheSessionRemainsUsable()
    {
        TaskCompletionSource<bool> handlerStarted = new TaskCompletionSource<bool>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            async (request, cancellationToken) =>
            {
                if (request.Method == "slow")
                {
                    handlerStarted.TrySetResult(true);
                    await Task.Delay(Timeout.InfiniteTimeSpan, cancellationToken);
                }

                return CreateOkReply();
            },
            registry,
            requestTimeout: TimeSpan.FromMilliseconds(150));

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);

            await WriteRequestAsync(client, CreateRequest("slow-request", server.InstanceId, "slow"));
            await handlerStarted.Task.WaitAsync(TimeSpan.FromSeconds(5));

            AgentReply timeoutReply = await ReadReplyAsync(client);
            Assert.That(timeoutReply.Id, Is.EqualTo("slow-request"));
            Assert.That(timeoutReply.Ok, Is.False);
            Assert.That(timeoutReply.Error.Code, Is.EqualTo(AgentStatusCode.Timeout));

            await WriteRequestAsync(client, CreateRequest("fast-request", server.InstanceId, "fast"));
            AgentReply fastReply = await ReadReplyAsync(client);
            Assert.That(fastReply.Ok, Is.True);
            Assert.That(fastReply.Id, Is.EqualTo("fast-request"));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task Disposal_CancelsPendingHandlersAndRemovesTheRegistryEntry()
    {
        TaskCompletionSource<bool> handlerStarted = new TaskCompletionSource<bool>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        TaskCompletionSource<bool> handlerCancelled = new TaskCompletionSource<bool>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            async (_, cancellationToken) =>
            {
                handlerStarted.TrySetResult(true);
                try
                {
                    await Task.Delay(Timeout.InfiniteTimeSpan, cancellationToken);
                }
                catch (OperationCanceledException)
                {
                    handlerCancelled.TrySetResult(true);
                    throw;
                }

                return CreateOkReply();
            },
            registry);

        await server.StartAsync();
        NamedPipeClientStream client = await ConnectAsync(server.PipeName);

        try
        {
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);
            await WriteRequestAsync(client, CreateRequest("pending-request", server.InstanceId, "wait"));
            await handlerStarted.Task.WaitAsync(TimeSpan.FromSeconds(5));

            await server.StopAsync().WaitAsync(TimeSpan.FromSeconds(5));
            await handlerCancelled.Task.WaitAsync(TimeSpan.FromSeconds(5));

            Assert.That(server.IsRunning, Is.False);
            Assert.That(registry.TryRead(server.InstanceId, out _), Is.False);

            await server.DisposeAsync();
            await server.DisposeAsync();

            try
            {
                AgentReply reply = await ReadReplyAsync(client);
                Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.Cancelled));
            }
            catch (EndOfStreamException)
            {
            }
            catch (IOException)
            {
            }
        }
        finally
        {
            client.Dispose();
            await server.DisposeAsync();
        }
    }

    [Test]
    public void Registry_RegistersAtomicallyIgnoresCorruptFilesAndRejectsUnsafeInstanceIds()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        string instanceId = Guid.NewGuid().ToString("D");
        DateTime processStart = GetCurrentProcessStartTimeUtc();

        registry.Register(new MetaDrawInstanceEntry
        {
            InstanceId = instanceId,
            PipeName = "MetaDraw.AgentBridge." + instanceId,
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = processStart,
            Title = "first"
        });

        string[] files = Directory.GetFiles(_registryDirectory, "*.json");
        Assert.That(files, Has.Length.EqualTo(1));
        Assert.That(Path.GetFileName(files[0]), Does.Not.Contain(".."));

        Assert.That(registry.TryRead(instanceId, out MetaDrawInstanceEntry firstEntry), Is.True);
        Assert.That(firstEntry.Title, Is.EqualTo("first"));

        registry.Register(new MetaDrawInstanceEntry
        {
            InstanceId = instanceId,
            PipeName = "MetaDraw.AgentBridge." + instanceId,
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = processStart,
            Title = "second"
        });

        Assert.That(Directory.GetFiles(_registryDirectory, "*.json"), Has.Length.EqualTo(1));
        Assert.That(registry.TryRead(instanceId, out MetaDrawInstanceEntry updatedEntry), Is.True);
        Assert.That(updatedEntry.Title, Is.EqualTo("second"));

        File.WriteAllText(Path.Combine(_registryDirectory, "corrupt.json"), "{ this is not json");
        Assert.That(registry.ReadAll(), Has.Length.EqualTo(1));

        Assert.Throws<ArgumentException>(() => registry.Register(new MetaDrawInstanceEntry
        {
            InstanceId = "../evil",
            PipeName = "evil",
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = processStart
        }));
        Assert.Throws<ArgumentException>(() => registry.TryRead("../evil", out _));
        Assert.Throws<ArgumentException>(() => registry.Unregister("../evil"));

        registry.Unregister(instanceId);
        Assert.That(registry.TryRead(instanceId, out _), Is.False);
        Assert.DoesNotThrow(() => registry.Unregister(instanceId));
    }

    [Test]
    public void Registry_ValidatesProcessStartTimeAgainstLiveProcessAndPrunesStaleEntries()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        DateTime processStart = GetCurrentProcessStartTimeUtc();

        MetaDrawInstanceEntry validEntry = new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-valid",
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = processStart
        };
        MetaDrawInstanceEntry staleStartEntry = new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-stale-start",
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = processStart.AddHours(-1)
        };
        MetaDrawInstanceEntry missingProcessEntry = new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-missing",
            ProcessId = 999_999,
            ProcessStartTimeUtc = processStart
        };

        Assert.That(registry.ValidateProcessIdentity(validEntry), Is.True);
        Assert.That(registry.ValidateProcessIdentity(staleStartEntry), Is.False);
        Assert.That(registry.ValidateProcessIdentity(missingProcessEntry), Is.False);
        Assert.That(registry.ValidateProcessIdentity(null), Is.False);

        registry.Register(validEntry);
        registry.Register(staleStartEntry);
        registry.Register(missingProcessEntry);

        Assert.That(registry.PruneInvalidEntries(), Is.EqualTo(2));
        Assert.That(registry.ReadAll().Select(entry => entry.InstanceId),
            Is.EquivalentTo(new[] { validEntry.InstanceId }));
    }

    [Test]
    public void DefaultRegistryDirectory_IsInsideCurrentUsersLocalApplicationData()
    {
        string expectedDirectory = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "MetaMorpheus",
            "AgentDraw",
            "instances");

        Assert.That(MetaDrawInstanceRegistry.DefaultDirectory, Is.EqualTo(expectedDirectory));
        Assert.That(MetaDrawPipeClientOptions.DefaultRegistryDirectory, Is.EqualTo(expectedDirectory));
        Assert.That(new MetaDrawInstanceRegistry().DirectoryPath,
            Is.EqualTo(MetaDrawInstanceRegistry.DefaultDirectory));
    }

    [Test]
    public void PipeSecurity_GrantsFullControlOnlyToTheCurrentUser()
    {
        if (!OperatingSystem.IsWindows())
            Assert.Ignore("Named pipe ACLs are Windows-specific.");

        using WindowsIdentity identity = WindowsIdentity.GetCurrent();
        PipeSecurity security = CurrentUserNamedPipeServerFactory.CreateCurrentUserPipeSecurity();

        PipeAccessRule[] rules = security
            .GetAccessRules(includeExplicit: true, includeInherited: true, targetType: typeof(SecurityIdentifier))
            .Cast<PipeAccessRule>()
            .ToArray();

        Assert.That(rules, Is.Not.Empty);
        Assert.That(rules.Select(rule => rule.IdentityReference.Value),
            Is.EquivalentTo(new[] { identity.User!.Value }));
        Assert.That(rules.All(rule => rule.AccessControlType == AccessControlType.Allow), Is.True);
        Assert.That(rules.Any(rule => (rule.PipeAccessRights & PipeAccessRights.FullControl) == PipeAccessRights.FullControl),
            Is.True);
    }

    private MetaDrawInstanceRegistry CreateRegistry() => new MetaDrawInstanceRegistry(_registryDirectory);

    private static DateTime GetCurrentProcessStartTimeUtc()
    {
        using Process process = Process.GetCurrentProcess();
        return process.StartTime.ToUniversalTime();
    }

    private static AgentReply CreateOkReply() => new AgentReply
    {
        Version = AgentProtocol.Version1,
        Ok = true,
        Error = AgentError.Ok(),
        Result = JsonSerializer.SerializeToElement(new { source = "ok" })
    };

    private static AgentRequest CreateRequest(string id, string instanceId, string method, object args = null)
    {
        return new AgentRequest
        {
            Version = AgentProtocol.Version1,
            Id = id,
            InstanceId = instanceId,
            Method = method,
            Args = args == null
                ? JsonSerializer.SerializeToElement<object>(null)
                : JsonSerializer.SerializeToElement(args)
        };
    }

    private static async Task<NamedPipeClientStream> ConnectAsync(string pipeName)
    {
        NamedPipeClientStream client = new NamedPipeClientStream(
            ".",
            pipeName,
            PipeDirection.InOut,
            PipeOptions.Asynchronous);
        try
        {
            await client.ConnectAsync(5000);
            return client;
        }
        catch
        {
            client.Dispose();
            throw;
        }
    }

    private static async Task<AgentReply> HandshakeAsync(Stream client, string instanceId, string requestId = "handshake-1")
    {
        await WriteRequestAsync(client, CreateRequest(requestId, instanceId, MetaDrawPipeServer.HandshakeMethod));
        return await ReadReplyAsync(client);
    }

    private static Task WriteRequestAsync(Stream client, AgentRequest request)
    {
        return WriteFrameAsync(client, JsonSerializer.SerializeToUtf8Bytes(request));
    }

    private static async Task WriteFrameAsync(Stream client, byte[] payload, bool byteByByte = false)
    {
        byte[] header = new byte[4];
        BinaryPrimitives.WriteInt32LittleEndian(header, payload.Length);

        if (byteByByte)
        {
            foreach (byte value in header)
                await WriteChunkedAsync(client, new[] { value }, chunkSize: 1);
            foreach (byte value in payload)
                await WriteChunkedAsync(client, new[] { value }, chunkSize: 1);
            return;
        }

        await WriteChunkedAsync(client, header, header.Length);
        await WriteChunkedAsync(client, payload, payload.Length);
    }

    private static async Task WriteRawHeaderAsync(Stream client, int declaredLength)
    {
        byte[] header = new byte[4];
        BinaryPrimitives.WriteInt32LittleEndian(header, declaredLength);
        await WriteChunkedAsync(client, header, header.Length);
    }

    private static async Task WriteChunkedAsync(Stream client, byte[] buffer, int chunkSize)
    {
        for (int offset = 0; offset < buffer.Length; offset += chunkSize)
        {
            int count = Math.Min(chunkSize, buffer.Length - offset);
            await client.WriteAsync(buffer.AsMemory(offset, count));
            await client.FlushAsync();
        }
    }

    private static async Task<AgentReply> ReadReplyAsync(Stream client)
    {
        byte[] payload = await ReadFrameAsync(client);
        return JsonSerializer.Deserialize<AgentReply>(payload);
    }

    private static async Task<byte[]> ReadFrameAsync(Stream client)
    {
        byte[] header = new byte[4];
        if (!await TryReadExactlyAsync(client, header))
            throw new EndOfStreamException("The session ended before a reply frame was received.");

        int length = BinaryPrimitives.ReadInt32LittleEndian(header);
        Assert.That(length, Is.GreaterThan(0));
        Assert.That(length, Is.LessThanOrEqualTo(AgentProtocol.MaxFrameBytes));

        byte[] payload = new byte[length];
        if (!await TryReadExactlyAsync(client, payload))
            throw new EndOfStreamException("The session ended in the middle of a reply frame.");
        return payload;
    }

    private static async Task<bool> TryReadExactlyAsync(Stream client, Memory<byte> buffer)
    {
        int totalRead = 0;
        while (totalRead < buffer.Length)
        {
            int read = await client.ReadAsync(buffer.Slice(totalRead));
            if (read <= 0)
            {
                if (totalRead == 0)
                    return false;
                throw new EndOfStreamException("The session ended in the middle of a frame.");
            }

            totalRead += read;
        }

        return true;
    }
}
