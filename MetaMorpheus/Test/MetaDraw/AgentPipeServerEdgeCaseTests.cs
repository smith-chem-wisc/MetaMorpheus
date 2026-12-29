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
using Microsoft.Win32.SafeHandles;
using NUnit.Framework;

namespace Test.MetaDraw;

/// <summary>
/// Failure and edge paths of <see cref="MetaDrawPipeServer"/> and <see cref="MetaDrawInstanceRegistry"/>
/// that the happy-path tests in <see cref="AgentPipeTests"/> do not reach. Nothing here opens a
/// window or touches the real per-user registry folder: every registry points at a temp directory.
/// </summary>
[TestFixture]
[NonParallelizable]
public class AgentPipeServerEdgeCaseTests
{
    private static readonly TimeSpan Patience = TimeSpan.FromSeconds(5);

    private string _registryDirectory;

    [SetUp]
    public void SetUp()
    {
        _registryDirectory = Path.Combine(
            Path.GetTempPath(),
            "MetaDrawAgentPipeServerEdgeCaseTests",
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

    #region Pipe factory and constructor

    [TestCase(null)]
    [TestCase("")]
    [TestCase("   ")]
    public void CurrentUserPipeFactory_RejectsBlankPipeNames(string pipeName)
    {
        ArgumentException exception = Assert.Throws<ArgumentException>(
            () => new CurrentUserNamedPipeServerFactory().Create(pipeName, 1));

        Assert.That(exception.ParamName, Is.EqualTo("pipeName"));
        Assert.That(exception.Message, Does.Contain("A pipe name is required."));
    }

    [Test]
    public void Constructor_RejectsMissingDispatchAndOutOfRangeArguments()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        AgentRequestDispatch dispatch = (_, _) => Task.FromResult(CreateOkReply());

        Assert.That(
            Assert.Throws<ArgumentNullException>(() => new MetaDrawPipeServer(null, registry)).ParamName,
            Is.EqualTo("dispatch"));
        Assert.That(
            Assert.Throws<ArgumentOutOfRangeException>(
                () => new MetaDrawPipeServer(dispatch, registry, requestTimeout: TimeSpan.Zero)).ParamName,
            Is.EqualTo("requestTimeout"));
        Assert.That(
            Assert.Throws<ArgumentOutOfRangeException>(
                () => new MetaDrawPipeServer(dispatch, registry, requestTimeout: TimeSpan.FromMilliseconds(-1))).ParamName,
            Is.EqualTo("requestTimeout"));
        Assert.That(
            Assert.Throws<ArgumentException>(
                () => new MetaDrawPipeServer(dispatch, registry, instanceId: "not-a-guid")).ParamName,
            Is.EqualTo("instanceId"));
        Assert.That(
            Assert.Throws<ArgumentOutOfRangeException>(
                () => new MetaDrawPipeServer(dispatch, registry, processId: 0)).ParamName,
            Is.EqualTo("processId"));
        Assert.That(
            Assert.Throws<ArgumentOutOfRangeException>(
                () => new MetaDrawPipeServer(dispatch, registry, processId: -7)).ParamName,
            Is.EqualTo("processId"));

        // A rejected constructor must not leave a registry entry behind.
        Assert.That(Directory.GetFiles(_registryDirectory), Is.Empty);
    }

    [Test]
    public void Constructor_NormalizesSuppliedIdentityAndFallsBackToDefaults()
    {
        Guid id = Guid.NewGuid();
        DateTime localStart = new DateTime(2024, 3, 4, 5, 6, 7, DateTimeKind.Local);

        MetaDrawPipeServer explicitServer = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            CreateRegistry(),
            instanceId: id.ToString("N").ToUpperInvariant(),
            pipeName: "custom-pipe-name",
            title: "Explicit window",
            processId: 4242,
            processStartTimeUtc: localStart,
            requestTimeout: TimeSpan.FromMilliseconds(1234));

        Assert.That(explicitServer.InstanceId, Is.EqualTo(id.ToString("D")));
        Assert.That(explicitServer.PipeName, Is.EqualTo("custom-pipe-name"));
        Assert.That(explicitServer.RequestTimeout, Is.EqualTo(TimeSpan.FromMilliseconds(1234)));
        Assert.That(explicitServer.IsRunning, Is.False);
        Assert.That(explicitServer.Entry.InstanceId, Is.EqualTo(id.ToString("D")));
        Assert.That(explicitServer.Entry.PipeName, Is.EqualTo("custom-pipe-name"));
        Assert.That(explicitServer.Entry.ProcessId, Is.EqualTo(4242));
        Assert.That(explicitServer.Entry.Title, Is.EqualTo("Explicit window"));
        Assert.That(explicitServer.Entry.ProtocolVersion, Is.EqualTo(AgentProtocol.Version1));
        Assert.That(explicitServer.Entry.ProcessStartTimeUtc.Kind, Is.EqualTo(DateTimeKind.Utc));
        Assert.That(explicitServer.Entry.ProcessStartTimeUtc, Is.EqualTo(localStart.ToUniversalTime()));

        // No registry, factory, identity or timeout supplied. Constructing must not touch the disk.
        MetaDrawPipeServer defaultServer = new MetaDrawPipeServer((_, _) => Task.FromResult(CreateOkReply()));

        Assert.That(Guid.TryParseExact(defaultServer.InstanceId, "D", out _), Is.True);
        Assert.That(defaultServer.PipeName, Is.EqualTo(MetaDrawPipeNames.Create(defaultServer.InstanceId)));
        Assert.That(defaultServer.PipeName, Does.StartWith(MetaDrawPipeNames.Prefix));
        Assert.That(defaultServer.RequestTimeout, Is.EqualTo(TimeSpan.FromSeconds(30)));
        Assert.That(defaultServer.Entry.ProcessId, Is.EqualTo(Environment.ProcessId));
        Assert.That(defaultServer.Entry.ProcessStartTimeUtc,
            Is.EqualTo(GetCurrentProcessStartTimeUtc()).Within(TimeSpan.FromSeconds(1)));
        Assert.That(defaultServer.Entry.Title, Is.Null);
        Assert.That(defaultServer.IsRunning, Is.False);
    }

    [Test]
    public async Task ExplicitIdentity_IsWrittenToTheRegistryFileAndReportedByTheHandshake()
    {
        Guid id = Guid.NewGuid();
        string pipeName = "MetaDrawEdgeCase." + Guid.NewGuid().ToString("N");
        DateTime start = new DateTime(2024, 3, 4, 5, 6, 7, DateTimeKind.Utc);
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            CreateRegistry(),
            instanceId: id.ToString("B"),
            pipeName: pipeName,
            title: "Window 7",
            processId: 31337,
            processStartTimeUtc: start);

        await server.StartAsync();

        try
        {
            string entryPath = Path.Combine(_registryDirectory, id.ToString("D") + ".json");
            Assert.That(Directory.GetFiles(_registryDirectory), Is.EqualTo(new[] { entryPath }));

            using (JsonDocument document = JsonDocument.Parse(File.ReadAllText(entryPath)))
            {
                JsonElement root = document.RootElement;
                Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(id.ToString("D")));
                Assert.That(root.GetProperty("pipeName").GetString(), Is.EqualTo(pipeName));
                Assert.That(root.GetProperty("processId").GetInt32(), Is.EqualTo(31337));
                Assert.That(root.GetProperty("processStartTimeUtc").GetDateTime(), Is.EqualTo(start));
                Assert.That(root.GetProperty("protocolVersion").GetInt32(), Is.EqualTo(AgentProtocol.Version1));
                Assert.That(root.GetProperty("title").GetString(), Is.EqualTo("Window 7"));
            }

            using NamedPipeClientStream client = await ConnectAsync(pipeName);
            AgentReply handshake = await HandshakeAsync(client, id.ToString("D"));

            Assert.That(handshake.Ok, Is.True);
            Assert.That(handshake.Result.GetProperty("instanceId").GetString(), Is.EqualTo(id.ToString("D")));
            Assert.That(handshake.Result.GetProperty("processId").GetInt32(), Is.EqualTo(31337));
            Assert.That(handshake.Result.GetProperty("processStartTimeUtc").GetDateTime(), Is.EqualTo(start));
        }
        finally
        {
            await server.DisposeAsync();
        }

        Assert.That(Directory.GetFiles(_registryDirectory), Is.Empty);
    }

    #endregion

    #region Lifecycle

    [Test]
    public async Task StartAsync_IsIdempotentHonoursCancellationAndFailsAfterDisposal()
    {
        HookedPipeFactory factory = new HookedPipeFactory();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            CreateRegistry(),
            factory);

        using (CancellationTokenSource cancelled = new CancellationTokenSource())
        {
            cancelled.Cancel();
            Assert.Throws<OperationCanceledException>(() => server.StartAsync(cancelled.Token));
            Assert.That(server.IsRunning, Is.False);
            Assert.That(factory.CreateCalls, Is.Zero);
        }

        // Stopping a server that never started is a no-op.
        await server.StopAsync().WaitAsync(Patience);
        Assert.That(server.IsRunning, Is.False);

        await server.StartAsync();
        Task second = server.StartAsync();

        try
        {
            Assert.That(second.IsCompletedSuccessfully, Is.True);
            Assert.That(server.IsRunning, Is.True);
            Assert.That(factory.CreateCalls, Is.EqualTo(1), "A second start must not open another listener.");
            Assert.That(Directory.GetFiles(_registryDirectory, "*.json"), Has.Length.EqualTo(1));

            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);
        }
        finally
        {
            await server.DisposeAsync();
        }

        Assert.That(server.IsRunning, Is.False);
        Assert.Throws<ObjectDisposedException>(() => server.StartAsync());
        Assert.That(Directory.GetFiles(_registryDirectory), Is.Empty);
    }

    [Test]
    public async Task StartAsync_WhenRegistrationFails_ClosesTheListenerAndCanBeRetried()
    {
        HookedPipeFactory factory = new HookedPipeFactory();
        FakeRegistry registry = new FakeRegistry { RegisterFailure = new IOException("registry volume is full") };
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            factory);

        IOException exception = Assert.Throws<IOException>(() => server.StartAsync());

        Assert.That(exception.Message, Is.EqualTo("registry volume is full"));
        Assert.That(server.IsRunning, Is.False);
        Assert.That(factory.CreatedCount, Is.EqualTo(1));
        Assert.That(factory.IsClosed(0), Is.True, "The listener opened before the failure must not leak.");
        AssertNoListener(server.PipeName);

        registry.RegisterFailure = null;
        await server.StartAsync();

        try
        {
            Assert.That(server.IsRunning, Is.True);
            Assert.That(registry.Registered.Select(entry => entry.InstanceId), Is.EqualTo(new[] { server.InstanceId }));

            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public void StartAsync_WhenThePipeCannotBeCreated_DoesNotRegisterAnEntry()
    {
        HookedPipeFactory factory = new HookedPipeFactory
        {
            BeforeCreate = _ => throw new IOException("all pipe instances are busy")
        };
        FakeRegistry registry = new FakeRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            factory);

        IOException exception = Assert.Throws<IOException>(() => server.StartAsync());

        Assert.That(exception.Message, Is.EqualTo("all pipe instances are busy"));
        Assert.That(server.IsRunning, Is.False);
        Assert.That(registry.Registered, Is.Empty);
        Assert.That(registry.RegisterCalls, Is.Zero);
    }

    [TestCase(typeof(IOException))]
    [TestCase(typeof(UnauthorizedAccessException))]
    public async Task StopAsync_SwallowsRegistryCleanupFailures(Type failureType)
    {
        FakeRegistry registry = new FakeRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry);

        await server.StartAsync();
        registry.UnregisterFailure = (Exception)Activator.CreateInstance(failureType, "entry file is locked");

        Assert.DoesNotThrowAsync(async () => await server.StopAsync().WaitAsync(Patience));

        Assert.That(server.IsRunning, Is.False);
        Assert.That(registry.Unregistered, Is.EqualTo(new[] { server.InstanceId }));
        AssertNoListener(server.PipeName);

        // Disposal after a stop does not try the registry a second time.
        await server.DisposeAsync();
        Assert.That(registry.Unregistered, Has.Count.EqualTo(1));
    }

    [Test]
    public async Task AcceptLoop_WhenAClientLeavesBeforeItIsAccepted_KeepsAcceptingLaterClients()
    {
        // A client that connects and hangs up before the server starts waiting on a listener makes
        // that wait fail. Only the one listener is lost: the server must replace it and go on.
        CurrentUserNamedPipeServerFactory production = new CurrentUserNamedPipeServerFactory();
        int created = 0;
        HookedPipeFactory factory = new HookedPipeFactory
        {
            CreatePipe = (pipeName, maxServerInstances) =>
            {
                NamedPipeServerStream pipe = production.Create(pipeName, maxServerInstances);
                if (Interlocked.Increment(ref created) == 1)
                {
                    using NamedPipeClientStream early = new NamedPipeClientStream(
                        ".",
                        pipeName,
                        PipeDirection.InOut,
                        PipeOptions.Asynchronous);
                    early.Connect(5000);
                }

                return pipe;
            }
        };
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            factory);

        await server.StartAsync();

        try
        {
            Assert.That(server.IsRunning, Is.True);
            Assert.That(registry.TryRead(server.InstanceId, out _), Is.True);

            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);
            Assert.That(factory.IsClosed(0), Is.True, "The listener the early client broke is closed, not leaked.");
            Assert.That(server.IsRunning, Is.True);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [TestCase(typeof(IOException))]
    [TestCase(typeof(ObjectDisposedException))]
    [TestCase(typeof(UnauthorizedAccessException))]
    public async Task AcceptLoop_WhenTheNextListenerCannotBeCreated_KeepsTheAcceptedSessionAndStopsAdvertising(Type failureType)
    {
        HookedPipeFactory factory = new HookedPipeFactory();
        factory.BeforeCreate = index =>
        {
            if (index > 0)
                throw (Exception)Activator.CreateInstance(failureType, "no more pipe instances");
        };
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            factory);

        await server.StartAsync();

        try
        {
            using (NamedPipeClientStream first = await ConnectAsync(server.PipeName))
            {
                await WaitUntilAsync(() => factory.CreateCalls >= 2, "the accept loop to ask for the next listener");

                // The client that was accepted just before the failure keeps its session.
                Assert.That((await HandshakeAsync(first, server.InstanceId)).Ok, Is.True);
                Assert.That((await RoundTripAsync(first, server, "after-failure", "get_state")).Ok, Is.True);
                Assert.That(factory.IsClosed(0), Is.False);

                // No later client can connect, so the server no longer says it is reachable.
                await WaitUntilAsync(() => !server.IsRunning, "the server to stop reporting that it is running");
                Assert.That(registry.TryRead(server.InstanceId, out _), Is.False);
                AssertNoListener(server.PipeName);

                // A stop still ends the surviving session and completes.
                Assert.DoesNotThrowAsync(async () => await server.StopAsync().WaitAsync(Patience));
                Assert.That(await SessionEndedAsync(first), Is.True);
            }

            Assert.That(server.IsRunning, Is.False);
            Assert.That(registry.TryRead(server.InstanceId, out _), Is.False);
            Assert.That(factory.IsClosed(0), Is.True);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task StopAsync_AfterTheAcceptLoopFaulted_CompletesItsCleanupAndTheServerCanRestart()
    {
        HookedPipeFactory factory = new HookedPipeFactory();
        factory.BeforeCreate = index =>
        {
            if (index == 1)
                throw new UnauthorizedAccessException("access to the pipe is denied");
        };
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            factory);

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            await WaitUntilAsync(() => factory.CreateCalls >= 2, "the accept loop to fail to open its next listener");

            Assert.DoesNotThrowAsync(async () => await server.StopAsync().WaitAsync(Patience));

            Assert.That(server.IsRunning, Is.False);
            Assert.That(registry.ReadAll(), Is.Empty);
            Assert.That(await SessionEndedAsync(client), Is.True);
            Assert.That(factory.IsClosed(0), Is.True);

            // The stop released everything, so the same server can be started again.
            await server.StartAsync();
            Assert.That(server.IsRunning, Is.True);
            Assert.That(registry.TryRead(server.InstanceId, out _), Is.True);
            using NamedPipeClientStream second = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(second, server.InstanceId)).Ok, Is.True);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task AcceptLoop_ThatEndsAfterAStopAndRestart_LeavesTheNewRegistrationAlone()
    {
        // The first accept loop is held inside the factory while the server is stopped and started
        // again. When that old loop finally ends it must not withdraw the restarted server.
        using ManualResetEventSlim oldLoopIsCreating = new ManualResetEventSlim();
        using ManualResetEventSlim releaseOldLoop = new ManualResetEventSlim();
        HookedPipeFactory factory = new HookedPipeFactory();
        factory.BeforeCreate = index =>
        {
            if (index == 1)
            {
                oldLoopIsCreating.Set();
                releaseOldLoop.Wait(Patience);
            }
        };
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            factory);

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream first = await ConnectAsync(server.PipeName);
            Assert.That(oldLoopIsCreating.Wait(Patience), Is.True);

            Task stop = server.StopAsync();
            await server.StartAsync();
            releaseOldLoop.Set();
            await stop.WaitAsync(Patience);

            Assert.That(server.IsRunning, Is.True);
            Assert.That(registry.TryRead(server.InstanceId, out _), Is.True);
            using NamedPipeClientStream second = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(second, server.InstanceId)).Ok, Is.True);
        }
        finally
        {
            releaseOldLoop.Set();
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task AcceptLoop_WhenStoppedWhileOpeningTheNextListener_ClosesThatListener()
    {
        HookedPipeFactory factory = new HookedPipeFactory();
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            registry,
            factory);
        TaskCompletionSource<Task> stopStarted = new TaskCompletionSource<Task>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        factory.BeforeCreate = index =>
        {
            // Runs on the accept loop, after the first client connected and before the loop
            // re-checks its cancellation token.
            if (index == 1)
                stopStarted.TrySetResult(server.StopAsync());
        };

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Task stop = await stopStarted.Task.WaitAsync(Patience);
            await stop.WaitAsync(Patience);

            Assert.That(server.IsRunning, Is.False);
            Assert.That(registry.ReadAll(), Is.Empty);
            Assert.That(factory.CreatedCount, Is.EqualTo(2));
            Assert.That(factory.IsClosed(0), Is.True, "The connected session pipe is closed by the stop.");
            Assert.That(factory.IsClosed(1), Is.True, "The listener opened during the stop must not leak.");
            Assert.That(await SessionEndedAsync(client), Is.True);
            AssertNoListener(server.PipeName);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task StopAsync_WithAnIdleConnectedClient_CancelsThePendingReadAndClosesTheSession()
    {
        int dispatchCalls = 0;
        HookedPipeFactory factory = new HookedPipeFactory();
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) =>
            {
                Interlocked.Increment(ref dispatchCalls);
                return Task.FromResult(CreateOkReply());
            },
            registry,
            factory);

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);

            // The accept loop asks for its next listener only after the session for this client
            // has started its first read, so from here on that read is parked and only shutdown
            // can end it.
            await WaitUntilAsync(() => factory.CreateCalls >= 2, "the session to start reading");

            await server.StopAsync().WaitAsync(Patience);

            Assert.That(server.IsRunning, Is.False);
            Assert.That(factory.IsClosed(0), Is.True);
            Assert.That(factory.IsClosed(1), Is.True);
            Assert.That(await SessionEndedAsync(client), Is.True);
            Assert.That(registry.ReadAll(), Is.Empty);
            Assert.That(dispatchCalls, Is.Zero);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task StopAsync_ReturnsAfterTheGracePeriodWhenAHandlerIgnoresCancellation()
    {
        // The only way to observe the bounded wait is to outlast the (private, 5 s) grace period,
        // so this test is deliberately the slow one in the fixture.
        TaskCompletionSource<bool> handlerStarted = new TaskCompletionSource<bool>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        TaskCompletionSource<bool> releaseHandler = new TaskCompletionSource<bool>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        TaskCompletionSource<bool> handlerFinished = new TaskCompletionSource<bool>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        HookedPipeFactory factory = new HookedPipeFactory();
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            async (_, _) =>
            {
                handlerStarted.TrySetResult(true);
                await releaseHandler.Task;
                handlerFinished.TrySetResult(true);
                return CreateOkReply();
            },
            registry,
            factory);

        await server.StartAsync();
        NamedPipeClientStream client = await ConnectAsync(server.PipeName);

        try
        {
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);
            await WriteRequestAsync(client, CreateRequest("stuck", server.InstanceId, "stuck"));
            await handlerStarted.Task.WaitAsync(Patience);

            Stopwatch stopwatch = Stopwatch.StartNew();
            await server.StopAsync().WaitAsync(TimeSpan.FromSeconds(30));
            stopwatch.Stop();

            Assert.That(handlerFinished.Task.IsCompleted, Is.False, "The handler is still stuck when the stop returns.");
            Assert.That(stopwatch.Elapsed, Is.GreaterThan(TimeSpan.FromSeconds(3)));
            Assert.That(server.IsRunning, Is.False);
            Assert.That(registry.ReadAll(), Is.Empty);
            Assert.That(factory.IsClosed(0), Is.True);
        }
        finally
        {
            releaseHandler.TrySetResult(true);
            await handlerFinished.Task.WaitAsync(Patience);
            client.Dispose();
            await server.DisposeAsync();
        }
    }

    #endregion

    #region Sessions

    [Test]
    public async Task TruncatedFrames_EndTheSessionWithoutDispatchingAndLeaveTheServerUsable()
    {
        int dispatchCalls = 0;
        HookedPipeFactory factory = new HookedPipeFactory();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) =>
            {
                Interlocked.Increment(ref dispatchCalls);
                return Task.FromResult(CreateOkReply());
            },
            CreateRegistry(),
            factory);

        byte[] fullFrame = Frame(JsonSerializer.SerializeToUtf8Bytes(
            CreateRequest("truncated", server.InstanceId, MetaDrawPipeServer.HandshakeMethod)));
        byte[][] truncatedStreams =
        {
            fullFrame.AsSpan(0, 2).ToArray(),                   // stream ends inside the length prefix
            fullFrame.AsSpan(0, 4).ToArray(),                   // length prefix but no payload at all
            fullFrame.AsSpan(0, 4 + (fullFrame.Length - 4) / 2).ToArray() // stream ends inside the payload
        };

        await server.StartAsync();

        try
        {
            for (int session = 0; session < truncatedStreams.Length; session++)
            {
                using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
                {
                    await client.WriteAsync(truncatedStreams[session]);
                    await client.FlushAsync();
                }

                int sessionIndex = session;
                await WaitUntilAsync(
                    () => factory.IsClosed(sessionIndex),
                    $"the server to drop truncated session {sessionIndex}");
            }

            Assert.That(dispatchCalls, Is.Zero);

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
    public async Task SessionThatFailsBeforeItsFirstRead_IsForgottenSoShutdownStaysClean()
    {
        // A transport the server cannot read from makes every session fail the moment it starts,
        // before the accept loop has even recorded it. Such a session must not be left behind:
        // a stop that still found it would surface its failure.
        int dispatchCalls = 0;
        HookedPipeFactory factory = new HookedPipeFactory
        {
            CreatePipe = (pipeName, maxServerInstances) => new NamedPipeServerStream(
                pipeName,
                PipeDirection.Out,
                maxServerInstances,
                PipeTransmissionMode.Byte,
                PipeOptions.Asynchronous | PipeOptions.CurrentUserOnly)
        };
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) =>
            {
                Interlocked.Increment(ref dispatchCalls);
                return Task.FromResult(CreateOkReply());
            },
            registry,
            factory);

        await server.StartAsync();

        try
        {
            for (int session = 0; session < 2; session++)
            {
                using NamedPipeClientStream client = new NamedPipeClientStream(
                    ".",
                    server.PipeName,
                    PipeDirection.In,
                    PipeOptions.Asynchronous);
                await client.ConnectAsync(5000);

                int sessionIndex = session;
                await WaitUntilAsync(
                    () => factory.CreateCalls >= sessionIndex + 2,
                    $"the accept loop to move past failed session {sessionIndex}");

                Assert.That(factory.IsClosed(sessionIndex), Is.True, "The failed session's pipe is closed.");
                Assert.That(await SessionEndedAsync(client), Is.True);
                Assert.That(server.IsRunning, Is.True);
            }

            Assert.DoesNotThrowAsync(async () => await server.StopAsync().WaitAsync(Patience));
            Assert.That(server.IsRunning, Is.False);
            Assert.That(registry.ReadAll(), Is.Empty);
            Assert.That(dispatchCalls, Is.Zero);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task JsonNullRequest_IsRejectedAsAMissingRequestWithoutAnId()
    {
        int dispatchCalls = 0;
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) =>
            {
                Interlocked.Increment(ref dispatchCalls);
                return Task.FromResult(CreateOkReply());
            },
            CreateRegistry());

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            await WriteFrameAsync(client, Encoding.UTF8.GetBytes("null"));
            AgentReply reply = await ReadReplyAsync(client);

            Assert.That(reply.Ok, Is.False);
            Assert.That(reply.Id, Is.Null);
            Assert.That(reply.Version, Is.EqualTo(AgentProtocol.Version1));
            Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.InvalidInput));
            Assert.That(reply.Error.Message, Is.EqualTo("Request is required."));
            Assert.That(reply.Result.ValueKind, Is.EqualTo(JsonValueKind.Null));
            Assert.That(await SessionEndedAsync(client), Is.True, "An invalid request ends the session.");
            Assert.That(dispatchCalls, Is.Zero);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task Handshake_CanBeRepeatedInsideASessionWithoutReachingTheDispatchHandler()
    {
        List<string> dispatched = new List<string>();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) =>
            {
                lock (dispatched)
                    dispatched.Add(request.Method);
                return Task.FromResult(CreateOkReply());
            },
            CreateRegistry());

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            AgentReply first = await HandshakeAsync(client, server.InstanceId, "handshake-first");
            AgentReply second = await HandshakeAsync(client, server.InstanceId, "handshake-second");

            Assert.That(first.Ok, Is.True);
            Assert.That(second.Ok, Is.True);
            Assert.That(second.Id, Is.EqualTo("handshake-second"));
            Assert.That(second.Error.Code, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(second.Result.GetProperty("instanceId").GetString(), Is.EqualTo(server.InstanceId));
            Assert.That(second.Result.GetProperty("processId").GetInt32(), Is.EqualTo(Environment.ProcessId));
            Assert.That(second.Result.GetProperty("protocolVersion").GetInt32(), Is.EqualTo(AgentProtocol.Version1));
            Assert.That(dispatched, Is.Empty);

            await WriteRequestAsync(client, CreateRequest("after", server.InstanceId, "get_state"));
            AgentReply reply = await ReadReplyAsync(client);

            Assert.That(reply.Ok, Is.True);
            Assert.That(reply.Id, Is.EqualTo("after"));
            Assert.That(dispatched, Is.EqualTo(new[] { "get_state" }));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    /// <summary>
    /// The client sends a request and goes away without ever reading the reply. The stage says
    /// which reply the server is left holding: the first handshake's, a repeated handshake's, or
    /// a dispatched method's.
    /// </summary>
    [TestCase("first-handshake")]
    [TestCase("repeated-handshake")]
    [TestCase("dispatched-reply")]
    public async Task ClientThatVanishesBeforeReadingAReply_OnlyLosesItsOwnSession(string stage)
    {
        HookedPipeFactory factory = new HookedPipeFactory();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (_, _) => Task.FromResult(CreateOkReply()),
            CreateRegistry(),
            factory);

        await server.StartAsync();

        try
        {
            using (NamedPipeClientStream client = await ConnectAsync(server.PipeName))
            {
                if (stage != "first-handshake")
                    Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);

                string method = stage == "dispatched-reply" ? "get_state" : MetaDrawPipeServer.HandshakeMethod;
                await WriteRequestAsync(client, CreateRequest("unread", server.InstanceId, method));
            }

            await WaitUntilAsync(() => factory.IsClosed(0), "the abandoned session to be closed");

            Assert.That(server.IsRunning, Is.True);
            using NamedPipeClientStream next = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(next, server.InstanceId)).Ok, Is.True);
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task ReplyForAPipeClosedDuringDispatch_IsDroppedAndOtherSessionsKeepWorking()
    {
        TaskCompletionSource<bool> handlerStarted = new TaskCompletionSource<bool>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        // Deliberately not RunContinuationsAsynchronously: completing this source runs the
        // session's continuation (the reply write) inline, so the write has been attempted by
        // the time SetResult returns and the test does not race the server.
        TaskCompletionSource<AgentReply> slowReply = new TaskCompletionSource<AgentReply>();
        int dispatchCalls = 0;
        HookedPipeFactory factory = new HookedPipeFactory();
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) =>
            {
                Interlocked.Increment(ref dispatchCalls);
                if (request.Method != "slow")
                    return Task.FromResult(CreateOkReply());

                handlerStarted.TrySetResult(true);
                return slowReply.Task;
            },
            CreateRegistry(),
            factory);

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);
            await WriteRequestAsync(client, CreateRequest("slow-1", server.InstanceId, "slow"));
            await handlerStarted.Task.WaitAsync(Patience);

            // The server end of this session goes away while the handler is still working, with
            // no shutdown in progress, so the reply has nowhere to go.
            factory.Pipe(0).Dispose();
            slowReply.SetResult(CreateOkReply());

            Assert.That(await SessionEndedAsync(client), Is.True);
            Assert.That(server.IsRunning, Is.True);

            using NamedPipeClientStream next = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(next, server.InstanceId)).Ok, Is.True);
            await WriteRequestAsync(next, CreateRequest("fast-1", server.InstanceId, "fast"));
            AgentReply reply = await ReadReplyAsync(next);

            Assert.That(reply.Ok, Is.True);
            Assert.That(reply.Id, Is.EqualTo("fast-1"));
            Assert.That(dispatchCalls, Is.EqualTo(2));
        }
        finally
        {
            slowReply.TrySetResult(CreateOkReply());
            await server.DisposeAsync();
        }
    }

    #endregion

    #region Dispatch results

    [Test]
    public async Task DispatchFailures_AreReportedAsInternalErrorsAndTheSessionSurvives()
    {
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            async (request, _) =>
            {
                switch (request.Method)
                {
                    case "returns_null":
                        return null;
                    case "throws_synchronously":
                        throw new InvalidOperationException("the window is busy");
                    case "throws_after_await":
                        await Task.Yield();
                        throw new FormatException("bad scan number");
                    default:
                        return CreateOkReply();
                }
            },
            CreateRegistry());

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);

            AgentReply noReply = await RoundTripAsync(client, server, "null-1", "returns_null");
            Assert.That(noReply.Ok, Is.False);
            Assert.That(noReply.Id, Is.EqualTo("null-1"));
            Assert.That(noReply.Error.Code, Is.EqualTo(AgentStatusCode.Internal));
            Assert.That(noReply.Error.Message, Is.EqualTo("The dispatch handler returned no reply."));
            Assert.That(noReply.Result.ValueKind, Is.EqualTo(JsonValueKind.Null));

            AgentReply syncFailure = await RoundTripAsync(client, server, "throw-1", "throws_synchronously");
            Assert.That(syncFailure.Ok, Is.False);
            Assert.That(syncFailure.Id, Is.EqualTo("throw-1"));
            Assert.That(syncFailure.Error.Code, Is.EqualTo(AgentStatusCode.Internal));
            Assert.That(syncFailure.Error.Message, Is.EqualTo("The dispatch handler failed: the window is busy"));

            AgentReply asyncFailure = await RoundTripAsync(client, server, "throw-2", "throws_after_await");
            Assert.That(asyncFailure.Ok, Is.False);
            Assert.That(asyncFailure.Id, Is.EqualTo("throw-2"));
            Assert.That(asyncFailure.Error.Code, Is.EqualTo(AgentStatusCode.Internal));
            Assert.That(asyncFailure.Error.Message, Is.EqualTo("The dispatch handler failed: bad scan number"));

            AgentReply healthy = await RoundTripAsync(client, server, "ok-1", "ping");
            Assert.That(healthy.Ok, Is.True);
            Assert.That(healthy.Id, Is.EqualTo("ok-1"));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task HandlerReplies_AreNormalizedBeforeTheyReachTheClient()
    {
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) => Task.FromResult(request.Method switch
            {
                // Success with neither an error object nor a result.
                "bare_success" => new AgentReply { Version = 77, Id = "handler-id", Ok = true },
                // Failure that forgot to say why.
                "bare_failure" => new AgentReply { Ok = false },
                // Failure with its own explanation and a partial result.
                "explained_failure" => new AgentReply
                {
                    Ok = false,
                    Error = AgentError.Create(AgentStatusCode.FilteredOut, "hidden by the q-value filter"),
                    Result = JsonSerializer.SerializeToElement(new { scan = 12 })
                },
                // Success that nevertheless carries a warning-style error object.
                _ => new AgentReply
                {
                    Ok = true,
                    Error = AgentError.Create(AgentStatusCode.Ambiguous, "kept as supplied")
                }
            }),
            CreateRegistry());

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);

            AgentReply bareSuccess = await RoundTripAsync(client, server, "r1", "bare_success");
            Assert.That(bareSuccess.Ok, Is.True);
            Assert.That(bareSuccess.Id, Is.EqualTo("r1"));
            Assert.That(bareSuccess.Version, Is.EqualTo(AgentProtocol.Version1));
            Assert.That(bareSuccess.Error.Code, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(bareSuccess.Error.Message, Is.Empty);
            Assert.That(bareSuccess.Result.ValueKind, Is.EqualTo(JsonValueKind.Null));

            AgentReply bareFailure = await RoundTripAsync(client, server, "r2", "bare_failure");
            Assert.That(bareFailure.Ok, Is.False);
            Assert.That(bareFailure.Id, Is.EqualTo("r2"));
            Assert.That(bareFailure.Error.Code, Is.EqualTo(AgentStatusCode.Internal));
            Assert.That(bareFailure.Error.Message, Is.EqualTo("The dispatch handler failed without an error."));
            Assert.That(bareFailure.Result.ValueKind, Is.EqualTo(JsonValueKind.Null));

            AgentReply explained = await RoundTripAsync(client, server, "r3", "explained_failure");
            Assert.That(explained.Ok, Is.False);
            Assert.That(explained.Error.Code, Is.EqualTo(AgentStatusCode.FilteredOut));
            Assert.That(explained.Error.Message, Is.EqualTo("hidden by the q-value filter"));
            Assert.That(explained.Result.GetProperty("scan").GetInt32(), Is.EqualTo(12));

            AgentReply warned = await RoundTripAsync(client, server, "r4", "success_with_error");
            Assert.That(warned.Ok, Is.True);
            Assert.That(warned.Error.Code, Is.EqualTo(AgentStatusCode.Ambiguous));
            Assert.That(warned.Error.Message, Is.EqualTo("kept as supplied"));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    [Test]
    public async Task OversizedReply_IsReplacedByAnInternalErrorThatFitsInAFrame()
    {
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) => Task.FromResult(request.Method == "huge"
                ? new AgentReply
                {
                    Ok = true,
                    Error = AgentError.Ok(),
                    Result = JsonSerializer.SerializeToElement(new { blob = new string('x', AgentProtocol.MaxFrameBytes) })
                }
                : CreateOkReply()),
            CreateRegistry());

        await server.StartAsync();

        try
        {
            using NamedPipeClientStream client = await ConnectAsync(server.PipeName);
            Assert.That((await HandshakeAsync(client, server.InstanceId)).Ok, Is.True);

            await WriteRequestAsync(client, CreateRequest("huge-1", server.InstanceId, "huge"));
            byte[] payload = await ReadFrameAsync(client);
            AgentReply reply = JsonSerializer.Deserialize<AgentReply>(payload);

            Assert.That(payload.Length, Is.LessThan(1024));
            Assert.That(reply.Ok, Is.False);
            Assert.That(reply.Id, Is.EqualTo("huge-1"));
            Assert.That(reply.Error.Code, Is.EqualTo(AgentStatusCode.Internal));
            Assert.That(reply.Error.Message, Is.EqualTo("The reply exceeds the maximum frame size."));
            Assert.That(reply.Result.ValueKind, Is.EqualTo(JsonValueKind.Null));

            AgentReply next = await RoundTripAsync(client, server, "small-1", "small");
            Assert.That(next.Ok, Is.True);
            Assert.That(next.Id, Is.EqualTo("small-1"));
        }
        finally
        {
            await server.DisposeAsync();
        }
    }

    #endregion

    #region Instance registry

    [Test]
    public void Registry_RegisterRejectsMissingOrIncompleteEntriesWithoutWritingAFile()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        DateTime start = GetCurrentProcessStartTimeUtc();
        string id = Guid.NewGuid().ToString("D");

        Assert.That(Assert.Throws<ArgumentNullException>(() => registry.Register(null)).ParamName, Is.EqualTo("entry"));

        ArgumentException noPipe = Assert.Throws<ArgumentException>(() => registry.Register(
            new MetaDrawInstanceEntry { InstanceId = id, PipeName = " ", ProcessId = 10, ProcessStartTimeUtc = start }));
        Assert.That(noPipe.Message, Does.Contain("A pipe name is required."));

        ArgumentException noProcess = Assert.Throws<ArgumentException>(() => registry.Register(
            new MetaDrawInstanceEntry { InstanceId = id, PipeName = "pipe", ProcessId = 0, ProcessStartTimeUtc = start }));
        Assert.That(noProcess.Message, Does.Contain("A process id is required."));

        ArgumentException noStart = Assert.Throws<ArgumentException>(() => registry.Register(
            new MetaDrawInstanceEntry { InstanceId = id, PipeName = "pipe", ProcessId = 10 }));
        Assert.That(noStart.Message, Does.Contain("A process start time is required."));

        ArgumentException noId = Assert.Throws<ArgumentException>(() => registry.Register(
            new MetaDrawInstanceEntry { InstanceId = null, PipeName = "pipe", ProcessId = 10, ProcessStartTimeUtc = start }));
        Assert.That(noId.Message, Does.Contain("The instance id must be a GUID."));

        Assert.That(Directory.GetFileSystemEntries(_registryDirectory), Is.Empty);
        Assert.That(registry.ReadAll(), Is.Empty);
    }

    [Test]
    public void Registry_CreatesItsDirectoryOnFirstRegisterAndWritesANormalizedEntry()
    {
        string nested = Path.Combine(_registryDirectory, "not", "yet", "created");
        MetaDrawInstanceRegistry registry = new MetaDrawInstanceRegistry(nested);
        Guid id = Guid.NewGuid();
        DateTime start = new DateTime(2025, 1, 2, 3, 4, 5, DateTimeKind.Utc);

        // Nothing exists yet: every read is empty rather than an error.
        Assert.That(registry.DirectoryPath, Is.EqualTo(Path.GetFullPath(nested)));
        Assert.That(registry.ReadAll(), Is.Empty);
        Assert.That(registry.PruneInvalidEntries(), Is.Zero);
        Assert.That(registry.TryRead(id.ToString("D"), out MetaDrawInstanceEntry missing), Is.False);
        Assert.That(missing, Is.Null);
        Assert.DoesNotThrow(() => registry.Unregister(id.ToString("D")));
        Assert.That(Directory.Exists(nested), Is.False, "Reading must not create the directory.");

        MetaDrawInstanceEntry entry = new MetaDrawInstanceEntry
        {
            InstanceId = id.ToString("N").ToUpperInvariant(),
            PipeName = "pipe-" + id.ToString("N"),
            ProcessId = 123,
            ProcessStartTimeUtc = start,
            Title = "Normalized"
        };
        registry.Register(entry);

        string expectedPath = Path.Combine(nested, id.ToString("D") + ".json");
        Assert.That(entry.InstanceId, Is.EqualTo(id.ToString("D")), "Register normalizes the caller's entry.");
        Assert.That(Directory.GetFiles(nested), Is.EqualTo(new[] { expectedPath }), "No temporary file is left behind.");

        using (JsonDocument document = JsonDocument.Parse(File.ReadAllText(expectedPath)))
        {
            JsonElement root = document.RootElement;
            Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(id.ToString("D")));
            Assert.That(root.GetProperty("pipeName").GetString(), Is.EqualTo("pipe-" + id.ToString("N")));
            Assert.That(root.GetProperty("processId").GetInt32(), Is.EqualTo(123));
            Assert.That(root.GetProperty("processStartTimeUtc").GetDateTime(), Is.EqualTo(start));
            Assert.That(root.GetProperty("protocolVersion").GetInt32(), Is.EqualTo(AgentProtocol.Version1));
            Assert.That(root.GetProperty("title").GetString(), Is.EqualTo("Normalized"));
        }

        // Any GUID spelling finds the same entry.
        Assert.That(registry.TryRead(id.ToString("B"), out MetaDrawInstanceEntry read), Is.True);
        Assert.That(read.InstanceId, Is.EqualTo(id.ToString("D")));
        Assert.That(read.PipeName, Is.EqualTo(entry.PipeName));
        Assert.That(read.ProcessId, Is.EqualTo(123));
        Assert.That(read.ProcessStartTimeUtc, Is.EqualTo(start));

        registry.Unregister(id.ToString("N"));
        Assert.That(Directory.GetFiles(nested), Is.Empty);
    }

    [Test]
    public void Registry_WhenTheEntryFileCannotBeReplaced_ThrowsAndRemovesItsTemporaryFile()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        string id = Guid.NewGuid().ToString("D");
        // A directory squatting on the entry's file name makes the final rename impossible.
        string blocker = Path.Combine(_registryDirectory, id + ".json");
        Directory.CreateDirectory(blocker);

        Exception exception = Assert.Catch(() => registry.Register(new MetaDrawInstanceEntry
        {
            InstanceId = id,
            PipeName = "pipe-blocked",
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = GetCurrentProcessStartTimeUtc()
        }));

        Assert.That(exception, Is.InstanceOf<IOException>().Or.InstanceOf<UnauthorizedAccessException>());
        Assert.That(Directory.GetFiles(_registryDirectory, "*", SearchOption.AllDirectories), Is.Empty,
            "The half-written temporary file must be cleaned up.");
        Assert.That(Directory.Exists(blocker), Is.True);
        Assert.That(registry.TryRead(id, out _), Is.False);
        Assert.That(registry.ReadAll(), Is.Empty);
    }

    [Test]
    public void Registry_IgnoresFilesThatAreNotTrustworthyEntries()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        DateTime start = GetCurrentProcessStartTimeUtc();

        MetaDrawInstanceEntry good = new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-good",
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = start
        };
        registry.Register(good);

        // 1. The file holds the JSON literal null.
        string nullId = Guid.NewGuid().ToString("D");
        File.WriteAllText(EntryPath(nullId), "null");

        // 2. The file holds an entry whose instance id is not a GUID.
        string badIdFile = Guid.NewGuid().ToString("D");
        File.WriteAllText(EntryPath(badIdFile), EntryJson("../../somewhere-else", "pipe-bad-id", start));

        // 3. The file holds a well-formed entry for a different instance than its name claims.
        string impostorFile = Guid.NewGuid().ToString("D");
        string impostorClaims = Guid.NewGuid().ToString("D");
        File.WriteAllText(EntryPath(impostorFile), EntryJson(impostorClaims, "pipe-impostor", start));

        // 4. The file has no instance id at all.
        string emptyObjectFile = Guid.NewGuid().ToString("D");
        File.WriteAllText(EntryPath(emptyObjectFile), "{}");

        Assert.That(registry.ReadAll().Select(entry => entry.InstanceId), Is.EqualTo(new[] { good.InstanceId }));

        foreach (string untrusted in new[] { nullId, badIdFile, impostorFile, emptyObjectFile })
        {
            Assert.That(registry.TryRead(untrusted, out MetaDrawInstanceEntry entry), Is.False, untrusted);
            Assert.That(entry, Is.Null);
        }

        Assert.That(registry.TryRead(impostorClaims, out _), Is.False, "The claimed id has no file of its own.");
        Assert.That(registry.PruneInvalidEntries(), Is.Zero, "Only readable entries are candidates for pruning.");
        Assert.That(registry.TryRead(good.InstanceId, out MetaDrawInstanceEntry stillThere), Is.True);
        Assert.That(stillThere.PipeName, Is.EqualTo("pipe-good"));
    }

    [Test]
    public void Registry_SkipsAnEntryFileThatIsLockedByAnotherWriter()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawInstanceEntry entry = new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-locked",
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = GetCurrentProcessStartTimeUtc()
        };
        registry.Register(entry);

        using (new FileStream(EntryPath(entry.InstanceId), FileMode.Open, FileAccess.ReadWrite, FileShare.None))
        {
            Assert.That(registry.TryRead(entry.InstanceId, out MetaDrawInstanceEntry locked), Is.False);
            Assert.That(locked, Is.Null);
            Assert.That(registry.ReadAll(), Is.Empty);
        }

        Assert.That(registry.TryRead(entry.InstanceId, out MetaDrawInstanceEntry unlocked), Is.True);
        Assert.That(unlocked.PipeName, Is.EqualTo("pipe-locked"));
    }

    [Test]
    public void Registry_SkipsAnEntryFileTheCurrentUserMayNotRead()
    {
        if (!OperatingSystem.IsWindows())
            Assert.Ignore("File ACLs are Windows-specific.");

        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawInstanceEntry entry = new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-denied",
            ProcessId = Environment.ProcessId,
            ProcessStartTimeUtc = GetCurrentProcessStartTimeUtc()
        };
        registry.Register(entry);

        FileInfo file = new FileInfo(EntryPath(entry.InstanceId));
        using WindowsIdentity identity = WindowsIdentity.GetCurrent();
        FileSystemAccessRule denyRead = new FileSystemAccessRule(
            identity.User!,
            FileSystemRights.ReadData,
            AccessControlType.Deny);
        FileSecurity security = file.GetAccessControl();
        security.AddAccessRule(denyRead);
        file.SetAccessControl(security);

        try
        {
            Assert.That(registry.TryRead(entry.InstanceId, out MetaDrawInstanceEntry denied), Is.False);
            Assert.That(denied, Is.Null);
            Assert.That(registry.ReadAll(), Is.Empty);
        }
        finally
        {
            security.RemoveAccessRule(denyRead);
            file.SetAccessControl(security);
        }

        Assert.That(registry.TryRead(entry.InstanceId, out MetaDrawInstanceEntry readable), Is.True);
        Assert.That(readable.PipeName, Is.EqualTo("pipe-denied"));
    }

    [Test]
    public void Registry_ProcessIdentityRequiresAPositiveProcessIdAndAStartTime()
    {
        MetaDrawInstanceRegistry registry = CreateRegistry();
        DateTime start = GetCurrentProcessStartTimeUtc();

        MetaDrawInstanceEntry Entry(int processId, DateTime processStart) => new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-identity",
            ProcessId = processId,
            ProcessStartTimeUtc = processStart
        };

        Assert.That(registry.ValidateProcessIdentity(Entry(Environment.ProcessId, start)), Is.True);
        Assert.That(registry.ValidateProcessIdentity(Entry(Environment.ProcessId, start.ToLocalTime())), Is.True,
            "A local-kind start time is compared in UTC.");
        Assert.That(registry.ValidateProcessIdentity(Entry(0, start)), Is.False);
        Assert.That(registry.ValidateProcessIdentity(Entry(-1, start)), Is.False);
        Assert.That(registry.ValidateProcessIdentity(Entry(Environment.ProcessId, default)), Is.False);
        Assert.That(registry.ValidateProcessIdentity(Entry(Environment.ProcessId, start.AddSeconds(30))), Is.False);
    }

    [Test]
    public void Registry_DoesNotTrustAnEntryThatPointsAtTheSystemProcess()
    {
        if (!OperatingSystem.IsWindows())
            Assert.Ignore("Process id 4 is the System process only on Windows.");

        // Process id 4 always exists on Windows. Either its start time cannot be read by this user
        // or it is not this test process's start time; both must be treated as "not that window".
        MetaDrawInstanceRegistry registry = CreateRegistry();
        MetaDrawInstanceEntry entry = new MetaDrawInstanceEntry
        {
            InstanceId = Guid.NewGuid().ToString("D"),
            PipeName = "pipe-system",
            ProcessId = 4,
            ProcessStartTimeUtc = GetCurrentProcessStartTimeUtc()
        };

        Assert.That(registry.ValidateProcessIdentity(entry), Is.False);

        registry.Register(entry);
        Assert.That(registry.PruneInvalidEntries(), Is.EqualTo(1));
        Assert.That(Directory.GetFiles(_registryDirectory), Is.Empty);
    }

    #endregion

    #region Helpers

    private MetaDrawInstanceRegistry CreateRegistry() => new MetaDrawInstanceRegistry(_registryDirectory);

    private string EntryPath(string instanceId) => Path.Combine(_registryDirectory, instanceId + ".json");

    private static string EntryJson(string instanceId, string pipeName, DateTime processStartTimeUtc)
    {
        return JsonSerializer.Serialize(new
        {
            instanceId,
            pipeName,
            processId = Environment.ProcessId,
            processStartTimeUtc,
            protocolVersion = AgentProtocol.Version1
        });
    }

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

    private static AgentRequest CreateRequest(string id, string instanceId, string method)
    {
        return new AgentRequest
        {
            Version = AgentProtocol.Version1,
            Id = id,
            InstanceId = instanceId,
            Method = method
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

    /// <summary>Asserts that nothing is listening on the pipe name any more.</summary>
    private static void AssertNoListener(string pipeName)
    {
        using NamedPipeClientStream client = new NamedPipeClientStream(
            ".",
            pipeName,
            PipeDirection.InOut,
            PipeOptions.Asynchronous);
        Assert.Throws<TimeoutException>(() => client.Connect(200));
    }

    private static async Task<AgentReply> HandshakeAsync(Stream client, string instanceId, string requestId = "handshake-1")
    {
        await WriteRequestAsync(client, CreateRequest(requestId, instanceId, MetaDrawPipeServer.HandshakeMethod));
        return await ReadReplyAsync(client);
    }

    private static async Task<AgentReply> RoundTripAsync(Stream client, MetaDrawPipeServer server, string id, string method)
    {
        await WriteRequestAsync(client, CreateRequest(id, server.InstanceId, method));
        return await ReadReplyAsync(client);
    }

    private static Task WriteRequestAsync(Stream client, AgentRequest request)
    {
        return WriteFrameAsync(client, JsonSerializer.SerializeToUtf8Bytes(request));
    }

    private static byte[] Frame(byte[] payload)
    {
        byte[] frame = new byte[4 + payload.Length];
        BinaryPrimitives.WriteInt32LittleEndian(frame, payload.Length);
        payload.CopyTo(frame, 4);
        return frame;
    }

    private static async Task WriteFrameAsync(Stream client, byte[] payload)
    {
        await client.WriteAsync(Frame(payload));
        await client.FlushAsync();
    }

    private static async Task<AgentReply> ReadReplyAsync(Stream client)
    {
        return JsonSerializer.Deserialize<AgentReply>(await ReadFrameAsync(client));
    }

    private static async Task<byte[]> ReadFrameAsync(Stream client)
    {
        using CancellationTokenSource timeout = new CancellationTokenSource(TimeSpan.FromSeconds(10));
        byte[] header = new byte[4];
        await client.ReadExactlyAsync(header, timeout.Token);

        int length = BinaryPrimitives.ReadInt32LittleEndian(header);
        Assert.That(length, Is.GreaterThan(0));
        Assert.That(length, Is.LessThanOrEqualTo(AgentProtocol.MaxFrameBytes));

        byte[] payload = new byte[length];
        await client.ReadExactlyAsync(payload, timeout.Token);
        return payload;
    }

    /// <summary>True when the server has closed its end without sending anything further.</summary>
    private static async Task<bool> SessionEndedAsync(Stream client)
    {
        using CancellationTokenSource timeout = new CancellationTokenSource(TimeSpan.FromSeconds(10));
        byte[] buffer = new byte[1];
        try
        {
            return await client.ReadAsync(buffer, timeout.Token) == 0;
        }
        catch (IOException)
        {
            return true;
        }
    }

    private static async Task WaitUntilAsync(Func<bool> condition, string description)
    {
        Stopwatch stopwatch = Stopwatch.StartNew();
        while (!condition())
        {
            if (stopwatch.Elapsed > TimeSpan.FromSeconds(10))
                Assert.Fail($"Timed out waiting for {description}.");
            await Task.Delay(10);
        }
    }

    /// <summary>
    /// Creates real current-user pipes through the production factory, remembers them so a test
    /// can see when the server closes one, and lets a test fail or observe individual creations.
    /// </summary>
    private sealed class HookedPipeFactory : INamedPipeServerFactory
    {
        private readonly CurrentUserNamedPipeServerFactory _inner = new CurrentUserNamedPipeServerFactory();
        private readonly object _sync = new object();
        private readonly List<NamedPipeServerStream> _pipes = new List<NamedPipeServerStream>();
        private readonly List<SafePipeHandle> _handles = new List<SafePipeHandle>();
        private int _createCalls;

        /// <summary>Invoked with the zero-based call number before the pipe is created; may throw.</summary>
        public Action<int> BeforeCreate { get; set; }

        /// <summary>Replaces the production factory for tests that need an unusual transport.</summary>
        public Func<string, int, NamedPipeServerStream> CreatePipe { get; set; }

        public int CreateCalls => Volatile.Read(ref _createCalls);

        public int CreatedCount
        {
            get
            {
                lock (_sync)
                    return _pipes.Count;
            }
        }

        public NamedPipeServerStream Create(string pipeName, int maxServerInstances)
        {
            int call = Interlocked.Increment(ref _createCalls) - 1;
            BeforeCreate?.Invoke(call);

            NamedPipeServerStream pipe = CreatePipe != null
                ? CreatePipe(pipeName, maxServerInstances)
                : _inner.Create(pipeName, maxServerInstances);
            lock (_sync)
            {
                _pipes.Add(pipe);
                _handles.Add(pipe.SafePipeHandle);
            }

            return pipe;
        }

        public NamedPipeServerStream Pipe(int index)
        {
            lock (_sync)
                return _pipes[index];
        }

        /// <summary>True once the server end of the index-th created pipe has been closed.</summary>
        public bool IsClosed(int index)
        {
            lock (_sync)
                return index < _handles.Count && _handles[index].IsClosed;
        }
    }

    private sealed class FakeRegistry : IMetaDrawInstanceRegistry
    {
        public string DirectoryPath => "in-memory";

        public Exception RegisterFailure { get; set; }

        public Exception UnregisterFailure { get; set; }

        public int RegisterCalls { get; private set; }

        public List<MetaDrawInstanceEntry> Registered { get; } = new List<MetaDrawInstanceEntry>();

        public List<string> Unregistered { get; } = new List<string>();

        public void Register(MetaDrawInstanceEntry entry)
        {
            RegisterCalls++;
            if (RegisterFailure != null)
                throw RegisterFailure;
            Registered.Add(entry);
        }

        public void Unregister(string instanceId)
        {
            Unregistered.Add(instanceId);
            if (UnregisterFailure != null)
                throw UnregisterFailure;
            Registered.RemoveAll(entry => entry.InstanceId == instanceId);
        }

        public MetaDrawInstanceEntry[] ReadAll() => Registered.ToArray();

        public bool TryRead(string instanceId, out MetaDrawInstanceEntry entry)
        {
            entry = Registered.FirstOrDefault(candidate => candidate.InstanceId == instanceId);
            return entry != null;
        }

        public bool ValidateProcessIdentity(MetaDrawInstanceEntry entry) => true;

        public int PruneInvalidEntries() => 0;
    }

    #endregion
}
