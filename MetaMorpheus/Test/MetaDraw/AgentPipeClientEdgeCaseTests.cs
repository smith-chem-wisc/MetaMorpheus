using System;
using System.Buffers.Binary;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Security.AccessControl;
using System.Security.Principal;
using System.Text;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using MetaDrawAgentMcp;
using NUnit.Framework;

namespace Test.MetaDraw;

/// <summary>
/// Error paths and input validation of <see cref="MetaDrawPipeClient"/>. The pipe is replaced by an
/// in-memory scripted stream so no MetaDraw window, named pipe server or real registry is involved.
/// </summary>
[TestFixture]
public class AgentPipeClientEdgeCaseTests
{
    private const string InstanceId = "instance-a";
    private const string PipeName = "pipe-instance-a";
    private const int RegistryProcessId = 1234;
    private const string StartTimeText = "2026-01-01T00:00:00Z";
    private static readonly DateTime StartTimeUtc = new(2026, 1, 1, 0, 0, 0, DateTimeKind.Utc);
    private static readonly byte[] Hang = new byte[0];

    private string _root;
    private string _registryDirectory;

    [SetUp]
    public void SetUp()
    {
        _root = Path.Combine(Path.GetTempPath(), "metadraw-agent-edge-" + Guid.NewGuid().ToString("N"));
        _registryDirectory = Path.Combine(_root, "instances");
        Directory.CreateDirectory(_registryDirectory);
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_root))
            Directory.Delete(_root, true);
    }

    #region Frames

    [Test]
    public void FrameWrite_NullStreamThrowsArgumentNull()
    {
        var exception = Assert.ThrowsAsync<ArgumentNullException>(async () =>
            await AgentPipeFrame.WriteAsync(null, new byte[] { 1 }, CancellationToken.None));

        Assert.That(exception.ParamName, Is.EqualTo("stream"));
    }

    [Test]
    public void FrameRead_NullStreamThrowsArgumentNull()
    {
        var exception = Assert.ThrowsAsync<ArgumentNullException>(async () =>
            await AgentPipeFrame.ReadAsync(null, CancellationToken.None));

        Assert.That(exception.ParamName, Is.EqualTo("stream"));
    }

    [Test]
    public void FrameRead_EndpointClosedBeforeHeaderIsReportedAsStaleInstance()
    {
        using var closed = new MemoryStream(Array.Empty<byte>());

        var exception = Assert.ThrowsAsync<AgentPipeProtocolException>(async () =>
            await AgentPipeFrame.ReadAsync(closed, CancellationToken.None));

        Assert.That(exception.ErrorCode, Is.EqualTo(AgentPipeErrorCode.StaleInstance));
        Assert.That(exception.Message, Is.EqualTo("Endpoint closed before sending a reply frame."));
    }

    [Test]
    public async Task Frame_WriteThenReadRoundTripsThePayloadBehindALittleEndianLength()
    {
        byte[] payload = Encoding.UTF8.GetBytes("{\"a\":1}");
        using var stream = new MemoryStream();

        await AgentPipeFrame.WriteAsync(stream, payload, CancellationToken.None);

        byte[] written = stream.ToArray();
        Assert.That(BinaryPrimitives.ReadInt32LittleEndian(written.AsSpan(0, 4)), Is.EqualTo(payload.Length));
        Assert.That(written.Length, Is.EqualTo(payload.Length + 4));

        stream.Position = 0;
        Assert.That(await AgentPipeFrame.ReadAsync(stream, CancellationToken.None), Is.EqualTo(payload));
    }

    #endregion

    #region Process identity

    [TestCase(0)]
    [TestCase(-7)]
    public void DefaultProcessMatches_RejectsNonPositiveProcessIds(int processId)
    {
        Assert.That(MetaDrawPipeClientOptions.DefaultProcessMatches(processId, DateTime.UtcNow), Is.False);
    }

    [Test]
    public void DefaultProcessMatches_ComparesTheRecordedStartTimeOfALiveProcess()
    {
        using Process current = Process.GetCurrentProcess();
        DateTime startTimeUtc = current.StartTime.ToUniversalTime();

        Assert.That(MetaDrawPipeClientOptions.DefaultProcessMatches(current.Id, startTimeUtc), Is.True);
        Assert.That(MetaDrawPipeClientOptions.DefaultProcessMatches(current.Id, startTimeUtc.AddSeconds(1)), Is.True,
            "a one second difference is inside the tolerance");
        Assert.That(MetaDrawPipeClientOptions.DefaultProcessMatches(current.Id, startTimeUtc.AddMinutes(10)), Is.False,
            "a recycled process id must not match");
        Assert.That(MetaDrawPipeClientOptions.DefaultProcessMatches(current.Id, default), Is.False,
            "a missing start time can never match");
    }

    [Test]
    public void DefaultProcessMatches_ProcessIdThatIsNotRunningIsNotAMatch()
    {
        int processId = 0x7FFFFFF0;
        while (Process.GetProcesses().Any(process => process.Id == processId))
            processId -= 4;

        Assert.That(MetaDrawPipeClientOptions.DefaultProcessMatches(processId, DateTime.UtcNow), Is.False);
    }

    [Test]
    public void DefaultProcessMatches_ProcessWhoseStartTimeIsUnreadableOrDifferentIsNotAMatch()
    {
        // Process id 4 is the Windows "System" process. An unprivileged caller is denied access to
        // its start time; a privileged one reads the boot time, which is not the recorded time either.
        const int systemProcessId = 4;

        Assert.That(
            MetaDrawPipeClientOptions.DefaultProcessMatches(systemProcessId, new DateTime(2001, 1, 1, 0, 0, 0, DateTimeKind.Utc)),
            Is.False);
    }

    #endregion

    #region Construction and the named pipe connector

    [Test]
    public void Constructor_RejectsNullOptionsAndNullConnector()
    {
        var noOptions = Assert.Throws<ArgumentNullException>(() => new MetaDrawPipeClient((MetaDrawPipeClientOptions)null));
        Assert.That(noOptions.ParamName, Is.EqualTo("options"));

        var noConnector = Assert.Throws<ArgumentNullException>(() =>
            new MetaDrawPipeClient(new MetaDrawPipeClientOptions { RegistryDirectory = _registryDirectory }, null));
        Assert.That(noConnector.ParamName, Is.EqualTo("connector"));
    }

    [Test]
    public void Constructor_RestoresTheDefaultProcessCheckWhenItWasClearedToNull()
    {
        var options = new MetaDrawPipeClientOptions { RegistryDirectory = _registryDirectory, ProcessMatches = null };

        _ = new MetaDrawPipeClient(options, FakeConnector.Throwing(new IOException("unused")));

        Assert.That(options.ProcessMatches,
            Is.EqualTo((Func<int, DateTime, bool>)MetaDrawPipeClientOptions.DefaultProcessMatches));
    }

    [Test]
    public async Task DefaultConstructor_ValidatesInputBeforeItLooksAtTheRegistry()
    {
        // Only requests that are rejected before the registry lookup are sent here, so the real
        // per-user registry directory the default constructor points at is never read.
        var client = new MetaDrawPipeClient();

        AgentPipeReply badInstance = await client.SendAsync("..\\other-user", "get_state", default);
        AgentPipeReply badMethod = await client.SendAsync(InstanceId, " ", default);

        AssertError(badInstance, AgentPipeErrorCode.InvalidInput, "A valid instance id is required.");
        AssertError(badMethod, AgentPipeErrorCode.InvalidInput, "A method name is required.");
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("   ")]
    public void NamedPipeConnector_RequiresAPipeName(string pipeName)
    {
        var exception = Assert.ThrowsAsync<ArgumentException>(async () =>
            await new NamedPipeAgentPipeConnector().ConnectAsync(pipeName, TimeSpan.FromMilliseconds(50), CancellationToken.None));

        Assert.That(exception.ParamName, Is.EqualTo("pipeName"));
        Assert.That(exception.Message, Does.StartWith("Pipe name is required."));
    }

    [Test]
    public void NamedPipeConnector_TimesOutOnAPipeNobodyServes()
    {
        string pipeName = "metadraw-agent-edge-" + Guid.NewGuid().ToString("N");

        var exception = Assert.ThrowsAsync<TimeoutException>(async () =>
            await new NamedPipeAgentPipeConnector().ConnectAsync(pipeName, TimeSpan.FromMilliseconds(100), CancellationToken.None));

        Assert.That(exception.Message, Is.EqualTo($"Timed out connecting to AgentDraw pipe '{pipeName}'."));
    }

    [Test]
    public void NamedPipeConnector_CallerCancellationIsNotReportedAsATimeout()
    {
        string pipeName = "metadraw-agent-edge-" + Guid.NewGuid().ToString("N");
        using var cancellation = new CancellationTokenSource();
        cancellation.Cancel();

        Assert.CatchAsync<OperationCanceledException>(async () =>
            await new NamedPipeAgentPipeConnector().ConnectAsync(pipeName, TimeSpan.FromSeconds(5), cancellation.Token));
    }

    #endregion

    #region SendAsync input validation

    [TestCase(null)]
    [TestCase("")]
    [TestCase("   ")]
    [TestCase(".")]
    [TestCase("..")]
    [TestCase("..\\instance-a")]
    [TestCase("instance/a")]
    [TestCase("instance a")]
    [TestCase("instance:a")]
    public async Task SendAsync_UnsafeInstanceIdIsRejectedWithoutTouchingRegistryOrPipe(string instanceId)
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Returning(Endpoint());

        AgentPipeReply reply = await CreateClient(connector).SendAsync(instanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.InvalidInput, "A valid instance id is required.");
        Assert.That(reply.Id, Is.Empty);
        Assert.That(connector.PipeNames, Is.Empty);
    }

    [Test]
    public async Task SendAsync_InstanceIdLongerThan128CharactersIsRejected()
    {
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector);

        AgentPipeReply tooLong = await client.SendAsync(new string('a', 129), "get_state", default);
        AgentPipeReply longest = await client.SendAsync(new string('a', 128), "get_state", default);

        AssertError(tooLong, AgentPipeErrorCode.InvalidInput, "A valid instance id is required.");
        AssertError(longest, AgentPipeErrorCode.StaleInstance,
            $"No live MetaDraw instance with id '{new string('a', 128)}' is registered.");
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("  ")]
    public async Task SendAsync_BlankMethodIsRejectedWithoutConnecting(string method)
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Returning(Endpoint());

        AgentPipeReply reply = await CreateClient(connector).SendAsync(InstanceId, method, default);

        AssertError(reply, AgentPipeErrorCode.InvalidInput, "A method name is required.");
        Assert.That(connector.PipeNames, Is.Empty);
    }

    [Test]
    public async Task SendAsync_AcceptsLettersDigitsDashUnderscoreAndDotInInstanceIds()
    {
        const string instanceId = "Inst-1_a.b";
        WriteEntry(instanceId);
        ScriptedStream stream = Endpoint(request => Reply(request, new { echoed = request.InstanceId }));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(instanceId, "get_state", default);

        Assert.That(reply.Ok, Is.True, reply.Error?.Message);
        Assert.That(reply.Result.GetProperty("echoed").GetString(), Is.EqualTo(instanceId));
    }

    #endregion

    #region Registry lookup

    [Test]
    public async Task MissingRegistryDirectory_MeansNoInstancesAndAStaleInstanceReply()
    {
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector,
            options => options.RegistryDirectory = Path.Combine(_root, "never-created"));

        IReadOnlyList<AgentInstanceEndpoint> instances = await client.ListInstancesAsync();
        AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default);

        Assert.That(instances, Is.Empty);
        AssertError(reply, AgentPipeErrorCode.StaleInstance, $"No live MetaDraw instance with id '{InstanceId}' is registered.");
        Assert.That(reply.Id, Is.Not.Empty);
        Assert.That(connector.PipeNames, Is.Empty);
    }

    [TestCaseSource(nameof(RejectedRegistryEntries))]
    public async Task RegistryEntryThatFailsValidation_IsNeitherListedNorContacted(string registryJson)
    {
        WriteRegistryFile(InstanceId, registryJson);
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector);

        IReadOnlyList<AgentInstanceEndpoint> instances = await client.ListInstancesAsync();
        AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default);

        Assert.That(instances, Is.Empty);
        AssertError(reply, AgentPipeErrorCode.StaleInstance, $"No live MetaDraw instance with id '{InstanceId}' is registered.");
        Assert.That(connector.PipeNames, Is.Empty);
    }

    private static IEnumerable<TestCaseData> RejectedRegistryEntries()
    {
        static TestCaseData Case(string name, string json) => new TestCaseData(json).SetArgDisplayNames(name);
        static TestCaseData Mutated(string name, Action<Dictionary<string, object>> mutate) => Case(name, EntryJson(mutate));

        yield return Case("root is an array", "[1,2,3]");
        yield return Case("root is a string", "\"instance-a\"");
        yield return Case("not json", "{ this is not json");
        yield return Mutated("instance id missing", entry => entry.Remove("instanceId"));
        yield return Mutated("instance id is a number", entry => entry["instanceId"] = 7);
        yield return Mutated("instance id has a space", entry => entry["instanceId"] = "instance a");
        yield return Mutated("instance id is a parent path", entry => entry["instanceId"] = "..");
        yield return Mutated("instance id differs from file name", entry => entry["instanceId"] = "instance-b");
        yield return Mutated("pipe name missing", entry => entry.Remove("pipeName"));
        yield return Mutated("pipe name blank", entry => entry["pipeName"] = "   ");
        yield return Mutated("process id missing", entry => entry.Remove("processId"));
        yield return Mutated("process id zero", entry => entry["processId"] = 0);
        yield return Mutated("process id negative", entry => entry["processId"] = -3);
        yield return Mutated("process id fractional", entry => entry["processId"] = 1.5);
        yield return Mutated("process id beyond int32", entry => entry["processId"] = 99999999999L);
        yield return Mutated("process id is text", entry => entry["processId"] = "abc");
        yield return Mutated("process id is a boolean", entry => entry["processId"] = true);
        yield return Mutated("start time missing", entry => entry.Remove("processStartTimeUtc"));
        yield return Mutated("start time is not a date", entry => entry["processStartTimeUtc"] = "yesterday");
        yield return Mutated("start time is a number", entry => entry["processStartTimeUtc"] = 5);
        yield return Mutated("protocol version 2", entry => entry["protocolVersion"] = 2);
        yield return Mutated("legacy version 2", entry =>
        {
            entry.Remove("protocolVersion");
            entry["version"] = 2;
        });
    }

    [Test]
    public async Task RegistryEntry_LegacyPropertyNamesAndTextNumbersAreAccepted()
    {
        string registryPath = WriteRegistryFile(InstanceId, JsonSerializer.Serialize(new Dictionary<string, object>
        {
            ["instanceId"] = InstanceId,
            ["pipe"] = "legacy-pipe",
            ["pid"] = "1234",
            ["processStartTime"] = StartTimeText,
            ["version"] = 1,
            ["title"] = "MetaDraw: legacy"
        }));
        var connector = FakeConnector.Returning(Endpoint());

        IReadOnlyList<AgentInstanceEndpoint> instances = await CreateClient(connector).ListInstancesAsync();

        Assert.That(instances, Has.Count.EqualTo(1));
        Assert.That(instances[0].InstanceId, Is.EqualTo(InstanceId));
        Assert.That(instances[0].PipeName, Is.EqualTo("legacy-pipe"));
        Assert.That(instances[0].ProcessId, Is.EqualTo(RegistryProcessId));
        Assert.That(instances[0].ProcessStartTimeUtc.ToUniversalTime(), Is.EqualTo(StartTimeUtc));
        Assert.That(instances[0].ProtocolVersion, Is.EqualTo(AgentPipeProtocol.Version1));
        Assert.That(instances[0].Title, Is.EqualTo("MetaDraw: legacy"));
        Assert.That(instances[0].RegistryFilePath, Is.EqualTo(registryPath));
        Assert.That(connector.PipeNames, Is.EqualTo(new[] { "legacy-pipe" }));
    }

    [Test]
    public async Task RegistryEntry_WithoutAnyProtocolVersionIsTreatedAsVersion1()
    {
        WriteRegistryFile(InstanceId, EntryJson(entry => entry.Remove("protocolVersion")));

        IReadOnlyList<AgentInstanceEndpoint> instances = await CreateClient(FakeConnector.Returning(Endpoint())).ListInstancesAsync();

        Assert.That(instances, Has.Count.EqualTo(1));
        Assert.That(instances[0].ProtocolVersion, Is.EqualTo(AgentPipeProtocol.Version1));
        Assert.That(instances[0].Title, Is.Null);
    }

    [Test]
    public async Task RegistryEntry_ForAProcessThatNoLongerMatchesIsStale()
    {
        WriteEntry(InstanceId);
        var checkedProcesses = new List<(int ProcessId, DateTime StartTimeUtc)>();
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector, options => options.ProcessMatches = (processId, startTime) =>
        {
            checkedProcesses.Add((processId, startTime.ToUniversalTime()));
            return false;
        });

        AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.StaleInstance, $"No live MetaDraw instance with id '{InstanceId}' is registered.");
        Assert.That(checkedProcesses, Is.EqualTo(new[] { (RegistryProcessId, StartTimeUtc) }));
        Assert.That(connector.PipeNames, Is.Empty);
    }

    [Test]
    public async Task RegistryEntry_LockedByAnotherWriterIsSkipped()
    {
        string registryPath = WriteEntry(InstanceId);
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector);

        using (new FileStream(registryPath, FileMode.Open, FileAccess.ReadWrite, FileShare.None))
        {
            IReadOnlyList<AgentInstanceEndpoint> instances = await client.ListInstancesAsync();
            AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default);

            Assert.That(instances, Is.Empty);
            AssertError(reply, AgentPipeErrorCode.StaleInstance, $"No live MetaDraw instance with id '{InstanceId}' is registered.");
            Assert.That(connector.PipeNames, Is.Empty);
        }

        Assert.That(await client.ListInstancesAsync(), Has.Count.EqualTo(1), "the entry is usable again once the lock is released");
    }

    [Test]
    public async Task RegistryEntry_ThatMayNotBeReadIsSkipped()
    {
        string registryPath = WriteEntry(InstanceId);
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector);

        using (DenyReadData(new FileInfo(registryPath)))
        {
            if (!Throws<UnauthorizedAccessException>(() => File.ReadAllText(registryPath)))
                Assert.Ignore("This file system does not enforce the deny rule the test relies on.");

            IReadOnlyList<AgentInstanceEndpoint> instances = await client.ListInstancesAsync();
            AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default);

            Assert.That(instances, Is.Empty);
            AssertError(reply, AgentPipeErrorCode.StaleInstance, $"No live MetaDraw instance with id '{InstanceId}' is registered.");
            Assert.That(connector.PipeNames, Is.Empty);
        }
    }

    [TestCase("title")]
    [TestCase("instanceId")]
    [TestCase("pipeName")]
    [TestCase("processId")]
    [TestCase("processStartTimeUtc")]
    public async Task RegistryEntry_WithALoneSurrogateEscapeIsSkippedAndTheOtherWindowsAreStillListed(string property)
    {
        // "\uD800" is valid JSON text, so the file parses, but the string cannot be decoded.
        const string placeholder = "@@lone-surrogate@@";
        WriteRegistryFile("instance-a", EntryJson(entry => entry[property] = placeholder)
            .Replace(placeholder, "\\uD800", StringComparison.Ordinal));
        WriteEntry("instance-b");
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector);

        IReadOnlyList<AgentInstanceEndpoint> instances = await client.ListInstancesAsync();
        AgentPipeReply reply = await client.SendAsync("instance-a", "get_state", default);

        Assert.That(instances.Select(instance => instance.InstanceId), Is.EqualTo(new[] { "instance-b" }));
        AssertError(reply, AgentPipeErrorCode.StaleInstance, "No live MetaDraw instance with id 'instance-a' is registered.");
        Assert.That(connector.PipeNames, Is.EqualTo(new[] { "pipe-instance-b" }), "the undecodable entry is never contacted");
    }

    [Test]
    public async Task RegistryDirectory_ThatMayNotBeListedYieldsNoInstances()
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Returning(Endpoint());
        MetaDrawPipeClient client = CreateClient(connector);

        using (DenyReadData(new DirectoryInfo(_registryDirectory)))
        {
            if (!Throws<UnauthorizedAccessException>(() => Directory.GetFiles(_registryDirectory)))
                Assert.Ignore("This file system does not enforce the deny rule the test relies on.");

            Assert.That(await client.ListInstancesAsync(), Is.Empty);
            Assert.That(connector.PipeNames, Is.Empty);
        }
    }

    [Test]
    public async Task SendAsync_NormalizesGuidInstanceIdsToTheRegistryFileNameForm()
    {
        Guid guid = Guid.NewGuid();
        string canonical = guid.ToString("D");
        WriteEntry(canonical);
        ScriptedStream stream = Endpoint();

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream))
            .SendAsync(guid.ToString("N").ToUpperInvariant(), "get_state", default);

        Assert.That(reply.Ok, Is.True, reply.Error?.Message);
        Assert.That(stream.Requests.Select(request => request.InstanceId), Is.All.EqualTo(canonical));
    }

    #endregion

    #region ListInstancesAsync failures

    [TestCaseSource(nameof(ExpectedTransportFailures))]
    public async Task ListInstances_TreatsAnUnreachableEntryAsADiscoveryMissAndKeepsGoing(Exception failure)
    {
        WriteEntry("instance-a", "pipe-broken");
        WriteEntry("instance-b", "pipe-live");
        ScriptedStream live = Endpoint();
        var connector = new FakeConnector((pipeName, _, _) =>
            pipeName == "pipe-broken" ? throw failure : Task.FromResult<Stream>(live));

        IReadOnlyList<AgentInstanceEndpoint> instances = await CreateClient(connector).ListInstancesAsync();

        Assert.That(instances.Select(instance => instance.InstanceId), Is.EqualTo(new[] { "instance-b" }));
        Assert.That(connector.PipeNames, Is.EqualTo(new[] { "pipe-broken", "pipe-live" }));
        Assert.That(live.Disposed, Is.True);
    }

    private static IEnumerable<TestCaseData> ExpectedTransportFailures()
    {
        static TestCaseData Case(Exception exception) => new TestCaseData(exception).SetArgDisplayNames(exception.GetType().Name);

        yield return Case(new TimeoutException("connect timed out"));
        yield return Case(new IOException("pipe is broken"));
        yield return Case(new UnauthorizedAccessException("pipe access denied"));
        yield return Case(new NotSupportedException("pipe not supported"));
        yield return Case(new Win32Exception(5));
        yield return Case(new ObjectDisposedException("pipe"));
        yield return Case(new ArgumentException("bad pipe name"));
        yield return Case(new AgentPipeProtocolException(AgentPipeErrorCode.Internal, "protocol violation"));
        yield return Case(new JsonException("bad json"));
    }

    [Test]
    public void ListInstances_DoesNotSwallowUnexpectedFailures()
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Throwing(new InvalidOperationException("a bug, not a transport failure"));

        var exception = Assert.ThrowsAsync<InvalidOperationException>(async () =>
            await CreateClient(connector).ListInstancesAsync());

        Assert.That(exception.Message, Is.EqualTo("a bug, not a transport failure"));
    }

    [Test]
    public async Task ListInstances_SkipsAnEndpointThatClosesDuringTheHandshake()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(onHandshake: _ => null);

        IReadOnlyList<AgentInstanceEndpoint> instances = await CreateClient(FakeConnector.Returning(stream)).ListInstancesAsync();

        Assert.That(instances, Is.Empty);
        Assert.That(stream.Requests.Select(request => request.Method), Is.EqualTo(new[] { AgentPipeProtocol.HandshakeMethod }));
        Assert.That(stream.Disposed, Is.True);
    }

    [Test]
    public void ListInstances_CancellationWhileConnectingPropagates()
    {
        WriteEntry(InstanceId);
        using var cancellation = new CancellationTokenSource();
        var connector = new FakeConnector((_, _, token) =>
        {
            cancellation.Cancel();
            token.ThrowIfCancellationRequested();
            return Task.FromResult<Stream>(Endpoint());
        });

        Assert.CatchAsync<OperationCanceledException>(async () =>
            await CreateClient(connector).ListInstancesAsync(cancellation.Token));
        Assert.That(connector.PipeNames, Is.EqualTo(new[] { PipeName }));
    }

    [Test]
    public void ListInstances_AlreadyCancelledTokenStopsBeforeConnecting()
    {
        WriteEntry(InstanceId);
        using var cancellation = new CancellationTokenSource();
        cancellation.Cancel();
        var connector = FakeConnector.Returning(Endpoint());

        Assert.CatchAsync<OperationCanceledException>(async () =>
            await CreateClient(connector).ListInstancesAsync(cancellation.Token));
        Assert.That(connector.PipeNames, Is.Empty);
    }

    #endregion

    #region SendAsync connection failures

    [Test]
    public async Task SendAsync_ConnectTimeoutIsReportedAsStaleInstance()
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Throwing(new TimeoutException("no server"));

        AgentPipeReply reply = await CreateClient(connector, options => options.ConnectTimeout = TimeSpan.FromMilliseconds(321))
            .SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.StaleInstance,
            $"Registered MetaDraw pipe '{PipeName}' did not accept a connection: no server");
        Assert.That(connector.Timeouts, Is.EqualTo(new[] { TimeSpan.FromMilliseconds(321) }));
    }

    [Test]
    public async Task SendAsync_ConnectIoFailureIsReportedAsStaleInstance()
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Throwing(new IOException("all pipe instances are busy"));

        AgentPipeReply reply = await CreateClient(connector).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.StaleInstance,
            $"Registered MetaDraw pipe '{PipeName}' is unavailable: all pipe instances are busy");
        Assert.That(reply.Id, Is.Not.Empty);
    }

    [TestCaseSource(nameof(ConnectionRejections))]
    public async Task SendAsync_OtherConnectFailuresAreReportedAsAClosedOrRejectedConnection(Exception failure)
    {
        WriteEntry(InstanceId);

        AgentPipeReply reply = await CreateClient(FakeConnector.Throwing(failure)).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.StaleInstance,
            $"MetaDraw instance '{InstanceId}' closed or rejected the connection: {failure.Message}");
    }

    private static IEnumerable<TestCaseData> ConnectionRejections()
    {
        static TestCaseData Case(Exception exception) => new TestCaseData(exception).SetArgDisplayNames(exception.GetType().Name);

        yield return Case(new UnauthorizedAccessException("pipe access denied"));
        yield return Case(new NotSupportedException("pipe not supported"));
        yield return Case(new Win32Exception(5));
        yield return Case(new ObjectDisposedException("pipe"));
        yield return Case(new ArgumentException("bad pipe name"));
    }

    [Test]
    public async Task SendAsync_JsonFailureFromTheTransportIsReportedAsMalformedReply()
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Throwing(new JsonException("unexpected token"));

        AgentPipeReply reply = await CreateClient(connector).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.InvalidInput,
            $"Malformed JSON reply from MetaDraw instance '{InstanceId}': unexpected token");
    }

    [Test]
    public async Task SendAsync_ProtocolFailureFromTheTransportKeepsItsErrorCode()
    {
        WriteEntry(InstanceId);
        var connector = FakeConnector.Throwing(new AgentPipeProtocolException(AgentPipeErrorCode.Unsupported, "wrong dialect"));

        AgentPipeReply reply = await CreateClient(connector).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.Unsupported, "wrong dialect");
    }

    [Test]
    public void SendAsync_CancellationWhileConnectingPropagates()
    {
        WriteEntry(InstanceId);
        using var cancellation = new CancellationTokenSource();
        var connector = new FakeConnector((_, _, token) =>
        {
            cancellation.Cancel();
            token.ThrowIfCancellationRequested();
            return Task.FromResult<Stream>(Endpoint());
        });

        Assert.CatchAsync<OperationCanceledException>(async () =>
            await CreateClient(connector).SendAsync(InstanceId, "get_state", default, cancellation.Token));
    }

    [Test]
    public void SendAsync_CancellationWhileWaitingForTheReplyPropagatesAndClosesThePipe()
    {
        WriteEntry(InstanceId);
        using var cancellation = new CancellationTokenSource();
        ScriptedStream stream = Endpoint(_ =>
        {
            cancellation.Cancel();
            return Hang;
        });

        Assert.CatchAsync<OperationCanceledException>(async () =>
            await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default, cancellation.Token));
        Assert.That(stream.Disposed, Is.True);
    }

    #endregion

    #region SendAsync exchange

    [Test]
    public async Task SendAsync_HandshakesFirstThenSendsTheRequestWithEmptyArgsByDefault()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(request => Reply(request, new { stateRevision = 3 }));
        var connector = FakeConnector.Returning(stream);

        AgentPipeReply reply = await CreateClient(connector).SendAsync(InstanceId, "get_state", default);

        Assert.That(reply.Ok, Is.True, reply.Error?.Message);
        Assert.That(reply.Result.GetProperty("stateRevision").GetInt32(), Is.EqualTo(3));
        Assert.That(connector.PipeNames, Is.EqualTo(new[] { PipeName }));
        Assert.That(stream.Requests.Select(request => request.Method),
            Is.EqualTo(new[] { AgentPipeProtocol.HandshakeMethod, "get_state" }));
        Assert.That(stream.Requests.Select(request => request.InstanceId), Is.All.EqualTo(InstanceId));
        Assert.That(stream.Requests.Select(request => request.Version), Is.All.EqualTo(AgentPipeProtocol.Version1));
        Assert.That(stream.Requests.Select(request => request.Args.GetRawText()), Is.All.EqualTo("{}"));
        Assert.That(stream.Requests[1].Id, Is.EqualTo(reply.Id));
        Assert.That(stream.Requests[0].Id, Is.Not.EqualTo(stream.Requests[1].Id));
        Assert.That(stream.Disposed, Is.True);
    }

    [Test]
    public async Task SendAsync_ForwardsSuppliedArgsUnchanged()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint();

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream))
            .SendAsync(InstanceId, "select_tab", JsonSerializer.SerializeToElement(new { tab = "PsmAnnotation" }));

        Assert.That(reply.Ok, Is.True, reply.Error?.Message);
        Assert.That(stream.Requests[1].Method, Is.EqualTo("select_tab"));
        Assert.That(stream.Requests[1].Args.GetProperty("tab").GetString(), Is.EqualTo("PsmAnnotation"));
    }

    [Test]
    public async Task SendAsync_ExplicitTimeoutOverridesTheConfiguredRequestTimeout()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(_ => Hang);
        MetaDrawPipeClient client = CreateClient(FakeConnector.Returning(stream), options =>
        {
            options.RequestTimeout = TimeSpan.FromSeconds(30);
            options.LoadingTimeout = TimeSpan.FromSeconds(30);
        });

        Stopwatch stopwatch = Stopwatch.StartNew();
        AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default, TimeSpan.FromMilliseconds(100));
        stopwatch.Stop();

        AssertError(reply, AgentPipeErrorCode.Timeout,
            $"Timed out waiting for 'get_state' from MetaDraw instance '{InstanceId}'.");
        Assert.That(stopwatch.Elapsed, Is.LessThan(TimeSpan.FromSeconds(15)));
        Assert.That(stream.Disposed, Is.True);
    }

    [Test]
    public async Task SendAsync_LoadFilesWaitsForTheLoadingTimeoutNotTheRequestTimeout()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(_ => Hang);
        MetaDrawPipeClient client = CreateClient(FakeConnector.Returning(stream), options =>
        {
            options.RequestTimeout = TimeSpan.FromSeconds(30);
            options.LoadingTimeout = TimeSpan.FromMilliseconds(100);
        });

        AgentPipeReply reply = await client.SendAsync(InstanceId, "load_files", default);

        AssertError(reply, AgentPipeErrorCode.Timeout,
            $"Timed out waiting for 'load_files' from MetaDraw instance '{InstanceId}'.");
    }

    [Test]
    public async Task SendAsync_ReturnsTheEndpointsOwnErrorReply()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(request => ErrorReply(request, "NotFound", "No PSM matched."));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "try_display_psm", default);

        AssertError(reply, AgentPipeErrorCode.NotFound, "No PSM matched.");
        Assert.That(reply.Id, Is.EqualTo(stream.Requests[1].Id));
    }

    [Test]
    public async Task SendAsync_ReplyThatIsNotJsonIsInvalidInput()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(_ => Frame("this is not json"));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default);

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.InvalidInput));
        Assert.That(reply.Error.Message, Does.StartWith("Malformed JSON reply: "));
        Assert.That(reply.Id, Is.EqualTo(stream.Requests[1].Id));
    }

    [Test]
    public async Task SendAsync_JsonNullReplyIsInvalidInput()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(_ => Frame("null"));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.InvalidInput, "Reply was empty.");
    }

    [Test]
    public async Task SendAsync_FailureReplyWithoutAnErrorIsInternal()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(request => Frame(JsonSerializer.Serialize(new { version = 1, id = request.Id, ok = false })));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.Internal, "Endpoint returned a failure without an error status.");
    }

    [Test]
    public async Task SendAsync_EndpointClosingAfterTheHandshakeIsStaleInstance()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(_ => null);

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.StaleInstance, "Endpoint closed before sending a reply frame.");
        Assert.That(stream.Disposed, Is.True);
    }

    [Test]
    public async Task SendAsync_BrokenPipeWhileSendingIsStaleInstance()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(_ => throw new IOException("Pipe is broken."));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.StaleInstance,
            $"MetaDraw instance '{InstanceId}' closed or rejected the connection: Pipe is broken.");
        Assert.That(stream.Disposed, Is.True);
    }

    [Test]
    public void SendAsync_UnexpectedFailureWhileSendingPropagatesAfterClosingThePipe()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(_ => throw new InvalidOperationException("a bug, not a transport failure"));

        var exception = Assert.ThrowsAsync<InvalidOperationException>(async () =>
            await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default));

        Assert.That(exception.Message, Is.EqualTo("a bug, not a transport failure"));
        Assert.That(stream.Disposed, Is.True);
    }

    #endregion

    #region Handshake validation

    [Test]
    public async Task Handshake_RejectionByTheEndpointIsReturnedAndTheRequestIsNeverSent()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(onHandshake: request => ErrorReply(request, "Unsupported", "Handshake refused."));
        MetaDrawPipeClient client = CreateClient(FakeConnector.Returning(stream));

        AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.Unsupported, "Handshake refused.");
        Assert.That(stream.Requests.Select(request => request.Method), Is.EqualTo(new[] { AgentPipeProtocol.HandshakeMethod }));
        Assert.That(reply.Id, Is.Not.EqualTo(stream.Requests[0].Id), "the reply carries the id of the caller's request, not the handshake's");

        stream.Reset();
        Assert.That(await client.ListInstancesAsync(), Is.Empty);
    }

    [TestCaseSource(nameof(RejectedHandshakeResults))]
    public async Task Handshake_ThatDoesNotProveTheRegisteredIdentityIsStale(string handshakeResultJson, string expectedMessage)
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(onHandshake: request => Frame(
            handshakeResultJson == null
                ? JsonSerializer.Serialize(new { version = 1, id = request.Id, ok = true })
                : $"{{\"version\":1,\"id\":\"{request.Id}\",\"ok\":true,\"result\":{handshakeResultJson}}}"));
        MetaDrawPipeClient client = CreateClient(FakeConnector.Returning(stream));

        AgentPipeReply reply = await client.SendAsync(InstanceId, "get_state", default);

        AssertError(reply, AgentPipeErrorCode.StaleInstance, expectedMessage);
        Assert.That(stream.Requests.Select(request => request.Method), Is.EqualTo(new[] { AgentPipeProtocol.HandshakeMethod }));

        stream.Reset();
        Assert.That(await client.ListInstancesAsync(), Is.Empty);
    }

    private static IEnumerable<TestCaseData> RejectedHandshakeResults()
    {
        const string noIdentity = "Handshake reply did not include an instance identity.";
        const string wrongInstance = "Handshake instance id did not match the registry entry.";
        const string wrongProcess = "Handshake process id did not match the registry entry.";
        const string wrongVersion = "Handshake protocol version did not match the registry entry.";
        const string noStartTime = "Handshake reply did not include a process start time.";

        static TestCaseData Case(string name, string json, string message) =>
            new TestCaseData(json, message).SetArgDisplayNames(name);
        static string Result(Action<Dictionary<string, object>> mutate)
        {
            var result = new Dictionary<string, object>
            {
                ["instanceId"] = InstanceId,
                ["processId"] = RegistryProcessId,
                ["processStartTimeUtc"] = StartTimeText,
                ["protocolVersion"] = 1
            };
            mutate(result);
            return JsonSerializer.Serialize(result);
        }

        yield return Case("no result", null, noIdentity);
        yield return Case("result is an array", "[1]", noIdentity);
        yield return Case("result is text", "\"instance-a\"", noIdentity);
        yield return Case("instance id missing", Result(result => result.Remove("instanceId")), wrongInstance);
        yield return Case("instance id differs only by case", Result(result => result["instanceId"] = "INSTANCE-A"), wrongInstance);
        yield return Case("process id missing", Result(result => result.Remove("processId")), wrongProcess);
        yield return Case("process id differs", Result(result => result["processId"] = 4321), wrongProcess);
        yield return Case("process id is not a number", Result(result => result["processId"] = "soon"), wrongProcess);
        yield return Case("process id is fractional", Result(result => result["processId"] = 1234.5), wrongProcess);
        yield return Case("protocol version missing", Result(result => result.Remove("protocolVersion")), wrongVersion);
        yield return Case("start time is not a date", Result(result => result["processStartTimeUtc"] = "soon"), noStartTime);
    }

    [Test]
    public async Task Handshake_AcceptsTheProcessIdAndProtocolVersionAsText()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(onHandshake: request => Reply(request, new
        {
            instanceId = InstanceId,
            processId = "1234",
            processStartTimeUtc = StartTimeText,
            protocolVersion = "1"
        }));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default);

        Assert.That(reply.Ok, Is.True, reply.Error?.Message);
        Assert.That(stream.Requests, Has.Count.EqualTo(2));
    }

    [Test]
    public async Task Handshake_MalformedReplyStopsBeforeTheRequestIsSent()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(onHandshake: _ => Frame("{ not json"));

        AgentPipeReply reply = await CreateClient(FakeConnector.Returning(stream)).SendAsync(InstanceId, "get_state", default);

        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error.Code, Is.EqualTo(AgentPipeErrorCode.InvalidInput));
        Assert.That(reply.Error.Message, Does.StartWith("Malformed JSON reply: "));
        Assert.That(stream.Requests, Has.Count.EqualTo(1));
    }

    [Test]
    public async Task Handshake_TimeoutUsesTheRequestTimeout()
    {
        WriteEntry(InstanceId);
        ScriptedStream stream = Endpoint(onHandshake: _ => Hang);
        MetaDrawPipeClient client = CreateClient(FakeConnector.Returning(stream), options =>
        {
            options.RequestTimeout = TimeSpan.FromMilliseconds(100);
            options.LoadingTimeout = TimeSpan.FromSeconds(30);
        });

        AgentPipeReply reply = await client.SendAsync(InstanceId, "load_files", default);

        AssertError(reply, AgentPipeErrorCode.Timeout,
            $"Timed out waiting for 'handshake' from MetaDraw instance '{InstanceId}'.");
    }

    #endregion

    #region Helpers

    private static void AssertError(AgentPipeReply reply, AgentPipeErrorCode code, string message)
    {
        Assert.That(reply.Ok, Is.False);
        Assert.That(reply.Error, Is.Not.Null);
        Assert.That(reply.Error.Code, Is.EqualTo(code), reply.Error.Message);
        Assert.That(reply.Error.Message, Is.EqualTo(message));
        Assert.That(reply.Error.IsSuccess, Is.False);
        Assert.That(reply.Version, Is.EqualTo(AgentPipeProtocol.Version1));
    }

    private MetaDrawPipeClient CreateClient(IAgentPipeConnector connector, Action<MetaDrawPipeClientOptions> configure = null)
    {
        var options = new MetaDrawPipeClientOptions
        {
            RegistryDirectory = _registryDirectory,
            ConnectTimeout = TimeSpan.FromSeconds(2),
            RequestTimeout = TimeSpan.FromSeconds(2),
            LoadingTimeout = TimeSpan.FromSeconds(2),
            ProcessMatches = (_, _) => true
        };
        configure?.Invoke(options);
        return new MetaDrawPipeClient(options, connector);
    }

    private string WriteRegistryFile(string fileNameWithoutExtension, string json)
    {
        string path = Path.Combine(_registryDirectory, fileNameWithoutExtension + ".json");
        File.WriteAllText(path, json);
        return path;
    }

    private string WriteEntry(string instanceId, string pipeName = null) => WriteRegistryFile(instanceId, EntryJson(entry =>
    {
        entry["instanceId"] = instanceId;
        entry["pipeName"] = pipeName ?? "pipe-" + instanceId;
    }));

    private static string EntryJson(Action<Dictionary<string, object>> mutate)
    {
        var entry = new Dictionary<string, object>
        {
            ["instanceId"] = InstanceId,
            ["pipeName"] = PipeName,
            ["processId"] = RegistryProcessId,
            ["processStartTimeUtc"] = StartTimeText,
            ["protocolVersion"] = AgentPipeProtocol.Version1
        };
        mutate(entry);
        return JsonSerializer.Serialize(entry);
    }

    /// <summary>An endpoint that answers handshakes correctly and every other request with an empty success.</summary>
    private static ScriptedStream Endpoint(
        Func<AgentPipeRequest, byte[]> onRequest = null,
        Func<AgentPipeRequest, byte[]> onHandshake = null)
    {
        return new ScriptedStream(request => request.Method == AgentPipeProtocol.HandshakeMethod
            ? (onHandshake ?? ValidHandshake)(request)
            : (onRequest ?? (other => Reply(other, new { })))(request));
    }

    private static byte[] ValidHandshake(AgentPipeRequest request) => Reply(request, new
    {
        instanceId = request.InstanceId,
        processId = RegistryProcessId,
        processStartTimeUtc = StartTimeText,
        protocolVersion = AgentPipeProtocol.Version1
    });

    private static byte[] Reply(AgentPipeRequest request, object result) =>
        Frame(JsonSerializer.Serialize(new { version = 1, id = request.Id, ok = true, result }));

    private static byte[] ErrorReply(AgentPipeRequest request, string code, string message) =>
        Frame(JsonSerializer.Serialize(new { version = 1, id = request.Id, ok = false, error = new { code, message } }));

    private static byte[] Frame(string json)
    {
        byte[] payload = Encoding.UTF8.GetBytes(json);
        var frame = new byte[payload.Length + 4];
        BinaryPrimitives.WriteInt32LittleEndian(frame, payload.Length);
        payload.CopyTo(frame, 4);
        return frame;
    }

    private static bool Throws<TException>(Action action) where TException : Exception
    {
        try
        {
            action();
            return false;
        }
        catch (TException)
        {
            return true;
        }
    }

    /// <summary>Denies the current user read/list access until the returned handle is disposed.</summary>
    private static IDisposable DenyReadData(FileSystemInfo target)
    {
        var rule = new FileSystemAccessRule(
            WindowsIdentity.GetCurrent().User, FileSystemRights.ReadData, AccessControlType.Deny);

        if (target is DirectoryInfo directory)
        {
            DirectorySecurity security = directory.GetAccessControl();
            security.AddAccessRule(rule);
            directory.SetAccessControl(security);
            return new Cleanup(() =>
            {
                DirectorySecurity restored = directory.GetAccessControl();
                restored.RemoveAccessRule(rule);
                directory.SetAccessControl(restored);
            });
        }

        var file = (FileInfo)target;
        FileSecurity fileSecurity = file.GetAccessControl();
        fileSecurity.AddAccessRule(rule);
        file.SetAccessControl(fileSecurity);
        return new Cleanup(() =>
        {
            FileSecurity restored = file.GetAccessControl();
            restored.RemoveAccessRule(rule);
            file.SetAccessControl(restored);
        });
    }

    private sealed class Cleanup(Action action) : IDisposable
    {
        public void Dispose() => action();
    }

    private sealed class FakeConnector(Func<string, TimeSpan, CancellationToken, Task<Stream>> connect) : IAgentPipeConnector
    {
        public List<string> PipeNames { get; } = new();

        public List<TimeSpan> Timeouts { get; } = new();

        public static FakeConnector Returning(Stream stream) => new((_, _, _) => Task.FromResult(stream));

        public static FakeConnector Throwing(Exception exception) => new((_, _, _) => throw exception);

        public Task<Stream> ConnectAsync(string pipeName, TimeSpan timeout, CancellationToken cancellationToken)
        {
            PipeNames.Add(pipeName);
            Timeouts.Add(timeout);
            return connect(pipeName, timeout, cancellationToken);
        }
    }

    /// <summary>
    /// In-memory stand-in for the client end of the pipe. Every request frame the client flushes is
    /// decoded and handed to the script, whose return value becomes the bytes the client reads next:
    /// a frame, <c>null</c> for an endpoint that closes, or <see cref="Hang"/> for one that never answers.
    /// </summary>
    private sealed class ScriptedStream(Func<AgentPipeRequest, byte[]> respond) : Stream
    {
        private readonly List<byte> _written = new();
        private readonly Queue<byte> _readable = new();
        private bool _hang;

        public List<AgentPipeRequest> Requests { get; } = new();

        public bool Disposed { get; private set; }

        public override bool CanRead => true;

        public override bool CanSeek => false;

        public override bool CanWrite => true;

        public override long Length => throw new NotSupportedException();

        public override long Position
        {
            get => throw new NotSupportedException();
            set => throw new NotSupportedException();
        }

        /// <summary>Makes the stream usable for another connection by the same client.</summary>
        public void Reset()
        {
            Requests.Clear();
            _written.Clear();
            _readable.Clear();
            _hang = false;
            Disposed = false;
        }

        public override void Write(byte[] buffer, int offset, int count) =>
            _written.AddRange(buffer.AsSpan(offset, count).ToArray());

        public override ValueTask WriteAsync(ReadOnlyMemory<byte> buffer, CancellationToken cancellationToken = default)
        {
            _written.AddRange(buffer.ToArray());
            return ValueTask.CompletedTask;
        }

        public override void Flush()
        {
            while (_written.Count >= 4)
            {
                int length = BinaryPrimitives.ReadInt32LittleEndian(_written.GetRange(0, 4).ToArray());
                if (_written.Count < 4 + length)
                    break;

                byte[] payload = _written.GetRange(4, length).ToArray();
                _written.RemoveRange(0, 4 + length);

                AgentPipeRequest request = JsonSerializer.Deserialize<AgentPipeRequest>(payload);
                Requests.Add(request);

                byte[] response = respond(request);
                if (ReferenceEquals(response, Hang))
                    _hang = true;
                else if (response != null)
                    foreach (byte value in response)
                        _readable.Enqueue(value);
            }
        }

        public override Task FlushAsync(CancellationToken cancellationToken)
        {
            Flush();
            return Task.CompletedTask;
        }

        public override int Read(byte[] buffer, int offset, int count)
        {
            int read = Math.Min(count, _readable.Count);
            for (int i = 0; i < read; i++)
                buffer[offset + i] = _readable.Dequeue();
            return read;
        }

        public override ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
        {
            if (_readable.Count == 0)
                return _hang ? new ValueTask<int>(NeverAsync(cancellationToken)) : new ValueTask<int>(0);

            int read = Math.Min(buffer.Length, _readable.Count);
            for (int i = 0; i < read; i++)
                buffer.Span[i] = _readable.Dequeue();
            return new ValueTask<int>(read);
        }

        private static async Task<int> NeverAsync(CancellationToken cancellationToken)
        {
            await Task.Delay(Timeout.InfiniteTimeSpan, cancellationToken);
            return 0;
        }

        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();

        public override void SetLength(long value) => throw new NotSupportedException();

        protected override void Dispose(bool disposing)
        {
            Disposed = true;
            base.Dispose(disposing);
        }
    }

    #endregion
}
