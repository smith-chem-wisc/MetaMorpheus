using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using MetaDrawAgentMcp;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Test.MetaDraw;

/// <summary>
/// Error paths, input validation and reply-shape handling of the MetaDraw MCP tool surface.
/// Every test drives <see cref="MetaDrawTools"/> through a recording fake client; no window,
/// pipe or registry folder is involved.
/// </summary>
[TestFixture]
public class AgentToolsEdgeCaseTests
{
    private const string InstanceA = "instance-a";
    private const string NoStateObject = "The endpoint returned no state object.";
    private const string NoFilterSnapshot = "The endpoint returned no filter snapshot.";

    private string _directory;

    [SetUp]
    public void SetUp()
    {
        _directory = Path.Combine(Path.GetTempPath(), "metadraw-agent-edge-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_directory);
    }

    [TearDown]
    public void TearDown()
    {
        try
        {
            Directory.Delete(_directory, true);
        }
        catch (IOException)
        {
        }
        catch (UnauthorizedAccessException)
        {
        }
    }

    #region Construction and instance id validation

    [Test]
    public void Constructor_RejectsANullClient()
    {
        var exception = Assert.Throws<ArgumentNullException>(() => new MetaDrawTools(null));

        Assert.That(exception.ParamName, Is.EqualTo("client"));
    }

    private static IEnumerable<TestCaseData> InstanceScopedTools()
    {
        static TestCaseData Case(string name, Func<MetaDrawTools, string, Task<CallToolResult>> invoke)
        {
            return new TestCaseData(invoke).SetArgDisplayNames(name);
        }

        string[] paths = { @"C:\never\validated.psmtsv" };
        yield return Case("get_state", (tools, id) => tools.GetStateAsync(id, CancellationToken.None));
        yield return Case("add_files", (tools, id) => tools.AddFilesAsync(id, paths, CancellationToken.None));
        yield return Case("load_files", (tools, id) => tools.LoadFilesAsync(id, paths, CancellationToken.None));
        yield return Case("unload_files", (tools, id) => tools.UnloadFilesAsync(id, paths, CancellationToken.None));
        yield return Case("try_display_psm", (tools, id) => tools.TryDisplayPsmAsync(id, paths[0], "input", 1, "PEPTIDE", 2, CancellationToken.None));
        yield return Case("select_tab", (tools, id) => tools.SelectTabAsync(id, "PsmAnnotation", CancellationToken.None));
        yield return Case("select_decon_scan", (tools, id) => tools.SelectDeconScanAsync(id, paths[0], 1, CancellationToken.None));
        yield return Case("select_chimera_group", (tools, id) => tools.SelectChimeraGroupAsync(id, paths[0], 1, 2, CancellationToken.None));
        yield return Case("get_filters", (tools, id) => tools.GetFiltersAsync(id, CancellationToken.None));
        yield return Case("set_filters", (tools, id) => tools.SetFiltersAsync(id, 0.01, false, false, true, CancellationToken.None));
    }

    [TestCaseSource(nameof(InstanceScopedTools))]
    public async Task EveryInstanceScopedTool_RejectsMissingAndOverlongInstanceIdsWithoutTouchingTheClient(
        Func<MetaDrawTools, string, Task<CallToolResult>> invoke)
    {
        var client = new RecordingClient();
        var tools = new MetaDrawTools(client);

        foreach (string missing in new[] { null, string.Empty, "   " })
        {
            CallToolResult result = await invoke(tools, missing);
            JsonElement root = Structured(result);

            Assert.That(Status(root), Is.EqualTo("InvalidInput"));
            Assert.That(Message(root), Is.EqualTo("An instanceId is required."));
            Assert.That(result.IsError, Is.True);
            Assert.That(root.TryGetProperty("instanceId", out _), Is.False, "A blank instance id must not be echoed.");
        }

        string overlong = new string('x', 129);
        CallToolResult tooLong = await invoke(tools, overlong);

        Assert.That(Status(Structured(tooLong)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(tooLong)), Is.EqualTo("The instanceId is too long."));
        Assert.That(Structured(tooLong).GetProperty("instanceId").GetString(), Is.EqualTo(overlong));
        Assert.That(tooLong.IsError, Is.True);

        Assert.That(client.Calls, Is.Empty);
        Assert.That(client.ListCalls, Is.EqualTo(0));
    }

    [Test]
    public async Task InstanceIdOfExactlyTheMaximumLength_PassesValidation()
    {
        var client = new RecordingClient();
        string longest = new string('x', 128);

        CallToolResult result = await new MetaDrawTools(client).GetStateAsync(longest, CancellationToken.None);

        // Validation passed, so the tool went on to discovery and found no such window.
        Assert.That(Status(Structured(result)), Is.EqualTo("StaleInstance"));
        Assert.That(Message(Structured(result)), Does.Contain(longest));
        Assert.That(client.ListCalls, Is.EqualTo(1));
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task SetFilters_WithMissingInstanceId_StillCarriesTheProcessScopeFields()
    {
        var client = new RecordingClient();

        CallToolResult result = await new MetaDrawTools(client).SetFiltersAsync(
            " ", 0.01, false, false, true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("InvalidInput"));
        Assert.That(root.GetProperty("processGlobalWarning").GetBoolean(), Is.True);
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.False);
        Assert.That(root.GetProperty("affectedInstanceIds").GetArrayLength(), Is.EqualTo(0));
        Assert.That(root.TryGetProperty("mutationApplied", out _), Is.False);
        Assert.That(client.Calls, Is.Empty);
    }

    #endregion

    #region list_instances

    [Test]
    public async Task ListInstances_WhenDiscoveryFails_ReturnsInternalErrorWithTheCause()
    {
        var client = new RecordingClient
        {
            List = _ => throw new IOException("The registry folder is unreadable.")
        };

        CallToolResult result = await new MetaDrawTools(client).ListInstancesAsync(CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Internal"));
        Assert.That(Message(root), Is.EqualTo("The registry folder is unreadable."));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.TryGetProperty("instances", out _), Is.False);
        Assert.That(root.TryGetProperty("instanceId", out _), Is.False);
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task ListInstances_WhenDiscoveryReturnsNull_ReturnsAnEmptyList()
    {
        var client = new RecordingClient { List = _ => Task.FromResult<IReadOnlyList<AgentInstanceEndpoint>>(null) };

        CallToolResult result = await new MetaDrawTools(client).ListInstancesAsync(CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(result.IsError, Is.Not.True);
        Assert.That(root.GetProperty("instances").GetArrayLength(), Is.EqualTo(0));
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task ListInstances_ReportsEachUnreadableWindowWithoutFabricatingItsState()
    {
        var replies = new Dictionary<string, Func<AgentPipeReply>>
        {
            ["throws"] = () => throw new IOException("The pipe is broken."),
            ["null-reply"] = () => null,
            ["no-status"] = () => new AgentPipeReply { Ok = false, Error = null },
            ["blank-message"] = () => Fail(AgentPipeErrorCode.Timeout, " "),
            ["not-an-object"] = () => Ok(new[] { 1, 2, 3 }),
            ["malformed"] = () => OkJson("{\"selected\":{\"scanNumber\":\"twelve\"},\"stateRevision\":4}"),
            ["healthy"] = () => Ok(State(revision: 6))
        };
        var client = new RecordingClient
        {
            Instances = replies.Keys.Select((id, index) => Endpoint(id, 100 + index, "Window " + id)).ToArray(),
            Send = (instanceId, method, args) => replies[instanceId]()
        };

        CallToolResult result = await new MetaDrawTools(client).ListInstancesAsync(CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Dictionary<string, JsonElement> byId = root.GetProperty("instances").EnumerateArray()
            .ToDictionary(instance => instance.GetProperty("instanceId").GetString());
        Assert.That(byId.Keys, Is.EqualTo(replies.Keys), "Every registered window is listed, in registry order.");

        void AssertStateError(string instanceId, string code, string message)
        {
            JsonElement instance = byId[instanceId];
            Assert.That(instance.GetProperty("state").ValueKind, Is.EqualTo(JsonValueKind.Null), instanceId);
            Assert.That(instance.GetProperty("title").GetString(), Is.EqualTo("Window " + instanceId), instanceId);
            Assert.That(instance.GetProperty("stateError").GetProperty("code").GetString(), Is.EqualTo(code), instanceId);
            if (message != null)
                Assert.That(instance.GetProperty("stateError").GetProperty("message").GetString(), Is.EqualTo(message), instanceId);
        }

        AssertStateError("throws", "Internal", "The pipe is broken.");
        AssertStateError("null-reply", "Internal", "The endpoint returned no reply.");
        AssertStateError("no-status", "Internal", "The endpoint returned an error without a status.");
        AssertStateError("blank-message", "Timeout", "The state snapshot is unavailable.");
        AssertStateError("not-an-object", "Internal", "The state snapshot is unavailable.");
        // A number of the wrong JSON type is reported as unknown; the rest of the snapshot stays readable.
        JsonElement malformed = byId["malformed"];
        Assert.That(malformed.TryGetProperty("stateError", out _), Is.False);
        Assert.That(malformed.GetProperty("state").GetProperty("stateRevision").GetInt64(), Is.EqualTo(4));
        Assert.That(
            malformed.GetProperty("state").GetProperty("selected").GetProperty("scanNumber").ValueKind,
            Is.EqualTo(JsonValueKind.Null));

        JsonElement healthy = byId["healthy"];
        Assert.That(healthy.TryGetProperty("stateError", out _), Is.False);
        Assert.That(healthy.GetProperty("state").GetProperty("stateRevision").GetInt64(), Is.EqualTo(6));

        Assert.That(client.Calls.Select(call => call.Method), Is.All.EqualTo("get_state"));
        Assert.That(client.Calls.Select(call => call.InstanceId), Is.EqualTo(replies.Keys));
    }

    [Test]
    public void ListInstances_WhenAStateRequestIsCancelled_PropagatesInsteadOfReportingAStateError()
    {
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint("first", 1), Endpoint("second", 1) },
            Send = (instanceId, method, args) => throw new OperationCanceledException("cancelled mid-listing")
        };

        Assert.ThrowsAsync<OperationCanceledException>(
            () => new MetaDrawTools(client).ListInstancesAsync(CancellationToken.None));

        Assert.That(client.Calls, Has.Count.EqualTo(1), "The listing stops at the cancelled window.");
    }

    [Test]
    public void ListInstances_WhenCancelledBetweenWindows_StopsBeforeQueryingTheNextOne()
    {
        using var cancellation = new CancellationTokenSource();
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint("first", 1), Endpoint("second", 1) },
            Send = (instanceId, method, args) =>
            {
                cancellation.Cancel();
                return Ok(State());
            }
        };

        Assert.ThrowsAsync<OperationCanceledException>(
            () => new MetaDrawTools(client).ListInstancesAsync(cancellation.Token));

        Assert.That(client.Calls.Select(call => call.InstanceId), Is.EqualTo(new[] { "first" }));
    }

    [Test]
    public async Task ListInstances_CompactsSparseStateAndFallsBackToTheStateTitle()
    {
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint(InstanceA, 7, title: null) },
            Send = (instanceId, method, args) => OkJson(
                "{\"title\":\"Title From State\","
                + "\"queuedFiles\":[\"C:\\\\data\\\\a.mzML\",5,\"  \",null,\"C:\\\\data\\\\b.mzML\"],"
                + "\"loadedFiles\":\"not-an-array\","
                + "\"activeTab\":3,"
                + "\"selected\":\"not-an-object\","
                + "\"filters\":[],"
                + "\"stateRevision\":1.5}")
        };

        CallToolResult result = await new MetaDrawTools(client).ListInstancesAsync(CancellationToken.None);

        JsonElement instance = Structured(result).GetProperty("instances")[0];
        Assert.That(instance.GetProperty("title").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(instance.TryGetProperty("stateError", out _), Is.False);

        JsonElement state = instance.GetProperty("state");
        Assert.That(state.GetProperty("title").GetString(), Is.EqualTo("Title From State"));
        Assert.That(
            state.GetProperty("queuedFiles").EnumerateArray().Select(item => item.GetString()),
            Is.EqualTo(new[] { @"C:\data\a.mzML", @"C:\data\b.mzML" }),
            "Non-string and blank entries are dropped.");
        Assert.That(state.GetProperty("loadedFiles").GetArrayLength(), Is.EqualTo(0));
        Assert.That(state.GetProperty("activeTab").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(state.GetProperty("selected").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(state.GetProperty("filters").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(state.TryGetProperty("stateRevision", out _), Is.False, "A non-integer revision is not reported.");
    }

    #endregion

    #region get_state

    [Test]
    public async Task GetState_WhenDiscoveryFails_ReturnsInternalErrorForTheRequestedInstance()
    {
        var client = new RecordingClient { List = _ => throw new UnauthorizedAccessException("Registry access denied.") };

        CallToolResult result = await new MetaDrawTools(client).GetStateAsync(InstanceA, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Internal"));
        Assert.That(Message(root), Is.EqualTo("Registry access denied."));
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(InstanceA));
        Assert.That(result.IsError, Is.True);
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public void GetState_WhenDiscoveryIsCancelled_Propagates()
    {
        var client = new RecordingClient { List = _ => throw new OperationCanceledException() };

        Assert.ThrowsAsync<OperationCanceledException>(
            () => new MetaDrawTools(client).GetStateAsync(InstanceA, CancellationToken.None));
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task GetState_WhenDiscoveryReturnsNull_ReportsAStaleInstance()
    {
        var client = new RecordingClient { List = _ => Task.FromResult<IReadOnlyList<AgentInstanceEndpoint>>(null) };

        CallToolResult result = await new MetaDrawTools(client).GetStateAsync(InstanceA, CancellationToken.None);

        Assert.That(Status(Structured(result)), Is.EqualTo("StaleInstance"));
        Assert.That(Message(Structured(result)), Does.Contain(InstanceA));
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task GetState_MatchesGuidInstanceIdsWhateverTheirFormat()
    {
        Guid guid = Guid.NewGuid();
        string requested = guid.ToString("N").ToUpperInvariant();
        var client = new RecordingClient
        {
            Instances = new[]
            {
                Endpoint(null, 1, "Window without an id"),
                Endpoint(Guid.NewGuid().ToString("D"), 2, "Another window"),
                Endpoint(guid.ToString("D"), 3, "The requested window")
            },
            Send = (instanceId, method, args) => Ok(State(revision: 5))
        };

        CallToolResult result = await new MetaDrawTools(client).GetStateAsync(requested, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("title").GetString(), Is.EqualTo("The requested window"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(5));
        Assert.That(client.Calls.Single().InstanceId, Is.EqualTo(requested));
    }

    [Test]
    public async Task GetState_UsesTheStateTitleWhenTheRegistryHasNone()
    {
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint(InstanceA, 1, title: " ") },
            Send = (instanceId, method, args) => Ok(State(title: "Title From State"))
        };

        CallToolResult result = await new MetaDrawTools(client).GetStateAsync(InstanceA, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("state").GetProperty("title").GetString(), Is.EqualTo("Title From State"));
        Assert.That(root.GetProperty("state").GetProperty("filters").GetProperty("scope").GetString(), Is.EqualTo("process"));
    }

    private static readonly string[] NonNumericJsonValues = { "\"7\"", "null", "true", "{}", "[7]" };

    /// <summary>A reply in which every number the tools read has the given JSON value instead.</summary>
    private static AgentPipeReply ReplyWithNumbersReplacedBy(string value, string resultFilePath)
    {
        return OkJson(
            "{\"stateRevision\":" + value + ",\"processId\":" + value + ","
            + "\"state\":{\"stateRevision\":" + value + "},"
            + "\"filter\":{\"maxQValue\":" + value + ",\"scope\":\"process\"},"
            + "\"filters\":{\"maxQValue\":" + value + ",\"scope\":\"process\"},"
            + "\"selected\":{\"resultFilePath\":" + JsonSerializer.Serialize(resultFilePath) + ","
            + "\"scanNumber\":" + value + ",\"precursorCharge\":" + value + "},"
            + "\"value\":[]}");
    }

    private static IEnumerable<TestCaseData> ToolsThatReadNumbersFromAReply()
    {
        static TestCaseData Case(string name, Func<MetaDrawTools, string, Task<CallToolResult>> invoke)
        {
            return new TestCaseData(invoke).SetArgDisplayNames(name);
        }

        yield return Case("get_state", (tools, path) => tools.GetStateAsync(InstanceA, CancellationToken.None));
        yield return Case("add_files", (tools, path) => tools.AddFilesAsync(InstanceA, new[] { path }, CancellationToken.None));
        yield return Case("load_files", (tools, path) => tools.LoadFilesAsync(InstanceA, new[] { path }, CancellationToken.None));
        yield return Case("unload_files", (tools, path) => tools.UnloadFilesAsync(InstanceA, new[] { path }, CancellationToken.None));
        yield return Case("try_display_psm", (tools, path) => tools.TryDisplayPsmAsync(InstanceA, path, "input", 1, "PEPTIDE", 2, CancellationToken.None));
        yield return Case("select_tab", (tools, path) => tools.SelectTabAsync(InstanceA, "PsmAnnotation", CancellationToken.None));
        yield return Case("select_decon_scan", (tools, path) => tools.SelectDeconScanAsync(InstanceA, path, 1, CancellationToken.None));
        yield return Case("select_chimera_group", (tools, path) => tools.SelectChimeraGroupAsync(InstanceA, path, 1, 2, CancellationToken.None));
        yield return Case("get_filters", (tools, path) => tools.GetFiltersAsync(InstanceA, CancellationToken.None));
        yield return Case("set_filters", (tools, path) => tools.SetFiltersAsync(InstanceA, 0.01, false, false, true, CancellationToken.None));
    }

    [TestCaseSource(nameof(ToolsThatReadNumbersFromAReply))]
    public async Task EveryTool_TreatsANumberOfTheWrongJsonTypeAsUnknownInsteadOfThrowing(
        Func<MetaDrawTools, string, Task<CallToolResult>> invoke)
    {
        string path = NewFile("input.psmtsv");
        foreach (string value in NonNumericJsonValues)
        {
            var client = new RecordingClient
            {
                Instances = new[] { Endpoint(InstanceA, 42, "Window") },
                Send = (instanceId, method, args) => ReplyWithNumbersReplacedBy(value, path)
            };

            CallToolResult result = await invoke(new MetaDrawTools(client), path);

            JsonElement root = Structured(result);
            Assert.That(Status(root), Is.EqualTo("Ok"), value);
            Assert.That(result.IsError, Is.Not.True, value);
            Assert.That(root.TryGetProperty("stateRevision", out _), Is.False, value);
            Assert.That(client.Calls, Is.Not.Empty, value);
        }
    }

    [TestCaseSource(nameof(NonNumericJsonValues))]
    public async Task GetState_ReportsUnknownForNumbersOfTheWrongJsonType(string value)
    {
        string results = NewFile("AllPSMs.psmtsv");
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint(InstanceA, 42, "Window") },
            Send = (instanceId, method, args) => ReplyWithNumbersReplacedBy(value, results)
        };

        CallToolResult result = await new MetaDrawTools(client).GetStateAsync(InstanceA, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.TryGetProperty("stateRevision", out _), Is.False);
        JsonElement state = root.GetProperty("state");
        Assert.That(state.TryGetProperty("stateRevision", out _), Is.False);
        Assert.That(state.GetProperty("selected").GetProperty("resultFilePath").GetString(), Is.EqualTo(results));
        Assert.That(state.GetProperty("selected").GetProperty("scanNumber").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(state.GetProperty("selected").GetProperty("precursorCharge").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(state.GetProperty("filters").GetProperty("maxQValue").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(state.GetProperty("filters").GetProperty("scope").GetString(), Is.EqualTo("process"));
    }

    private static IEnumerable<TestCaseData> UnusableStateReplies()
    {
        yield return new TestCaseData((Func<AgentPipeReply>)(() => new AgentPipeReply { Ok = true }), "Internal", NoStateObject)
            .SetArgDisplayNames("ok reply without a result");
        yield return new TestCaseData((Func<AgentPipeReply>)(() => Ok(new[] { "array" })), "Internal", NoStateObject)
            .SetArgDisplayNames("ok reply with an array result");
        yield return new TestCaseData((Func<AgentPipeReply>)(() => null), "Internal", "The endpoint returned no reply.")
            .SetArgDisplayNames("null reply");
        yield return new TestCaseData((Func<AgentPipeReply>)(() => new AgentPipeReply { Ok = false }), "Internal", "The endpoint returned an error without a status.")
            .SetArgDisplayNames("failed reply without an error");
        yield return new TestCaseData((Func<AgentPipeReply>)(() => throw new InvalidOperationException("The pipe closed early.")), "Internal", "The pipe closed early.")
            .SetArgDisplayNames("client throws");
        yield return new TestCaseData((Func<AgentPipeReply>)(() => Fail(AgentPipeErrorCode.NotFound, string.Empty)), "NotFound", "NotFound")
            .SetArgDisplayNames("failed reply with an empty message");
        yield return new TestCaseData((Func<AgentPipeReply>)(() => Fail(AgentPipeErrorCode.Timeout, "The window did not answer.")), "Timeout", "The window did not answer.")
            .SetArgDisplayNames("failed reply with a message");
        yield return new TestCaseData((Func<AgentPipeReply>)(() => Fail(AgentPipeErrorCode.Ok, "The window contradicted itself.")), "Internal", "The window contradicted itself.")
            .SetArgDisplayNames("failed reply coded Ok");
    }

    [TestCaseSource(nameof(UnusableStateReplies))]
    public async Task GetState_WhenTheReplyIsUnusable_ReturnsAnErrorNamingTheCause(
        Func<AgentPipeReply> reply, string expectedStatus, string expectedMessage)
    {
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint(InstanceA, 1, "Window") },
            Send = (instanceId, method, args) => reply()
        };

        CallToolResult result = await new MetaDrawTools(client).GetStateAsync(InstanceA, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo(expectedStatus));
        Assert.That(Message(root), Is.EqualTo(expectedMessage));
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(InstanceA));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.TryGetProperty("state", out _), Is.False);
        Assert.That(client.Calls.Single().Method, Is.EqualTo("get_state"));
    }

    #endregion

    #region add_files, load_files and unload_files

    [Test]
    public async Task AddFiles_ForwardsCanonicalPathsAndReturnsTheFileSnapshots()
    {
        string spectra = NewFile("input.mzML");
        string results = NewFile("AllPSMs.psmtsv");
        string bruker = NewDirectory("run.d");
        string spectraWithDots = Path.Combine(_directory, "nested", "..", "input.mzML");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(new
            {
                value = new object[]
                {
                    FileSnapshot(spectra, "spectra", isQueued: true, isLoaded: false),
                    "not-a-file-object",
                    FileSnapshot(results, "result", isQueued: true, isLoaded: false, error: "Already queued.")
                },
                state = State(revision: 21)
            })
        };

        CallToolResult result = await new MetaDrawTools(client).AddFilesAsync(
            InstanceA, new[] { spectraWithDots, results, bruker }, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(Message(root), Is.Empty);
        Assert.That(result.IsError, Is.Not.True);
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(InstanceA));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(21));

        JsonElement files = root.GetProperty("files");
        Assert.That(files.GetArrayLength(), Is.EqualTo(2), "The non-object entry is skipped.");
        Assert.That(files[0].GetProperty("path").GetString(), Is.EqualTo(spectra));
        Assert.That(files[0].GetProperty("kind").GetString(), Is.EqualTo("spectra"));
        Assert.That(files[0].GetProperty("isQueued").GetBoolean(), Is.True);
        Assert.That(files[0].GetProperty("isLoaded").GetBoolean(), Is.False);
        Assert.That(files[0].GetProperty("error").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(files[1].GetProperty("error").GetString(), Is.EqualTo("Already queued."));

        RecordedCall call = client.Calls.Single();
        Assert.That(call.InstanceId, Is.EqualTo(InstanceA));
        Assert.That(call.Method, Is.EqualTo("add_files"));
        Assert.That(
            call.Args.GetProperty("paths").EnumerateArray().Select(item => item.GetString()),
            Is.EqualTo(new[] { spectra, results, bruker }));
    }

    [Test]
    public async Task AddFiles_ReadsASingleFileFromTheFileProperty()
    {
        string spectra = NewFile("single.mzML");
        var client = new RecordingClient
        {
            // No nested state, so the revision is taken from the top level of the result.
            Send = (instanceId, method, args) => OkJson(
                "{\"value\":null,\"file\":{\"path\":\"queued.mzML\",\"kind\":\"spectra\",\"isQueued\":\"yes\"},\"stateRevision\":33}")
        };

        CallToolResult result = await new MetaDrawTools(client).AddFilesAsync(InstanceA, new[] { spectra }, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(33));
        JsonElement file = root.GetProperty("files").EnumerateArray().Single();
        Assert.That(file.GetProperty("path").GetString(), Is.EqualTo("queued.mzML"));
        Assert.That(file.GetProperty("isQueued").ValueKind, Is.EqualTo(JsonValueKind.Null), "A non-boolean flag is not coerced.");
        Assert.That(file.GetProperty("isLoaded").ValueKind, Is.EqualTo(JsonValueKind.Null), "An absent flag is reported as unknown.");
    }

    [Test]
    public async Task AddFiles_AcceptsASingleObjectValueAndFallsBackToTheTopLevelRevision()
    {
        string spectra = NewFile("single-value.mzML");
        var client = new RecordingClient
        {
            // The nested state carries no revision, so the top-level one is used.
            Send = (instanceId, method, args) => Ok(new
            {
                value = FileSnapshot(spectra, "spectra", isQueued: true, isLoaded: true),
                state = new { activeTab = "PsmAnnotation" },
                stateRevision = 17
            })
        };

        CallToolResult result = await new MetaDrawTools(client).AddFilesAsync(InstanceA, new[] { spectra }, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(17));
        JsonElement file = root.GetProperty("files").EnumerateArray().Single();
        Assert.That(file.GetProperty("path").GetString(), Is.EqualTo(spectra));
        Assert.That(file.GetProperty("isLoaded").GetBoolean(), Is.True);
    }

    [Test]
    public async Task AddFiles_WhenTheReplyCarriesNoFileSnapshot_OmitsOrEmptiesTheFileList()
    {
        string spectra = NewFile("no-snapshot.mzML");
        AgentPipeReply reply = null;
        var client = new RecordingClient { Send = (instanceId, method, args) => reply };
        var tools = new MetaDrawTools(client);

        reply = OkJson("{\"value\":\"just-text\"}");
        JsonElement scalarValue = Structured(await tools.AddFilesAsync(InstanceA, new[] { spectra }, CancellationToken.None));
        Assert.That(Status(scalarValue), Is.EqualTo("Ok"));
        Assert.That(scalarValue.GetProperty("files").GetArrayLength(), Is.EqualTo(0));
        Assert.That(scalarValue.TryGetProperty("stateRevision", out _), Is.False);

        reply = OkJson("{\"value\":null,\"file\":null}");
        JsonElement nulls = Structured(await tools.AddFilesAsync(InstanceA, new[] { spectra }, CancellationToken.None));
        Assert.That(Status(nulls), Is.EqualTo("Ok"));
        Assert.That(nulls.TryGetProperty("files", out _), Is.False);

        reply = OkJson("{}");
        JsonElement empty = Structured(await tools.AddFilesAsync(InstanceA, new[] { spectra }, CancellationToken.None));
        Assert.That(Status(empty), Is.EqualTo("Ok"));
        Assert.That(empty.TryGetProperty("files", out _), Is.False);

        reply = new AgentPipeReply { Ok = true };
        JsonElement noResult = Structured(await tools.AddFilesAsync(InstanceA, new[] { spectra }, CancellationToken.None));
        Assert.That(Status(noResult), Is.EqualTo("Ok"));
        Assert.That(noResult.TryGetProperty("files", out _), Is.False);
        Assert.That(noResult.TryGetProperty("stateRevision", out _), Is.False);
    }

    [Test]
    public async Task AddFiles_ForwardsTheEndpointFailure()
    {
        string spectra = NewFile("rejected.mzML");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Fail(AgentPipeErrorCode.LoadFailed, "The file could not be queued.")
        };

        CallToolResult result = await new MetaDrawTools(client).AddFilesAsync(InstanceA, new[] { spectra }, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("LoadFailed"));
        Assert.That(Message(root), Is.EqualTo("The file could not be queued."));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.TryGetProperty("files", out _), Is.False);
    }

    [Test]
    public async Task AddFiles_RejectsTheWholeBatchWhenAnyPathIsInvalid()
    {
        string existing = NewFile("good.mzML");
        string plainDirectory = NewDirectory("plain-folder");
        string missing = Path.Combine(_directory, "missing.mzML");
        var client = new RecordingClient();
        var tools = new MetaDrawTools(client);

        async Task<string> Rejection(params string[] paths)
        {
            CallToolResult result = await tools.AddFilesAsync(InstanceA, paths, CancellationToken.None);
            Assert.That(Status(Structured(result)), Is.EqualTo("InvalidInput"));
            Assert.That(result.IsError, Is.True);
            return Message(Structured(result));
        }

        Assert.That(await Rejection(null), Is.EqualTo("At least one path is required."));
        Assert.That(await Rejection(existing, " "), Is.EqualTo("Paths cannot be empty."));
        Assert.That(await Rejection(existing, null), Is.EqualTo("Paths cannot be empty."));
        Assert.That(await Rejection(existing, missing), Is.EqualTo("Path does not exist: " + missing));
        Assert.That(
            await Rejection(existing, plainDirectory),
            Is.EqualTo("Path does not exist: " + plainDirectory),
            "Only Bruker .d directories count as existing inputs.");
        Assert.That(await Rejection(existing, "bad\0path.mzML"), Does.StartWith("Invalid path 'bad\0path.mzML': "));

        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task LoadFiles_WithExplicitPaths_ForwardsThemWithoutReadingTheQueue()
    {
        string results = NewFile("explicit.psmtsv");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(new
            {
                value = new[] { FileSnapshot(results, "result", isQueued: true, isLoaded: true) },
                state = State(revision: 9)
            })
        };

        CallToolResult result = await new MetaDrawTools(client).LoadFilesAsync(InstanceA, new[] { results }, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(9));
        Assert.That(root.GetProperty("files")[0].GetProperty("isLoaded").GetBoolean(), Is.True);
        Assert.That(client.Calls.Select(call => call.Method), Is.EqualTo(new[] { "load_files" }));
        Assert.That(client.Calls[0].Args.GetProperty("paths")[0].GetString(), Is.EqualTo(results));
    }

    [Test]
    public async Task LoadFiles_WithAnExplicitMissingPath_IsRejectedBeforeForwarding()
    {
        string missing = Path.Combine(_directory, "gone.psmtsv");
        var client = new RecordingClient();

        CallToolResult result = await new MetaDrawTools(client).LoadFilesAsync(InstanceA, new[] { missing }, CancellationToken.None);

        Assert.That(Status(Structured(result)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(result)), Is.EqualTo("Path does not exist: " + missing));
        Assert.That(client.Calls, Is.Empty);
    }

    private static IEnumerable<TestCaseData> UnusableQueueStateReplies()
    {
        yield return new TestCaseData(Fail(AgentPipeErrorCode.StaleInstance, "The window has closed."), "StaleInstance", "The window has closed.")
            .SetArgDisplayNames("state request fails");
        yield return new TestCaseData(Ok("not-an-object"), "Internal", NoStateObject)
            .SetArgDisplayNames("state is not an object");
        yield return new TestCaseData(Ok(new { activeTab = "PsmAnnotation" }), "InvalidInput", "No queued files to load. Call add_files first.")
            .SetArgDisplayNames("state has no queue");
        yield return new TestCaseData(Ok(new { queuedFiles = "not-an-array" }), "InvalidInput", "No queued files to load. Call add_files first.")
            .SetArgDisplayNames("queue is not an array");
    }

    [TestCaseSource(nameof(UnusableQueueStateReplies))]
    public async Task LoadFiles_WhenTheQueueCannotBeRead_DoesNotForwardALoad(
        AgentPipeReply stateReply, string expectedStatus, string expectedMessage)
    {
        var client = new RecordingClient { Send = (instanceId, method, args) => stateReply };

        CallToolResult result = await new MetaDrawTools(client).LoadFilesAsync(InstanceA, null, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo(expectedStatus));
        Assert.That(Message(root), Is.EqualTo(expectedMessage));
        Assert.That(result.IsError, Is.True);
        Assert.That(client.Calls.Select(call => call.Method), Is.EqualTo(new[] { "get_state" }));
    }

    [Test]
    public async Task LoadFiles_WhenAQueuedFileHasDisappeared_RejectsWithoutLoading()
    {
        string present = NewFile("present.psmtsv");
        string vanished = Path.Combine(_directory, "vanished.psmtsv");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(State(queued: new[] { present, vanished }))
        };

        CallToolResult result = await new MetaDrawTools(client).LoadFilesAsync(InstanceA);

        Assert.That(Status(Structured(result)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(result)), Is.EqualTo("Path does not exist: " + vanished));
        Assert.That(client.Calls.Select(call => call.Method), Is.EqualTo(new[] { "get_state" }));
    }

    [Test]
    public async Task UnloadFiles_ForwardsCanonicalPathsEvenWhenTheSourceFileIsGone()
    {
        string deleted = Path.Combine(_directory, "deleted-after-loading.psmtsv");
        string bruker = NewDirectory("loaded.D");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(new
            {
                value = new[] { FileSnapshot(deleted, "result", isQueued: false, isLoaded: false) },
                state = State(revision: 30)
            })
        };

        CallToolResult result = await new MetaDrawTools(client).UnloadFilesAsync(
            InstanceA, new[] { Path.Combine(_directory, ".", "deleted-after-loading.psmtsv"), bruker }, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(30));
        Assert.That(root.GetProperty("files")[0].GetProperty("isLoaded").GetBoolean(), Is.False);
        Assert.That(File.Exists(deleted), Is.False);

        RecordedCall call = client.Calls.Single();
        Assert.That(call.Method, Is.EqualTo("unload_files"));
        Assert.That(
            call.Args.GetProperty("paths").EnumerateArray().Select(item => item.GetString()),
            Is.EqualTo(new[] { deleted, bruker }));
    }

    [Test]
    public async Task UnloadFiles_RejectsAnOrdinaryDirectory()
    {
        string plainDirectory = NewDirectory("results-folder");
        var client = new RecordingClient();

        CallToolResult result = await new MetaDrawTools(client).UnloadFilesAsync(
            InstanceA, new[] { plainDirectory }, CancellationToken.None);

        Assert.That(Status(Structured(result)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(result)), Is.EqualTo("Unsupported directory path: " + plainDirectory));
        Assert.That(client.Calls, Is.Empty);
        Assert.That(Directory.Exists(plainDirectory), Is.True);
    }

    [Test]
    public async Task UnloadFiles_ForwardsTheEndpointFailure()
    {
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Fail(AgentPipeErrorCode.NotFound, "That path is not loaded.")
        };

        CallToolResult result = await new MetaDrawTools(client).UnloadFilesAsync(
            InstanceA, new[] { Path.Combine(_directory, "never-loaded.psmtsv") }, CancellationToken.None);

        Assert.That(Status(Structured(result)), Is.EqualTo("NotFound"));
        Assert.That(Message(Structured(result)), Is.EqualTo("That path is not loaded."));
        Assert.That(result.IsError, Is.True);
    }

    #endregion

    #region try_display_psm

    [Test]
    public async Task TryDisplayPsm_RejectsAMissingResultFile()
    {
        string missing = Path.Combine(_directory, "missing.psmtsv");
        var client = new RecordingClient();

        CallToolResult result = await new MetaDrawTools(client).TryDisplayPsmAsync(
            InstanceA, missing, "input", 12, "PEPTIDE", 2, CancellationToken.None);

        Assert.That(Status(Structured(result)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(result)), Is.EqualTo("Path does not exist: " + missing));
        Assert.That(client.Calls, Is.Empty);
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("   ")]
    [TestCase("folder/input")]
    [TestCase(@"folder\input")]
    [TestCase("in|put")]
    public async Task TryDisplayPsm_RejectsFileNamesThatAreBlankOrNotBareNames(string fileName)
    {
        string results = NewFile("AllPSMs.psmtsv");
        var client = new RecordingClient();

        CallToolResult result = await new MetaDrawTools(client).TryDisplayPsmAsync(
            InstanceA, results, fileName, 12, "PEPTIDE", 2, CancellationToken.None);

        Assert.That(Status(Structured(result)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(result)), Is.EqualTo("A valid result file name without a directory is required."));
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task TryDisplayPsm_ForwardsTheFullIdentityAndReportsTheSelectionFromState()
    {
        string results = NewFile("AllPSMs.psmtsv");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => method == "try_display_psm"
                ? Ok(new { status = "Ok" })
                // The scan number does not fit an Int32, so it is reported as unknown rather than truncated.
                : OkJson("{\"activeTab\":\"PsmAnnotation\",\"stateRevision\":14,\"selected\":{"
                    + "\"resultFilePath\":" + JsonSerializer.Serialize(results) + ","
                    + "\"fileName\":\"input\",\"scanNumber\":3000000000,\"fullSequence\":\"PEPT[Phospho]IDE\"}}")
        };

        CallToolResult result = await new MetaDrawTools(client).TryDisplayPsmAsync(
            InstanceA, results, "input", 12, "PEPT[Phospho]IDE", 3, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(14));
        JsonElement selected = root.GetProperty("selected");
        Assert.That(selected.GetProperty("resultFilePath").GetString(), Is.EqualTo(results));
        Assert.That(selected.GetProperty("fullSequence").GetString(), Is.EqualTo("PEPT[Phospho]IDE"));
        Assert.That(selected.GetProperty("scanNumber").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(selected.GetProperty("precursorCharge").ValueKind, Is.EqualTo(JsonValueKind.Null));

        Assert.That(client.Calls.Select(call => call.Method), Is.EqualTo(new[] { "try_display_psm", "get_state" }));
        JsonElement forwarded = client.Calls[0].Args;
        Assert.That(forwarded.GetProperty("resultFilePath").GetString(), Is.EqualTo(results));
        Assert.That(forwarded.GetProperty("fileName").GetString(), Is.EqualTo("input"));
        Assert.That(forwarded.GetProperty("scanNumber").GetInt32(), Is.EqualTo(12));
        Assert.That(forwarded.GetProperty("fullSequence").GetString(), Is.EqualTo("PEPT[Phospho]IDE"));
        Assert.That(forwarded.GetProperty("precursorCharge").GetInt32(), Is.EqualTo(3));
    }

    private static IEnumerable<TestCaseData> UnusableStateAfterSelection()
    {
        yield return new TestCaseData(Fail(AgentPipeErrorCode.Timeout, "The window is busy."), "Timeout", "The window is busy.")
            .SetArgDisplayNames("state request fails");
        yield return new TestCaseData(Ok(42), "Internal", NoStateObject)
            .SetArgDisplayNames("state is not an object");
        yield return new TestCaseData(Ok(State(selected: null)), "Internal", "The state snapshot did not include a selected PSM source path.")
            .SetArgDisplayNames("state has no selection");
        yield return new TestCaseData(
                Ok(State(selected: new { fileName = "input", scanNumber = 12, fullSequence = "PEPTIDE", precursorCharge = 2 })),
                "Internal",
                "The state snapshot did not include a selected PSM source path.")
            .SetArgDisplayNames("selection has no source path");
        yield return new TestCaseData(
                Ok(State(selected: new { resultFilePath = "  ", fileName = "input" })),
                "Internal",
                "The state snapshot did not include a selected PSM source path.")
            .SetArgDisplayNames("selection has a blank source path");
    }

    [TestCaseSource(nameof(UnusableStateAfterSelection))]
    public async Task TryDisplayPsm_WhenTheFollowUpStateIsUnusable_ReturnsAnErrorInsteadOfAGuessedSelection(
        AgentPipeReply stateReply, string expectedStatus, string expectedMessage)
    {
        string results = NewFile("AllPSMs.psmtsv");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => method == "try_display_psm" ? Ok(new { status = "Ok" }) : stateReply
        };

        CallToolResult result = await new MetaDrawTools(client).TryDisplayPsmAsync(
            InstanceA, results, "input", 12, "PEPTIDE", 2, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo(expectedStatus));
        Assert.That(Message(root), Is.EqualTo(expectedMessage));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.TryGetProperty("selected", out _), Is.False);
        Assert.That(client.Calls.Select(call => call.Method), Is.EqualTo(new[] { "try_display_psm", "get_state" }));
    }

    #endregion

    #region select_tab, select_decon_scan and select_chimera_group

    private static IEnumerable<string> TabNames() => Enum.GetNames<MetaDrawTab>();

    [TestCaseSource(nameof(TabNames))]
    public async Task SelectTab_AcceptsAnyCasingAndForwardsTheCanonicalName(string canonicalName)
    {
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(new { state = State(revision: 19) })
        };

        CallToolResult result = await new MetaDrawTools(client).SelectTabAsync(
            InstanceA, canonicalName.ToLowerInvariant(), CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("tab").GetString(), Is.EqualTo(canonicalName));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(19));
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(InstanceA));
        Assert.That(client.Calls.Single().Method, Is.EqualTo("select_tab"));
        Assert.That(client.Calls.Single().Args.GetProperty("tab").GetString(), Is.EqualTo(canonicalName));
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("  ")]
    [TestCase("Psm Annotation")]
    [TestCase("0")]
    public async Task SelectTab_RejectsBlankOrUndefinedTabs(string tab)
    {
        var client = new RecordingClient();

        CallToolResult result = await new MetaDrawTools(client).SelectTabAsync(InstanceA, tab, CancellationToken.None);

        Assert.That(Status(Structured(result)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(result)), Is.EqualTo("Unknown MetaDraw tab."));
        Assert.That(client.Calls, Is.Empty);
    }

    [Test]
    public async Task SelectTab_ForwardsTheEndpointFailure()
    {
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Fail(AgentPipeErrorCode.Unsupported, "That tab is not available yet.")
        };

        CallToolResult result = await new MetaDrawTools(client).SelectTabAsync(InstanceA, "ChimeraAnalysis", CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Unsupported"));
        Assert.That(Message(root), Is.EqualTo("That tab is not available yet."));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.TryGetProperty("tab", out _), Is.False);
    }

    [Test]
    public async Task SelectDeconScan_ForwardsTheCanonicalSpectraFileAndScan()
    {
        string spectra = NewFile("decon.mzML");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(new { value = spectra, state = State(revision: 23) })
        };

        CallToolResult result = await new MetaDrawTools(client).SelectDeconScanAsync(
            InstanceA, Path.Combine(_directory, "x", "..", "decon.mzML"), 451, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("spectraFile").GetString(), Is.EqualTo(spectra));
        Assert.That(root.GetProperty("scanNumber").GetInt32(), Is.EqualTo(451));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(23));

        RecordedCall call = client.Calls.Single();
        Assert.That(call.Method, Is.EqualTo("select_decon_scan"));
        Assert.That(call.Args.GetProperty("spectraFile").GetString(), Is.EqualTo(spectra));
        Assert.That(call.Args.GetProperty("scanNumber").GetInt32(), Is.EqualTo(451));
    }

    [Test]
    public async Task SelectDeconScan_RejectsAMissingSpectraFileAndForwardsEndpointFailures()
    {
        string spectra = NewFile("decon.mzML");
        string missing = Path.Combine(_directory, "missing.mzML");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Fail(AgentPipeErrorCode.NotFound, "Deconvolution scan could not be selected.")
        };
        var tools = new MetaDrawTools(client);

        CallToolResult rejected = await tools.SelectDeconScanAsync(InstanceA, missing, 1, CancellationToken.None);
        Assert.That(Status(Structured(rejected)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(rejected)), Is.EqualTo("Path does not exist: " + missing));
        Assert.That(client.Calls, Is.Empty);

        CallToolResult failed = await tools.SelectDeconScanAsync(InstanceA, spectra, 1, CancellationToken.None);
        Assert.That(Status(Structured(failed)), Is.EqualTo("NotFound"));
        Assert.That(Message(Structured(failed)), Is.EqualTo("Deconvolution scan could not be selected."));
        Assert.That(failed.IsError, Is.True);
        Assert.That(Structured(failed).TryGetProperty("scanNumber", out _), Is.False);
        Assert.That(client.Calls, Has.Count.EqualTo(1));
    }

    [Test]
    public async Task SelectChimeraGroup_ForwardsTheCanonicalSpectraFileAndBothScans()
    {
        string bruker = NewDirectory("chimera.d");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(new { state = State(revision: 27) })
        };

        CallToolResult result = await new MetaDrawTools(client).SelectChimeraGroupAsync(
            InstanceA, bruker, 100, 101, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("spectraFile").GetString(), Is.EqualTo(bruker));
        Assert.That(root.GetProperty("ms1Scan").GetInt32(), Is.EqualTo(100));
        Assert.That(root.GetProperty("ms2Scan").GetInt32(), Is.EqualTo(101));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(27));

        RecordedCall call = client.Calls.Single();
        Assert.That(call.Method, Is.EqualTo("select_chimera_group"));
        Assert.That(call.Args.GetProperty("spectraFile").GetString(), Is.EqualTo(bruker));
        Assert.That(call.Args.GetProperty("ms1Scan").GetInt32(), Is.EqualTo(100));
        Assert.That(call.Args.GetProperty("ms2Scan").GetInt32(), Is.EqualTo(101));
    }

    [Test]
    public async Task SelectChimeraGroup_RejectsBadInputAndForwardsEndpointFailures()
    {
        string spectra = NewFile("chimera.mzML");
        string missing = Path.Combine(_directory, "missing.mzML");
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Fail(AgentPipeErrorCode.FilteredOut, "The chimera group is filtered out.")
        };
        var tools = new MetaDrawTools(client);

        CallToolResult missingFile = await tools.SelectChimeraGroupAsync(InstanceA, missing, 1, 2, CancellationToken.None);
        Assert.That(Status(Structured(missingFile)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(missingFile)), Is.EqualTo("Path does not exist: " + missing));

        CallToolResult badMs2 = await tools.SelectChimeraGroupAsync(InstanceA, spectra, 1, 0, CancellationToken.None);
        Assert.That(Status(Structured(badMs2)), Is.EqualTo("InvalidInput"));
        Assert.That(Message(Structured(badMs2)), Is.EqualTo("Positive MS1 and MS2 scan numbers are required."));
        Assert.That(client.Calls, Is.Empty);

        CallToolResult failed = await tools.SelectChimeraGroupAsync(InstanceA, spectra, 1, 2, CancellationToken.None);
        Assert.That(Status(Structured(failed)), Is.EqualTo("FilteredOut"));
        Assert.That(Message(Structured(failed)), Is.EqualTo("The chimera group is filtered out."));
        Assert.That(failed.IsError, Is.True);
        Assert.That(client.Calls, Has.Count.EqualTo(1));
    }

    #endregion

    #region get_filters and set_filters

    [Test]
    public async Task GetFilters_ReturnsTheFilterSnapshotAndRevision()
    {
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => Ok(new
            {
                filter = new { maxQValue = 0.05, includeDecoys = true, includeContaminants = false, includeAmbiguous = true, scope = "process" },
                state = State(revision: 31)
            })
        };

        CallToolResult result = await new MetaDrawTools(client).GetFiltersAsync(InstanceA, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(31));
        JsonElement filter = root.GetProperty("filter");
        Assert.That(filter.GetProperty("maxQValue").GetDouble(), Is.EqualTo(0.05));
        Assert.That(filter.GetProperty("includeDecoys").GetBoolean(), Is.True);
        Assert.That(filter.GetProperty("includeContaminants").GetBoolean(), Is.False);
        Assert.That(filter.GetProperty("includeAmbiguous").GetBoolean(), Is.True);
        Assert.That(filter.GetProperty("scope").GetString(), Is.EqualTo("process"));
        Assert.That(client.Calls.Single().Method, Is.EqualTo("get_filters"));
        Assert.That(client.Calls.Single().Args.EnumerateObject().Any(), Is.False, "get_filters takes no arguments.");
    }

    [Test]
    public async Task GetFilters_ReportsUnknownForAbsentOrMistypedFilterFields()
    {
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => OkJson("{\"filter\":{\"includeDecoys\":\"true\",\"includeContaminants\":1,\"scope\":7}}")
        };

        CallToolResult result = await new MetaDrawTools(client).GetFiltersAsync(InstanceA, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.TryGetProperty("stateRevision", out _), Is.False);
        JsonElement filter = root.GetProperty("filter");
        foreach (string field in new[] { "maxQValue", "includeDecoys", "includeContaminants", "includeAmbiguous", "scope" })
            Assert.That(filter.GetProperty(field).ValueKind, Is.EqualTo(JsonValueKind.Null), field);
    }

    [TestCase("{}")]
    [TestCase("{\"filter\":null}")]
    [TestCase("{\"filter\":\"q<0.01\"}")]
    [TestCase("[]")]
    public async Task GetFilters_WhenTheReplyHasNoFilterObject_ReturnsInternalError(string resultJson)
    {
        var client = new RecordingClient { Send = (instanceId, method, args) => OkJson(resultJson) };

        CallToolResult result = await new MetaDrawTools(client).GetFiltersAsync(InstanceA, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Internal"));
        Assert.That(Message(root), Is.EqualTo(NoFilterSnapshot));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.TryGetProperty("filter", out _), Is.False);
    }

    [TestCase(0.0)]
    [TestCase(1.0)]
    public async Task SetFilters_AcceptsTheBoundaryQValuesAndForwardsEveryFlag(double maxQValue)
    {
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint(InstanceA, 42) },
            Send = (instanceId, method, args) => method == "set_filters"
                ? Ok(new { filter = FilterSnapshot(maxQValue) })
                : Ok(State(revision: 2, processId: 42))
        };

        CallToolResult result = await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, maxQValue, includeDecoys: true, includeContaminants: true, includeAmbiguous: false, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("filter").GetProperty("maxQValue").GetDouble(), Is.EqualTo(maxQValue));
        Assert.That(root.TryGetProperty("mutationApplied", out _), Is.False);

        JsonElement forwarded = client.Calls[0].Args;
        Assert.That(forwarded.GetProperty("maxQValue").GetDouble(), Is.EqualTo(maxQValue));
        Assert.That(forwarded.GetProperty("includeDecoys").GetBoolean(), Is.True);
        Assert.That(forwarded.GetProperty("includeContaminants").GetBoolean(), Is.True);
        Assert.That(forwarded.GetProperty("includeAmbiguous").GetBoolean(), Is.False);
        Assert.That(forwarded.GetProperty("scope").GetString(), Is.EqualTo("process"));
    }

    private static IEnumerable<TestCaseData> SetFiltersRepliesAfterTheMutation()
    {
        AgentPipeReply goodFilter = Ok(new { filter = FilterSnapshot(0.01) });
        AgentPipeReply goodState = Ok(State());

        yield return new TestCaseData(OkJson("{}"), goodState, "Internal", NoFilterSnapshot, 1)
            .SetArgDisplayNames("no filter in the reply");
        yield return new TestCaseData(OkJson("{\"filter\":[0.01]}"), goodState, "Internal", NoFilterSnapshot, 1)
            .SetArgDisplayNames("filter is not an object");
        yield return new TestCaseData(goodFilter, Fail(AgentPipeErrorCode.StaleInstance, "The window closed after filtering."), "StaleInstance", "The window closed after filtering.", 2)
            .SetArgDisplayNames("state request fails");
        yield return new TestCaseData(goodFilter, Ok("not-an-object"), "Internal", NoStateObject, 2)
            .SetArgDisplayNames("state is not an object");
    }

    [TestCaseSource(nameof(SetFiltersRepliesAfterTheMutation))]
    public async Task SetFilters_WhenTheFollowUpIsUnusable_ReportsThatTheMutationWasApplied(
        AgentPipeReply filterReply, AgentPipeReply stateReply, string expectedStatus, string expectedMessage, int expectedCalls)
    {
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => method == "set_filters" ? filterReply : stateReply
        };

        CallToolResult result = await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, 0.01, false, false, true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo(expectedStatus));
        Assert.That(Message(root), Is.EqualTo(expectedMessage));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.GetProperty("mutationApplied").GetBoolean(), Is.True);
        Assert.That(root.GetProperty("processGlobalWarning").GetBoolean(), Is.True);
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.False);
        Assert.That(root.GetProperty("affectedInstanceIds").GetArrayLength(), Is.EqualTo(0));
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(InstanceA));
        Assert.That(client.Calls, Has.Count.EqualTo(expectedCalls));
        Assert.That(client.ListCalls, Is.EqualTo(0), "Affected windows are only discovered after a complete success.");
    }

    [Test]
    public async Task SetFilters_WhenTheEndpointRejectsTheChange_DoesNotClaimAMutation()
    {
        var client = new RecordingClient
        {
            Send = (instanceId, method, args) => throw new TimeoutException("The window did not answer in time.")
        };

        CallToolResult result = await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, 0.01, false, false, true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Internal"));
        Assert.That(Message(root), Is.EqualTo("The window did not answer in time."));
        Assert.That(root.TryGetProperty("mutationApplied", out _), Is.False);
        Assert.That(root.GetProperty("processGlobalWarning").GetBoolean(), Is.True);
        Assert.That(client.Calls.Select(call => call.Method), Is.EqualTo(new[] { "set_filters" }));
    }

    [Test]
    public void SetFilters_WhenAffectedWindowDiscoveryIsCancelled_Propagates()
    {
        var client = new RecordingClient
        {
            Send = FilterThenState(Ok(State(processId: 100))),
            List = _ => throw new OperationCanceledException()
        };

        Assert.ThrowsAsync<OperationCanceledException>(
            () => new MetaDrawTools(client).SetFiltersAsync(InstanceA, 0.01, false, false, true, CancellationToken.None));
        Assert.That(client.Calls.Select(call => call.Method), Is.EqualTo(new[] { "set_filters", "get_state" }));
    }

    [Test]
    public async Task SetFilters_WhenDiscoveryReturnsNull_ListsOnlyTheTargetAsIncomplete()
    {
        var client = new RecordingClient
        {
            Send = FilterThenState(Ok(State(processId: 100, revision: 8))),
            List = _ => Task.FromResult<IReadOnlyList<AgentInstanceEndpoint>>(null)
        };

        JsonElement root = Structured(await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, 0.01, false, false, true, CancellationToken.None));

        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(8));
        Assert.That(AffectedIds(root), Is.EqualTo(new[] { InstanceA }));
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.False);
    }

    [Test]
    public async Task SetFilters_WhenStateHasNoProcessId_UsesTheRegistryProcessOfTheTarget()
    {
        var client = new RecordingClient
        {
            Instances = new[]
            {
                Endpoint("other-process", 200),
                Endpoint(InstanceA, 100),
                Endpoint("same-process", 100)
            },
            Send = FilterThenState(Ok(State(processId: null)))
        };

        JsonElement root = Structured(await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, 0.01, false, false, true, CancellationToken.None));

        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(AffectedIds(root), Is.EqualTo(new[] { InstanceA, "same-process" }));
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.True);
    }

    [Test]
    public async Task SetFilters_WhenTheProcessIsUnknownEverywhere_ListsOnlyTheTargetAsIncomplete()
    {
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint("unrelated", 200) },
            Send = FilterThenState(Ok(State(processId: null)))
        };

        JsonElement root = Structured(await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, 0.01, false, false, true, CancellationToken.None));

        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(AffectedIds(root), Is.EqualTo(new[] { InstanceA }));
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.False);
    }

    [Test]
    public async Task SetFilters_WhenTheTargetIsMissingFromTheRegistry_StillListsItFirst()
    {
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint("sibling", 100), Endpoint("unrelated", 200) },
            Send = FilterThenState(Ok(State(processId: 100)))
        };

        JsonElement root = Structured(await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, 0.01, false, false, true, CancellationToken.None));

        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(AffectedIds(root), Is.EqualTo(new[] { InstanceA, "sibling" }));
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.True);
    }

    [Test]
    public async Task SetFilters_DoesNotListTheTargetTwiceWhenItsGuidIsFormattedDifferently()
    {
        Guid guid = Guid.NewGuid();
        string requested = "{" + guid.ToString("D").ToUpperInvariant() + "}";
        string registered = guid.ToString("D");
        var client = new RecordingClient
        {
            Instances = new[] { Endpoint(registered, 100), Endpoint("sibling", 100) },
            Send = FilterThenState(Ok(State(processId: 100)))
        };

        JsonElement root = Structured(await new MetaDrawTools(client).SetFiltersAsync(
            requested, 0.01, false, false, true, CancellationToken.None));

        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(AffectedIds(root), Is.EqualTo(new[] { registered, "sibling" }));
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.True);
        Assert.That(client.Calls.Select(call => call.InstanceId), Is.All.EqualTo(requested));
    }

    [TestCase(true)]
    [TestCase(false)]
    public async Task SetFilters_SpellsTheTargetOneWayInInstanceIdAndAffectedInstanceIds(bool targetIsRegistered)
    {
        Guid guid = Guid.NewGuid();
        string requested = "{" + guid.ToString("D").ToUpperInvariant() + "}";
        string registered = guid.ToString("D");
        var client = new RecordingClient
        {
            Instances = targetIsRegistered
                ? new[] { Endpoint("sibling", 100), Endpoint(registered, 100) }
                : new[] { Endpoint("sibling", 100) },
            Send = FilterThenState(Ok(State(processId: 100)))
        };

        JsonElement root = Structured(await new MetaDrawTools(client).SetFiltersAsync(
            requested, 0.01, false, false, true, CancellationToken.None));

        // The registry's spelling is used when the window is registered, the caller's otherwise.
        string expected = targetIsRegistered ? registered : requested;
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo(expected));
        Assert.That(AffectedIds(root), Is.EquivalentTo(new[] { expected, "sibling" }));
        Assert.That(client.Calls.Select(call => call.InstanceId), Is.All.EqualTo(requested));
    }

    [TestCaseSource(nameof(NonNumericJsonValues))]
    public async Task SetFilters_WhenTheStateProcessIdIsNotANumber_UsesTheRegistryProcessOfTheTarget(string value)
    {
        var client = new RecordingClient
        {
            Instances = new[]
            {
                Endpoint("other-process", 200),
                Endpoint(InstanceA, 100),
                Endpoint("same-process", 100)
            },
            Send = (instanceId, method, args) => ReplyWithNumbersReplacedBy(value, @"C:\data\AllPSMs.psmtsv")
        };

        CallToolResult result = await new MetaDrawTools(client).SetFiltersAsync(
            InstanceA, 0.01, false, false, true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(result.IsError, Is.Not.True);
        Assert.That(root.GetProperty("filter").GetProperty("maxQValue").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(root.TryGetProperty("stateRevision", out _), Is.False);
        Assert.That(AffectedIds(root), Is.EqualTo(new[] { InstanceA, "same-process" }));
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.True);
    }

    #endregion

    #region Helpers

    private string NewFile(string name)
    {
        string path = Path.Combine(_directory, name);
        File.WriteAllText(path, "test");
        return path;
    }

    private string NewDirectory(string name)
    {
        string path = Path.Combine(_directory, name);
        Directory.CreateDirectory(path);
        return path;
    }

    private static Func<string, string, JsonElement, AgentPipeReply> FilterThenState(AgentPipeReply stateReply)
    {
        return (instanceId, method, args) => method == "set_filters"
            ? Ok(new { filter = FilterSnapshot(0.01) })
            : stateReply;
    }

    private static string[] AffectedIds(JsonElement root)
    {
        return root.GetProperty("affectedInstanceIds").EnumerateArray().Select(item => item.GetString()).ToArray();
    }

    private static AgentInstanceEndpoint Endpoint(string instanceId, int processId, string title = null)
    {
        return new AgentInstanceEndpoint
        {
            InstanceId = instanceId,
            ProcessId = processId,
            PipeName = "pipe-" + instanceId,
            ProtocolVersion = AgentPipeProtocol.Version1,
            ProcessStartTimeUtc = new DateTime(2026, 1, 1, 0, 0, 0, DateTimeKind.Utc),
            RegistryFilePath = $@"C:\registry\{instanceId}.json",
            Title = title
        };
    }

    private static Dictionary<string, object> State(
        string[] queued = null,
        object selected = null,
        long revision = 1,
        int? processId = 42,
        string title = null)
    {
        var state = new Dictionary<string, object>
        {
            ["instanceId"] = InstanceA,
            ["title"] = title,
            ["queuedFiles"] = queued ?? Array.Empty<string>(),
            ["loadedFiles"] = Array.Empty<string>(),
            ["activeTab"] = "PsmAnnotation",
            ["filters"] = FilterSnapshot(0.01),
            ["selected"] = selected,
            ["stateRevision"] = revision
        };

        if (processId.HasValue)
            state["processId"] = processId.Value;

        return state;
    }

    private static object FilterSnapshot(double maxQValue)
    {
        return new { maxQValue, includeDecoys = false, includeContaminants = false, includeAmbiguous = true, scope = "process" };
    }

    private static object FileSnapshot(string path, string kind, bool isQueued, bool isLoaded, string error = null)
    {
        return new { path, kind, isQueued, isLoaded, error };
    }

    private static AgentPipeReply Ok(object result)
    {
        return new AgentPipeReply
        {
            Version = AgentPipeProtocol.Version1,
            Ok = true,
            Result = JsonSerializer.SerializeToElement(result)
        };
    }

    private static AgentPipeReply OkJson(string resultJson)
    {
        using JsonDocument document = JsonDocument.Parse(resultJson);
        return new AgentPipeReply
        {
            Version = AgentPipeProtocol.Version1,
            Ok = true,
            Result = document.RootElement.Clone()
        };
    }

    private static AgentPipeReply Fail(AgentPipeErrorCode code, string message)
    {
        return new AgentPipeReply
        {
            Version = AgentPipeProtocol.Version1,
            Ok = false,
            Error = AgentPipeError.Create(code, message)
        };
    }

    private static JsonElement Structured(CallToolResult result)
    {
        Assert.That(result.StructuredContent.HasValue, Is.True);
        return result.StructuredContent.Value;
    }

    private static string Status(JsonElement root)
    {
        return root.GetProperty("status").GetString();
    }

    private static string Message(JsonElement root)
    {
        return root.GetProperty("message").GetString();
    }

    private sealed class RecordedCall
    {
        public RecordedCall(string instanceId, string method, JsonElement args)
        {
            InstanceId = instanceId;
            Method = method;
            Args = args;
        }

        public string InstanceId { get; }

        public string Method { get; }

        public JsonElement Args { get; }
    }

    /// <summary>
    /// Records every request and answers from the configured delegates. Send answers
    /// synchronously; a null return models an endpoint that produced no reply at all.
    /// </summary>
    private sealed class RecordingClient : IMetaDrawAgentClient
    {
        public List<RecordedCall> Calls { get; } = new();

        public IReadOnlyList<AgentInstanceEndpoint> Instances { get; set; } = Array.Empty<AgentInstanceEndpoint>();

        public Func<CancellationToken, Task<IReadOnlyList<AgentInstanceEndpoint>>> List { get; set; }

        public Func<string, string, JsonElement, AgentPipeReply> Send { get; set; }

        public int ListCalls { get; private set; }

        public Task<IReadOnlyList<AgentInstanceEndpoint>> ListInstancesAsync(CancellationToken cancellationToken = default)
        {
            ListCalls++;
            return List is null ? Task.FromResult(Instances) : List(cancellationToken);
        }

        public Task<AgentPipeReply> SendAsync(
            string instanceId,
            string method,
            JsonElement args,
            CancellationToken cancellationToken = default)
        {
            Calls.Add(new RecordedCall(instanceId, method, args.Clone()));
            if (Send is null)
                throw new InvalidOperationException("No send handler was configured.");

            return Task.FromResult(Send(instanceId, method, args));
        }
    }

    #endregion
}
