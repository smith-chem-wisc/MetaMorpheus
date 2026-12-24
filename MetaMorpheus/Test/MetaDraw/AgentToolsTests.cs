using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using GuiFunctions.MetaDraw.AgentBridge;
using MetaDrawAgentMcp;
using Microsoft.Extensions.DependencyInjection;
using Microsoft.Extensions.Logging.Abstractions;
using Microsoft.Extensions.Options;
using ModelContextProtocol.Protocol;
using ModelContextProtocol.Server;
using NUnit.Framework;

namespace Test.MetaDraw;

[TestFixture]
public class AgentToolsTests
{
    private static readonly string[] ExpectedToolNames =
    {
        "list_instances",
        "get_state",
        "add_files",
        "load_files",
        "unload_files",
        "try_display_psm",
        "select_tab",
        "select_decon_scan",
        "select_chimera_group",
        "get_filters",
        "set_filters"
    };

    private static readonly Dictionary<string, string[]> ExpectedParameters = new(StringComparer.Ordinal)
    {
        ["list_instances"] = Array.Empty<string>(),
        ["get_state"] = new[] { "instanceId" },
        ["add_files"] = new[] { "instanceId", "paths" },
        ["load_files"] = new[] { "instanceId", "paths" },
        ["unload_files"] = new[] { "instanceId", "paths" },
        ["try_display_psm"] = new[] { "instanceId", "resultFilePath", "fileName", "scanNumber", "fullSequence", "precursorCharge" },
        ["select_tab"] = new[] { "instanceId", "tab" },
        ["select_decon_scan"] = new[] { "instanceId", "spectraFile", "scanNumber" },
        ["select_chimera_group"] = new[] { "instanceId", "spectraFile", "ms1Scan", "ms2Scan" },
        ["get_filters"] = new[] { "instanceId" },
        ["set_filters"] = new[] { "instanceId", "maxQValue", "includeDecoys", "includeContaminants", "includeAmbiguous" }
    };

    private readonly List<string> _temporaryFiles = new();

    [TearDown]
    public void TearDown()
    {
        foreach (string file in _temporaryFiles)
        {
            try
            {
                File.Delete(file);
            }
            catch (IOException)
            {
            }
            catch (UnauthorizedAccessException)
            {
            }
        }

        _temporaryFiles.Clear();
    }

    [Test]
    public void ToolSurface_ExposesExactlyTheElevenNamedToolsAndParameters()
    {
        MethodInfo[] methods = GetToolMethods();

        Assert.That(methods, Has.Length.EqualTo(11));
        Assert.That(
            methods.Select(method => method.GetCustomAttribute<McpServerToolAttribute>().Name),
            Is.EquivalentTo(ExpectedToolNames));

        foreach (MethodInfo method in methods)
        {
            string name = method.GetCustomAttribute<McpServerToolAttribute>().Name;
            string[] parameterNames = method.GetParameters()
                .Where(parameter => parameter.ParameterType != typeof(CancellationToken))
                .Select(parameter => parameter.Name)
                .ToArray();

            Assert.That(parameterNames, Is.EquivalentTo(ExpectedParameters[name]), name);
            Assert.That(method.ReturnType, Is.EqualTo(typeof(Task<CallToolResult>)), name);

            if (name != "list_instances")
            {
                Assert.That(parameterNames, Does.Contain("instanceId"), $"{name} must require an explicit instanceId.");
            }
        }
    }

    [Test]
    public void SdkDiscovery_RegistersOnlyTheBoundedToolSurface()
    {
        var services = new ServiceCollection();
        services.AddSingleton<IMetaDrawAgentClient>(new FakeAgentClient());
        services.AddSingleton<MetaDrawTools>();
        services.AddMcpServer().WithToolsFromAssembly(typeof(MetaDrawTools).Assembly);

        using ServiceProvider provider = services.BuildServiceProvider();
        McpServerTool[] tools = provider.GetServices<McpServerTool>().ToArray();

        Assert.That(tools.Select(tool => tool.ProtocolTool.Name), Is.EquivalentTo(ExpectedToolNames));
    }

    [Test]
    public void SdkInputSchemas_RequireInstanceIdExceptForDiscoveryAndMakeLoadPathsOptional()
    {
        var services = new ServiceCollection();
        services.AddSingleton<IMetaDrawAgentClient>(new FakeAgentClient());
        services.AddSingleton<MetaDrawTools>();
        services.AddMcpServer().WithToolsFromAssembly(typeof(MetaDrawTools).Assembly);

        using ServiceProvider provider = services.BuildServiceProvider();
        McpServerOptions options = provider.GetRequiredService<IOptions<McpServerOptions>>().Value;
        Dictionary<string, McpServerTool> tools = options.ToolCollection.ToDictionary(tool => tool.ProtocolTool.Name);

        foreach (string name in ExpectedToolNames.Where(name => name != "list_instances"))
        {
            string[] required = tools[name].ProtocolTool.InputSchema
                .GetProperty("required")
                .EnumerateArray()
                .Select(item => item.GetString())
                .ToArray();

            Assert.That(required, Does.Contain("instanceId"), name);
        }

        JsonElement discoverySchema = tools["list_instances"].ProtocolTool.InputSchema;
        Assert.That(discoverySchema.GetProperty("properties").TryGetProperty("instanceId", out _), Is.False);

        JsonElement loadSchema = tools["load_files"].ProtocolTool.InputSchema;
        Assert.That(
            loadSchema.GetProperty("required").EnumerateArray().Select(item => item.GetString()),
            Is.EquivalentTo(new[] { "instanceId" }));
        Assert.That(loadSchema.GetProperty("properties").TryGetProperty("paths", out _), Is.True);
    }

    [Test]
    public async Task SdkProtocolInvocation_ResolvesInjectedClientAndReturnsStructuredContent()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[] { Endpoint("instance-a", 42, "SDK Title") },
            SendHandler = (instanceId, method, args, cancellationToken) =>
                Task.FromResult(Success(State(revision: 11)))
        };

        var services = new ServiceCollection();
        services.AddSingleton<IMetaDrawAgentClient>(fake);
        services.AddSingleton<MetaDrawTools>();
        services.AddMcpServer().WithToolsFromAssembly(typeof(MetaDrawTools).Assembly);

        using ServiceProvider provider = services.BuildServiceProvider();
        McpServerOptions options = provider.GetRequiredService<IOptions<McpServerOptions>>().Value;
        McpServerTool tool = options.ToolCollection.Single(item => item.ProtocolTool.Name == "get_state");

        await using McpServer server = McpServer.Create(
            new StreamServerTransport(new MemoryStream(), new MemoryStream()),
            options,
            NullLoggerFactory.Instance,
            provider);

        var parameters = new CallToolRequestParams
        {
            Name = "get_state",
            Arguments = new Dictionary<string, JsonElement>
            {
                ["instanceId"] = JsonSerializer.SerializeToElement("instance-a")
            }
        };
        var context = new RequestContext<CallToolRequestParams>(
            server,
            new JsonRpcRequest { Method = "tools/call" },
            parameters)
        {
            Services = provider
        };

        CallToolResult result = await tool.InvokeAsync(context, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("title").GetString(), Is.EqualTo("SDK Title"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(11));
        Assert.That(result.Content, Has.Count.EqualTo(1));
        Assert.That(((TextContentBlock)result.Content[0]).Text, Does.Contain("\"stateRevision\":11"));
        Assert.That(fake.ListCalls, Is.EqualTo(1));
        Assert.That(fake.Calls.Single().InstanceId, Is.EqualTo("instance-a"));
        Assert.That(fake.Calls.Single().Method, Is.EqualTo("get_state"));
    }

    [Test]
    public void ToolSurface_HasNoBulkResultOrGenericExecuteApi()
    {
        MethodInfo[] publicMethods = typeof(MetaDrawTools)
            .GetMethods(BindingFlags.Public | BindingFlags.Instance | BindingFlags.DeclaredOnly);

        string[] forbiddenMethodFragments =
        {
            "ListPsms",
            "SearchPsm",
            "QueryPsm",
            "Execute",
            "RunCommand",
            "Paged",
            "PagePsm"
        };

        foreach (MethodInfo method in publicMethods)
        {
            foreach (string fragment in forbiddenMethodFragments)
            {
                Assert.That(method.Name.Contains(fragment, StringComparison.OrdinalIgnoreCase), Is.False, method.Name);
            }
        }

        foreach (MethodInfo method in GetToolMethods())
        {
            string name = method.GetCustomAttribute<McpServerToolAttribute>().Name;
            Assert.That(name, Does.Not.Contain("psm_list"));
            Assert.That(name, Does.Not.Contain("search"));
            Assert.That(name, Does.Not.Contain("execute"));
            Assert.That(name, Does.Not.Contain("query"));

            foreach (ParameterInfo parameter in method.GetParameters())
            {
                Assert.That(parameter.Name, Is.Not.EqualTo("psms"));
                Assert.That(parameter.Name, Is.Not.EqualTo("offset"));
                Assert.That(parameter.Name, Is.Not.EqualTo("limit"));
                Assert.That(parameter.Name, Is.Not.EqualTo("page"));
            }
        }
    }

    [Test]
    public async Task ListInstances_ReturnsEndpointMetadataAndSkipsStaleStateSnapshots()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[]
            {
                Endpoint("instance-a", 100, "MetaDraw - A"),
                Endpoint("instance-b", 100, "MetaDraw - B")
            },
            SendHandler = (instanceId, method, args, cancellationToken) =>
            {
                Assert.That(method, Is.EqualTo("get_state"));
                return Task.FromResult(instanceId == "instance-a"
                    ? Success(State(queued: new[] { @"C:\data\input.mzML" }, loaded: new[] { @"C:\data\result.psmtsv" }, revision: 7))
                    : Failure(AgentPipeErrorCode.StaleInstance, "The endpoint is stale."));
            }
        };

        CallToolResult result = await new MetaDrawTools(fake).ListInstancesAsync(CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(result.IsError, Is.Not.True);
        Assert.That(root.GetProperty("instances").GetArrayLength(), Is.EqualTo(2));

        JsonElement live = root.GetProperty("instances")[0];
        Assert.That(live.GetProperty("instanceId").GetString(), Is.EqualTo("instance-a"));
        Assert.That(live.GetProperty("title").GetString(), Is.EqualTo("MetaDraw - A"));
        Assert.That(live.GetProperty("processId").GetInt32(), Is.EqualTo(100));
        Assert.That(live.GetProperty("pipeName").GetString(), Is.EqualTo("pipe-instance-a"));
        Assert.That(live.GetProperty("protocolVersion").GetInt32(), Is.EqualTo(1));
        Assert.That(live.GetProperty("state").GetProperty("title").GetString(), Is.EqualTo("MetaDraw - A"));
        Assert.That(live.GetProperty("state").GetProperty("queuedFiles")[0].GetString(), Is.EqualTo(@"C:\data\input.mzML"));
        Assert.That(live.GetProperty("state").GetProperty("loadedFiles")[0].GetString(), Is.EqualTo(@"C:\data\result.psmtsv"));
        Assert.That(live.GetProperty("state").GetProperty("stateRevision").GetInt64(), Is.EqualTo(7));
        Assert.That(live.GetProperty("state").TryGetProperty("files", out _), Is.False);
        Assert.That(live.GetProperty("state").TryGetProperty("psms", out _), Is.False);

        JsonElement stale = root.GetProperty("instances")[1];
        Assert.That(stale.GetProperty("instanceId").GetString(), Is.EqualTo("instance-b"));
        Assert.That(stale.GetProperty("state").ValueKind, Is.EqualTo(JsonValueKind.Null));
        Assert.That(stale.GetProperty("stateError").GetProperty("code").GetString(), Is.EqualTo("StaleInstance"));
        Assert.That(stale.TryGetProperty("stateRevision", out _), Is.False);

        Assert.That(fake.Calls.Select(call => call.Method), Is.EqualTo(new[] { "get_state", "get_state" }));
    }

    [Test]
    public async Task GetState_ReturnsLiveTitleAndForwardsStatusAndStateRevision()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[] { Endpoint("instance-a", 42, "MetaDraw - Live Title") },
            SendHandler = (instanceId, method, args, cancellationToken) =>
                Task.FromResult(Success(State(activeTab: "ChimeraAnalysis", revision: 42)))
        };

        CallToolResult result = await new MetaDrawTools(fake).GetStateAsync("instance-a", CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo("instance-a"));
        Assert.That(root.GetProperty("title").GetString(), Is.EqualTo("MetaDraw - Live Title"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(42));
        Assert.That(root.GetProperty("state").GetProperty("title").GetString(), Is.EqualTo("MetaDraw - Live Title"));
        Assert.That(root.GetProperty("state").GetProperty("activeTab").GetString(), Is.EqualTo("ChimeraAnalysis"));
        Assert.That(fake.ListCalls, Is.EqualTo(1));
        Assert.That(fake.Calls.Single().InstanceId, Is.EqualTo("instance-a"));
        Assert.That(fake.Calls.Single().Method, Is.EqualTo("get_state"));
    }

    [Test]
    public async Task GetState_WhenTargetIsNotLive_ReturnsStaleInstanceWithoutForwarding()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[] { Endpoint("instance-b", 42, "Other Window") },
            SendHandler = (instanceId, method, args, cancellationToken) =>
                throw new InvalidOperationException("The stale target must not be queried.")
        };

        CallToolResult result = await new MetaDrawTools(fake).GetStateAsync("instance-a", CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("StaleInstance"));
        Assert.That(result.IsError, Is.True);
        Assert.That(fake.ListCalls, Is.EqualTo(1));
        Assert.That(fake.Calls, Is.Empty);
    }

    [Test]
    public async Task Tools_ForwardOnlyToTheRequestedInstance()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[] { Endpoint("instance-a", 42, "Title A") },
            SendHandler = (instanceId, method, args, cancellationToken) =>
                Task.FromResult(method == "get_state"
                    ? Success(State())
                    : Success(Compact(state: State())))
        };

        var tools = new MetaDrawTools(fake);

        await tools.GetStateAsync("instance-a", CancellationToken.None);
        await tools.GetFiltersAsync("instance-b", CancellationToken.None);
        await tools.SelectTabAsync("instance-c", "PsmAnnotation", CancellationToken.None);

        Assert.That(
            fake.Calls.Select(call => (call.InstanceId, call.Method)),
            Is.EqualTo(new[]
            {
                ("instance-a", "get_state"),
                ("instance-b", "get_filters"),
                ("instance-c", "select_tab")
            }));
    }

    [Test]
    public async Task LoadFiles_WhenPathsOmitted_LoadsTheQueuedPathsFromGetState()
    {
        string queuedPath = CreateTemporaryFile(".psmtsv");
        var fake = new FakeAgentClient
        {
            SendHandler = (instanceId, method, args, cancellationToken) => method switch
            {
                "get_state" => Task.FromResult(Success(State(queued: new[] { queuedPath }, revision: 3))),
                "load_files" => Task.FromResult(Success(Compact(
                    value: new[] { FileSnapshot(queuedPath, true, true) },
                    state: State(queued: new[] { queuedPath }, loaded: new[] { queuedPath }, revision: 4)))),
                _ => throw new InvalidOperationException($"Unexpected method {method}")
            }
        };

        CallToolResult result = await new MetaDrawTools(fake).LoadFilesAsync("instance-a", null, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(4));
        Assert.That(root.GetProperty("files")[0].GetProperty("path").GetString(), Is.EqualTo(Path.GetFullPath(queuedPath)));

        Assert.That(fake.Calls.Select(call => call.Method), Is.EqualTo(new[] { "get_state", "load_files" }));
        Assert.That(fake.Calls.All(call => call.Method != "add_files"), Is.True);
        Assert.That(fake.Calls[1].Args.GetProperty("paths")[0].GetString(), Is.EqualTo(Path.GetFullPath(queuedPath)));
    }

    [Test]
    public async Task LoadFiles_WhenQueueIsEmpty_RejectsWithoutAddingOrLoading()
    {
        var fake = new FakeAgentClient
        {
            SendHandler = (instanceId, method, args, cancellationToken) =>
                Task.FromResult(Success(State(queued: Array.Empty<string>())))
        };

        CallToolResult result = await new MetaDrawTools(fake).LoadFilesAsync("instance-a", Array.Empty<string>(), CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("InvalidInput"));
        Assert.That(result.IsError, Is.True);
        Assert.That(root.GetProperty("message").GetString(), Does.Contain("queued"));
        Assert.That(fake.Calls.Select(call => call.Method), Is.EqualTo(new[] { "get_state" }));
        Assert.That(fake.Calls.All(call => call.Method != "add_files"), Is.True);
        Assert.That(fake.Calls.All(call => call.Method != "load_files"), Is.True);
    }

    [Test]
    public async Task TryDisplayPsm_UsesTheSubsequentStateSnapshotForTheExactSourcePath()
    {
        string resultPath = CreateTemporaryFile(".psmtsv");
        var selected = new
        {
            resultFilePath = resultPath,
            fileName = "input",
            scanNumber = 12,
            fullSequence = "PEPTIDE",
            precursorCharge = 2
        };
        var fake = new FakeAgentClient
        {
            SendHandler = (instanceId, method, args, cancellationToken) => method switch
            {
                "try_display_psm" => Task.FromResult(Success(Compact(
                    selected: new { fileName = "input", ms2ScanNumber = 12, fullSequence = "PEPTIDE", precursorCharge = 2 },
                    state: State(selected: selected, revision: 8)))),
                "get_state" => Task.FromResult(Success(State(activeTab: "PsmAnnotation", selected: selected, revision: 8))),
                _ => throw new InvalidOperationException($"Unexpected method {method}")
            }
        };

        CallToolResult result = await new MetaDrawTools(fake).TryDisplayPsmAsync(
            "instance-a", resultPath, "input", 12, "PEPTIDE", 2, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("instanceId").GetString(), Is.EqualTo("instance-a"));
        Assert.That(root.GetProperty("activeTab").GetString(), Is.EqualTo("PsmAnnotation"));
        Assert.That(root.GetProperty("selected").GetProperty("resultFilePath").GetString(), Is.EqualTo(Path.GetFullPath(resultPath)));
        Assert.That(root.GetProperty("selected").GetProperty("fileName").GetString(), Is.EqualTo("input"));
        Assert.That(root.GetProperty("selected").GetProperty("scanNumber").GetInt32(), Is.EqualTo(12));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(8));
        Assert.That(root.TryGetProperty("psms", out _), Is.False);
        Assert.That(root.GetProperty("selected").ValueKind, Is.EqualTo(JsonValueKind.Object));
        Assert.That(fake.Calls.Select(call => call.Method), Is.EqualTo(new[] { "try_display_psm", "get_state" }));
        Assert.That(fake.Calls[0].Args.GetProperty("resultFilePath").GetString(), Is.EqualTo(Path.GetFullPath(resultPath)));
    }

    [Test]
    public async Task TryDisplayPsm_ForwardsSelectionErrorsWithoutRequestingState()
    {
        string resultPath = CreateTemporaryFile(".psmtsv");
        var fake = new FakeAgentClient
        {
            SendHandler = (instanceId, method, args, cancellationToken) =>
                Task.FromResult(Failure(AgentPipeErrorCode.Ambiguous, "More than one PSM matched."))
        };

        CallToolResult result = await new MetaDrawTools(fake).TryDisplayPsmAsync(
            "instance-a", resultPath, "input", 12, "PEPTIDE", 2, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ambiguous"));
        Assert.That(root.GetProperty("message").GetString(), Is.EqualTo("More than one PSM matched."));
        Assert.That(result.IsError, Is.True);
        Assert.That(fake.Calls.Select(call => call.Method), Is.EqualTo(new[] { "try_display_psm" }));
    }

    [Test]
    public async Task ProtocolErrors_AreForwardedWithTheOriginalStatusAndMessage()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[] { Endpoint("instance-a", 42, "Title A") },
            SendHandler = (instanceId, method, args, cancellationToken) =>
                Task.FromResult(method == "get_filters"
                    ? Failure(AgentPipeErrorCode.FilteredOut, "The selection is filtered out.")
                    : Failure(AgentPipeErrorCode.NotFound, "No such instance."))
        };

        var tools = new MetaDrawTools(fake);

        CallToolResult filters = await tools.GetFiltersAsync("instance-a", CancellationToken.None);
        CallToolResult state = await tools.GetStateAsync("instance-a", CancellationToken.None);

        Assert.That(Status(Structured(filters)), Is.EqualTo("FilteredOut"));
        Assert.That(Structured(filters).GetProperty("message").GetString(), Is.EqualTo("The selection is filtered out."));
        Assert.That(filters.IsError, Is.True);

        Assert.That(Status(Structured(state)), Is.EqualTo("NotFound"));
        Assert.That(Structured(state).GetProperty("message").GetString(), Is.EqualTo("No such instance."));
        Assert.That(state.IsError, Is.True);
    }

    [Test]
    public async Task SetFilters_ReturnsProcessGlobalWarningAndSameProcessAffectedInstances()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[]
            {
                Endpoint("instance-a", 100, "MetaDraw - A"),
                Endpoint("instance-b", 100, "MetaDraw - B"),
                Endpoint("instance-c", 200, "MetaDraw - C")
            },
            SendHandler = (instanceId, method, args, cancellationToken) => method switch
            {
                "set_filters" => Task.FromResult(Success(Compact(
                    filter: new { maxQValue = 0.02, includeDecoys = true, includeContaminants = false, includeAmbiguous = true, scope = "process" },
                    state: State(processId: 100, revision: 9)))),
                "get_state" => Task.FromResult(Success(State(processId: 100, revision: 10))),
                _ => throw new InvalidOperationException($"Unexpected method {method}")
            }
        };

        CallToolResult result = await new MetaDrawTools(fake).SetFiltersAsync(
            "instance-a", 0.02, includeDecoys: true, includeContaminants: false, includeAmbiguous: true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("processGlobalWarning").GetBoolean(), Is.True);
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.True);
        Assert.That(
            root.GetProperty("affectedInstanceIds").EnumerateArray().Select(item => item.GetString()),
            Is.EquivalentTo(new[] { "instance-a", "instance-b" }));
        Assert.That(root.GetProperty("filter").GetProperty("maxQValue").GetDouble(), Is.EqualTo(0.02));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(10));

        Assert.That(fake.Calls.Select(call => call.Method), Is.EqualTo(new[] { "set_filters", "get_state" }));
        Assert.That(fake.Calls.All(call => call.InstanceId == "instance-a"), Is.True);
        Assert.That(fake.Calls[0].Args.GetProperty("scope").GetString(), Is.EqualTo("process"));
        Assert.That(fake.Calls[0].Args.GetProperty("maxQValue").GetDouble(), Is.EqualTo(0.02));
        Assert.That(fake.ListCalls, Is.EqualTo(1));
    }

    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(-0.01)]
    [TestCase(1.01)]
    public async Task SetFilters_RejectsInvalidQValuesWithoutForwarding(double maxQValue)
    {
        var fake = new FakeAgentClient();
        var tools = new MetaDrawTools(fake);

        CallToolResult result = await tools.SetFiltersAsync(
            "instance-a", maxQValue, includeDecoys: false, includeContaminants: false, includeAmbiguous: true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("InvalidInput"));
        Assert.That(root.GetProperty("processGlobalWarning").GetBoolean(), Is.True);
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.False);
        Assert.That(root.GetProperty("affectedInstanceIds").GetArrayLength(), Is.EqualTo(0));
        Assert.That(fake.Calls, Is.Empty);
        Assert.That(fake.ListCalls, Is.EqualTo(0));
    }

    [Test]
    public async Task SetFilters_WhenTargetIsStale_DoesNotRedirectToAnotherInstance()
    {
        var fake = new FakeAgentClient
        {
            Instances = new[] { Endpoint("instance-b", 100) },
            SendHandler = (instanceId, method, args, cancellationToken) =>
                Task.FromResult(Failure(AgentPipeErrorCode.StaleInstance, "The target instance is stale."))
        };

        CallToolResult result = await new MetaDrawTools(fake).SetFiltersAsync(
            "instance-a", 0.01, includeDecoys: false, includeContaminants: false, includeAmbiguous: true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("StaleInstance"));
        Assert.That(root.GetProperty("processGlobalWarning").GetBoolean(), Is.True);
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.False);
        Assert.That(root.GetProperty("affectedInstanceIds").GetArrayLength(), Is.EqualTo(0));
        Assert.That(fake.Calls.Count, Is.EqualTo(1));
        Assert.That(fake.Calls[0].InstanceId, Is.EqualTo("instance-a"));
        Assert.That(fake.ListCalls, Is.EqualTo(0));
    }

    [Test]
    public async Task SetFilters_WhenAffectedListFails_ReportsIncompleteWithStateRevision()
    {
        var fake = new FakeAgentClient
        {
            SendHandler = (instanceId, method, args, cancellationToken) => method switch
            {
                "set_filters" => Task.FromResult(Success(Compact(
                    filter: new { maxQValue = 0.03, includeDecoys = false, includeContaminants = false, includeAmbiguous = true, scope = "process" },
                    state: State(processId: 100, revision: 11)))),
                "get_state" => Task.FromResult(Success(State(processId: 100, revision: 12))),
                _ => throw new InvalidOperationException($"Unexpected method {method}")
            },
            ListHandler = cancellationToken => throw new IOException("Instance discovery failed.")
        };

        CallToolResult result = await new MetaDrawTools(fake).SetFiltersAsync(
            "instance-a", 0.03, includeDecoys: false, includeContaminants: false, includeAmbiguous: true, CancellationToken.None);

        JsonElement root = Structured(result);
        Assert.That(Status(root), Is.EqualTo("Ok"));
        Assert.That(root.GetProperty("stateRevision").GetInt64(), Is.EqualTo(12));
        Assert.That(root.GetProperty("processGlobalWarning").GetBoolean(), Is.True);
        Assert.That(root.GetProperty("affectedInstancesComplete").GetBoolean(), Is.False);
        Assert.That(
            root.GetProperty("affectedInstanceIds").EnumerateArray().Select(item => item.GetString()),
            Is.EquivalentTo(new[] { "instance-a" }));
        Assert.That(fake.Calls.Select(call => call.Method), Is.EqualTo(new[] { "set_filters", "get_state" }));
        Assert.That(fake.ListCalls, Is.EqualTo(1));
    }

    [Test]
    public async Task InvalidPathsScansTabsAndPsmIdentifiers_AreRejectedBeforeForwarding()
    {
        var fake = new FakeAgentClient();
        var tools = new MetaDrawTools(fake);
        string missingPath = Path.Combine(Path.GetTempPath(), Guid.NewGuid().ToString("N") + ".psmtsv");
        string existingPath = CreateTemporaryFile(".psmtsv");

        Assert.That(Status(Structured(await tools.AddFilesAsync("instance-a", new[] { missingPath }, CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.AddFilesAsync("instance-a", Array.Empty<string>(), CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.UnloadFilesAsync("instance-a", Array.Empty<string>(), CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.SelectTabAsync("instance-a", "NotATab", CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.SelectDeconScanAsync("instance-a", existingPath, 0, CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.SelectChimeraGroupAsync("instance-a", existingPath, 0, 2, CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.TryDisplayPsmAsync("instance-a", existingPath, "input", 0, "PEPTIDE", 2, CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.TryDisplayPsmAsync("instance-a", existingPath, "input", 1, "", 2, CancellationToken.None))), Is.EqualTo("InvalidInput"));
        Assert.That(Status(Structured(await tools.TryDisplayPsmAsync("instance-a", existingPath, "input", 1, "PEPTIDE", 0, CancellationToken.None))), Is.EqualTo("InvalidInput"));

        Assert.That(fake.Calls, Is.Empty);
    }

    [Test]
    public void MetaDrawTabNames_MatchTheBridgeAgentTabIds()
    {
        string[] toolTabNames = Enum.GetNames(typeof(MetaDrawTab)).OrderBy(name => name, StringComparer.Ordinal).ToArray();
        string[] bridgeTabNames = Enum.GetNames(typeof(AgentTabId)).OrderBy(name => name, StringComparer.Ordinal).ToArray();

        Assert.That(toolTabNames, Is.EqualTo(bridgeTabNames));
    }

    [Test]
    public void RegistryEndpoint_ParsesTitleFromExistingEntryJson()
    {
        string directory = Path.Combine(Path.GetTempPath(), "metadraw-agent-title-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(directory);

        try
        {
            string instanceId = Guid.NewGuid().ToString("D");
            string registryPath = Path.Combine(directory, instanceId + ".json");
            File.WriteAllText(registryPath, JsonSerializer.Serialize(new
            {
                instanceId,
                processId = 1234,
                processStartTimeUtc = new DateTime(2026, 1, 1, 0, 0, 0, DateTimeKind.Utc),
                pipeName = "pipe-title",
                protocolVersion = AgentPipeProtocol.Version1,
                title = "MetaDraw - Registry Title"
            }));

            var client = new MetaDrawPipeClient(new MetaDrawPipeClientOptions { RegistryDirectory = directory });
            MethodInfo readEndpoint = typeof(MetaDrawPipeClient).GetMethod(
                "TryReadEndpoint",
                BindingFlags.NonPublic | BindingFlags.Instance);
            var endpoint = (AgentInstanceEndpoint)readEndpoint.Invoke(client, new object[] { registryPath });

            Assert.That(endpoint, Is.Not.Null);
            Assert.That(endpoint.InstanceId, Is.EqualTo(instanceId));
            Assert.That(endpoint.Title, Is.EqualTo("MetaDraw - Registry Title"));
        }
        finally
        {
            try
            {
                Directory.Delete(directory, true);
            }
            catch (IOException)
            {
            }
            catch (UnauthorizedAccessException)
            {
            }
        }
    }

    [Test]
    public void Tools_ObserveCancellationForRequestsAndDiscovery()
    {
        var fake = new FakeAgentClient
        {
            SendHandler = (instanceId, method, args, cancellationToken) =>
            {
                cancellationToken.ThrowIfCancellationRequested();
                return Task.FromResult(Success(State()));
            },
            ListHandler = cancellationToken =>
            {
                cancellationToken.ThrowIfCancellationRequested();
                return Task.FromResult<IReadOnlyList<AgentInstanceEndpoint>>(Array.Empty<AgentInstanceEndpoint>());
            }
        };
        var tools = new MetaDrawTools(fake);

        using var requestCancellation = new CancellationTokenSource();
        requestCancellation.Cancel();
        Assert.ThrowsAsync<OperationCanceledException>(
            () => tools.GetFiltersAsync("instance-a", requestCancellation.Token));
        Assert.That(fake.Calls.Single().CancellationToken.IsCancellationRequested, Is.True);

        using var discoveryCancellation = new CancellationTokenSource();
        discoveryCancellation.Cancel();
        Assert.ThrowsAsync<OperationCanceledException>(
            () => tools.ListInstancesAsync(discoveryCancellation.Token));
        Assert.That(fake.ListToken.IsCancellationRequested, Is.True);
    }

    private static MethodInfo[] GetToolMethods()
    {
        return typeof(MetaDrawTools)
            .GetMethods(BindingFlags.Public | BindingFlags.Instance | BindingFlags.DeclaredOnly)
            .Where(method => method.GetCustomAttribute<McpServerToolAttribute>() != null)
            .ToArray();
    }

    private string CreateTemporaryFile(string extension)
    {
        string path = Path.Combine(Path.GetTempPath(), "metadraw-agent-tools-" + Guid.NewGuid().ToString("N") + extension);
        File.WriteAllText(path, "test");
        _temporaryFiles.Add(path);
        return path;
    }

    private static AgentInstanceEndpoint Endpoint(string instanceId, int processId, string title = null)
    {
        return new AgentInstanceEndpoint
        {
            InstanceId = instanceId,
            ProcessId = processId,
            PipeName = "pipe-" + instanceId,
            ProtocolVersion = 1,
            ProcessStartTimeUtc = new DateTime(2026, 1, 1, 0, 0, 0, DateTimeKind.Utc),
            RegistryFilePath = $@"C:\registry\{instanceId}.json",
            Title = title
        };
    }

    private static object State(
        string[] queued = null,
        string[] loaded = null,
        string activeTab = "PsmAnnotation",
        object selected = null,
        long revision = 1,
        int processId = 42)
    {
        return new
        {
            instanceId = "instance-a",
            processId,
            title = (string)null,
            queuedFiles = queued ?? Array.Empty<string>(),
            loadedFiles = loaded ?? Array.Empty<string>(),
            files = Array.Empty<object>(),
            activeTab,
            filters = new
            {
                maxQValue = 0.01,
                includeDecoys = false,
                includeContaminants = false,
                includeAmbiguous = true,
                scope = "process"
            },
            selected,
            stateRevision = revision
        };
    }

    private static object Compact(
        object value = null,
        object state = null,
        object filter = null,
        object selected = null,
        string status = "Ok",
        string message = "")
    {
        return new
        {
            status,
            message,
            value,
            file = (object)null,
            filter,
            selected,
            state
        };
    }

    private static object FileSnapshot(string path, bool isQueued, bool isLoaded)
    {
        return new
        {
            path,
            kind = "result",
            isQueued,
            isLoaded,
            error = (string)null
        };
    }

    private static AgentPipeReply Success(object result)
    {
        return new AgentPipeReply
        {
            Version = AgentPipeProtocol.Version1,
            Ok = true,
            Result = JsonSerializer.SerializeToElement(result)
        };
    }

    private static AgentPipeReply Failure(AgentPipeErrorCode code, string message)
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

    private sealed class FakeAgentClient : IMetaDrawAgentClient
    {
        public List<Call> Calls { get; } = new();

        public IReadOnlyList<AgentInstanceEndpoint> Instances { get; set; } = Array.Empty<AgentInstanceEndpoint>();

        public Func<string, string, JsonElement, CancellationToken, Task<AgentPipeReply>> SendHandler { get; set; }

        public Func<CancellationToken, Task<IReadOnlyList<AgentInstanceEndpoint>>> ListHandler { get; set; }

        public int ListCalls { get; private set; }

        public CancellationToken ListToken { get; private set; }

        public Task<IReadOnlyList<AgentInstanceEndpoint>> ListInstancesAsync(CancellationToken cancellationToken = default)
        {
            ListCalls++;
            ListToken = cancellationToken;
            return ListHandler is null
                ? Task.FromResult(Instances ?? Array.Empty<AgentInstanceEndpoint>())
                : ListHandler(cancellationToken);
        }

        public Task<AgentPipeReply> SendAsync(
            string instanceId,
            string method,
            JsonElement args,
            CancellationToken cancellationToken = default)
        {
            Calls.Add(new Call(instanceId, method, args.Clone(), cancellationToken));
            if (SendHandler is null)
                throw new InvalidOperationException("No send handler was configured.");

            return SendHandler(instanceId, method, args, cancellationToken);
        }
    }

    private sealed class Call
    {
        public Call(string instanceId, string method, JsonElement args, CancellationToken cancellationToken)
        {
            InstanceId = instanceId;
            Method = method;
            Args = args;
            CancellationToken = cancellationToken;
        }

        public string InstanceId { get; }

        public string Method { get; }

        public JsonElement Args { get; }

        public CancellationToken CancellationToken { get; }
    }
}
