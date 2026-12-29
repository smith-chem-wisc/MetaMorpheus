using System;
using System.Collections.Generic;
using System.Text;
using System.Text.Json;
using GuiFunctions.MetaDraw.AgentBridge;
using NUnit.Framework;

namespace Test.MetaDraw;

[TestFixture]
public class AgentContractsTests
{
    [Test]
    public void RequestAndSnapshot_RoundTripWithoutGuiObjectsOrPsmCollections()
    {
        var request = new AgentRequest
        {
            Version = AgentProtocol.Version1,
            Id = "request-1",
            InstanceId = "instance-a",
            Method = "get_state",
            Args = JsonDocument.Parse("{\"includeFilters\":true}").RootElement
        };
        var snapshot = new AgentInstanceSnapshot
        {
            InstanceId = "instance-a",
            ProcessId = 42,
            Title = "MetaDraw",
            QueuedFiles = new[] { "C:\\data\\input.mzML" },
            LoadedFiles = new[] { "C:\\data\\input.mzML" },
            ActiveTab = AgentTabId.PsmAnnotation,
            Filters = new AgentFilterSnapshot { MaxQValue = 0.01, IncludeDecoys = false },
            Selected = new SelectedPsmIdentity { ResultFilePath = "C:\\data\\results.psmtsv", FileName = "input", ScanNumber = 12, FullSequence = "PEPTIDE", PrecursorCharge = 2 },
            StateRevision = 7
        };

        var json = JsonSerializer.Serialize(new { request, snapshot });
        var roundTrip = JsonSerializer.Deserialize<JsonElement>(json);

        Assert.That(roundTrip.GetProperty("request").GetProperty("id").GetString(), Is.EqualTo("request-1"));
        Assert.That(roundTrip.GetProperty("snapshot").GetProperty("instanceId").GetString(), Is.EqualTo("instance-a"));
        Assert.That(roundTrip.GetProperty("snapshot").GetProperty("loadedFiles").GetArrayLength(), Is.EqualTo(1));
        Assert.That(roundTrip.GetProperty("snapshot").GetProperty("stateRevision").GetInt64(), Is.EqualTo(7));
    }

    [Test]
    public void RequestValidation_ReportsExplicitStatuses()
    {
        Assert.That(AgentProtocol.ValidateRequest(new AgentRequest { Version = 999, Id = "id", InstanceId = "instance", Method = "get_state" }).Code,
            Is.EqualTo(AgentStatusCode.Unsupported));
        Assert.That(AgentProtocol.ValidateRequest(new AgentRequest { Version = 1, Id = "", InstanceId = "instance", Method = "get_state" }).Code,
            Is.EqualTo(AgentStatusCode.InvalidInput));
        Assert.That(AgentProtocol.ValidateRequest(new AgentRequest { Version = 1, Id = "id", InstanceId = "", Method = "get_state" }).Code,
            Is.EqualTo(AgentStatusCode.InvalidInput));
        Assert.That(AgentProtocol.ValidateRequest(new AgentRequest { Version = 1, Id = "id", InstanceId = "instance", Method = "" }).Code,
            Is.EqualTo(AgentStatusCode.InvalidInput));
    }

    [TestCase(-1, AgentStatusCode.InvalidInput)]
    [TestCase(0, AgentStatusCode.InvalidInput)]
    [TestCase(AgentProtocol.MaxFrameBytes + 1, AgentStatusCode.InvalidInput)]
    [TestCase(1, AgentStatusCode.Ok)]
    public void FrameLengthValidation_EnforcesPositiveOneMiBBound(int length, AgentStatusCode expected)
    {
        Assert.That(AgentProtocol.ValidateFrameLength(length).Code, Is.EqualTo(expected));
    }

    [Test]
    public void ParseRequest_ReportsMalformedAndUnsupportedPayloads()
    {
        Assert.That(AgentProtocol.TryParseRequest(Encoding.UTF8.GetBytes("not-json"), out _, out var malformed).Code,
            Is.EqualTo(AgentStatusCode.InvalidInput));

        var unsupported = Encoding.UTF8.GetBytes("{\"version\":999,\"id\":\"id\",\"instanceId\":\"instance\",\"method\":\"get_state\"}");
        Assert.That(AgentProtocol.TryParseRequest(unsupported, out _, out var versionError).Code,
            Is.EqualTo(AgentStatusCode.Unsupported));
        Assert.That(malformed.Message, Is.Not.Empty);
        Assert.That(versionError.Message, Is.Not.Empty);
    }

    private const string RequiredFilterFields = "Required fields: maxQValue, includeDecoys, includeContaminants, includeAmbiguous.";

    [TestCase("{\"maxQValue\":1}", "includeDecoys, includeContaminants, includeAmbiguous")]
    [TestCase("{}", "maxQValue, includeDecoys, includeContaminants, includeAmbiguous")]
    [TestCase("{\"includeDecoys\":true,\"includeContaminants\":true,\"includeAmbiguous\":true}", "maxQValue")]
    [TestCase("{\"maxQValue\":0.5,\"includeDecoys\":true,\"includeAmbiguous\":true,\"scope\":\"process\"}", "includeContaminants")]
    public void SetFiltersArguments_ThatOmitARequiredField_AreRejectedInsteadOfDefaulted(string args, string missing)
    {
        // The same steps a set_filters request takes: the frame is parsed into a request and its
        // arguments are then read as a filter snapshot.
        AgentRequest request = JsonSerializer.Deserialize<AgentRequest>(
            "{\"version\":1,\"id\":\"request-1\",\"instanceId\":\"instance-a\",\"method\":\"set_filters\",\"args\":" + args + "}");

        JsonException exception = Assert.Throws<JsonException>(() => request.Args.Deserialize<AgentFilterSnapshot>());

        Assert.That(exception.Message, Is.EqualTo($"Filters are missing required field(s): {missing}. {RequiredFilterFields}"));
    }

    [TestCase("[]")]
    [TestCase("\"strict\"")]
    [TestCase("0.01")]
    public void SetFiltersArguments_ThatAreNotAnObject_AreRejected(string args)
    {
        JsonException exception = Assert.Throws<JsonException>(() => JsonSerializer.Deserialize<AgentFilterSnapshot>(args));

        Assert.That(exception.Message, Is.EqualTo($"Filters must be a JSON object. {RequiredFilterFields}"));
    }

    [TestCase("{\"maxQValue\":\"0.01\",\"includeDecoys\":true,\"includeContaminants\":true,\"includeAmbiguous\":true}")]
    [TestCase("{\"maxQValue\":0.01,\"includeDecoys\":1,\"includeContaminants\":true,\"includeAmbiguous\":true}")]
    [TestCase("{\"maxQValue\":0.01,\"includeDecoys\":true,\"includeContaminants\":true,\"includeAmbiguous\":null}")]
    [TestCase("{\"maxQValue\":0.01,\"includeDecoys\":true,\"includeContaminants\":true,\"includeAmbiguous\":true,\"scope\":7}")]
    public void SetFiltersArguments_WithAValueOfTheWrongType_AreRejected(string args)
    {
        JsonException exception = Assert.Throws<JsonException>(() => JsonSerializer.Deserialize<AgentFilterSnapshot>(args));

        Assert.That(exception.Message, Does.StartWith("A filter field has the wrong JSON type: "));
    }

    [Test]
    public void SetFiltersArguments_WithAllFourFields_ReadAndWriteAsBefore()
    {
        AgentFilterSnapshot complete = JsonSerializer.Deserialize<AgentFilterSnapshot>(
            "{\"maxQValue\":0.25,\"includeDecoys\":true,\"includeContaminants\":false,\"includeAmbiguous\":true}");
        AgentFilterSnapshot scoped = JsonSerializer.Deserialize<AgentFilterSnapshot>(
            "{\"scope\":\"window\",\"includeAmbiguous\":false,\"includeContaminants\":true,\"includeDecoys\":false,\"maxQValue\":1,\"extra\":[1,2]}");

        Assert.That(complete.MaxQValue, Is.EqualTo(0.25));
        Assert.That(complete.IncludeDecoys, Is.True);
        Assert.That(complete.IncludeContaminants, Is.False);
        Assert.That(complete.IncludeAmbiguous, Is.True);
        Assert.That(complete.Scope, Is.EqualTo("process"));
        Assert.That(scoped.MaxQValue, Is.EqualTo(1));
        Assert.That(scoped.IncludeDecoys, Is.False);
        Assert.That(scoped.IncludeContaminants, Is.True);
        Assert.That(scoped.IncludeAmbiguous, Is.False);
        Assert.That(scoped.Scope, Is.EqualTo("window"));

        Assert.That(JsonSerializer.Deserialize<AgentFilterSnapshot>("null"), Is.Null);
        Assert.That(JsonSerializer.Serialize(complete), Is.EqualTo(
            "{\"maxQValue\":0.25,\"includeDecoys\":true,\"includeContaminants\":false,\"includeAmbiguous\":true,\"scope\":\"process\"}"));
        Assert.That(JsonSerializer.Serialize(new AgentInstanceSnapshot { Filters = scoped }), Does.Contain(
            "\"filters\":{\"maxQValue\":1,\"includeDecoys\":false,\"includeContaminants\":true,\"includeAmbiguous\":false,\"scope\":\"window\"}"));
    }

    [Test]
    public void Tabs_ContainOnlyCurrentMetaDrawTabs()
    {
        Assert.That(Enum.GetNames<AgentTabId>(), Is.EquivalentTo(new[]
        {
            "PsmAnnotation", "DataVisualization", "ProteinCoverage", "ChimeraAnalysis", "DeconvolutionExploration",
            "ChildScan", "ParentChildScan", "SequenceCoverage"
        }));
    }
}
