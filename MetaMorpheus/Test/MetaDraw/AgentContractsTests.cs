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
