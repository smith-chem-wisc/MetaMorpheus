using System;
using System.Collections.Generic;
using System.IO;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using MetaDrawAgentMcp;
using MetaDrawCli;
using NUnit.Framework;

namespace Test.MetaDraw;

[TestFixture]
public class AgentCliTests
{
    private string _directory;
    private FakeClient _client;

    [SetUp]
    public void SetUp()
    {
        _directory = Path.Combine(Path.GetTempPath(), "metadraw-cli-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_directory);
        _client = new FakeClient();
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_directory))
            Directory.Delete(_directory, true);
    }

    [Test]
    public async Task Show_ResolvesTheSpectraNameAndRunsAddLoadDisplay()
    {
        string result = WriteResultTable("File Name Only\tFull Sequence\tMS2 Scan Number\tPrecursor Charge",
            "spectra\tPEPTIDE\t7\t2");
        File.WriteAllText(Path.Combine(_directory, "spectra.MGF"), string.Empty);

        (int code, string output, string error) = await Run("show", result,
            "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2", "--json");

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_client.Methods, Is.EqualTo(new[] { "add_files", "load_files", "try_display_psm" }));
        Assert.That(_client.Arguments[0], Does.Contain("spectra.MGF"));
        Assert.That(output, Does.Contain("\"ok\":true"));
        Assert.That(output, Does.Contain("\"instanceId\":\"instance-a\""));
    }

    [Test]
    public async Task Show_ReturnsAmbiguousExitCodeWithoutRetrying()
    {
        string result = WriteResultTable("File Name Only\tFull Sequence\tMS2 Scan Number\tPrecursor Charge",
            "spectra\tPEPTIDE\t7\t2");
        File.WriteAllText(Path.Combine(_directory, "spectra.mgf"), string.Empty);
        _client.Handler = (method, _) => method == "try_display_psm"
            ? Error(AgentPipeErrorCode.Ambiguous, "More than one loaded PSM matched the exact identity.")
            : Success();

        (int code, _, string error) = await Run("show", result,
            "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2");

        Assert.That(code, Is.EqualTo(4));
        Assert.That(error, Does.Contain("Ambiguous"));
        Assert.That(_client.Methods, Does.Not.Contain("get_state"));
    }

    [Test]
    public async Task Show_RequiresSpectraWhenNoneSitsBesideTheResultTable()
    {
        string result = WriteResultTable("File Name Only\tFull Sequence\tMS2 Scan Number\tPrecursor Charge",
            "spectra\tPEPTIDE\t7\t2");

        (int code, _, string error) = await Run("show", result,
            "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2");

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.Contain("--spectra"));
        Assert.That(_client.Methods, Is.Empty);
    }

    [Test]
    public async Task Show_RequiresFileNameWhenDifferentSpectraShareTheSameIdentity()
    {
        string result = WriteResultTable("File Name\tFull Sequence\tScan Number\tPrecursor Charge",
            "first\tPEPTIDE\t7\t2" + Environment.NewLine + "second\tPEPTIDE\t7\t2");
        File.WriteAllText(Path.Combine(_directory, "first.mgf"), string.Empty);
        File.WriteAllText(Path.Combine(_directory, "second.mgf"), string.Empty);

        (int code, _, string error) = await Run("show", result,
            "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2");

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.Contain("--file-name"));
        Assert.That(_client.Methods, Is.Empty);
    }

    [Test]
    public async Task Show_AcceptsExplicitSpectraAndFileNameOverrides()
    {
        string result = WriteResultTable("File Name Only\tFull Sequence\tMS2 Scan Number\tPrecursor Charge",
            "ignored\tPEPTIDE\t7\t2");
        string spectra = Path.Combine(_directory, "custom.mgf");
        File.WriteAllText(spectra, string.Empty);

        (int code, _, string error) = await Run("show", Path.Combine(_directory, "missing.tsv"),
            "--file-name", "custom", "--spectra", spectra,
            "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2");

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.Contain("not found"));

        (code, _, error) = await Run("show", result,
            "--file-name", "custom", "--spectra", spectra,
            "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2");

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_client.Arguments[0], Does.Contain("custom.mgf"));
    }

    [Test]
    public async Task Show_AcceptsLegacyHeaderNamesAndDecimalCharge()
    {
        string result = WriteResultTable("File Name\tFull Sequence\tScan Number\tPrecursor Charge",
            "spectra\tPEPTIDE\t7\t2.00000");
        File.WriteAllText(Path.Combine(_directory, "spectra.mgf"), string.Empty);

        (int code, _, string error) = await Run("show", result,
            "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2");

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_client.Methods, Is.EqualTo(new[] { "add_files", "load_files", "try_display_psm" }));
    }

    [Test]
    public async Task State_WithoutARunningWindowReturnsStaleInstance()
    {
        _client.SuppressDefaultInstance = true;

        (int code, _, string error) = await Run("state");

        Assert.That(code, Is.EqualTo(6));
        Assert.That(error, Does.Contain("No MetaDraw window"));
    }

    [Test]
    public async Task List_PrintsLiveInstances()
    {
        _client.Instances.Add(new AgentInstanceEndpoint
        {
            InstanceId = "instance-a",
            ProcessId = 42,
            ProcessStartTimeUtc = DateTime.UtcNow,
            PipeName = "MetaDraw.AgentBridge.instance-a",
            ProtocolVersion = 1,
            Title = "MetaDraw: test"
        });

        (int code, string output, _) = await Run("list", "--json");

        Assert.That(code, Is.EqualTo(0));
        Assert.That(output, Does.Contain("instance-a"));
    }

    [Test]
    public async Task GenericCall_ForwardsTheNamedActionWithoutASecondSchema()
    {
        (int code, _, string error) = await Run("call", "select_tab", "--args", "{\"tab\":\"PsmAnnotation\"}");

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_client.Methods, Is.EqualTo(new[] { "select_tab" }));
        Assert.That(_client.Arguments[0], Does.Contain("PsmAnnotation"));
    }

    [Test]
    public async Task GenericCall_RejectsUnknownMethods()
    {
        (int code, _, string error) = await Run("call", "handshake");

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.Contain("supported method"));
        Assert.That(_client.Methods, Is.Empty);
    }

    private string WriteResultTable(string header, string row)
    {
        string path = Path.Combine(_directory, "results.psmtsv");
        File.WriteAllText(path, header + Environment.NewLine + row + Environment.NewLine);
        return path;
    }

    private async Task<(int Code, string Output, string Error)> Run(params string[] args)
    {
        if (_client.Instances.Count == 0 && !_client.SuppressDefaultInstance)
        {
            _client.Instances.Add(new AgentInstanceEndpoint
            {
                InstanceId = "instance-a",
                ProcessId = 42,
                ProcessStartTimeUtc = DateTime.UtcNow,
                PipeName = "MetaDraw.AgentBridge.instance-a",
                ProtocolVersion = 1,
                Title = "MetaDraw: test"
            });
        }

        var output = new StringWriter();
        var error = new StringWriter();
        var app = new MetaDrawCliApp(_client, new MetaDrawLauncher(_client), output, error);
        int code = await app.ExecuteAsync(args);
        return (code, output.ToString(), error.ToString());
    }

    private static AgentPipeReply Success(object result = null) => new()
    {
        Ok = true,
        Result = JsonSerializer.SerializeToElement(result ?? new { })
    };

    private static AgentPipeReply Error(AgentPipeErrorCode code, string message) => new()
    {
        Ok = false,
        Error = AgentPipeError.Create(code, message)
    };

    private sealed class FakeClient : IMetaDrawAgentClient
    {
        public List<AgentInstanceEndpoint> Instances { get; } = new();

        public List<string> Methods { get; } = new();

        public List<string> Arguments { get; } = new();

        public bool SuppressDefaultInstance { get; set; }

        public Func<string, JsonElement, AgentPipeReply> Handler { get; set; } = (_, _) => Success();

        public Task<IReadOnlyList<AgentInstanceEndpoint>> ListInstancesAsync(CancellationToken cancellationToken = default) =>
            Task.FromResult<IReadOnlyList<AgentInstanceEndpoint>>(Instances.ToArray());

        public Task<AgentPipeReply> SendAsync(
            string instanceId, string method, JsonElement args, CancellationToken cancellationToken = default)
        {
            Methods.Add(method);
            Arguments.Add(args.ValueKind == JsonValueKind.Undefined ? "{}" : args.GetRawText());
            return Task.FromResult(Handler(method, args));
        }
    }
}
