using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using MetaDrawAgentMcp;
using MetaDrawCli;
using NUnit.Framework;

namespace Test.MetaDraw;

/// <summary>
/// Argument handling, window selection, reporting and exit codes of the <c>metadraw</c> command line.
/// The pipe client and the process launcher are fakes: no MetaDraw window is ever started.
/// </summary>
[TestFixture]
public class AgentCliEdgeCaseTests
{
    private const string Header = "File Name Only\tFull Sequence\tMS2 Scan Number\tPrecursor Charge";

    private string _directory;
    private AgentEdgeCaseFakeClient _client;
    private AgentEdgeCaseFakeProcessLauncher _processLauncher;
    private MetaDrawLauncherOptions _launcherOptions;

    [SetUp]
    public void SetUp()
    {
        _directory = Path.Combine(Path.GetTempPath(), "metadraw-cli-edge-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_directory);
        _client = new AgentEdgeCaseFakeClient();
        _processLauncher = new AgentEdgeCaseFakeProcessLauncher { ProcessId = 4242 };

        string fakeGui = Path.Combine(_directory, "FakeGui.exe");
        File.WriteAllText(fakeGui, string.Empty);
        _launcherOptions = new MetaDrawLauncherOptions
        {
            GuiExecutablePath = fakeGui,
            ProcessLauncher = _processLauncher,
            StartupTimeout = TimeSpan.FromSeconds(5),
            PollInterval = TimeSpan.FromMilliseconds(5)
        };
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_directory))
            Directory.Delete(_directory, true);
    }

    #region Help and list

    [TestCase]
    [TestCase("--help")]
    [TestCase("help")]
    [TestCase("--help", "list")]
    [TestCase("HELP")]
    [TestCase("Help")]
    [TestCase("--HELP")]
    [TestCase("--Help", "list")]
    public async Task Help_PrintsUsageWithoutContactingMetaDraw(params string[] args)
    {
        _client.Add("instance-a");

        (int code, string output, string error) = await Run(args);

        Assert.That(code, Is.EqualTo(0));
        Assert.That(output, Does.StartWith("metadraw list | state [--instance ID] | call METHOD"));
        Assert.That(output, Does.Contain("show RESULT.psmtsv --scan N --sequence FULL_SEQUENCE --charge Z"));
        Assert.That(error, Is.Empty);
        Assert.That(_client.ListCalls, Is.EqualTo(0));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test, NonParallelizable]
    public async Task RunAsync_HelpWritesUsageToTheConsole()
    {
        TextWriter originalOutput = Console.Out;
        var captured = new StringWriter();
        int code;
        Console.SetOut(captured);
        try
        {
            // --help returns before the real pipe client is asked for anything, so the
            // per-user registry is not read and nothing is launched.
            code = await MetaDrawCliApp.RunAsync(new[] { "--help" });
        }
        finally
        {
            Console.SetOut(originalOutput);
        }

        Assert.That(code, Is.EqualTo(0));
        Assert.That(captured.ToString(), Does.StartWith("metadraw list | state"));
    }

    [Test]
    public async Task List_WithoutWindowsSaysSoInTextAndPrintsAnEmptyArrayAsJson()
    {
        (int code, string output, string error) = await Run("list");

        Assert.That(code, Is.EqualTo(0));
        Assert.That(output.Trim(), Is.EqualTo("No MetaDraw windows are running."));
        Assert.That(error, Is.Empty);

        (code, output, _) = await Run("list", "--json");

        Assert.That(code, Is.EqualTo(0));
        Assert.That(output.Trim(), Is.EqualTo("[]"));
    }

    [Test]
    public async Task List_PrintsOneTabSeparatedLinePerWindowAndAcceptsAnyVerbCasing()
    {
        _client.Add("instance-a", processId: 11, title: "MetaDraw: first");
        _client.Add("instance-b", processId: 22, title: "MetaDraw: second");

        (int code, string output, _) = await Run("LIST");

        Assert.That(code, Is.EqualTo(0));
        Assert.That(output.Split(new[] { '\r', '\n' }, StringSplitOptions.RemoveEmptyEntries),
            Is.EqualTo(new[] { "instance-a\tMetaDraw: first", "instance-b\tMetaDraw: second" }));

        (code, output, _) = await Run("list", "--json");

        using JsonDocument document = JsonDocument.Parse(output);
        Assert.That(code, Is.EqualTo(0));
        Assert.That(document.RootElement.GetArrayLength(), Is.EqualTo(2));
        Assert.That(document.RootElement[1].GetProperty("InstanceId").GetString(), Is.EqualTo("instance-b"));
        Assert.That(document.RootElement[1].GetProperty("Title").GetString(), Is.EqualTo("MetaDraw: second"));
        Assert.That(document.RootElement[1].GetProperty("ProcessId").GetInt32(), Is.EqualTo(22));
    }

    #endregion

    #region Argument parsing

    [Test]
    public async Task UnknownVerb_IsInvalidInput()
    {
        _client.Add("instance-a");

        (int code, string output, string error) = await Run("Frobnicate");

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error.Trim(), Is.EqualTo("InvalidInput: Unknown verb 'frobnicate'. Run 'metadraw --help'."));
        Assert.That(output, Is.Empty);
        Assert.That(_client.ListCalls, Is.EqualTo(0));
    }

    [Test]
    public async Task UnknownOption_IsInvalidInput()
    {
        (int code, _, string error) = await Run("list", "--bogus", "1");

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error.Trim(), Is.EqualTo("InvalidInput: Unknown option '--bogus'."));
        Assert.That(_client.ListCalls, Is.EqualTo(0));
    }

    [TestCase("--instance")]
    [TestCase("--scan")]
    [TestCase("--charge")]
    [TestCase("--sequence")]
    [TestCase("--spectra")]
    [TestCase("--file-name")]
    [TestCase("--args")]
    public async Task OptionWithoutAValue_IsInvalidInput(string option)
    {
        (int code, _, string error) = await Run("state", option);

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error.Trim(), Is.EqualTo($"InvalidInput: {option} requires a value."));
        Assert.That(_client.ListCalls, Is.EqualTo(0));
    }

    #endregion

    #region show: validation and inputs

    [TestCase("no result table", "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2")]
    [TestCase("two result tables", "a.psmtsv", "b.psmtsv", "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2")]
    [TestCase("no scan", "a.psmtsv", "--sequence", "PEPTIDE", "--charge", "2")]
    [TestCase("scan zero", "a.psmtsv", "--scan", "0", "--sequence", "PEPTIDE", "--charge", "2")]
    [TestCase("scan not a number", "a.psmtsv", "--scan", "seven", "--sequence", "PEPTIDE", "--charge", "2")]
    [TestCase("no charge", "a.psmtsv", "--scan", "7", "--sequence", "PEPTIDE")]
    [TestCase("negative charge", "a.psmtsv", "--scan", "7", "--sequence", "PEPTIDE", "--charge", "-2")]
    [TestCase("fractional charge", "a.psmtsv", "--scan", "7", "--sequence", "PEPTIDE", "--charge", "2.5")]
    [TestCase("no sequence", "a.psmtsv", "--scan", "7", "--charge", "2")]
    [TestCase("blank sequence", "a.psmtsv", "--scan", "7", "--sequence", "  ", "--charge", "2")]
    public async Task Show_IncompleteIdentityIsInvalidInput(string reason, params string[] showArgs)
    {
        _client.Add("instance-a");

        (int code, _, string error) = await Run(new[] { "show" }.Concat(showArgs).ToArray());

        Assert.That(code, Is.EqualTo(2), reason);
        Assert.That(error.Trim(),
            Is.EqualTo("InvalidInput: show requires RESULT.psmtsv --scan N --sequence FULL_SEQUENCE --charge Z."), reason);
        Assert.That(_client.ListCalls, Is.EqualTo(0));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Show_MissingResultTableIsInvalidInput()
    {
        _client.Add("instance-a");

        (int code, _, string error) = await Run(ShowArgs(Path.Combine(_directory, "absent.psmtsv")));

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error.Trim(), Is.EqualTo("InvalidInput: Result table not found."));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Show_MissingExplicitSpectraFileIsInvalidInput()
    {
        _client.Add("instance-a");
        string result = WriteResultTable("spectra\tPEPTIDE\t7\t2");

        (int code, _, string error) = await Run(ShowArgs(result, "--spectra", Path.Combine(_directory, "absent.mzML")));

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error.Trim(), Is.EqualTo("InvalidInput: Input not found."));
        Assert.That(_client.ListCalls, Is.EqualTo(0));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Show_RowThatIsNotInTheResultTableIsInvalidInput()
    {
        _client.Add("instance-a");
        string result = WriteResultTable("spectra\tPEPTIDE\t7\t2");

        (int code, _, string error) = await Run(ShowScanArgs(result, "8"));

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.StartWith("InvalidInput: No row in 'results.psmtsv' matched scan 8, charge 2"));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Show_SendsEverySpectraPathThenTheResultAndTheExactIdentity()
    {
        _client.Add("instance-a");
        string result = WriteResultTable("ignored\tPEPTIDE\t7\t2");
        string firstSpectra = Path.Combine(_directory, "first.mgf");
        string brukerDirectory = Path.Combine(_directory, "second.d");
        File.WriteAllText(firstSpectra, string.Empty);
        Directory.CreateDirectory(brukerDirectory);

        (int code, string output, string error) = await Run(ShowArgs(result,
            "--spectra", firstSpectra, "--spectra", brukerDirectory, "--file-name", "first"));

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(output.Trim(), Is.EqualTo("Displayed first scan 7 in instance-a"));
        Assert.That(_client.Sent.Select(sent => sent.Method), Is.EqualTo(new[] { "add_files", "load_files", "try_display_psm" }));
        Assert.That(_client.Sent.Select(sent => sent.InstanceId), Is.All.EqualTo("instance-a"));

        string[] expectedPaths = { firstSpectra, brukerDirectory, result };
        foreach (var sent in _client.Sent.Take(2))
        {
            using JsonDocument paths = JsonDocument.Parse(sent.Args);
            Assert.That(paths.RootElement.GetProperty("paths").EnumerateArray().Select(path => path.GetString()),
                Is.EqualTo(expectedPaths));
        }

        using JsonDocument identity = JsonDocument.Parse(_client.Sent[2].Args);
        Assert.That(identity.RootElement.GetProperty("resultFilePath").GetString(), Is.EqualTo(result));
        Assert.That(identity.RootElement.GetProperty("fileName").GetString(), Is.EqualTo("first"));
        Assert.That(identity.RootElement.GetProperty("scanNumber").GetInt32(), Is.EqualTo(7));
        Assert.That(identity.RootElement.GetProperty("fullSequence").GetString(), Is.EqualTo("PEPTIDE"));
        Assert.That(identity.RootElement.GetProperty("precursorCharge").GetInt32(), Is.EqualTo(2));
    }

    [Test]
    public async Task Show_FindsABrukerDirectoryBesideTheResultTable()
    {
        _client.Add("instance-a");
        string result = WriteResultTable("run1\tPEPTIDE\t7\t2");
        string brukerDirectory = Path.Combine(_directory, "run1.d");
        Directory.CreateDirectory(brukerDirectory);

        (int code, _, string error) = await Run(ShowArgs(result));

        Assert.That(code, Is.EqualTo(0), error);
        using JsonDocument paths = JsonDocument.Parse(_client.Sent[0].Args);
        Assert.That(paths.RootElement.GetProperty("paths").EnumerateArray().Select(path => path.GetString()),
            Is.EqualTo(new[] { brukerDirectory, result }));
    }

    [TestCase("add_files", 1)]
    [TestCase("load_files", 2)]
    public async Task Show_StopsAtTheFirstFailedStep(string failingMethod, int expectedRequests)
    {
        _client.Add("instance-a");
        string result = WriteShowInputs();
        _client.Handler = (method, _) => method == failingMethod
            ? Error(AgentPipeErrorCode.LoadFailed, "Could not load the files.")
            : Success();

        (int code, string output, string error) = await Run(ShowArgs(result));

        Assert.That(code, Is.EqualTo(7));
        Assert.That(error.Trim(), Is.EqualTo("LoadFailed: Could not load the files."));
        Assert.That(output, Is.Empty);
        Assert.That(_client.Sent, Has.Count.EqualTo(expectedRequests));
        Assert.That(_client.Sent[^1].Method, Is.EqualTo(failingMethod));
    }

    [TestCase(true)]
    [TestCase(false)]
    public async Task Show_PassesOnWhatTheWindowSaidAboutASuccessfulLoad(bool json)
    {
        const string notice = "122 PSMs from YeastB were not loaded because this spectra file was not found";
        _client.Add("instance-a");
        string result = WriteShowInputs();
        _client.Handler = (method, _) => new AgentPipeReply
        {
            Ok = true,
            Error = AgentPipeError.Ok(), // what a real window sends with a success
            Result = method switch
            {
                "load_files" => JsonSerializer.SerializeToElement(new { status = "Ok", message = notice }),
                "add_files" => JsonSerializer.SerializeToElement(new { status = "Ok", message = (string)null }),
                _ => JsonSerializer.SerializeToElement(new { status = "Ok" })
            }
        };

        (int code, string output, string error) = await Run(json ? ShowArgs(result, "--json") : ShowArgs(result));

        Assert.That(code, Is.EqualTo(0), error);
        if (json)
        {
            using JsonDocument document = JsonDocument.Parse(output);
            Assert.That(document.RootElement.GetProperty("ok").GetBoolean(), Is.True);
            Assert.That(document.RootElement.GetProperty("message").GetString(), Is.EqualTo(notice));
        }
        else
        {
            string[] lines = output.Split(new[] { '\r', '\n' }, StringSplitOptions.RemoveEmptyEntries);
            Assert.That(lines, Has.Length.EqualTo(2));
            Assert.That(lines[0], Does.StartWith("Displayed "));
            Assert.That(lines[1], Is.EqualTo(notice));
        }
    }

    #endregion

    #region Window selection

    [Test]
    public async Task Instance_IsMatchedIgnoringCaseAmongSeveralWindows()
    {
        _client.Add("instance-a");
        _client.Add("Instance-B");

        (int code, string output, string error) = await Run("state", "--instance", "INSTANCE-b");

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_client.Sent.Select(sent => (sent.InstanceId, sent.Method)), Is.EqualTo(new[] { ("Instance-B", "get_state") }));
        Assert.That(output, Does.StartWith("Ok: Instance-B "));
    }

    [Test]
    public async Task Instance_ThatIsNotLiveIsStaleInTextAndJson()
    {
        _client.Add("instance-a");

        (int code, string output, string error) = await Run("state", "--instance", "gone");

        Assert.That(code, Is.EqualTo(6));
        Assert.That(error.Trim(), Is.EqualTo("StaleInstance: No live MetaDraw window with id 'gone'."));
        Assert.That(output, Is.Empty);

        (code, output, error) = await Run("state", "--instance", "gone", "--json");

        using JsonDocument document = JsonDocument.Parse(output);
        Assert.That(code, Is.EqualTo(6));
        Assert.That(error, Is.Empty);
        Assert.That(document.RootElement.GetProperty("ok").GetBoolean(), Is.False);
        Assert.That(document.RootElement.GetProperty("status").GetString(), Is.EqualTo("StaleInstance"));
        Assert.That(document.RootElement.GetProperty("message").GetString(), Is.EqualTo("No live MetaDraw window with id 'gone'."));
        Assert.That(_client.Sent, Is.Empty);
    }

    [TestCase("state")]
    [TestCase("call", "get_state")]
    public async Task SeveralWindows_WithoutAChoiceIsInvalidInput(params string[] args)
    {
        _client.Add("instance-a");
        _client.Add("instance-b");

        (int code, _, string error) = await Run(args);

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error.Trim(), Is.EqualTo("InvalidInput: Multiple windows are open. Pass --instance ID or --new-window."));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Show_WithSeveralWindowsAndNoChoiceDoesNotGuessOrLaunch()
    {
        _client.Add("instance-a");
        _client.Add("instance-b");

        (int code, _, string error) = await Run(ShowArgs(WriteShowInputs()));

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.Contain("Multiple windows are open."));
        Assert.That(_processLauncher.Starts, Is.Empty);
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Call_WithoutARunningWindowIsStaleAndDoesNotLaunch()
    {
        (int code, _, string error) = await Run("call", "get_state");

        Assert.That(code, Is.EqualTo(6));
        Assert.That(error.Trim(), Is.EqualTo("StaleInstance: No MetaDraw window is running. Use 'metadraw show'."));
        Assert.That(_processLauncher.Starts, Is.Empty);
    }

    [Test]
    public async Task Show_WithoutARunningWindowLaunchesMetaDrawAndUsesTheNewWindow()
    {
        string result = WriteShowInputs();
        _client.OnList = call =>
        {
            // Call 1 is the command's own lookup, call 2 the launcher's baseline, call 3 its first poll.
            if (call == 3)
                _client.Add("launched", processId: 4242);
        };

        (int code, string output, string error) = await Run(ShowArgs(result));

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_processLauncher.Starts, Has.Count.EqualTo(1));
        Assert.That(_processLauncher.Starts[0].Executable, Is.EqualTo(_launcherOptions.GuiExecutablePath));
        Assert.That(_processLauncher.Starts[0].Arguments, Is.EqualTo(new[] { "--metadraw" }));
        Assert.That(_client.Sent.Select(sent => sent.InstanceId), Is.All.EqualTo("launched"));
        Assert.That(_client.Sent, Has.Count.EqualTo(3));
        Assert.That(output.Trim(), Is.EqualTo("Displayed spectra scan 7 in launched"));
    }

    [Test]
    public async Task Show_NewWindowLaunchesEvenThoughAWindowIsAlreadyOpen()
    {
        _client.Add("instance-a", processId: 11);
        string result = WriteShowInputs();
        _client.OnList = call =>
        {
            if (call == 3)
                _client.Add("launched", processId: 4242);
        };

        (int code, _, string error) = await Run(ShowArgs(result, "--new-window"));

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_processLauncher.Starts, Has.Count.EqualTo(1));
        Assert.That(_client.Sent.Select(sent => sent.InstanceId), Is.All.EqualTo("launched"));
    }

    [Test]
    public async Task Show_ReportsATimeoutWhenTheLaunchedWindowNeverRegisters()
    {
        _launcherOptions.StartupTimeout = TimeSpan.FromMilliseconds(60);

        (int code, _, string error) = await Run(ShowArgs(WriteShowInputs()));

        Assert.That(code, Is.EqualTo(8));
        Assert.That(error, Does.StartWith("Timeout: MetaMorpheus did not register a MetaDraw window within"));
        Assert.That(_processLauncher.Starts, Has.Count.EqualTo(1));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Show_ReportsInvalidInputWhenTheGuiExecutableCannotBeFound()
    {
        _launcherOptions.GuiExecutablePath = Path.Combine(_directory, "nowhere", "MetaMorpheusGUI.exe");

        (int code, _, string error) = await Run(ShowArgs(WriteShowInputs()));

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.StartWith("InvalidInput: Could not locate MetaMorpheusGUI.exe."));
        Assert.That(_processLauncher.Starts, Is.Empty);
    }

    #endregion

    #region state, call and reporting

    [Test]
    public async Task State_SendsGetStateWithEmptyArgsAndPrintsTheResult()
    {
        _client.Add("instance-a");
        _client.Handler = (_, _) => Success(new { stateRevision = 5 });

        (int code, string output, string error) = await Run("STATE");

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_client.Sent, Is.EqualTo(new[] { ("instance-a", "get_state", "{}") }));
        Assert.That(output.Trim(), Is.EqualTo("Ok: instance-a {\"stateRevision\":5}"));

        (code, output, _) = await Run("state", "--json");

        using JsonDocument document = JsonDocument.Parse(output);
        Assert.That(code, Is.EqualTo(0));
        Assert.That(document.RootElement.GetProperty("instanceId").GetString(), Is.EqualTo("instance-a"));
        Assert.That(document.RootElement.GetProperty("ok").GetBoolean(), Is.True);
        Assert.That(document.RootElement.GetProperty("status").GetString(), Is.EqualTo("Ok"));
        Assert.That(document.RootElement.GetProperty("message").GetString(), Is.Empty);
        Assert.That(document.RootElement.GetProperty("result").GetProperty("stateRevision").GetInt32(), Is.EqualTo(5));
    }

    [Test]
    public async Task Json_SuccessWithoutAResultReportsNull()
    {
        _client.Add("instance-a");
        _client.Handler = (_, _) => new AgentPipeReply { Ok = true };

        (int code, string output, _) = await Run("state", "--json");

        using JsonDocument document = JsonDocument.Parse(output);
        Assert.That(code, Is.EqualTo(0));
        Assert.That(document.RootElement.GetProperty("ok").GetBoolean(), Is.True);
        Assert.That(document.RootElement.GetProperty("result").ValueKind, Is.EqualTo(JsonValueKind.Null));
    }

    [Test]
    public async Task Json_FailureCarriesStatusAndMessageAndNoResult()
    {
        _client.Add("instance-a");
        _client.Handler = (_, _) => new AgentPipeReply
        {
            Ok = false,
            Error = AgentPipeError.Create(AgentPipeErrorCode.FilteredOut, "Hidden by the q-value filter."),
            Result = JsonSerializer.SerializeToElement(new { ignored = true })
        };

        (int code, string output, string error) = await Run("state", "--json");

        using JsonDocument document = JsonDocument.Parse(output);
        Assert.That(code, Is.EqualTo(5));
        Assert.That(error, Is.Empty);
        Assert.That(document.RootElement.GetProperty("ok").GetBoolean(), Is.False);
        Assert.That(document.RootElement.GetProperty("status").GetString(), Is.EqualTo("FilteredOut"));
        Assert.That(document.RootElement.GetProperty("message").GetString(), Is.EqualTo("Hidden by the q-value filter."));
        Assert.That(document.RootElement.GetProperty("result").ValueKind, Is.EqualTo(JsonValueKind.Null));
    }

    [Test]
    public async Task FailureWithoutAnErrorIsReportedAsInternal()
    {
        _client.Add("instance-a");
        _client.Handler = (_, _) => new AgentPipeReply { Ok = false };

        (int code, string output, string error) = await Run("state");

        Assert.That(code, Is.EqualTo(9));
        Assert.That(error.Trim(), Is.EqualTo("Internal:"));
        Assert.That(output, Is.Empty);

        (code, output, _) = await Run("state", "--json");

        using JsonDocument document = JsonDocument.Parse(output);
        Assert.That(code, Is.EqualTo(9));
        Assert.That(document.RootElement.GetProperty("status").GetString(), Is.EqualTo("Internal"));
        Assert.That(document.RootElement.GetProperty("message").GetString(), Is.Empty);
    }

    [Test]
    public async Task FailureCarryingTheOkCodeIsReportedAsInternalAndNeverExitsZero()
    {
        _client.Add("instance-a");
        _client.Handler = (_, _) => Error(AgentPipeErrorCode.Ok, "The window contradicted itself.");

        (int code, string output, string error) = await Run("state");

        Assert.That(code, Is.EqualTo(9));
        Assert.That(error.Trim(), Is.EqualTo("Internal: The window contradicted itself."));
        Assert.That(output, Is.Empty);

        (code, output, error) = await Run("state", "--json");

        using JsonDocument document = JsonDocument.Parse(output);
        Assert.That(code, Is.EqualTo(9));
        Assert.That(error, Is.Empty);
        Assert.That(document.RootElement.GetProperty("ok").GetBoolean(), Is.False);
        Assert.That(document.RootElement.GetProperty("status").GetString(), Is.EqualTo("Internal"));
        Assert.That(document.RootElement.GetProperty("message").GetString(), Is.EqualTo("The window contradicted itself."));
        Assert.That(document.RootElement.GetProperty("result").ValueKind, Is.EqualTo(JsonValueKind.Null));
    }

    [TestCase(AgentPipeErrorCode.InvalidInput, 2)]
    [TestCase(AgentPipeErrorCode.NotFound, 3)]
    [TestCase(AgentPipeErrorCode.Ambiguous, 4)]
    [TestCase(AgentPipeErrorCode.FilteredOut, 5)]
    [TestCase(AgentPipeErrorCode.StaleInstance, 6)]
    [TestCase(AgentPipeErrorCode.LoadFailed, 7)]
    [TestCase(AgentPipeErrorCode.Timeout, 8)]
    [TestCase(AgentPipeErrorCode.Internal, 9)]
    [TestCase(AgentPipeErrorCode.Unsupported, 10)]
    [TestCase(AgentPipeErrorCode.Cancelled, 11)]
    public async Task EveryStatusHasItsOwnExitCode(AgentPipeErrorCode status, int expectedExitCode)
    {
        _client.Add("instance-a");
        _client.Handler = (_, _) => Error(status, "boom");

        (int code, string output, string error) = await Run("state");

        Assert.That(code, Is.EqualTo(expectedExitCode));
        Assert.That(error.Trim(), Is.EqualTo($"{status}: boom"));
        Assert.That(output, Is.Empty);
    }

    [Test]
    public async Task Call_WithoutArgsSendsAnEmptyObject()
    {
        _client.Add("instance-a");

        (int code, _, string error) = await Run("call", "get_filters");

        Assert.That(code, Is.EqualTo(0), error);
        Assert.That(_client.Sent, Is.EqualTo(new[] { ("instance-a", "get_filters", "{}") }));
    }

    [TestCase]
    [TestCase("get_state", "select_tab")]
    [TestCase("GET_STATE")]
    public async Task Call_NeedsExactlyOneSupportedMethod(params string[] methods)
    {
        _client.Add("instance-a");

        (int code, _, string error) = await Run(new[] { "call" }.Concat(methods).ToArray());

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.StartWith("InvalidInput: call requires one supported method name"));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Call_MalformedArgsJsonIsInvalidInput()
    {
        _client.Add("instance-a");

        (int code, _, string error) = await Run("call", "set_filters", "--args", "{ not json");

        Assert.That(code, Is.EqualTo(2));
        Assert.That(error, Does.StartWith("InvalidInput: "));
        Assert.That(_client.Sent, Is.Empty);
    }

    [Test]
    public async Task Cancellation_IsReportedWithItsOwnExitCode()
    {
        _client.OnList = _ => throw new OperationCanceledException();

        (int code, string output, string error) = await Run("state");

        Assert.That(code, Is.EqualTo(11));
        Assert.That(error.Trim(), Is.EqualTo("Cancelled: Cancelled."));
        Assert.That(output, Is.Empty);
    }

    [Test]
    public async Task ClientTimeout_IsReportedWithItsOwnExitCode()
    {
        _client.Add("instance-a");
        _client.Handler = (_, _) => throw new TimeoutException("MetaDraw did not answer in time.");

        (int code, _, string error) = await Run("state");

        Assert.That(code, Is.EqualTo(8));
        Assert.That(error.Trim(), Is.EqualTo("Timeout: MetaDraw did not answer in time."));
    }

    [Test]
    public void UnexpectedClientFailure_IsNotDisguisedAsAnExitCode()
    {
        _client.OnList = _ => throw new NotSupportedException("a bug");

        Assert.ThrowsAsync<NotSupportedException>(async () => await Run("list"));
    }

    #endregion

    #region Helpers

    private string WriteResultTable(params string[] rows)
    {
        string path = Path.Combine(_directory, "results.psmtsv");
        File.WriteAllLines(path, new[] { Header }.Concat(rows));
        return path;
    }

    /// <summary>A result table with one PEPTIDE row for scan 7, charge 2, and its spectra file beside it.</summary>
    private string WriteShowInputs()
    {
        File.WriteAllText(Path.Combine(_directory, "spectra.mgf"), string.Empty);
        return WriteResultTable("spectra\tPEPTIDE\t7\t2");
    }

    private static string[] ShowArgs(string result, params string[] extra) => ShowScanArgs(result, "7").Concat(extra).ToArray();

    private static string[] ShowScanArgs(string result, string scan) =>
        new[] { "show", result, "--scan", scan, "--sequence", "PEPTIDE", "--charge", "2" };

    private async Task<(int Code, string Output, string Error)> Run(params string[] args)
    {
        var output = new StringWriter();
        var error = new StringWriter();
        var app = new MetaDrawCliApp(_client, new MetaDrawLauncher(_client, _launcherOptions), output, error);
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

    #endregion
}

/// <summary>Locating the GUI executable and waiting for the window it starts to register.</summary>
[TestFixture]
public class AgentLauncherEdgeCaseTests
{
    private string _directory;

    [SetUp]
    public void SetUp()
    {
        _directory = Path.Combine(Path.GetTempPath(), "metadraw-launcher-edge-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_directory);
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_directory))
            Directory.Delete(_directory, true);
    }

    [Test]
    public void Options_DefaultsAllowForASlowFirstStart()
    {
        var options = new MetaDrawLauncherOptions();

        Assert.That(options.GuiExecutablePath, Is.Null);
        Assert.That(options.StartupTimeout, Is.EqualTo(TimeSpan.FromSeconds(150)));
        Assert.That(options.PollInterval, Is.EqualTo(TimeSpan.FromMilliseconds(250)));
        Assert.That(options.ProcessLauncher, Is.InstanceOf<ShellMetaDrawProcessLauncher>());
        Assert.That(MetaDrawLauncherOptions.MetaDrawArgument, Is.EqualTo("--metadraw"));
    }

    [Test, NonParallelizable]
    public void KnownGuiPaths_ExplicitPathWinsOverTheEnvironmentVariable()
    {
        WithGuiPathVariable(Path.Combine(_directory, "from-environment.exe"), () =>
        {
            string explicitPath = Path.Combine(_directory, "explicit.exe");

            IReadOnlyList<string> paths = new MetaDrawLauncherOptions { GuiExecutablePath = explicitPath }.KnownGuiPaths();

            Assert.That(paths, Is.EqualTo(new[] { explicitPath }));
        });
    }

    [Test, NonParallelizable]
    public void KnownGuiPaths_EnvironmentVariableReplacesTheBuildOutputSearch()
    {
        string fromEnvironment = Path.Combine(_directory, "from-environment.exe");
        WithGuiPathVariable(fromEnvironment, () =>
        {
            Assert.That(new MetaDrawLauncherOptions().KnownGuiPaths(), Is.EqualTo(new[] { fromEnvironment }));
            Assert.That(new MetaDrawLauncherOptions { GuiExecutablePath = "  " }.KnownGuiPaths(), Is.EqualTo(new[] { fromEnvironment }));
        });
    }

    [Test, NonParallelizable]
    public void KnownGuiPaths_WithoutConfigurationSearchesBesideTheToolAndInBuildOutputsAboveIt()
    {
        foreach (string blank in new[] { null, "   " })
        {
            WithGuiPathVariable(blank, () =>
            {
                IReadOnlyList<string> paths = new MetaDrawLauncherOptions().KnownGuiPaths();

                var baseDirectory = new DirectoryInfo(AppContext.BaseDirectory);
                Assert.That(paths[0], Is.EqualTo(Path.Combine(AppContext.BaseDirectory, "MetaMorpheusGUI.exe")));
                Assert.That(paths, Does.Contain(Path.Combine(baseDirectory.FullName,
                    "GUI", "bin", "Release", "net10.0-windows", "MetaMorpheusGUI.exe")));
                Assert.That(paths, Does.Contain(Path.Combine(baseDirectory.FullName,
                    "MetaMorpheus", "GUI", "bin", "Debug", "net10.0-windows", "MetaMorpheusGUI.exe")));
                if (baseDirectory.Parent != null)
                {
                    Assert.That(paths, Does.Contain(Path.Combine(baseDirectory.Parent.FullName,
                        "GUI", "bin", "Debug", "net10.0-windows", "MetaMorpheusGUI.exe")));
                    Assert.That(paths, Does.Contain(Path.Combine(baseDirectory.Parent.FullName,
                        "MetaMorpheus", "GUI", "bin", "Release", "net10.0-windows", "MetaMorpheusGUI.exe")));
                }

                Assert.That(paths, Has.All.EndsWith("MetaMorpheusGUI.exe"));
                Assert.That(paths.Distinct(StringComparer.OrdinalIgnoreCase).Count(), Is.EqualTo(paths.Count));
                Assert.That(paths.Count, Is.LessThanOrEqualTo(25), "one beside the tool plus four for each of at most six levels");
            });
        }
    }

    [TestCase("Debug", "Debug", "Release")]
    [TestCase("debug", "Debug", "Release")]
    [TestCase("Release", "Release", "Debug")]
    [TestCase("Installed", "Release", "Debug")]
    public void BuildOutputPaths_TriesTheToolsOwnBuildConfigurationFirst(string toolFolder, string first, string second)
    {
        // The layout of a source tree: MetaMorpheus\MetaDrawAgentMcp\bin\<configuration>\net10.0-windows.
        string tree = Path.Combine(_directory, "MetaMorpheus");
        string toolDirectory = Path.Combine(tree, "MetaDrawAgentMcp", "bin", toolFolder, "net10.0-windows");

        var paths = MetaDrawLauncherOptions.BuildOutputPaths(toolDirectory).ToList();

        string Gui(string configuration) =>
            Path.Combine(tree, "GUI", "bin", configuration, "net10.0-windows", "MetaMorpheusGUI.exe");
        Assert.That(paths[0], Is.EqualTo(Path.Combine(toolDirectory, "MetaMorpheusGUI.exe")), "beside the tool comes first");
        Assert.That(paths, Does.Contain(Gui(first)).And.Contain(Gui(second)));
        Assert.That(paths.IndexOf(Gui(first)), Is.LessThan(paths.IndexOf(Gui(second))));
    }

    [Test]
    public void BuildOutputPaths_TheNearestConfigurationFolderDecides()
    {
        // A checkout that itself sits under a folder called Release must not hide a Debug build of the tool.
        string tree = Path.Combine(_directory, "Release", "MetaMorpheus");
        string toolDirectory = Path.Combine(tree, "MetaDrawAgentMcp", "bin", "Debug", "net10.0-windows");

        var paths = MetaDrawLauncherOptions.BuildOutputPaths(toolDirectory).ToList();

        string Gui(string configuration) =>
            Path.Combine(tree, "GUI", "bin", configuration, "net10.0-windows", "MetaMorpheusGUI.exe");
        Assert.That(paths.IndexOf(Gui("Debug")), Is.InRange(0, paths.IndexOf(Gui("Release")) - 1));
    }

    [Test]
    public void ResolveGuiExecutable_StartsTheDebugGuiForADebugBuildOfTheToolWhenBothExist()
    {
        string tree = Path.Combine(_directory, "MetaMorpheus");
        string toolDirectory = Path.Combine(tree, "MetaDrawAgentMcp", "bin", "Debug", "net10.0-windows");
        foreach (string configuration in new[] { "Release", "Debug" })
        {
            string folder = Path.Combine(tree, "GUI", "bin", configuration, "net10.0-windows");
            Directory.CreateDirectory(folder);
            File.WriteAllText(Path.Combine(folder, "MetaMorpheusGUI.exe"), "");
        }

        string found = MetaDrawLauncherOptions.BuildOutputPaths(toolDirectory).First(File.Exists);

        Assert.That(found, Is.EqualTo(Path.Combine(tree, "GUI", "bin", "Debug", "net10.0-windows", "MetaMorpheusGUI.exe")));
    }

    [Test]
    public void ResolveGuiExecutable_ReturnsAnExistingFileAsGiven()
    {
        string executable = Path.Combine(_directory, "Custom.exe");
        File.WriteAllText(executable, string.Empty);

        Assert.That(new MetaDrawLauncherOptions { GuiExecutablePath = executable }.ResolveGuiExecutable(), Is.EqualTo(executable));
    }

    [Test, NonParallelizable]
    public void ResolveGuiExecutable_LooksInsideADirectoryForTheGuiExecutable()
    {
        string executable = Path.Combine(_directory, "MetaMorpheusGUI.exe");
        File.WriteAllText(executable, string.Empty);

        Assert.That(new MetaDrawLauncherOptions { GuiExecutablePath = _directory }.ResolveGuiExecutable(), Is.EqualTo(executable));
        WithGuiPathVariable(_directory, () =>
            Assert.That(new MetaDrawLauncherOptions().ResolveGuiExecutable(), Is.EqualTo(executable)));
    }

    [Test]
    public void ResolveGuiExecutable_DirectoryWithoutTheGuiExecutableIsNotFound()
    {
        var exception = Assert.Throws<FileNotFoundException>(() =>
            new MetaDrawLauncherOptions { GuiExecutablePath = _directory }.ResolveGuiExecutable());

        Assert.That(exception.Message, Is.EqualTo(
            "Could not locate MetaMorpheusGUI.exe. Set METAMORPHEUS_GUI_PATH to the executable. Searched: " + _directory));
    }

    [Test]
    public void ResolveGuiExecutable_MissingPathIsNotFound()
    {
        string missing = Path.Combine(_directory, "absent", "MetaMorpheusGUI.exe");

        var exception = Assert.Throws<FileNotFoundException>(() =>
            new MetaDrawLauncherOptions { GuiExecutablePath = missing }.ResolveGuiExecutable());

        Assert.That(exception.Message, Does.EndWith("Searched: " + missing));
    }

    [Test]
    public void Launcher_RequiresAClient()
    {
        var exception = Assert.Throws<ArgumentNullException>(() => new MetaDrawLauncher(null));

        Assert.That(exception.ParamName, Is.EqualTo("client"));
    }

    [Test]
    public void Launch_DoesNotStartAProcessWhenTheGuiExecutableCannotBeFound()
    {
        var client = new AgentEdgeCaseFakeClient();
        var processLauncher = new AgentEdgeCaseFakeProcessLauncher();
        MetaDrawLauncherOptions options = Options(processLauncher);
        options.GuiExecutablePath = Path.Combine(_directory, "absent.exe");

        Assert.ThrowsAsync<FileNotFoundException>(async () => await new MetaDrawLauncher(client, options).LaunchAsync());
        Assert.That(processLauncher.Starts, Is.Empty);
    }

    [TestCase(0)]
    [TestCase(-1)]
    public async Task Launch_WithoutAProcessIdAcceptsTheNewestWindowThatWasNotThereBefore(int reportedProcessId)
    {
        var client = new AgentEdgeCaseFakeClient();
        client.Add("existing", processId: 11, startTimeUtc: DateTime.UtcNow.AddHours(-1));
        client.OnList = call =>
        {
            if (call != 2)
                return;

            // The id of the window that was already open comes back with different casing: still not new.
            client.Instances[0] = AgentEdgeCaseFakeClient.Endpoint("EXISTING", 11, "MetaDraw", DateTime.UtcNow);
            client.Add("older-new", processId: 21, startTimeUtc: DateTime.UtcNow.AddSeconds(-30));
            client.Add("newest-new", processId: 22, startTimeUtc: DateTime.UtcNow.AddSeconds(-1));
        };
        var processLauncher = new AgentEdgeCaseFakeProcessLauncher { ProcessId = reportedProcessId };

        AgentInstanceEndpoint started = await new MetaDrawLauncher(client, Options(processLauncher)).LaunchAsync();

        Assert.That(started.InstanceId, Is.EqualTo("newest-new"));
        Assert.That(processLauncher.Starts, Has.Count.EqualTo(1));
        Assert.That(client.ListCalls, Is.EqualTo(2), "one baseline listing and one poll");
    }

    [Test]
    public void Launch_IgnoresNewWindowsOfOtherProcessesAndTimesOut()
    {
        var client = new AgentEdgeCaseFakeClient();
        client.OnList = call =>
        {
            if (call == 2)
                client.Add("someone-elses-window", processId: 999);
        };
        var processLauncher = new AgentEdgeCaseFakeProcessLauncher { ProcessId = 4242 };
        MetaDrawLauncherOptions options = Options(processLauncher);
        options.StartupTimeout = TimeSpan.FromMilliseconds(80);

        var exception = Assert.ThrowsAsync<TimeoutException>(async () =>
            await new MetaDrawLauncher(client, options).LaunchAsync());

        Assert.That(exception.Message, Is.EqualTo(
            "MetaMorpheus did not register a MetaDraw window within 0 seconds. If a MetaDraw window did open, its agent " +
            "bridge could not start: check that MetaMorpheus can write to " + MetaDrawPipeClientOptions.DefaultRegistryDirectory +
            ". Executable: " + options.GuiExecutablePath));
        Assert.That(processLauncher.Starts, Has.Count.EqualTo(1));
        Assert.That(client.ListCalls, Is.GreaterThanOrEqualTo(2));
    }

    [Test]
    public void Launch_CancellationWhileWaitingStopsThePolling()
    {
        using var cancellation = new CancellationTokenSource();
        var client = new AgentEdgeCaseFakeClient();
        client.OnList = call =>
        {
            if (call == 3)
                cancellation.Cancel();
        };
        var processLauncher = new AgentEdgeCaseFakeProcessLauncher { ProcessId = 4242 };

        Assert.CatchAsync<OperationCanceledException>(async () =>
            await new MetaDrawLauncher(client, Options(processLauncher)).LaunchAsync(cancellation.Token));
        Assert.That(processLauncher.Starts, Has.Count.EqualTo(1));
        Assert.That(client.ListCalls, Is.EqualTo(3));
    }

    private MetaDrawLauncherOptions Options(AgentEdgeCaseFakeProcessLauncher processLauncher)
    {
        string fakeGui = Path.Combine(_directory, "FakeGui.exe");
        File.WriteAllText(fakeGui, string.Empty);
        return new MetaDrawLauncherOptions
        {
            GuiExecutablePath = fakeGui,
            ProcessLauncher = processLauncher,
            StartupTimeout = TimeSpan.FromSeconds(5),
            PollInterval = TimeSpan.FromMilliseconds(5)
        };
    }

    private static void WithGuiPathVariable(string value, Action action)
    {
        string original = Environment.GetEnvironmentVariable(MetaDrawLauncherOptions.GuiPathVariable);
        Environment.SetEnvironmentVariable(MetaDrawLauncherOptions.GuiPathVariable, value);
        try
        {
            action();
        }
        finally
        {
            Environment.SetEnvironmentVariable(MetaDrawLauncherOptions.GuiPathVariable, original);
        }
    }
}

/// <summary>Reading the spectra file name out of a PSM table and finding that spectra file on disk.</summary>
[TestFixture]
public class AgentResultLocatorEdgeCaseTests
{
    private const string Header = "File Name Only\tFull Sequence\tMS2 Scan Number\tPrecursor Charge";

    private string _directory;

    [SetUp]
    public void SetUp()
    {
        _directory = Path.Combine(Path.GetTempPath(), "metadraw-locator-edge-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_directory);
    }

    [TearDown]
    public void TearDown()
    {
        if (Directory.Exists(_directory))
            Directory.Delete(_directory, true);
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("   ")]
    public void ResolveFileName_BlankPathIsNotFound(string resultPath)
    {
        var exception = Assert.Throws<FileNotFoundException>(() => PsmResultLocator.ResolveFileName(resultPath, 7, "PEPTIDE", 2));

        Assert.That(exception.Message, Is.EqualTo("The result table was not found."));
    }

    [Test]
    public void ResolveFileName_MissingFileIsNotFound()
    {
        string missing = Path.Combine(_directory, "absent.psmtsv");

        var exception = Assert.Throws<FileNotFoundException>(() => PsmResultLocator.ResolveFileName(missing, 7, "PEPTIDE", 2));

        Assert.That(exception.Message, Is.EqualTo("The result table was not found."));
        Assert.That(exception.FileName, Is.EqualTo(missing));
    }

    [Test]
    public void ResolveFileName_EmptyFileIsRejected()
    {
        string result = Path.Combine(_directory, "results.psmtsv");
        File.WriteAllText(result, string.Empty);

        var exception = Assert.Throws<InvalidOperationException>(() => PsmResultLocator.ResolveFileName(result, 7, "PEPTIDE", 2));

        Assert.That(exception.Message, Is.EqualTo($"'{result}' is empty."));
    }

    [TestCase("Full Sequence\tMS2 Scan Number\tPrecursor Charge", "PEPTIDE\t7\t2", TestName = "ResolveFileName_MissingColumn(file name)")]
    [TestCase("File Name Only\tFull Sequence\tPrecursor Charge", "spectra\tPEPTIDE\t2", TestName = "ResolveFileName_MissingColumn(scan number)")]
    [TestCase("File Name Only\tMS2 Scan Number\tPrecursor Charge", "spectra\t7\t2", TestName = "ResolveFileName_MissingColumn(full sequence)")]
    [TestCase("File Name Only\tFull Sequence\tMS2 Scan Number", "spectra\tPEPTIDE\t7", TestName = "ResolveFileName_MissingColumn(precursor charge)")]
    public void ResolveFileName_MissingColumnIsRejected(string header, string row)
    {
        string result = WriteTable(header, row);

        var exception = Assert.Throws<InvalidOperationException>(() => PsmResultLocator.ResolveFileName(result, 7, "PEPTIDE", 2));

        Assert.That(exception.Message, Does.StartWith("'results.psmtsv' is missing one of the columns MetaDraw needs: "));
        Assert.That(exception.Message, Does.EndWith("Pass --file-name to supply the spectra name explicitly."));
    }

    [Test]
    public void ResolveFileName_NoRowWithTheExactIdentityIsRejected()
    {
        string result = WriteTable(Header,
            "too\tshort",
            "spectra\tPEPTIDE\tseven\t2",
            "spectra\tPEPTIDE\t8\t2",
            "spectra\tPEPTIDE\t7\ttwo",
            "spectra\tPEPTIDE\t7\t3",
            "spectra\tPEPTIDE[Oxidation]\t7\t2",
            "spectra\tpeptide\t7\t2",
            "   \tPEPTIDE\t7\t2");

        var exception = Assert.Throws<InvalidOperationException>(() => PsmResultLocator.ResolveFileName(result, 7, "PEPTIDE", 2));

        Assert.That(exception.Message, Is.EqualTo(
            "No row in 'results.psmtsv' matched scan 7, charge 2, and the supplied sequence. Pass --file-name to skip this lookup."));
    }

    [Test]
    public void ResolveFileName_SkipsRowsWithoutAFileNameAndTrimsTheOneItFinds()
    {
        string result = WriteTable(Header,
            "\tPEPTIDE\t7\t2",
            "other\tPEPTIDE\t9\t2",
            "  spectra  \tPEPTIDE\t7\t2",
            "SPECTRA\tPEPTIDE\t7\t2");

        Assert.That(PsmResultLocator.ResolveFileName(result, 7, "PEPTIDE", 2), Is.EqualTo("spectra").IgnoreCase);
    }

    [Test]
    public void ResolveFileName_MatchesHeadersIgnoringCaseAndPaddingAndPrefersTheSpecificNames()
    {
        string result = WriteTable(
            "File Name\tScan Number\t full sequence \tPRECURSOR CHARGE\tFile Name Only\tMS2 Scan Number",
            @"C:\data\wrong.raw" + "\t1\tPEPTIDE\t2\tright\t7");

        Assert.That(PsmResultLocator.ResolveFileName(result, 7, "PEPTIDE", 2), Is.EqualTo("right"));
    }

    [Test]
    public void FindSpectra_WithoutAFileNameFindsNothing()
    {
        File.WriteAllText(Path.Combine(_directory, "spectra.mgf"), string.Empty);
        string result = Path.Combine(_directory, "results.psmtsv");

        Assert.That(PsmResultLocator.FindSpectra(result, null), Is.Empty);
        Assert.That(PsmResultLocator.FindSpectra(result, "  "), Is.Empty);
    }

    [Test]
    public void FindSpectra_ResultInAMissingDirectoryOrAtADriveRootFindsNothing()
    {
        string missingDirectory = Path.Combine(_directory, "absent", "results.psmtsv");
        string driveRoot = Path.GetPathRoot(Path.GetFullPath(_directory));

        Assert.That(PsmResultLocator.FindSpectra(missingDirectory, "spectra"), Is.Empty);
        Assert.That(PsmResultLocator.FindSpectra(driveRoot, "spectra"), Is.Empty);
    }

    [Test]
    public void FindSpectra_ReturnsSpectraFilesAndBrukerDirectoriesForThatNameOnly()
    {
        string[] expected =
        {
            Touch("spectra.baf"), Touch("spectra.MGF"), Touch("spectra.mzML"), Touch("spectra.raw"),
            CreateDirectory("spectra.D")
        };
        Touch("spectra");
        Touch("spectra.txt");
        Touch("spectra.psmtsv");
        Touch("spectra2.raw");
        Touch("other.raw");
        Touch("my-spectra.raw");
        CreateDirectory("spectra.tdf");
        CreateDirectory("spectra.results");
        string result = Touch("results.psmtsv");

        string[] found = PsmResultLocator.FindSpectra(result, "Spectra");

        Assert.That(found, Is.EquivalentTo(expected));
        Assert.That(found, Is.Ordered.Using((System.Collections.IComparer)StringComparer.OrdinalIgnoreCase));
    }

    [Test]
    public void FindSpectra_AcceptsAFileNameThatAlreadyHasItsExtension()
    {
        string spectraFile = Touch("run1.mzML");
        string brukerDirectory = CreateDirectory("run2.d");
        Touch("run1.mzML.bak");
        string result = Touch("results.psmtsv");

        Assert.That(PsmResultLocator.FindSpectra(result, "run1.mzml"), Is.EqualTo(new[] { spectraFile }));
        Assert.That(PsmResultLocator.FindSpectra(result, "run2.d"), Is.EqualTo(new[] { brukerDirectory }));
    }

    private string WriteTable(string header, params string[] rows)
    {
        string path = Path.Combine(_directory, "results.psmtsv");
        File.WriteAllLines(path, new[] { header }.Concat(rows));
        return path;
    }

    private string Touch(string name)
    {
        string path = Path.Combine(_directory, name);
        File.WriteAllText(path, string.Empty);
        return path;
    }

    private string CreateDirectory(string name) => Directory.CreateDirectory(Path.Combine(_directory, name)).FullName;
}

/// <summary>A pipe client whose live windows and replies are set by the test.</summary>
internal sealed class AgentEdgeCaseFakeClient : IMetaDrawAgentClient
{
    public List<AgentInstanceEndpoint> Instances { get; } = new();

    public List<(string InstanceId, string Method, string Args)> Sent { get; } = new();

    public int ListCalls { get; private set; }

    /// <summary>Runs at the start of every listing with the 1-based number of that call.</summary>
    public Action<int> OnList { get; set; } = _ => { };

    public Func<string, JsonElement, AgentPipeReply> Handler { get; set; } =
        (_, _) => new AgentPipeReply { Ok = true, Result = JsonSerializer.SerializeToElement(new { }) };

    public static AgentInstanceEndpoint Endpoint(string instanceId, int processId, string title, DateTime startTimeUtc) => new()
    {
        InstanceId = instanceId,
        ProcessId = processId,
        ProcessStartTimeUtc = startTimeUtc,
        PipeName = "MetaDraw.AgentBridge." + instanceId,
        ProtocolVersion = AgentPipeProtocol.Version1,
        Title = title
    };

    public void Add(string instanceId, int processId = 42, string title = "MetaDraw: test", DateTime? startTimeUtc = null) =>
        Instances.Add(Endpoint(instanceId, processId, title, startTimeUtc ?? DateTime.UtcNow));

    public Task<IReadOnlyList<AgentInstanceEndpoint>> ListInstancesAsync(CancellationToken cancellationToken = default)
    {
        ListCalls++;
        OnList(ListCalls);
        return Task.FromResult<IReadOnlyList<AgentInstanceEndpoint>>(Instances.ToArray());
    }

    public Task<AgentPipeReply> SendAsync(
        string instanceId, string method, JsonElement args, CancellationToken cancellationToken = default)
    {
        Sent.Add((instanceId, method, args.ValueKind == JsonValueKind.Undefined ? "{}" : args.GetRawText()));
        return Task.FromResult(Handler(method, args));
    }
}

/// <summary>Records what would have been started instead of starting it.</summary>
internal sealed class AgentEdgeCaseFakeProcessLauncher : IMetaDrawProcessLauncher
{
    public int ProcessId { get; set; }

    public List<(string Executable, string[] Arguments)> Starts { get; } = new();

    public int Start(string executablePath, IReadOnlyList<string> arguments)
    {
        Starts.Add((executablePath, arguments.ToArray()));
        return ProcessId;
    }
}
