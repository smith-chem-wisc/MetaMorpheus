using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using GuiFunctions.MetaDraw.AgentBridge;
using MetaDrawAgentMcp;
using NUnit.Framework;

namespace Test.MetaDraw;

[TestFixture]
public class AgentLaunchTests
{
    [Test]
    public void LaunchOptions_WithoutMetaDrawFlag_LoadsMainWindow()
    {
        MetaDrawLaunchOptions options = MetaDrawLaunchOptions.Parse(Array.Empty<string>());

        Assert.That(options.MetaDrawOnly, Is.False);
        Assert.That(options.Files, Is.Empty);
    }

    [Test]
    public void LaunchOptions_MetaDrawFlagCollectsFilesAndIgnoresUnknownSwitches()
    {
        MetaDrawLaunchOptions options = MetaDrawLaunchOptions.Parse(new[]
        {
            "--METADRAW", "results.psmtsv", "--future-flag", "spectra.mgf", "results.psmtsv"
        });

        Assert.That(options.MetaDrawOnly, Is.True);
        Assert.That(options.Files, Is.EqualTo(new[] { "results.psmtsv", "spectra.mgf" }));
    }

    [Test]
    public async Task Launcher_StartsMetaDrawOnlyAndWaitsForTheNewRegistration()
    {
        var client = new SequencedClient();
        client.Enqueue();
        client.Enqueue(Endpoint("existing-instance", processId: 11));
        client.Enqueue(Endpoint("new-instance", processId: 4242));
        var processLauncher = new FakeProcessLauncher { ProcessId = 4242 };
        MetaDrawLauncherOptions options = Options(processLauncher);

        AgentInstanceEndpoint result = await new MetaDrawLauncher(client, options)
            .LaunchAsync();

        Assert.That(result.InstanceId, Is.EqualTo("new-instance"));
        Assert.That(processLauncher.Starts, Has.Count.EqualTo(1));
        Assert.That(processLauncher.Starts[0].Arguments, Is.EqualTo(new[] { "--metadraw" }));
        Assert.That(processLauncher.Starts[0].Executable, Is.EqualTo(options.GuiExecutablePath));
    }

    [Test]
    public void Launcher_TimesOutWhenNoWindowRegisters()
    {
        var client = new SequencedClient();
        client.Enqueue();
        MetaDrawLauncherOptions options = Options(new FakeProcessLauncher());
        options.StartupTimeout = TimeSpan.FromMilliseconds(300);
        options.PollInterval = TimeSpan.FromMilliseconds(20);

        Assert.ThrowsAsync<TimeoutException>(async () =>
            await new MetaDrawLauncher(client, options).LaunchAsync());
    }

    private static MetaDrawLauncherOptions Options(FakeProcessLauncher launcher) => new()
    {
        GuiExecutablePath = Path.GetTempFileName(),
        ProcessLauncher = launcher,
        StartupTimeout = TimeSpan.FromSeconds(2),
        PollInterval = TimeSpan.FromMilliseconds(10)
    };

    private static AgentInstanceEndpoint Endpoint(string instanceId, int processId) => new()
    {
        InstanceId = instanceId,
        PipeName = "MetaDraw.AgentBridge." + instanceId,
        ProcessId = processId,
        ProcessStartTimeUtc = processId == 4242 ? DateTime.UtcNow : DateTime.UtcNow.AddMinutes(-5),
        ProtocolVersion = 1,
        Title = "MetaDraw"
    };

    private sealed class FakeProcessLauncher : IMetaDrawProcessLauncher
    {
        public int ProcessId { get; set; }

        public List<(string Executable, string[] Arguments)> Starts { get; } = new();

        public int Start(string executablePath, IReadOnlyList<string> arguments)
        {
            Starts.Add((executablePath, arguments.ToArray()));
            return ProcessId;
        }
    }

    private sealed class SequencedClient : IMetaDrawAgentClient
    {
        private readonly Queue<AgentInstanceEndpoint[]> _lists = new();

        public void Enqueue(params AgentInstanceEndpoint[] instances) => _lists.Enqueue(instances);

        public Task<IReadOnlyList<AgentInstanceEndpoint>> ListInstancesAsync(CancellationToken cancellationToken = default) =>
            Task.FromResult<IReadOnlyList<AgentInstanceEndpoint>>(
                _lists.Count > 0 ? _lists.Dequeue() : Array.Empty<AgentInstanceEndpoint>());

        public Task<AgentPipeReply> SendAsync(
            string instanceId, string method, JsonElement args, CancellationToken cancellationToken = default) =>
            throw new NotSupportedException();
    }
}
