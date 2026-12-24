using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using MetaDrawAgentMcp;

namespace MetaDrawCli;

/// <summary>A shell entry point to the same pipe client used by the MCP tools.</summary>
public sealed class MetaDrawCliApp(
    IMetaDrawAgentClient client, MetaDrawLauncher launcher, TextWriter output, TextWriter error)
{
    private static readonly JsonElement Empty = JsonSerializer.SerializeToElement(new { });
    private readonly IMetaDrawAgentClient _client = client;
    private readonly MetaDrawLauncher _launcher = launcher;
    private readonly TextWriter _output = output;
    private readonly TextWriter _error = error;

    public static Task<int> RunAsync(string[] args)
    {
        var client = new MetaDrawPipeClient();
        return new MetaDrawCliApp(client, new MetaDrawLauncher(client), Console.Out, Console.Error).ExecuteAsync(args);
    }

    public async Task<int> ExecuteAsync(string[] args, CancellationToken cancellationToken = default)
    {
        if (args.Length == 0 || string.Equals(args[0], "--help", StringComparison.OrdinalIgnoreCase)
            || string.Equals(args[0], "help", StringComparison.OrdinalIgnoreCase))
        {
            _output.WriteLine("metadraw list | state [--instance ID] | call METHOD [--args JSON] [--instance ID] | show RESULT.psmtsv --scan N --sequence FULL_SEQUENCE --charge Z [--spectra PATH] [--file-name NAME] [--instance ID | --new-window] [--json]");
            return 0;
        }

        try
        {
            var options = Parse(args.Skip(1).ToArray());
            string verb = args[0].ToLowerInvariant();
            if (verb == "list")
            {
                var instances = await _client.ListInstancesAsync(cancellationToken);
                if (options.Json) _output.WriteLine(JsonSerializer.Serialize(instances.Select(i => new { i.InstanceId, i.Title, i.ProcessId })));
                else if (instances.Count == 0) _output.WriteLine("No MetaDraw windows are running.");
                else foreach (var instance in instances) _output.WriteLine($"{instance.InstanceId}\t{instance.Title}");
                return 0;
            }

            if (verb is not ("state" or "call" or "show"))
                throw new ArgumentException($"Unknown verb '{verb}'. Run 'metadraw --help'.");

            string[] paths = [];
            string fileName = null;
            int scan = 0, charge = 0;
            string sequence = null;
            if (verb == "show")
            {
                if (options.Positionals.Count != 1 || !options.TryPositiveInt("scan", out scan)
                    || !options.TryPositiveInt("charge", out charge)
                    || string.IsNullOrWhiteSpace(sequence = options.Get("sequence")))
                    throw new ArgumentException("show requires RESULT.psmtsv --scan N --sequence FULL_SEQUENCE --charge Z.");

                string result = Path.GetFullPath(options.Positionals[0]);
                if (!File.Exists(result)) throw new FileNotFoundException("Result table not found.", result);
                fileName = options.Get("file-name") ?? PsmResultLocator.ResolveFileName(result, scan, sequence, charge);
                string[] spectra = options.Spectra.Count > 0
                    ? options.Spectra.Select(Path.GetFullPath).ToArray()
                    : PsmResultLocator.FindSpectra(result, fileName);
                if (spectra.Length == 0) throw new ArgumentException($"Spectra for '{fileName}' not found beside the result table. Pass --spectra PATH.");
                paths = spectra.Append(result).ToArray();
                foreach (string path in paths)
                    if (!File.Exists(path) && !Directory.Exists(path)) throw new FileNotFoundException("Input not found.", path);
            }

            var live = await _client.ListInstancesAsync(cancellationToken);
            string requested = options.Get("instance");
            AgentInstanceEndpoint target;
            if (requested != null)
            {
                target = live.FirstOrDefault(i => string.Equals(i.InstanceId, requested, StringComparison.OrdinalIgnoreCase));
                if (target == null) return Fail(AgentPipeErrorCode.StaleInstance, $"No live MetaDraw window with id '{requested}'.", options.Json);
            }
            else if (verb == "show" && (options.NewWindow || live.Count == 0))
            {
                target = await _launcher.LaunchAsync(cancellationToken);
            }
            else if (live.Count == 1) target = live[0];
            else return Fail(live.Count == 0 ? AgentPipeErrorCode.StaleInstance : AgentPipeErrorCode.InvalidInput,
                live.Count == 0 ? "No MetaDraw window is running. Use 'metadraw show'." : "Multiple windows are open. Pass --instance ID or --new-window.", options.Json);

            if (verb == "show")
            {
                // What the window had to say about a load that succeeded, such as PSMs it skipped
                // because their spectra file was not given.
                string notices = null;
                foreach (string method in new[] { "add_files", "load_files" })
                {
                    AgentPipeReply step = await _client.SendAsync(target.InstanceId, method,
                        JsonSerializer.SerializeToElement(new { paths }), cancellationToken);
                    if (!step.Ok) return Report(target.InstanceId, step, options.Json);
                    if (step.Result.ValueKind == JsonValueKind.Object && step.Result.TryGetProperty("message", out JsonElement message)
                        && message.ValueKind == JsonValueKind.String && !string.IsNullOrWhiteSpace(message.GetString()))
                        notices = message.GetString();
                }

                AgentPipeReply displayed = await _client.SendAsync(target.InstanceId, "try_display_psm",
                    JsonSerializer.SerializeToElement(new { resultFilePath = paths[^1], fileName, scanNumber = scan, fullSequence = sequence, precursorCharge = charge }), cancellationToken);
                return Report(target.InstanceId, displayed, options.Json, $"Displayed {fileName} scan {scan} in {target.InstanceId}", notices);
            }

            if (verb == "state")
                return Report(target.InstanceId, await _client.SendAsync(target.InstanceId, "get_state", Empty, cancellationToken), options.Json);

            if (options.Positionals.Count != 1 || !AllowedMethods.Contains(options.Positionals[0]))
                throw new ArgumentException("call requires one supported method name (run the MCP tool listing to see available methods).");
            string raw = options.Get("args") ?? "{}";
            using var document = JsonDocument.Parse(raw);
            return Report(target.InstanceId, await _client.SendAsync(target.InstanceId, options.Positionals[0], document.RootElement, cancellationToken), options.Json);
        }
        catch (OperationCanceledException) { return Fail(AgentPipeErrorCode.Cancelled, "Cancelled."); }
        catch (TimeoutException ex) { return Fail(AgentPipeErrorCode.Timeout, ex.Message); }
        catch (Exception ex) when (ex is ArgumentException or FileNotFoundException or InvalidOperationException or JsonException)
        {
            return Fail(AgentPipeErrorCode.InvalidInput, ex.Message);
        }
    }

    private static readonly HashSet<string> AllowedMethods = new(StringComparer.Ordinal)
    {
        "get_state", "add_files", "load_files", "unload_files", "try_display_psm", "select_tab",
        "select_decon_scan", "select_chimera_group", "get_filters", "set_filters"
    };

    private int Report(string instanceId, AgentPipeReply reply, bool json, string success = null, string notices = null)
    {
        AgentPipeErrorCode status = reply.Ok ? AgentPipeErrorCode.Ok : reply.Error?.Code ?? AgentPipeErrorCode.Internal;
        if (!reply.Ok && status == AgentPipeErrorCode.Ok) status = AgentPipeErrorCode.Internal; // a failed reply never reports success
        if (json)
            _output.WriteLine(JsonSerializer.Serialize(new
            {
                instanceId, ok = reply.Ok, status = status.ToString(),
                message = (reply.Ok ? notices : null) ?? reply.Error?.Message ?? "",
                result = reply.Ok && reply.Result.ValueKind != JsonValueKind.Undefined ? (object)reply.Result : null
            }));
        else if (reply.Ok)
        {
            _output.WriteLine(success ?? $"Ok: {instanceId} {reply.Result}");
            if (notices != null) _output.WriteLine(notices);
        }
        else _error.WriteLine($"{status}: {reply.Error?.Message}");
        return ExitCode(status);
    }

    private int Fail(AgentPipeErrorCode code, string message, bool json = false)
    {
        if (json) _output.WriteLine(JsonSerializer.Serialize(new { ok = false, status = code.ToString(), message }));
        else _error.WriteLine($"{code}: {message}");
        return ExitCode(code);
    }

    private static int ExitCode(AgentPipeErrorCode code) => code switch
    {
        AgentPipeErrorCode.Ok => 0, AgentPipeErrorCode.InvalidInput => 2,
        AgentPipeErrorCode.NotFound => 3, AgentPipeErrorCode.Ambiguous => 4,
        AgentPipeErrorCode.FilteredOut => 5, AgentPipeErrorCode.StaleInstance => 6,
        AgentPipeErrorCode.LoadFailed => 7, AgentPipeErrorCode.Timeout => 8,
        AgentPipeErrorCode.Unsupported => 10, AgentPipeErrorCode.Cancelled => 11, _ => 9
    };

    private static Options Parse(string[] args)
    {
        var options = new Options();
        for (int i = 0; i < args.Length; i++)
        {
            string arg = args[i];
            if (arg is "--json" or "--new-window")
            {
                if (arg == "--json") options.Json = true;
                else options.NewWindow = true;
                continue;
            }
            if (!arg.StartsWith("--", StringComparison.Ordinal)) { options.Positionals.Add(arg); continue; }
            string name = arg[2..];
            if (name is not ("instance" or "scan" or "charge" or "sequence" or "spectra" or "file-name" or "args"))
                throw new ArgumentException($"Unknown option '{arg}'.");
            if (++i >= args.Length) throw new ArgumentException($"{arg} requires a value.");
            if (name == "spectra") options.Spectra.Add(args[i]);
            else options.Values[name] = args[i];
        }
        return options;
    }

    private sealed class Options
    {
        public bool Json { get; set; }
        public bool NewWindow { get; set; }
        public List<string> Positionals { get; } = [];
        public List<string> Spectra { get; } = [];
        public Dictionary<string, string> Values { get; } = new(StringComparer.Ordinal);
        public string Get(string key) => Values.GetValueOrDefault(key);
        public bool TryPositiveInt(string key, out int value) =>
            int.TryParse(Get(key), NumberStyles.Integer, CultureInfo.InvariantCulture, out value) && value > 0;
    }
}
