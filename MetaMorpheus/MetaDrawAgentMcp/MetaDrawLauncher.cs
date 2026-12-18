using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;

namespace MetaDrawAgentMcp;

/// <summary>
/// Locates a built MetaMorpheus GUI, starts it in MetaDraw-only mode, and waits for the
/// new window to publish itself in the instance registry. The launcher never kills
/// the GUI process after starting it.
/// </summary>
public sealed class MetaDrawLauncherOptions
{
    public const string GuiPathVariable = "METAMORPHEUS_GUI_PATH";
    public const string MetaDrawArgument = "--metadraw";

    public string GuiExecutablePath { get; set; }

    public TimeSpan StartupTimeout { get; set; } = TimeSpan.FromSeconds(150);

    public TimeSpan PollInterval { get; set; } = TimeSpan.FromMilliseconds(250);

    public IMetaDrawProcessLauncher ProcessLauncher { get; set; } = new ShellMetaDrawProcessLauncher();

    public IReadOnlyList<string> KnownGuiPaths()
    {
        if (!string.IsNullOrWhiteSpace(GuiExecutablePath))
            return new[] { GuiExecutablePath };

        var candidates = new List<string>();
        var fromEnvironment = Environment.GetEnvironmentVariable(GuiPathVariable);
        if (!string.IsNullOrWhiteSpace(fromEnvironment))
            return new[] { fromEnvironment };

        var baseDirectory = AppContext.BaseDirectory;
        candidates.Add(Path.Combine(baseDirectory, "MetaMorpheusGUI.exe"));

        var directory = new DirectoryInfo(baseDirectory);
        for (int depth = 0; depth < 6 && directory != null; depth++, directory = directory.Parent)
        {
            foreach (string configuration in new[] { "Release", "Debug" })
            {
                candidates.Add(Path.Combine(directory.FullName, "GUI", "bin", configuration,
                    "net10.0-windows", "MetaMorpheusGUI.exe"));
                candidates.Add(Path.Combine(directory.FullName, "MetaMorpheus", "GUI", "bin", configuration,
                    "net10.0-windows", "MetaMorpheusGUI.exe"));
            }
        }

        return candidates.Distinct(StringComparer.OrdinalIgnoreCase).ToArray();
    }

    public string ResolveGuiExecutable()
    {
        foreach (string candidate in KnownGuiPaths())
        {
            if (string.IsNullOrWhiteSpace(candidate))
                continue;

            if (Directory.Exists(candidate))
            {
                string executable = Path.Combine(candidate, "MetaMorpheusGUI.exe");
                if (File.Exists(executable))
                    return executable;
            }
            else if (File.Exists(candidate))
            {
                return candidate;
            }
        }

        throw new FileNotFoundException(
            $"Could not locate MetaMorpheusGUI.exe. Set {GuiPathVariable} to the executable. " +
            $"Searched: {string.Join("; ", KnownGuiPaths())}");
    }
}

public interface IMetaDrawProcessLauncher
{
    int Start(string executablePath, IReadOnlyList<string> arguments);
}

[System.Diagnostics.CodeAnalysis.ExcludeFromCodeCoverage] // starts the real GUI process; tests use a fake IMetaDrawProcessLauncher
public sealed class ShellMetaDrawProcessLauncher : IMetaDrawProcessLauncher
{
    public int Start(string executablePath, IReadOnlyList<string> arguments)
    {
        var startInfo = new ProcessStartInfo(executablePath)
        {
            // ShellExecute launches the GUI without inheriting this CLI's redirected
            // standard handles. Otherwise a shell waiting for output hangs until the
            // user closes MetaDraw even after the CLI has returned.
            UseShellExecute = true,
            WorkingDirectory = Path.GetDirectoryName(executablePath) ?? Environment.CurrentDirectory
        };

        foreach (string argument in arguments)
            startInfo.ArgumentList.Add(argument);

        using Process process = Process.Start(startInfo);
        return process?.Id ?? -1;
    }
}

public sealed class MetaDrawLauncher
{
    private readonly IMetaDrawAgentClient _client;
    private readonly MetaDrawLauncherOptions _options;

    public MetaDrawLauncher(IMetaDrawAgentClient client, MetaDrawLauncherOptions options = null)
    {
        _client = client ?? throw new ArgumentNullException(nameof(client));
        _options = options ?? new MetaDrawLauncherOptions();
    }

    public async Task<AgentInstanceEndpoint> LaunchAsync(CancellationToken cancellationToken = default)
    {
        IReadOnlyList<AgentInstanceEndpoint> live = await _client
            .ListInstancesAsync(cancellationToken)
            .ConfigureAwait(false);

        var knownIds = new HashSet<string>(live.Select(instance => instance.InstanceId), StringComparer.OrdinalIgnoreCase);
        string executable = _options.ResolveGuiExecutable();

        int processId = _options.ProcessLauncher.Start(executable, new[] { MetaDrawLauncherOptions.MetaDrawArgument });
        DateTime deadline = DateTime.UtcNow + _options.StartupTimeout;

        while (DateTime.UtcNow < deadline)
        {
            cancellationToken.ThrowIfCancellationRequested();

            IReadOnlyList<AgentInstanceEndpoint> current = await _client
                .ListInstancesAsync(cancellationToken)
                .ConfigureAwait(false);

            AgentInstanceEndpoint started = current
                .Where(instance => !knownIds.Contains(instance.InstanceId))
                .Where(instance => processId <= 0 || instance.ProcessId == processId)
                .OrderByDescending(instance => instance.ProcessStartTimeUtc)
                .FirstOrDefault();

            if (started != null)
                return started;

            await Task.Delay(_options.PollInterval, cancellationToken).ConfigureAwait(false);
        }

        throw new TimeoutException(
            $"MetaMorpheus did not register a MetaDraw window within " +
            $"{_options.StartupTimeout.TotalSeconds:0} seconds. Executable: {executable}");
    }

}
