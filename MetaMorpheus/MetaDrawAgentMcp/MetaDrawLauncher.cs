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

        var fromEnvironment = Environment.GetEnvironmentVariable(GuiPathVariable);
        if (!string.IsNullOrWhiteSpace(fromEnvironment))
            return new[] { fromEnvironment };

        return BuildOutputPaths(AppContext.BaseDirectory);
    }

    /// <summary>
    /// Where the GUI can be for a tool in <paramref name="baseDirectory"/>: beside the tool, which is
    /// where the installer puts it, then in the GUI build outputs of a source tree above the tool.
    /// The build configuration the tool itself was built in is tried first, so that a Debug build of
    /// the tool starts the Debug GUI built with it and not an older Release build.
    /// </summary>
    public static IReadOnlyList<string> BuildOutputPaths(string baseDirectory)
    {
        var candidates = new List<string> { Path.Combine(baseDirectory, "MetaMorpheusGUI.exe") };
        string[] configurations = BuildConfigurationOf(baseDirectory) == "Debug"
            ? new[] { "Debug", "Release" }
            : new[] { "Release", "Debug" };

        var directory = new DirectoryInfo(baseDirectory);
        for (int depth = 0; depth < 6 && directory != null; depth++, directory = directory.Parent)
        {
            foreach (string configuration in configurations)
            {
                candidates.Add(Path.Combine(directory.FullName, "GUI", "bin", configuration,
                    "net10.0-windows", "MetaMorpheusGUI.exe"));
                candidates.Add(Path.Combine(directory.FullName, "MetaMorpheus", "GUI", "bin", configuration,
                    "net10.0-windows", "MetaMorpheusGUI.exe"));
            }
        }

        return candidates.Distinct(StringComparer.OrdinalIgnoreCase).ToArray();
    }

    /// <summary>
    /// "Debug" or "Release" when a folder of that name holds <paramref name="baseDirectory"/>, as in
    /// bin\Debug\net10.0-windows; the nearest one wins. Null for an installed copy.
    /// </summary>
    private static string BuildConfigurationOf(string baseDirectory)
    {
        for (var directory = new DirectoryInfo(baseDirectory); directory != null; directory = directory.Parent)
        {
            foreach (string configuration in new[] { "Debug", "Release" })
            {
                if (directory.Name.Equals(configuration, StringComparison.OrdinalIgnoreCase))
                    return configuration;
            }
        }

        return null;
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

        // A window that opened but could not start its bridge looks the same from here as one that
        // never opened. The bridge needs the registry folder, so name it.
        throw new TimeoutException(
            $"MetaMorpheus did not register a MetaDraw window within " +
            $"{_options.StartupTimeout.TotalSeconds:0} seconds. If a MetaDraw window did open, its agent bridge " +
            $"could not start: check that MetaMorpheus can write to {MetaDrawPipeClientOptions.DefaultRegistryDirectory}. " +
            $"Executable: {executable}");
    }

}
