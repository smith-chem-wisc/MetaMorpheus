using System;
using System.Collections.Generic;
using System.Linq;

namespace GuiFunctions.MetaDraw.AgentBridge;

/// <summary>
/// Parses the process command line for MetaDraw-only startup. Kept free of WPF types so
/// the contract can be tested without creating a window.
/// </summary>
public sealed class MetaDrawLaunchOptions
{
    public const string MetaDrawArgument = "--metadraw";

    public bool MetaDrawOnly { get; private init; }

    public string[] Files { get; private init; } = Array.Empty<string>();

    public static MetaDrawLaunchOptions Parse(string[] args)
    {
        if (args == null || args.Length == 0)
            return new MetaDrawLaunchOptions();

        var files = new List<string>();
        bool metaDrawOnly = false;

        foreach (string argument in args)
        {
            if (string.IsNullOrWhiteSpace(argument))
                continue;

            if (string.Equals(argument, MetaDrawArgument, StringComparison.OrdinalIgnoreCase))
            {
                metaDrawOnly = true;
                continue;
            }

            // Ignore unknown switches so future flags do not become file paths.
            if (argument.StartsWith("-", StringComparison.Ordinal))
                continue;

            files.Add(argument);
        }

        return new MetaDrawLaunchOptions
        {
            MetaDrawOnly = metaDrawOnly,
            Files = files.Distinct(StringComparer.OrdinalIgnoreCase).ToArray()
        };
    }
}
