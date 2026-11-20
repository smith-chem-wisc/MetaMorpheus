using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Serialization;

namespace GuiFunctions.MetaDraw.AgentBridge;

/// <summary>
/// A discoverable hint that a MetaDraw window is listening on a named pipe.
/// Readers must treat this data as untrusted and confirm it with a live handshake.
/// </summary>
public sealed class MetaDrawInstanceEntry
{
    [JsonPropertyName("instanceId")]
    public string InstanceId { get; set; }

    [JsonPropertyName("pipeName")]
    public string PipeName { get; set; }

    [JsonPropertyName("processId")]
    public int ProcessId { get; set; }

    [JsonPropertyName("processStartTimeUtc")]
    public DateTime ProcessStartTimeUtc { get; set; }

    [JsonPropertyName("protocolVersion")]
    public int ProtocolVersion { get; set; } = AgentProtocol.Version1;

    [JsonPropertyName("title")]
    public string Title { get; set; }
}

public interface IMetaDrawInstanceRegistry
{
    string DirectoryPath { get; }

    void Register(MetaDrawInstanceEntry entry);

    void Unregister(string instanceId);

    MetaDrawInstanceEntry[] ReadAll();

    bool TryRead(string instanceId, out MetaDrawInstanceEntry entry);

    /// <summary>
    /// Confirms that the entry still refers to the same live process. The process start time
    /// distinguishes this process from an unrelated process that later reused the same PID.
    /// </summary>
    bool ValidateProcessIdentity(MetaDrawInstanceEntry entry);

    int PruneInvalidEntries();
}

/// <summary>
/// Per-user discovery directory containing one atomically replaced JSON file per MetaDraw instance.
/// Files live under LocalApplicationData so other users cannot read or write them.
/// </summary>
public sealed class MetaDrawInstanceRegistry : IMetaDrawInstanceRegistry
{
    private const string EntryFileExtension = ".json";
    private static readonly JsonSerializerOptions JsonOptions = new() { WriteIndented = true };
    private static readonly TimeSpan ProcessStartTimeTolerance = TimeSpan.FromSeconds(1);

    private readonly object _sync = new();

    public MetaDrawInstanceRegistry(string directoryPath = null)
    {
        DirectoryPath = string.IsNullOrWhiteSpace(directoryPath)
            ? DefaultDirectory
            : Path.GetFullPath(directoryPath);
    }

    public static string DefaultDirectory => Path.Combine(
        Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
        "MetaMorpheus",
        "AgentDraw",
        "instances");

    public string DirectoryPath { get; }

    public void Register(MetaDrawInstanceEntry entry)
    {
        if (entry == null)
            throw new ArgumentNullException(nameof(entry));

        entry.InstanceId = NormalizeInstanceId(entry.InstanceId);
        ValidateEntryForRegistration(entry);

        lock (_sync)
        {
            Directory.CreateDirectory(DirectoryPath);

            string finalPath = GetEntryPath(entry.InstanceId);
            string temporaryPath = Path.Combine(
                DirectoryPath,
                $".{Guid.NewGuid():N}{EntryFileExtension}.tmp");

            try
            {
                File.WriteAllText(temporaryPath, JsonSerializer.Serialize(entry, JsonOptions));
                // Move on the same volume replaces the destination atomically, so a reader never
                // observes a half-written entry.
                File.Move(temporaryPath, finalPath, overwrite: true);
            }
            finally
            {
                if (File.Exists(temporaryPath))
                    File.Delete(temporaryPath);
            }
        }
    }

    public void Unregister(string instanceId)
    {
        string normalizedInstanceId = NormalizeInstanceId(instanceId);

        lock (_sync)
        {
            string path = GetEntryPath(normalizedInstanceId);
            if (File.Exists(path))
                File.Delete(path);
        }
    }

    public MetaDrawInstanceEntry[] ReadAll()
    {
        lock (_sync)
        {
            if (!Directory.Exists(DirectoryPath))
                return Array.Empty<MetaDrawInstanceEntry>();

            List<MetaDrawInstanceEntry> entries = new();
            foreach (string file in Directory.EnumerateFiles(DirectoryPath, "*" + EntryFileExtension))
            {
                MetaDrawInstanceEntry entry = TryReadFile(file);
                if (entry != null)
                    entries.Add(entry);
            }

            return entries.ToArray();
        }
    }

    public bool TryRead(string instanceId, out MetaDrawInstanceEntry entry)
    {
        string normalizedInstanceId = NormalizeInstanceId(instanceId);

        lock (_sync)
        {
            string path = GetEntryPath(normalizedInstanceId);
            if (!File.Exists(path))
            {
                entry = null;
                return false;
            }

            entry = TryReadFile(path);
            return entry != null;
        }
    }

    public bool ValidateProcessIdentity(MetaDrawInstanceEntry entry)
    {
        if (entry == null || entry.ProcessId <= 0 || entry.ProcessStartTimeUtc == default)
            return false;

        try
        {
            using Process process = Process.GetProcessById(entry.ProcessId);
            DateTime actualStartTimeUtc = process.StartTime.ToUniversalTime();
            TimeSpan difference = (actualStartTimeUtc - entry.ProcessStartTimeUtc.ToUniversalTime()).Duration();
            return difference <= ProcessStartTimeTolerance;
        }
        catch (ArgumentException)
        {
            return false;
        }
        catch (InvalidOperationException)
        {
            return false;
        }
        catch (System.ComponentModel.Win32Exception)
        {
            return false;
        }
        catch (NotSupportedException)
        {
            return false;
        }
    }

    public int PruneInvalidEntries()
    {
        int removed = 0;
        foreach (MetaDrawInstanceEntry entry in ReadAll())
        {
            if (ValidateProcessIdentity(entry))
                continue;

            Unregister(entry.InstanceId);
            removed++;
        }

        return removed;
    }

    private static MetaDrawInstanceEntry TryReadFile(string path)
    {
        try
        {
            MetaDrawInstanceEntry entry = JsonSerializer.Deserialize<MetaDrawInstanceEntry>(
                File.ReadAllText(path),
                JsonOptions);

            if (entry == null || !Guid.TryParse(entry.InstanceId, out Guid parsedInstanceId))
                return null;

            entry.InstanceId = parsedInstanceId.ToString("D");

            // The file name is derived from the instance id, so a mismatched pair is not a
            // trustworthy hint.
            if (!string.Equals(
                    Path.GetFileName(path),
                    GetEntryFileName(entry.InstanceId),
                    StringComparison.OrdinalIgnoreCase))
                return null;

            return entry;
        }
        catch (JsonException)
        {
            return null;
        }
        catch (IOException)
        {
            return null;
        }
        catch (UnauthorizedAccessException)
        {
            return null;
        }
    }

    private static void ValidateEntryForRegistration(MetaDrawInstanceEntry entry)
    {
        if (string.IsNullOrWhiteSpace(entry.PipeName))
            throw new ArgumentException("A pipe name is required.", nameof(entry));
        if (entry.ProcessId <= 0)
            throw new ArgumentException("A process id is required.", nameof(entry));
        if (entry.ProcessStartTimeUtc == default)
            throw new ArgumentException("A process start time is required.", nameof(entry));
    }

    private static string NormalizeInstanceId(string instanceId)
    {
        if (!Guid.TryParse(instanceId, out Guid parsedInstanceId))
            throw new ArgumentException("The instance id must be a GUID.", nameof(instanceId));

        return parsedInstanceId.ToString("D");
    }

    private string GetEntryPath(string instanceId) =>
        Path.Combine(DirectoryPath, GetEntryFileName(instanceId));

    private static string GetEntryFileName(string instanceId) =>
        NormalizeInstanceId(instanceId) + EntryFileExtension;
}
