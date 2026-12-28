using System;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Net.Http;
using System.Security.Cryptography;
using System.Text.Json;
using System.Threading;

namespace EngineLayer
{
    /// <summary>
    /// The weights file that <c>Prosit2026MetaMorpheusPTM</c> loads: where it is kept, whether the copy on disk is the
    /// one this build expects, and how to fetch it.
    /// <para>
    /// mzLib carries the network but not the weights, by its authors' licence terms (see its THIRD-PARTY-NOTICES.md,
    /// "Ported models"): they are published separately under CC BY 4.0 and are not redistributed with the package. So a
    /// user who turns on <see cref="TaskLayer.SearchParameters.UsePredictedSpectraForSpectralAngle"/> downloads them
    /// once, and MetaMorpheus owns the question of where they then live.
    /// </para>
    /// </summary>
    /// <remarks>
    /// <para>
    /// <b>Why not <see cref="GlobalVariables.DataDir"/>, where every other user file lives.</b> DataDir is
    /// <c>%LOCALAPPDATA%\MetaMorpheus</c> only when the program runs from Program Files; any other build -- portable,
    /// unzipped, or built from source -- gets its own install folder (<see cref="GlobalVariables.SetUpDataDirectory"/>).
    /// A 14 MB download that had to be repeated for every new unzipped build is the one case where that is worth a
    /// deliberate exception, so the weights are always kept in the per-user folder. Everything else, including the
    /// downloaded proteomes in <c>DataDir\Proteomes</c>, keeps the ordinary rule.
    /// </para>
    /// <para>
    /// <b>The build is pinned to one published version.</b> These weights decide spectral angles, which are a PEP
    /// feature, which set q-values, so swapping them changes a search's answers; and the model's held-out verdict was
    /// measured on exactly this file. <see cref="NewerVersionOnZenodo"/> therefore only reports that a newer version
    /// exists. Nothing here ever replaces a verified file.
    /// </para>
    /// </remarks>
    public static class LocalModelWeights
    {
        /// <summary>The file name, as published and as <c>Prosit2026MetaMorpheusPTM</c>'s default path expects it.</summary>
        public const string FileName = "Prosit2026MetaMorpheusPTM.dat";

        /// <summary>The published version this build is pinned to, for messages and for the citation it carries.</summary>
        public const string VersionDoi = "10.5281/zenodo." + PinnedRecordId;

        /// <summary>The Zenodo record of <see cref="VersionDoi"/>. Its "all versions" DOI is not an API record.</summary>
        internal const string PinnedRecordId = "25064622";

        private static string RecordId => PublishedForTests?.RecordId ?? PinnedRecordId;

        /// <summary>
        /// Zenodo answers 403 to a request that names no client, and HttpClient sends no User-Agent of its own, so
        /// every request from here says what it is. A program name and version only: nothing about the person running it.
        /// </summary>
        private const string UserAgent = "MetaMorpheus";

        private static long ExpectedBytes => PublishedForTests?.Bytes ?? 14_446_878;
        private static string ExpectedSha256 => PublishedForTests?.Sha256
            ?? "b9ef2cd74d1aa24d9fd159ae9fe7ac8eb89a4db472c6f122b3a8e68d2a025a44";

        /// <summary>
        /// Set by tests to stand a made-up file in for the published one, which is not redistributed with this
        /// repository. Null in production.
        /// </summary>
        internal static (string RecordId, long Bytes, string Sha256)? PublishedForTests { get; set; }

        /// <summary>Set by tests to answer in Zenodo's place, so they never use the network. Null in production.</summary>
        internal static HttpMessageHandler HandlerForTests { get; set; }

        /// <summary>
        /// Where the weights are kept: per user, so a new build of MetaMorpheus finds the ones already fetched, and under
        /// their Zenodo record, so builds pinned to different versions do not overwrite each other's file.
        /// DoNotVerify because a new Linux account has no ~/.local/share yet, and the default then returns an empty
        /// string, which would make this relative to wherever the command was run.
        /// </summary>
        public static string Folder => Path.Combine(FolderForTests ?? Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData, Environment.SpecialFolderOption.DoNotVerify),
            "MetaMorpheus", "Models"), RecordId);

        /// <summary>Set by tests, in place of the per-user Models folder, so they never read or write it. Null in production.</summary>
        internal static string FolderForTests { get; set; }

        /// <summary>The weights file, whether or not it is there yet.</summary>
        public static string FilePath => Path.Combine(Folder, FileName);

        /// <summary>What the copy on disk is, if anything.</summary>
        public enum State
        {
            /// <summary>Nothing at <see cref="FilePath"/>.</summary>
            Missing,

            /// <summary>A file is there, but it is not the one this build is pinned to.</summary>
            WrongContent,

            /// <summary>The expected file, verified by size and SHA-256.</summary>
            Ready
        }

        /// <summary>
        /// Whether the weights are present and are the ones this build expects, with a sentence saying what to do when
        /// they are not. Hashing 14 MB costs tens of milliseconds, and a search reads this once.
        /// </summary>
        /// <param name="problem">Null when the result is <see cref="State.Ready"/>.</param>
        public static State Check(out string problem)
        {
            if (!File.Exists(FilePath))
            {
                problem = $"The prediction weights are not on this computer. Download {FileName} "
                    + $"({ExpectedBytes / 1_000_000} MB) from https://doi.org/{VersionDoi} into {Folder}, "
                    + "or let MetaMorpheus fetch it for you.";
                return State.Missing;
            }

            var file = new FileInfo(FilePath);
            if (file.Length != ExpectedBytes)
            {
                problem = $"{FilePath} is {file.Length:N0} bytes, and this build expects {ExpectedBytes:N0} "
                    + $"(the weights published at https://doi.org/{VersionDoi}). Delete it and download it again.";
                return State.WrongContent;
            }

            string actual = Sha256Of(FilePath);
            if (!string.Equals(actual, ExpectedSha256, StringComparison.OrdinalIgnoreCase))
            {
                problem = $"{FilePath} is the right size but its SHA-256 is {actual}, where this build expects "
                    + $"{ExpectedSha256}. Delete it and download it again.";
                return State.WrongContent;
            }

            problem = null;
            return State.Ready;
        }

        /// <summary>
        /// How long a download may deliver nothing before it is abandoned. Each read gets a fresh window, so a slow
        /// transfer that keeps delivering runs as long as it needs to. Settable for tests.
        /// </summary>
        internal static TimeSpan StallTimeout = TimeSpan.FromMinutes(1);

        /// <summary>
        /// Fetches the weights into <see cref="FilePath"/> and returns where they landed. The body is streamed to a
        /// neighbouring partial file, checked, and only then moved into place, so an interrupted or corrupted download
        /// never leaves something that <see cref="Check"/> would later trust -- the same write-then-move rule
        /// <see cref="CustomDataFile"/> follows, which matters more here because the file is large enough to be
        /// interrupted in the ordinary course of things. The partial file's name is this download's own, so downloads
        /// that overlap, as cluster jobs started together do, each finish.
        /// </summary>
        /// <param name="report">Called with the bytes received so far and the total, for a progress bar. May be null.</param>
        /// <exception cref="MetaMorpheusException">
        /// The download failed, delivered nothing for <see cref="StallTimeout"/>, or what arrived was not the published file. The partial file is removed first.
        /// </exception>
        /// <exception cref="OperationCanceledException">The caller cancelled.</exception>
        public static string Download(Action<long, long> report = null, CancellationToken cancellationToken = default)
        {
            using var client = NewClient(Timeout.InfiniteTimeSpan);
            return Download(client, report, cancellationToken);
        }

        /// <summary>
        /// <see cref="Download(Action{long,long},CancellationToken)"/> over a caller-supplied client, so the failure
        /// paths -- a refusal, and a body that is not the published file -- can be driven without a live host. The same
        /// seam, for the same reason, that mzLib's <c>Loaders.DownloadContent</c> exposes: those paths matter precisely
        /// when the network is misbehaving, which is the one condition a live test cannot summon on demand.
        /// </summary>
        internal static string Download(HttpClient client, Action<long, long> report = null, CancellationToken cancellationToken = default)
        {
            string partial = $"{FilePath}.{Guid.NewGuid():N}{CustomDataFile.PartialFileExtension}";
            try
            {
                Directory.CreateDirectory(Folder);
                using (var response = WithinStallTimeout(token => client.Send(
                    new HttpRequestMessage(HttpMethod.Get, ContentUrl), HttpCompletionOption.ResponseHeadersRead, token), cancellationToken))
                {
                    if (!response.IsSuccessStatusCode)
                    {
                        throw new MetaMorpheusException(
                            $"Zenodo answered {(int)response.StatusCode} {response.ReasonPhrase}.");
                    }

                    long total = response.Content.Headers.ContentLength ?? ExpectedBytes;
                    using var body = response.Content.ReadAsStream(cancellationToken);
                    using var file = new FileStream(partial, FileMode.CreateNew, FileAccess.Write, FileShare.None);
                    var buffer = new byte[81920];
                    long received = 0;
                    int read;
                    // ReadAsync, because a blocked Read never looks at the token.
                    while ((read = WithinStallTimeout(token => body.ReadAsync(buffer.AsMemory(), token).AsTask().GetAwaiter().GetResult(),
                        cancellationToken)) > 0)
                    {
                        cancellationToken.ThrowIfCancellationRequested();
                        file.Write(buffer, 0, read);
                        received += read;
                        report?.Invoke(received, total);
                    }
                }

                string problem = ContentProblem(partial);
                if (problem != null)
                {
                    throw new MetaMorpheusException(problem);
                }

                try
                {
                    File.Move(partial, FilePath, overwrite: true);
                }
                catch (Exception e) when (e is IOException or UnauthorizedAccessException && Check(out _) == State.Ready)
                {
                    // Another download finished first and its file is being read, which on Windows refuses the
                    // replacement. It is the same verified file, so there is nothing to replace.
                    TryDelete(partial);
                }
                return FilePath;
            }
            catch (MetaMorpheusException)
            {
                TryDelete(partial);
                throw;
            }
            catch (OperationCanceledException)
            {
                TryDelete(partial);
                throw;
            }
            catch (Exception e)
            {
                TryDelete(partial);
                throw new MetaMorpheusException($"Could not download the prediction weights from {ContentUrl}: {e.Message}", e);
            }
        }

        /// <summary>Runs one step of a download, giving up when it takes longer than <see cref="StallTimeout"/>.</summary>
        private static T WithinStallTimeout<T>(Func<CancellationToken, T> step, CancellationToken cancellationToken)
        {
            using var window = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            window.CancelAfter(StallTimeout);
            try
            {
                return step(window.Token);
            }
            catch (OperationCanceledException e) when (!cancellationToken.IsCancellationRequested)
            {
                throw new MetaMorpheusException(
                    $"The download from {ContentUrl} delivered nothing for {StallTimeout.TotalSeconds:N0} seconds, so it was abandoned.", e);
            }
        }

        /// <summary>
        /// The version of the weights published since this build was pinned, as "1.1 (2027-03-04)", or null when this
        /// build has the newest or when Zenodo could not be asked. One small request: the record's metadata, not the
        /// file, and given up on after five seconds, since a search waits for it. Never throws, because a search must
        /// not fail over a version check.
        /// </summary>
        public static string NewerVersionOnZenodo(CancellationToken cancellationToken = default)
        {
            try
            {
                using var client = NewClient(TimeSpan.FromSeconds(5));
                using var response = client.Send(
                    new HttpRequestMessage(HttpMethod.Get, $"https://zenodo.org/api/records/{RecordId}/versions/latest"),
                    cancellationToken);
                if (!response.IsSuccessStatusCode)
                {
                    return null;
                }

                using var json = JsonDocument.Parse(response.Content.ReadAsStream(cancellationToken));
                var record = json.RootElement;
                string doi = Text(record, "doi");
                if (doi == null || doi.EndsWith(RecordId, StringComparison.Ordinal))
                {
                    return null; // this build is pinned to the newest version
                }

                var metadata = record.TryGetProperty("metadata", out var m) ? m : default;
                string version = metadata.ValueKind == JsonValueKind.Object ? Text(metadata, "version") : null;
                string date = metadata.ValueKind == JsonValueKind.Object ? Text(metadata, "publication_date") : null;
                return (version ?? doi) + (date == null ? "" : $" ({date})");
            }
            catch
            {
                return null; // offline, blocked, or Zenodo changed shape: not something a search reports
            }
        }

        private static HttpClient NewClient(TimeSpan timeout)
        {
            var client = HandlerForTests == null ? new HttpClient() : new HttpClient(HandlerForTests, disposeHandler: false);
            client.Timeout = timeout;
            Identify(client);
            return client;
        }

        /// <summary>Names this program to Zenodo; see <see cref="UserAgent"/>.</summary>
        internal static void Identify(HttpClient client)
        {
            if (!client.DefaultRequestHeaders.Contains("User-Agent"))
            {
                client.DefaultRequestHeaders.UserAgent.ParseAdd(UserAgent + "/"
                    + (typeof(LocalModelWeights).Assembly.GetName().Version?.ToString() ?? "0"));
            }
        }

        /// <summary>Where the pinned version's file is served.</summary>
        internal static string ContentUrl =>
            $"https://zenodo.org/api/records/{RecordId}/files/{FileName}/content";

        /// <summary>Why a downloaded file is not the published one, or null when it is.</summary>
        private static string ContentProblem(string path)
        {
            var file = new FileInfo(path);
            if (file.Length != ExpectedBytes)
            {
                return $"the download is {file.Length:N0} bytes, where the published file is {ExpectedBytes:N0}";
            }

            string actual = Sha256Of(path);
            return string.Equals(actual, ExpectedSha256, StringComparison.OrdinalIgnoreCase)
                ? null
                : $"the download's SHA-256 is {actual}, where the published file's is {ExpectedSha256}";
        }

        private static string Sha256Of(string path)
        {
            using var stream = File.OpenRead(path);
            return Convert.ToHexString(SHA256.HashData(stream)).ToLowerInvariant();
        }

        private static string Text(JsonElement element, string name) =>
            element.TryGetProperty(name, out var value) && value.ValueKind == JsonValueKind.String ? value.GetString() : null;

        /// <summary>Best-effort removal of a partial download.</summary>
        private static void TryDelete(string path)
        {
            try
            {
                if (File.Exists(path))
                {
                    File.Delete(path);
                }
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
            }
        }
    }
}
