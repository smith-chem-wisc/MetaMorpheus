using EngineLayer;
using NUnit.Framework;
using System;
using System.IO;
using System.Net;
using System.Net.Http;
using System.Security.Cryptography;
using System.Text;
using System.Threading;
using System.Threading.Tasks;

namespace Test
{
    /// <summary>
    /// The weights a local prediction model loads are 14 MB fetched from Zenodo, kept per user, and pinned by this
    /// build to one published version. What these tests hold to: a file that is not that version is never accepted,
    /// and a download that goes wrong leaves nothing behind that a later run would trust.
    /// </summary>
    [TestFixture]
    [NonParallelizable]
    public static class LocalModelWeightsTests
    {
        private static string _dir;

        [SetUp]
        public static void SetUp()
        {
            _dir = Path.Combine(TestContext.CurrentContext.TestDirectory, "LocalModelWeightsTests", Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(_dir);
            LocalModelWeights.FolderForTests = _dir;
            Directory.CreateDirectory(LocalModelWeights.Folder);
        }

        [TearDown]
        public static void TearDown()
        {
            LocalModelWeights.FolderForTests = null;
            LocalModelWeights.PublishedForTests = null;
            LocalModelWeights.HandlerForTests = null;
            LocalModelWeights.StallTimeout = StallTimeoutBeforeTests;
            if (Directory.Exists(_dir)) Directory.Delete(_dir, true);
        }

        private static readonly TimeSpan StallTimeoutBeforeTests = LocalModelWeights.StallTimeout;

        /// <summary>Everything under the weights folder, in any version's subfolder, partial files included.</summary>
        private static string[] WeightsFolderFiles() => Directory.GetFiles(_dir, "*", SearchOption.AllDirectories);

        /// <summary>The published file's length; a file of any other length is refused before it is hashed.</summary>
        private const long PublishedBytes = 14_446_878;

        [Test]
        public static void Check_WithNothingDownloaded_SaysWhereToGetIt()
        {
            var state = LocalModelWeights.Check(out string problem);

            Assert.That(state, Is.EqualTo(LocalModelWeights.State.Missing));
            Assert.That(problem, Does.Contain(LocalModelWeights.VersionDoi).And.Contains(LocalModelWeights.Folder));
        }

        [Test]
        public static void Check_OfAFileOfTheWrongLength_NamesBothLengths()
        {
            File.WriteAllBytes(LocalModelWeights.FilePath, new byte[16]);

            var state = LocalModelWeights.Check(out string problem);

            Assert.That(state, Is.EqualTo(LocalModelWeights.State.WrongContent));
            Assert.That(problem, Does.Contain("16").And.Contains(PublishedBytes.ToString("N0")));
        }

        /// <summary>
        /// The case a length check alone would pass: the right number of bytes, the wrong bytes. This is what makes
        /// the hash worth computing, so truncating the check to a length comparison must fail here.
        /// </summary>
        [Test]
        public static void Check_OfAFileOfTheRightLengthButWrongContent_NamesTheHash()
        {
            File.WriteAllBytes(LocalModelWeights.FilePath, new byte[PublishedBytes]);

            var state = LocalModelWeights.Check(out string problem);

            Assert.That(state, Is.EqualTo(LocalModelWeights.State.WrongContent));
            Assert.That(problem, Does.Contain("SHA-256").And.Contains("b9ef2cd74d1aa24d9fd159ae9fe7ac8eb89a4db472c6f122b3a8e68d2a025a44"));
        }

        /// <summary>
        /// Zenodo answers 403 to a request that names no client, and HttpClient sends none of its own, so every
        /// request from here has to say what it is. Found by running the window: the download failed on a live
        /// machine while every offline test passed.
        /// </summary>
        [Test]
        public static void EveryRequest_NamesThisProgram()
        {
            using var client = new HttpClient();

            LocalModelWeights.Identify(client);

            Assert.That(client.DefaultRequestHeaders.UserAgent.ToString(), Does.StartWith("MetaMorpheus/"));
        }

        [Test]
        public static void ContentUrl_IsThePinnedRecordsOwnFile()
        {
            Assert.That(LocalModelWeights.ContentUrl,
                Does.Contain("25064622").And.Contains(LocalModelWeights.FileName).And.EndsWith("/content"));
        }

        [Test]
        public static void Download_WhenZenodoRefuses_SaysSoAndLeavesNothingBehind()
        {
            using var client = new HttpClient(new StubHandler(HttpStatusCode.NotFound, Array.Empty<byte>()));

            var thrown = Assert.Throws<MetaMorpheusException>(() => LocalModelWeights.Download(client));

            Assert.That(thrown.Message, Does.Contain("404"));
            Assert.That(File.Exists(LocalModelWeights.FilePath), Is.False, "no weights file");
            Assert.That(WeightsFolderFiles(), Is.Empty, "and no partial file either");
        }

        /// <summary>
        /// A body that arrives whole but is not the published file -- a proxy's error page is the realistic one, and it
        /// would be a plausible 14 MB of nothing. It must not be moved into place, because <see cref="LocalModelWeights.Check"/>
        /// would then be asked to distrust a file the download had already blessed.
        /// </summary>
        [Test]
        public static void Download_OfSomethingThatIsNotThePublishedFile_IsRefusedAndCleanedUp()
        {
            using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, new byte[64]));

            var thrown = Assert.Throws<MetaMorpheusException>(() => LocalModelWeights.Download(client));

            Assert.That(thrown.Message, Does.Contain("64").And.Contains(PublishedBytes.ToString("N0")));
            Assert.That(WeightsFolderFiles(), Is.Empty);
        }

        [Test]
        public static void Download_ReportsProgressAsBytesArrive()
        {
            using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, new byte[64]));
            long lastReceived = 0;

            Assert.Throws<MetaMorpheusException>(() => LocalModelWeights.Download(client, (received, _) => lastReceived = received));

            Assert.That(lastReceived, Is.EqualTo(64), "the whole body was reported, even though it was then refused");
        }

        /// <summary>The published file moves into place, and is then what <see cref="LocalModelWeights.Check"/> accepts.</summary>
        [Test]
        public static void Download_OfThePublishedFile_LeavesItReady()
        {
            byte[] published = Publish(64);
            var zenodo = new StubHandler(HttpStatusCode.OK, published);
            LocalModelWeights.HandlerForTests = zenodo;

            string path = LocalModelWeights.Download();

            Assert.That(zenodo.LastUserAgent, Does.StartWith("MetaMorpheus/"), "Zenodo answers 403 to a request that names no client");
            Assert.That(path, Is.EqualTo(LocalModelWeights.FilePath));
            Assert.That(File.ReadAllBytes(path), Is.EqualTo(published));
            Assert.That(WeightsFolderFiles(), Has.Length.EqualTo(1), "the partial file became the weights file");
            Assert.That(LocalModelWeights.Check(out string problem), Is.EqualTo(LocalModelWeights.State.Ready));
            Assert.That(problem, Is.Null);
        }

        /// <summary>The right number of bytes is not enough: a body with the wrong hash is refused before it is moved.</summary>
        [Test]
        public static void Download_OfTheRightLengthButWrongContent_IsRefusedAndCleanedUp()
        {
            Publish(64);
            using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, new byte[64]));

            var thrown = Assert.Throws<MetaMorpheusException>(() => LocalModelWeights.Download(client));

            Assert.That(thrown.Message, Does.Contain("SHA-256"));
            Assert.That(WeightsFolderFiles(), Is.Empty);
        }

        /// <summary>Cancelled after the first of several reads, so there is a partial file to clean up.</summary>
        [Test]
        public static void Download_WhenCancelledPartWay_LeavesNothingBehind()
        {
            using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, Publish(300_000)));
            using var cancel = new CancellationTokenSource();

            Assert.Catch<OperationCanceledException>(() => LocalModelWeights.Download(client, (_, _) => cancel.Cancel(), cancel.Token));

            Assert.That(WeightsFolderFiles(), Is.Empty);
        }

        /// <summary>
        /// Two copies of MetaMorpheus fetching at once, as cluster jobs started together do: a second download runs
        /// from start to finish while the first has its partial file open, and both succeed.
        /// </summary>
        [Test]
        public static void Download_WhileAnotherIsUnderWay_BothFinish()
        {
            using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, Publish(64)));
            string second = null;

            string first = LocalModelWeights.Download(client, (_, _) => second ??= LocalModelWeights.Download(client));

            Assert.That(second, Is.EqualTo(LocalModelWeights.FilePath));
            Assert.That(first, Is.EqualTo(second));
            Assert.That(LocalModelWeights.Check(out _), Is.EqualTo(LocalModelWeights.State.Ready));
            Assert.That(WeightsFolderFiles(), Has.Length.EqualTo(1), "no partial file is left");
        }

        /// <summary>
        /// The other download finished first and its file is being read, which on Windows refuses the replacement: the
        /// file there is the same one, so this download has succeeded too.
        /// </summary>
        [Test]
        public static void Download_WhenTheSameFileIsAlreadyThereAndInUse_Succeeds()
        {
            byte[] published = Publish(64);
            File.WriteAllBytes(LocalModelWeights.FilePath, published);
            using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, published));
            using (File.OpenRead(LocalModelWeights.FilePath))
            {
                Assert.That(LocalModelWeights.Download(client), Is.EqualTo(LocalModelWeights.FilePath));
            }

            Assert.That(LocalModelWeights.Check(out _), Is.EqualTo(LocalModelWeights.State.Ready));
            Assert.That(WeightsFolderFiles(), Has.Length.EqualTo(1), "no partial file is left");
        }

        /// <summary>
        /// A connection that goes quiet without closing, before any answer or part way through the file, ends in an
        /// error rather than a wait for ever.
        /// </summary>
        [TestCase(false)]
        [TestCase(true)]
        public static void Download_WhenNothingMoreArrives_GivesUpAndLeavesNothingBehind(bool answersFirst)
        {
            Publish(300_000);
            LocalModelWeights.StallTimeout = TimeSpan.FromMilliseconds(200);
            using var client = new HttpClient(new StallingHandler(answersFirst)) { Timeout = Timeout.InfiniteTimeSpan };
            long received = 0;
            MetaMorpheusException thrown = null;

            // On a task of its own, so that a download with no limit fails this test instead of hanging the run.
            var download = Task.Run(() => thrown = Assert.Throws<MetaMorpheusException>(
                () => LocalModelWeights.Download(client, (bytes, _) => received = bytes)));

            Assert.That(download.Wait(TimeSpan.FromSeconds(30)), Is.True, "the download is still waiting");
            Assert.That(thrown.Message, Does.Contain("delivered nothing"));
            Assert.That(received, Is.EqualTo(answersFirst ? 1000 : 0));
            Assert.That(WeightsFolderFiles(), Is.Empty);
        }

        /// <summary>Builds pinned to different versions share the per-user folder, and each keeps its own file.</summary>
        [Test]
        public static void TwoPinnedVersions_EachKeepTheirOwnFile()
        {
            var pins = new (string RecordId, int Bytes)[] { ("1", 64), ("2", 128) };
            foreach (var (recordId, bytes) in pins)
            {
                using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, Publish(bytes, recordId)));
                LocalModelWeights.Download(client);
            }

            foreach (var (recordId, bytes) in pins)
            {
                Publish(bytes, recordId);
                Assert.That(LocalModelWeights.Check(out string problem), Is.EqualTo(LocalModelWeights.State.Ready), problem);
            }
        }

        /// <summary>
        /// Relative, it would be a different folder for every place MetaMorpheus is run from. It was, on a Linux account
        /// with no ~/.local/share yet; elsewhere this only pins that it is absolute.
        /// </summary>
        [Test]
        public static void Folder_InProduction_IsAbsolute()
        {
            LocalModelWeights.FolderForTests = null;

            Assert.That(Path.IsPathFullyQualified(LocalModelWeights.Folder), Is.True, LocalModelWeights.Folder);
        }

        /// <summary>No network at all: the message says what was being fetched, and keeps the cause.</summary>
        [Test]
        public static void Download_WhenZenodoCannotBeReached_SaysWhatItWasFetching()
        {
            using var client = new HttpClient(new StubHandler(new HttpRequestException("No such host is known.")));

            var thrown = Assert.Throws<MetaMorpheusException>(() => LocalModelWeights.Download(client));

            Assert.That(thrown.Message, Does.Contain(LocalModelWeights.ContentUrl).And.Contains("No such host is known."));
            Assert.That(thrown.InnerException, Is.TypeOf<HttpRequestException>());
        }

        [TestCase("""{"doi":"10.5281/zenodo.99","metadata":{"version":"1.1","publication_date":"2027-03-04"}}""", "1.1 (2027-03-04)")]
        [TestCase("""{"doi":"10.5281/zenodo.99"}""", "10.5281/zenodo.99", TestName = "NewerVersion_WithoutMetadata_IsItsDoi")]
        [TestCase("""{"doi":"10.5281/zenodo.25064622","metadata":{"version":"1.0"}}""", null, TestName = "NewerVersion_WhenThisIsTheNewest_IsNull")]
        [TestCase("<html>a proxy's sign-in page</html>", null, TestName = "NewerVersion_FromAnUnreadableAnswer_IsNull")]
        public static void NewerVersion_IsTheLatestRecordsWhenItIsNotThisBuilds(string answer, string expected)
        {
            var zenodo = new StubHandler(HttpStatusCode.OK, Encoding.UTF8.GetBytes(answer));
            LocalModelWeights.HandlerForTests = zenodo;

            Assert.That(LocalModelWeights.NewerVersionOnZenodo(), Is.EqualTo(expected));
            Assert.That(zenodo.LastUserAgent, Does.StartWith("MetaMorpheus/"));
        }

        [Test]
        public static void NewerVersion_WhenZenodoRefuses_IsNull()
        {
            LocalModelWeights.HandlerForTests = new StubHandler(HttpStatusCode.ServiceUnavailable, Array.Empty<byte>());

            Assert.That(LocalModelWeights.NewerVersionOnZenodo(), Is.Null);
        }

        /// <summary>Makes a made-up file of this length the one this build is pinned to, and returns it.</summary>
        internal static byte[] Publish(int bytes, string recordId = LocalModelWeights.PinnedRecordId)
        {
            var body = new byte[bytes];
            new Random(1).NextBytes(body);
            LocalModelWeights.PublishedForTests = (recordId, bytes, Convert.ToHexString(SHA256.HashData(body)));
            return body;
        }

        /// <summary>Answers every request with one body, or fails every request as a dead network would.</summary>
        internal sealed class StubHandler(HttpStatusCode status, byte[] body) : HttpMessageHandler
        {
            private readonly Exception _failure;
            internal int Requests { get; private set; }
            internal string LastUserAgent { get; private set; }

            internal StubHandler(Exception failure) : this(default, null) => _failure = failure;

            protected override HttpResponseMessage Send(HttpRequestMessage request, CancellationToken cancellationToken)
            {
                Requests++;
                LastUserAgent = request.Headers.UserAgent.ToString();
                return _failure == null ? new(status) { Content = new ByteArrayContent(body) } : throw _failure;
            }

            protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken) =>
                Task.FromResult(Send(request, cancellationToken));
        }

        /// <summary>Never answers, or answers with 1,000 bytes and then nothing, and never closes the connection.</summary>
        private sealed class StallingHandler(bool answersFirst) : HttpMessageHandler
        {
            protected override HttpResponseMessage Send(HttpRequestMessage request, CancellationToken cancellationToken)
            {
                if (!answersFirst)
                {
                    cancellationToken.WaitHandle.WaitOne();
                    cancellationToken.ThrowIfCancellationRequested();
                }
                return new(HttpStatusCode.OK) { Content = new StreamContent(new StallingStream()) };
            }

            protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken) =>
                Task.FromResult(Send(request, cancellationToken));
        }

        private sealed class StallingStream : MemoryStream
        {
            private bool _started;

            // As on a socket, a blocked Read never looks at a token.
            public override int Read(byte[] buffer, int offset, int count)
            {
                if (_started) Thread.Sleep(Timeout.Infinite);
                _started = true;
                return 1000;
            }

            public override async ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                if (_started) await Task.Delay(Timeout.Infinite, cancellationToken);
                _started = true;
                return 1000;
            }
        }
    }
}
