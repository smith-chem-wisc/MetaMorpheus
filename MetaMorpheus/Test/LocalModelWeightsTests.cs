using EngineLayer;
using NUnit.Framework;
using System;
using System.IO;
using System.Net;
using System.Net.Http;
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
        }

        [TearDown]
        public static void TearDown()
        {
            LocalModelWeights.FolderForTests = null;
            if (Directory.Exists(_dir)) Directory.Delete(_dir, true);
        }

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
            Assert.That(problem, Does.Contain("SHA-256"));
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
            Assert.That(Directory.GetFiles(_dir), Is.Empty, "and no partial file either");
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
            Assert.That(Directory.GetFiles(_dir), Is.Empty);
        }

        [Test]
        public static void Download_ReportsProgressAsBytesArrive()
        {
            using var client = new HttpClient(new StubHandler(HttpStatusCode.OK, new byte[64]));
            long lastReceived = 0;

            Assert.Throws<MetaMorpheusException>(() => LocalModelWeights.Download(client, (received, _) => lastReceived = received));

            Assert.That(lastReceived, Is.EqualTo(64), "the whole body was reported, even though it was then refused");
        }

        private sealed class StubHandler(HttpStatusCode status, byte[] body) : HttpMessageHandler
        {
            protected override HttpResponseMessage Send(HttpRequestMessage request, CancellationToken cancellationToken) =>
                new(status) { Content = new ByteArrayContent(body) };

            protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken) =>
                Task.FromResult(Send(request, cancellationToken));
        }
    }
}
