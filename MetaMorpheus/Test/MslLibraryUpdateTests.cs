using Chemistry;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.SpectralMatch.MslSpectralLibrary;
using Omics.SpectrumMatch;
using PredictionClients.Koina.Client;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers.SpectralLibrary;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using System.Net.Http;
using System.Text;
using System.Threading.Tasks;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// The spectral-library update when the library is an .msl (PostSearchAnalysisTaskMsl.cs): spectra, then times
    /// calibrated onto the iRT scale per raw file, then predicted times for entries never measured.
    ///
    /// Nothing here touches the network: the Koina predictor is replaced through PostSearchAnalysisTask.IrtPredictor
    /// with a table of iRT values, and each raw file's scan times are a straight line of those values. The live
    /// Koina test is in MslLibraryUpdateLiveTests. NonParallelizable: some tests set the process-wide StopLoops and
    /// AnalyteType, and every test listens to the static WarnHandler.
    /// </summary>
    [TestFixture]
    [NonParallelizable]
    [ExcludeFromCodeCoverage]
    public class MslLibraryUpdateTests
    {
        private const int Charge = 2;
        private const string FileA = @"C:\data\runA.raw";
        private const string FileB = @"C:\data\runB.raw";
        private const string NeverMeasured = "NEVERMEASVREDK";
        private const string NoPrediction = "NQPREDICTIQNK";
        private const string KeptElsewhere = "KEPTELSEWHEREK";
        /// <summary>Identified in both files in the void at the start of the run, so no time is taken for it.</summary>
        private const string InTheVoid = "VQIDFLEMAGHK";
        /// <summary>Never measured, unmodified and 35 residues long: past Prosit, so Chronologer predicts it.</summary>
        private const string LongNeverMeasured = "ADEFGHILMNQSTVWYADEFGHILMNQSTVWYADE";

        private static readonly CommonParameters SearchParameters = new(
            digestionParams: new DigestionParams(protease: "trypsin"),
            productMassTolerance: new PpmTolerance(20),
            precursorMassTolerance: new PpmTolerance(5));

        private string _folder;
        private readonly List<string> _warnings = new();
        private void CaptureWarning(object sender, StringEventArgs e) => _warnings.Add(e.S);

        /// <summary>The peptides the search identifies, with the iRT the substitute predictor gives each.</summary>
        private static readonly List<(string Sequence, double Irt)> Peptides = SearchPeptides(150);

        /// <summary>Timed in the library and not identified by the search: what the library's iRT scale is checked with.</summary>
        private static readonly List<(string Sequence, double Irt)> TimedInTheLibrary =
            SearchPeptides(270).Skip(150).Select((p, i) => (p.Item1, -8.0 + i)).ToList();

        /// <summary>A library's time for an iRT on the predictor's scale.</summary>
        private static readonly Dictionary<string, Func<double, double>> Scales = new()
        {
            ["2x + 50"] = irt => 2 * irt + 50,
            ["0.8x"] = irt => 0.8 * irt,
            ["Biognosys"] = irt => (irt - 24.2) * 100 / 113,
            ["1.25x - 26"] = irt => 1.25 * irt - 26,
            ["bent"] = irt => 20 + 0.35 * (irt + 10) + 0.0015 * (irt + 10) * Math.Abs(irt + 10), // twice as steep at the end
            ["bowed"] = irt => irt + 20 * (1 - Math.Pow((irt - 52) / 60, 2)) - 40.0 / 3, // a straight line through it is Prosit's scale
            ["arched"] = irt => irt + 10 * Math.Sin(Math.PI * (irt + 10) / 130), // Prosit's scale at both ends
        };

        [SetUp]
        public void SetUp()
        {
            _folder = Path.Combine(TestContext.CurrentContext.TestDirectory, "MslLibraryUpdate");
            if (Directory.Exists(_folder))
                Directory.Delete(_folder, true);
            Directory.CreateDirectory(_folder);
            _warnings.Clear();
            MetaMorpheusTask.WarnHandler += CaptureWarning;
        }

        [TearDown]
        public void TearDown()
        {
            MetaMorpheusTask.WarnHandler -= CaptureWarning;
            GlobalVariables.StopLoops = false;
            GlobalVariables.AnalyteType = AnalyteType.Peptide;
            Directory.Delete(_folder, true);
        }

        [Test]
        public void AnMslLibrary_IsUpdatedAsMsl_WithEachFilesTimesOnTheIrtScale()
        {
            var asked = new List<string>();
            var task = TaskUpdating(WriteLibrary(), sequences =>
            {
                asked.AddRange(sequences);
                return sequences.Select(PredictedIrt).ToArray();
            });

            task.UpdateSpectralLibrary();

            string written = Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single();
            Assert.That(Path.GetExtension(written), Is.EqualTo(".msl"));
            Assert.That(task.Parameters.SearchTaskResults.NewDatabases.Select(d => d.FilePath),
                Is.EqualTo(new[] { written, "proteins.fasta" }));
            Assert.That(File.Exists(Path.Combine(_folder, "UpdateSpectralLibrary_crash.txt")), Is.False);
            Assert.That(_warnings, Is.Empty);
            AssertNoRunMinutes(written);

            using var library = MslLibrary.Load(written);
            var entries = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));

            // Each identified peptide: the search's spectrum where it has more ions, the file's dissociation type
            // where the spectrum is the search's, and a time from both files, mapped onto the iRT scale.
            foreach (var (sequence, irt) in Peptides)
            {
                var entry = entries[(sequence, false)];
                Assert.That(entry.RtStatus, Is.Not.EqualTo(MslFormat.RetentionTimeStatus.None), sequence);
                Assert.That(entry.RtIsCalibrated, Is.False, sequence);
                Assert.That(entry.RetentionTime, Is.EqualTo(irt).Within(2), sequence);
            }
            var replaced = entries[(Peptides[0].Sequence, false)];
            Assert.That(replaced.MatchedFragmentIons, Has.Count.EqualTo(5));
            Assert.That(replaced.DissociationType, Is.EqualTo(DissociationType.CID)); // file A's, file-specific
            var keptForItsIons = entries[(Peptides[1].Sequence, false)];
            Assert.That(keptForItsIons.MatchedFragmentIons, Has.Count.EqualTo(6));
            Assert.That(keptForItsIons.DissociationType, Is.EqualTo(DissociationType.ETD)); // the library's own
            Assert.That(entries[(Peptides[2].Sequence, false)].DissociationType, Is.EqualTo(DissociationType.CID));

            Assert.That(replaced.RtStatus, Is.EqualTo(MslFormat.RetentionTimeStatus.Confirmed), "a better spectrum keeps the confirmed time");
            Assert.That(entries[(InTheVoid, false)].RetentionTime, Is.NaN);
            Assert.That(entries[(InTheVoid, false)].RtStatus, Is.EqualTo(MslFormat.RetentionTimeStatus.None));

            // Entries the search did not see: a measured time is kept, a never-measured one gets a prediction
            Assert.That(entries[(KeptElsewhere, false)].RetentionTime, Is.EqualTo(55.5).Within(1e-4));
            Assert.That(entries[(KeptElsewhere, false)].RtStatus, Is.EqualTo(MslFormat.RetentionTimeStatus.Confirmed));
            Assert.That(entries[(KeptElsewhere, false)].DissociationType, Is.EqualTo(DissociationType.ETD));
            Assert.That(entries[(NeverMeasured, false)].RetentionTime, Is.EqualTo(42.0).Within(1e-4));
            Assert.That(entries[(NeverMeasured, false)].RtStatus, Is.EqualTo(MslFormat.RetentionTimeStatus.None));
            Assert.That(entries[(NoPrediction, false)].RetentionTime, Is.NaN);
            Assert.That(entries[(LongNeverMeasured, false)].RetentionTime, Is.Not.NaN, () => "Chronologer, mapped onto the library's iRT: " + task.Parameters.SearchTaskResults);
            Assert.That(asked, Does.Not.Contain(LongNeverMeasured), "Prosit is not asked past 30 residues");

            // Each sequence is asked once for the whole update: the peptide in the void is asked as a calibration
            // candidate, refused a time, and not asked again for a predicted one
            Assert.That(asked, Is.Unique);
            Assert.That(asked, Does.Contain(InTheVoid));
            Assert.That(asked, Does.Contain(NeverMeasured));

            string summary = task.Parameters.SearchTaskResults.ToString();
            Assert.That(summary, Does.Contain("Spectral library updated as .msl"));
            Assert.That(summary, Does.Contain("It holds no decoys, so a DIA library search refuses it."));
            Assert.That(summary, Does.Contain($"{Peptides.Count - 1} added, 1 replaced, {5 + TimedInTheLibrary.Count} kept"));
            Assert.That(summary, Does.Contain("2 of 2 files calibrated"));
            Assert.That(summary, Does.Contain("Do not update this library with the same files again"));
            Assert.That(summary, Does.Contain("Predicted times given to 2 entries never measured; 2 have none."), "none for NoPrediction and InTheVoid");
        }

        [Test]
        public void AKoinaOutage_KeepsTheSpectra_LeavesTheTimesForAnotherUpdate_AndSaysWhy()
        {
            int calls = 0;
            var task = TaskUpdating(WriteLibrary(), _ =>
            {
                calls++;
                throw new HttpRequestException("Koina is unreachable");
            });

            task.UpdateSpectralLibrary();

            Assert.That(calls, Is.EqualTo(1), "a predictor that failed is not asked again");
            string written = Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single();
            Assert.That(task.Parameters.SearchTaskResults.NewDatabases[0].FilePath, Is.EqualTo(written));
            Assert.That(File.Exists(Path.Combine(_folder, "UpdateSpectralLibrary_crash.txt")), Is.False);
            AssertNoRunMinutes(written);

            using var library = MslLibrary.Load(written);
            var entries = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));
            foreach (var (sequence, _) in Peptides.Skip(2))
            {
                Assert.That(entries[(sequence, false)].RetentionTime, Is.NaN, sequence);
                Assert.That(entries[(sequence, false)].RtStatus, Is.EqualTo(MslFormat.RetentionTimeStatus.None), sequence);
            }
            Assert.That(entries[(Peptides[0].Sequence, false)].MatchedFragmentIons, Has.Count.EqualTo(5));
            Assert.That(entries[(KeptElsewhere, false)].RetentionTime, Is.EqualTo(55.5).Within(1e-4));
            Assert.That(entries[(NeverMeasured, false)].RetentionTime, Is.NaN);

            Assert.That(_warnings.Single(), Does.Contain("retention times were not updated: HttpRequestException: Koina is unreachable"));
            string summary = task.Parameters.SearchTaskResults.ToString();
            Assert.That(summary, Does.Contain("Retention times not updated: HttpRequestException: Koina is unreachable"));
            Assert.That(summary, Does.Contain("No predicted times given: the predictor was unavailable"));
        }

        /// <summary>
        /// The update keeps the library's own iRT scale (the third case is the Biognosys kit's, by the live test's three
        /// peptides). Every time added, measured or predicted, is on it, and no time already there is converted.
        /// </summary>
        [TestCase("2x + 50")]
        [TestCase("0.8x")] // the two scales meet at the early end
        [TestCase("Biognosys")]
        [TestCase("1.25x - 26")] // and at the late end
        [TestCase("bent")]
        [TestCase("bowed")]
        [TestCase("arched")]
        public void ALibraryOnAnotherIrtScale_IsGivenTimesOnThatScale(string scaleName)
        {
            Func<double, double> scale = Scales[scaleName];
            string path = WriteLibrary(scale);
            Dictionary<(string, bool), double> before;
            using (var library = MslLibrary.Load(path))
                before = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy), e => e.RetentionTime);
            var task = TaskUpdating(path, sequences => sequences.Select(PredictedIrt).ToArray());

            task.UpdateSpectralLibrary();

            Assert.That(_warnings, Is.Empty);
            string updated = Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single();
            AssertNoRunMinutes(updated);
            using var written = MslLibrary.Load(updated);
            var entries = written.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));

            // Within 4 iRT of the right time, on the predictor's scale or the library's (the wider, as a scale can be flat): the curve is fitted to 121 times that are each up to 5 off
            void AssertOnTheScale(MslLibraryEntry entry, double irt) => Assert.That(entry.RetentionTime,
                Is.InRange(Math.Min(scale(irt - 4), scale(irt) - 4), Math.Max(scale(irt + 4), scale(irt) + 4)), $"{entry.FullSequence}, predicted iRT {irt:F1}");
            foreach (var (sequence, irt) in Peptides)
            {
                Assert.That(entries[(sequence, false)].RtStatus, Is.Not.EqualTo(MslFormat.RetentionTimeStatus.None), sequence);
                AssertOnTheScale(entries[(sequence, false)], irt);
            }
            AssertOnTheScale(entries[(NeverMeasured, false)], 42);
            Assert.That(entries[(LongNeverMeasured, false)].RetentionTime, Is.InRange(scale(-60), scale(200)), "Chronologer");

            foreach (var (sequence, _) in TimedInTheLibrary.Append((KeptElsewhere, 55.5)))
                Assert.That(entries[(sequence, false)].RetentionTime, Is.EqualTo(before[(sequence, false)]), sequence);

            string summary = task.Parameters.SearchTaskResults.ToString();
            Assert.That(summary, Does.Contain("2 of 2 files calibrated"));
            Assert.That(summary, Does.Contain("converted to the library's own iRT scale (a predicted iRT of "));
        }

        /// <summary>A library without decoys stays one: the search's targets are added, and no decoy is made for them.</summary>
        [Test]
        public void ALibraryWithoutDecoys_IsGivenTargetsOnly()
        {
            TaskUpdating(WriteLibrary(), sequences => sequences.Select(PredictedIrt).ToArray()).UpdateSpectralLibrary();

            using var written = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            Assert.That(written.DecoyCount, Is.Zero);
            Assert.That(written.GetAllEntries().Select(e => e.FullSequence), Is.SupersetOf(Peptides.Select(p => p.Sequence)));
        }

        /// <summary>
        /// A library with decoys is one for DIA searches, and measured spectra beside its decoys would give them false results:
        /// the update leaves it alone, however its decoys were made, and says so. The search's other results stand.
        /// </summary>
        [TestCase("predicted pairs")] // as the DIA task predicts a library: without this, 126 targets and 125 decoys became 275 and 125
        [TestCase("reversed, with measured spectra and times")]
        [TestCase("one decoy, without a time")]
        public void ALibraryWithDecoys_IsLeftAsItIs_AndTheSearchSaysWhy(string made)
        {
            List<MslLibraryEntry> targets;
            using (var library = MslLibrary.Load(WriteLibrary()))
                targets = library.GetAllEntries().Where(e => e.BaseSequence.Length <= 30).ToList();
            bool predicted = made == "predicted pairs";
            List<MslLibraryEntry> decoys = made == "one decoy, without a time"
                ? new List<MslLibraryEntry> { Entry("YQEDITPEPK", ions: 4, decoy: true) }
                : targets.Select(t =>
                {
                    var decoy = Entry(new string(t.BaseSequence[..^1].Reverse().ToArray()) + t.BaseSequence[^1], ions: 4, time: t.RetentionTime, t.RtStatus, decoy: true);
                    decoy.Source = predicted ? MslFormat.SourceType.Predicted : MslFormat.SourceType.Empirical;
                    return decoy;
                }).ToList();
            if (predicted)
                targets.ForEach(t => t.Source = MslFormat.SourceType.Predicted);
            string path = Path.Combine(_folder, "withDecoys.msl");
            MslLibrary.Save(path, targets.Concat(decoys).ToList());
            byte[] before = File.ReadAllBytes(path);
            var task = TaskUpdating(path, _ => throw new AssertionException("Prosit must not be asked"));

            task.UpdateSpectralLibrary();

            Assert.That(Directory.GetFiles(_folder, "updateSpectralLibrary*"), Is.Empty);
            Assert.That(File.ReadAllBytes(path), Is.EqualTo(before));
            Assert.That(task.Parameters.SearchTaskResults.NewDatabases, Is.Null, "a later task searches the library that was given");
            Assert.That(File.Exists(Path.Combine(_folder, "UpdateSpectralLibrary_crash.txt")), Is.False);
            foreach (string said in new[] { _warnings.Single(), task.Parameters.SearchTaskResults.ToString() })
                Assert.That(said, Does.Contain($"withDecoys.msl was not updated: it holds {decoys.Count} decoy").And.Contain("false results").And.Contain("Write spectral library"));
        }

        /// <summary>
        /// mzLib's thresholds are in Prosit 2025's iRT. On a scale twice as wide, a stored time 5 iRT off is 10 units off,
        /// and still agrees; unscaled, the 7 would call it a disagreement.
        /// </summary>
        [Test]
        public void OnAWiderScale_TwoTimesAgree_WhenTheyWouldOnPrositsScale()
        {
            string path = WriteLibrary(Scales["2x + 50"]);
            string sequence = Peptides[75].Sequence;
            double stored = Scales["2x + 50"](Peptides[75].Irt + 5);
            List<MslLibraryEntry> entries;
            using (var library = MslLibrary.Load(path))
                entries = library.GetAllEntries().Append(Entry(sequence, 4, stored, MslFormat.RetentionTimeStatus.ObservedOnce)).ToList();
            string withOneOff = Path.Combine(_folder, "oneOff.msl");
            MslLibrary.Save(withOneOff, entries);

            TaskUpdating(withOneOff, sequences => sequences.Select(PredictedIrt).ToArray()).UpdateSpectralLibrary();

            using var written = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            var confirmed = written.GetAllEntries().Single(e => e.FullSequence == sequence);
            Assert.That(confirmed.RtStatus, Is.EqualTo(MslFormat.RetentionTimeStatus.Confirmed));
            Assert.That(confirmed.RetentionTime, Is.LessThan(stored), "the mean of the two");
        }

        /// <summary>
        /// A stored time its prediction disputed is replaced by this search's, which the prediction disputes too.
        /// mzLib counts it in ReplacedSecondStrike and, of those, in ReplacedAndStruckAgain: it is one replacement.
        /// </summary>
        [Test]
        public void AReplacedTime_ThePredictionDisputesAgain_IsCountedOnce()
        {
            var (sequence, irt) = Peptides[75];
            string path = WriteLibrary();
            List<MslLibraryEntry> entries;
            using (var library = MslLibrary.Load(path))
                entries = library.GetAllEntries().ToList();
            var disputed = Entry(sequence, 4, irt + 40, MslFormat.RetentionTimeStatus.Challenged);
            disputed.RtStruckByPrediction = true;
            entries.Add(disputed);
            // Times this search agrees with: if too many shared times disagreed, mzLib would replace none
            entries.AddRange(Peptides.Skip(100).Take(30).Select(p => Entry(p.Sequence, 4, p.Irt, MslFormat.RetentionTimeStatus.ObservedOnce)));
            string withDisputed = Path.Combine(_folder, "disputed.msl");
            MslLibrary.Save(withDisputed, entries);

            var task = TaskUpdating(withDisputed, sequences =>
                sequences.Select(s => s == sequence ? irt - 40 : PredictedIrt(s)).ToArray());
            task.UpdateSpectralLibrary();

            using var written = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            var replaced = written.GetAllEntries().Single(e => e.FullSequence == sequence);
            Assert.That(replaced.RetentionTime, Is.EqualTo(irt).Within(2), "this search's time");
            Assert.That(replaced.RtStatus, Is.EqualTo(MslFormat.RetentionTimeStatus.Challenged));
            Assert.That(replaced.RtStruckByPrediction, Is.True, "struck again");
            Assert.That(task.Parameters.SearchTaskResults.ToString(), Does.Contain("30 confirmed, 0 challenged, 1 replaced"));
        }

        /// <summary>A library whose times follow no one scale has none to convert to: it keeps its times and is given none.</summary>
        [TestCase("reversed", "follow no single iRT scale")]
        [TestCase("two scales", "follow no single iRT scale")]
        [TestCase("two scales, Prosit's on average", "follow no single iRT scale")]
        [TestCase("minutes", "122 of the library's 122 times are in run minutes")]
        [TestCase("minutes, as converted from .msp", "122 of the library's 122 times are in run minutes")] // status None: not measured
        [TestCase("one in minutes", "1 of the library's 122 times is in run minutes")]
        public void ALibraryWithNoSingleTimeScale_KeepsItsTimes_AndIsGivenNone(string times, string why)
        {
            int i = 0;
            string path = times switch
            {
                "reversed" => WriteLibrary(irt => 100 - irt),
                "two scales" => WriteLibrary(irt => (irt + 10) * (i++ % 2 == 0 ? 0.25 : 1)),
                "two scales, Prosit's on average" => WriteLibrary(irt => irt + (i++ % 2 == 0 ? 25 : -25)),
                "minutes" => WriteLibrary(minutes: true),
                "minutes, as converted from .msp" => WriteLibrary(minutes: true, measured: false),
                _ => WriteLibrary(),
            };
            List<MslLibraryEntry> entries;
            using (var library = MslLibrary.Load(path))
                entries = library.GetAllEntries().ToList();
            if (times == "one in minutes")
            {
                entries.Single(e => e.FullSequence == KeptElsewhere).RtIsCalibrated = true;
                MslLibrary.Save(path = Path.Combine(_folder, "both.msl"), entries);
            }
            var before = entries.ToDictionary(e => (e.FullSequence, e.IsDecoy));
            var task = TaskUpdating(path, sequences => sequences.Select(PredictedIrt).ToArray());

            task.UpdateSpectralLibrary();

            using (var library = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single()))
            {
                var after = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));
                Assert.That(after, Has.Count.EqualTo(Peptides.Count + 5 + TimedInTheLibrary.Count), "the search's spectra went in");
                foreach (var (key, entry) in after)
                {
                    Assert.That(entry.RetentionTime, Is.EqualTo(before.TryGetValue(key, out var was) ? was.RetentionTime : double.NaN), key.ToString());
                    Assert.That(entry.RtIsCalibrated, Is.EqualTo(was?.RtIsCalibrated ?? false), key.ToString());
                }
                Assert.That(after[(KeptElsewhere, false)].RtStatus, Is.EqualTo(before[(KeptElsewhere, false)].RtStatus));
                Assert.That(after[(Peptides[0].Sequence, false)].MatchedFragmentIons, Has.Count.EqualTo(5), "the spectra still update");
            }
            Assert.That(_warnings.Single(), Does.Contain(why).And.Contain("keeps the times it had"));
            Assert.That(_warnings.Single(), Does.Not.Contain("can update the library again"));
            Assert.That(_warnings.Single().Contains("clear them, or replace them with predicted iRT"), Is.EqualTo(why.Contains("minutes")), "what to do about it");
            string summary = task.Parameters.SearchTaskResults.ToString();
            Assert.That(summary, Does.Contain("Retention times not updated: ").And.Contain(why));
            Assert.That(summary, Does.Contain("No predicted times given: the scale of the library's own times is not known"));
        }

        [Test]
        public void ALibraryWithTooFewTimesToFindItsScale_IsGivenNone()
        {
            // 98 of the timed targets and the first identified peptide have a prediction; the curve needs 100
            var task = TaskUpdating(WriteLibrary(timed: 98), sequences => sequences.Select(PredictedIrt).ToArray());

            task.UpdateSpectralLibrary();

            using var library = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            var entries = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));
            Assert.That(entries[(NeverMeasured, false)].RetentionTime, Is.NaN);
            Assert.That(entries[(Peptides[5].Sequence, false)].RetentionTime, Is.NaN);
            Assert.That(entries[(KeptElsewhere, false)].RetentionTime, Is.EqualTo(55.5).Within(1e-4));
            Assert.That(_warnings.Single(), Does.Contain("only 99 of the library's timed targets have a predicted iRT, and 100 are needed"));
        }

        [Test]
        public void APredictorFailing_AfterTheTimes_KeepsTheTimes_AndSaysWhy()
        {
            var task = TaskUpdating(WriteLibrary(), sequences => sequences.Contains(NeverMeasured)
                ? throw new HttpRequestException("Koina went down")
                : sequences.Select(PredictedIrt).ToArray());

            task.UpdateSpectralLibrary();

            using var library = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            var entries = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));
            Assert.That(entries[(Peptides[5].Sequence, false)].RetentionTime, Is.EqualTo(Peptides[5].Irt).Within(2));
            Assert.That(entries[(NeverMeasured, false)].RetentionTime, Is.NaN);
            Assert.That(_warnings.Single(), Does.Contain("were not given a predicted one: HttpRequestException: Koina went down"));
            Assert.That(task.Parameters.SearchTaskResults.ToString(), Does.Contain("2 of 2 files calibrated"));
        }

        [TestCase(true, TestName = "Stop_DuringTheScaleCheck_WritesNoLibrary")]
        [TestCase(false, TestName = "Stop_DuringThePredictions_WritesNoLibrary")]
        public void Stop_DuringThePredictions_WritesNoLibrary(bool libraryHasTimes)
        {
            // The first call checks the scale of the library's times; with none, it predicts the calibration peptides
            string library = libraryHasTimes ? WriteLibrary() : WriteLibrary(_ => double.NaN, timed: 0);
            var task = TaskUpdating(library, sequences =>
            {
                GlobalVariables.StopLoops = true;
                return sequences.Select(PredictedIrt).ToArray();
            });

            task.UpdateSpectralLibrary();

            Assert.That(Directory.GetFiles(_folder, "updateSpectralLibrary_*"), Is.Empty);
            Assert.That(task.Parameters.SearchTaskResults.NewDatabases, Is.Null);
        }

        [Test]
        public void Stop_BeforeTheTimes_WritesNoLibrary_AndNeverAsksKoina()
        {
            // No substitute predictor, so this is the Koina model, built offline. Each call to it is announced just
            // after the Stop check, so with Stop pressed there must be no announcement. A later Stop check would still
            // write no library, so the files alone do not show that Koina was never asked.
            var statuses = new List<string>();
            void CaptureStatus(object sender, StringEventArgs e) => statuses.Add(e.S);
            var task = TaskUpdating(WriteLibrary(), predictor: null);
            GlobalVariables.StopLoops = true;

            MetaMorpheusTask.OutLabelStatusHandler += CaptureStatus;
            try
            {
                task.UpdateSpectralLibrary();
            }
            finally
            {
                MetaMorpheusTask.OutLabelStatusHandler -= CaptureStatus;
            }

            Assert.That(statuses, Has.None.StartsWith("Predicting retention times"));
            Assert.That(statuses, Has.Some.StartsWith("Updating the .msl spectral library"), "the status listener heard the update");
            Assert.That(Directory.GetFiles(_folder, "updateSpectralLibrary_*"), Is.Empty);
            Assert.That(task.Parameters.SearchTaskResults.NewDatabases, Is.Null);
        }

        [TestCase(false, TestName = "Stop_DuringThePredictedTimes_WritesNoLibrary")]
        [TestCase(true, TestName = "Stop_DuringThePredictedTimes_WhenThePredictorCancels_WritesNoLibrary")]
        public void Stop_DuringThePredictedTimes_WritesNoLibrary(bool predictorCancels)
        {
            // Only step 3 asks for a peptide the search never measured. The predictor either answers (Stop is then
            // seen after step 3) or cancels, as the chunk loop does when Stop is pressed between its calls.
            var task = TaskUpdating(WriteLibrary(), sequences =>
            {
                if (sequences.Contains(NeverMeasured))
                {
                    GlobalVariables.StopLoops = true;
                    if (predictorCancels)
                        throw new OperationCanceledException("Stop was pressed.");
                }
                return sequences.Select(PredictedIrt).ToArray();
            });

            task.UpdateSpectralLibrary();

            Assert.That(Directory.GetFiles(_folder, "updateSpectralLibrary_*"), Is.Empty);
            Assert.That(task.Parameters.SearchTaskResults.NewDatabases, Is.Null);
        }

        [Test]
        public void ANonPeptideSearch_UpdatesTheSpectra_WithoutAskingProsit()
        {
            var task = TaskUpdating(WriteLibrary(), _ => throw new AssertionException("Prosit must not be asked"));
            GlobalVariables.AnalyteType = AnalyteType.Oligo;

            task.UpdateSpectralLibrary();

            string written = Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single();
            using var library = MslLibrary.Load(written);
            Assert.That(library.GetAllEntries().Count(), Is.EqualTo(Peptides.Count + 5 + TimedInTheLibrary.Count));
            Assert.That(task.Parameters.SearchTaskResults.ToString(),
                Does.Contain("Retention times not updated: Prosit predicts peptides, and this is a Oligo search"));
        }

        [Test]
        public void OnlyALoneMslLibrary_IsUpdatedAsMsl()
        {
            string msl = WriteLibrary();
            string msp = Path.Combine(_folder, "other.msp");

            Assert.That(TaskWithLibraries(msl).SingleMslLibraryPath(), Is.EqualTo(msl));
            Assert.That(TaskWithLibraries(msp).SingleMslLibraryPath(), Is.Null);
            Assert.That(_warnings, Is.Empty);

            Assert.That(TaskWithLibraries(msl, msp).SingleMslLibraryPath(), Is.Null);
            Assert.That(_warnings.Single(), Does.Contain("written together as .msp"));
        }

        [Test]
        public void NoFileCalibrating_WritesNoMinutes_AndSaysWhichFilesAndWhy()
        {
            // The predictor knows none of the search's peptides: no anchors, so neither file can be put on the iRT scale;
            // and the library has no times yet, so there is no scale of its own to keep to.
            var task = TaskUpdating(WriteLibrary(_ => double.NaN, timed: 0), sequences => sequences.Select(_ => double.NaN).ToArray());

            task.UpdateSpectralLibrary();

            string written = Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single();
            AssertNoRunMinutes(written);
            using var library = MslLibrary.Load(written);
            var entries = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));
            foreach (var (sequence, _) in Peptides)
                Assert.That(entries[(sequence, false)].RetentionTime, Is.NaN, sequence);
            Assert.That(entries[(LongNeverMeasured, false)].RetentionTime, Is.NaN, "no known times to map Chronologer with");

            string summary = task.Parameters.SearchTaskResults.ToString();
            Assert.That(summary, Does.Contain("0 of 2 files calibrated (not: runA, too few anchors, runB, too few anchors)"));
            Assert.That(summary, Does.Contain("Chronologer (peptides of 31-50 residues) not used: ArgumentException"));
        }

        [Test]
        public void APredictorGivingTheWrongNumberOfTimes_UpdatesNoTimes_IsNotAskedAgain_AndSaysWhy()
        {
            int calls = 0;
            var task = TaskUpdating(WriteLibrary(), _ =>
            {
                calls++;
                return Array.Empty<double>();
            });

            task.UpdateSpectralLibrary();

            using var library = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            var entries = library.GetAllEntries().ToDictionary(e => (e.FullSequence, e.IsDecoy));
            Assert.That(entries[(Peptides[0].Sequence, false)].MatchedFragmentIons, Has.Count.EqualTo(5), "the spectra still update");
            Assert.That(entries[(Peptides[5].Sequence, false)].RetentionTime, Is.NaN);
            Assert.That(calls, Is.EqualTo(1), "a predictor that answered wrongly is not asked again");
            Assert.That(_warnings.Single(), Does.Contain("retention times were not updated: InvalidOperationException: The iRT predictor returned 0 values for"));
            Assert.That(task.Parameters.SearchTaskResults.ToString(), Does.Contain("No predicted times given: the predictor was unavailable"));
        }

        [Test]
        public void AFileSearchedWithAutodetect_GivesItsSpectraNoDissociationType_AndResultsTxtCountsNone()
        {
            var task = TaskUpdating(WriteLibrary(), sequences => sequences.Select(PredictedIrt).ToArray());
            task.FileSpecificParameters = new List<(string, CommonParameters)>
            {
                (FileA, new CommonParameters(dissociationType: DissociationType.Autodetect))
            };

            task.UpdateSpectralLibrary();

            using var library = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            var replaced = library.GetAllEntries().Single(e => e.FullSequence == Peptides[0].Sequence && !e.IsDecoy);
            Assert.That(replaced.DissociationType, Is.EqualTo(DissociationType.Unknown), "Autodetect decides per scan, and a PSM does not record it");
            Assert.That(task.Parameters.SearchTaskResults.ToString(), Does.Contain("; 0 given their file's dissociation type"));
        }

        [Test]
        public void TheSearchsSpectra_NameTheirProteins_WhereTheLibraryNamesNone()
        {
            string path = WriteLibrary();
            List<MslLibraryEntry> given;
            using (var library = MslLibrary.Load(path))
                given = library.GetAllEntries().ToList();
            given.Single(e => e.FullSequence == Peptides[0].Sequence).ProteinAccession = "the library's";
            MslLibrary.Save(path, given);
            var task = TaskUpdating(path, sequences => sequences.Select(PredictedIrt).ToArray());

            task.UpdateSpectralLibrary();

            using var updated = MslLibrary.Load(Directory.GetFiles(_folder, "updateSpectralLibrary_*").Single());
            var proteins = updated.GetAllEntries().ToDictionary(e => e.FullSequence, e => e.ProteinAccession);
            Assert.That(proteins[Peptides[0].Sequence], Is.EqualTo("the library's"), "replaced, and already named");
            Assert.That(proteins[Peptides[1].Sequence], Is.Empty, "the library's own spectrum was kept");
            foreach (var (sequence, _) in Peptides.Skip(2))
                Assert.That(proteins[sequence], Is.EqualTo("accession"), sequence);
            Assert.That(task.Parameters.SearchTaskResults.ToString(),
                Does.Contain($"; {Peptides.Count} given their file's dissociation type"), "all but the kept spectrum, and the one in the void");
        }

        /// <summary>Every time in the library is iRT, or there is none: never run minutes, as the .msp update would have written.</summary>
        private static void AssertNoRunMinutes(string path)
        {
            using var library = MslLibrary.Load(path);
            Assert.That(library.GetAllEntries().Any(e => e.RtIsCalibrated), Is.False, "run minutes in the library");
        }

        /// <summary>
        /// The library before the search: the first identified peptide with fewer ions than the search finds (replaced),
        /// with a confirmed time, and the second with more (kept), both from an ETD library; a peptide the search does not see, with a
        /// confirmed time; three never measured, one with no prediction and one past Prosit's 30 residues; and
        /// <paramref name="timed"/> of <see cref="TimedInTheLibrary"/>, each up to 5 iRT from its prediction, as measured times are.
        /// </summary>
        /// <param name="scale">The library's time for an iRT on the predictor's scale; the same when null, no time when it gives NaN.</param>
        /// <param name="minutes">The library's times are run minutes.</param>
        /// <param name="measured">False gives every time status None, as in a library converted from .msp.</param>
        private string WriteLibrary(Func<double, double> scale = null, int timed = 120, bool minutes = false, bool measured = true)
        {
            MslLibraryEntry Timed(string sequence, int ions, double irt, MslFormat.RetentionTimeStatus status)
            {
                double time = scale is null ? irt : scale(irt);
                var entry = Entry(sequence, ions, time, double.IsNaN(time) || !measured ? MslFormat.RetentionTimeStatus.None : status);
                entry.RtIsCalibrated = minutes && !double.IsNaN(time);
                return entry;
            }
            var entries = new List<MslLibraryEntry>
            {
                Timed(Peptides[0].Sequence, ions: 3, Peptides[0].Irt, MslFormat.RetentionTimeStatus.Confirmed),
                Entry(Peptides[1].Sequence, ions: 6),
                Timed(KeptElsewhere, ions: 4, 55.5, MslFormat.RetentionTimeStatus.Confirmed),
                Entry(NeverMeasured, ions: 4),
                Entry(NoPrediction, ions: 4),
                Entry(LongNeverMeasured, ions: 4),
            };
            entries.AddRange(TimedInTheLibrary.Take(timed).Select((p, i) =>
                Timed(p.Sequence, ions: 4, p.Irt + 5 * (i % 3 - 1), MslFormat.RetentionTimeStatus.ObservedOnce)));
            string path = Path.Combine(_folder, "library.msl");
            MslLibrary.Save(path, entries);
            return path;
        }

        internal static MslLibraryEntry Entry(string sequence, int ions, double time = double.NaN,
            MslFormat.RetentionTimeStatus status = MslFormat.RetentionTimeStatus.None, bool decoy = false)
        {
            var peptide = new PeptideWithSetModifications(sequence, new Dictionary<string, Omics.Modifications.Modification>());
            var entry = MslLibraryEntry.FromLibrarySpectrum(new LibrarySpectrum(sequence, peptide.MonoisotopicMass.ToMz(Charge), Charge,
                Fragments(peptide, ions), double.IsNaN(time) ? null : time, decoy));
            entry.RtStatus = status;
            entry.RtIsCalibrated = false;
            entry.DissociationType = DissociationType.ETD;
            return entry;
        }

        /// <summary>
        /// A task updating <paramref name="libraryPath"/> from two raw files that identify every peptide in
        /// <see cref="Peptides"/> and <see cref="InTheVoid"/>, file A with the higher score (so its spectrum is the library's) and searched as CID.
        /// </summary>
        private PostSearchAnalysisTask TaskUpdating(string libraryPath, Func<IReadOnlyList<string>, IReadOnlyList<double>> predictor)
        {
            var psms = new List<SpectralMatch>();
            for (int i = 0; i < Peptides.Count; i++)
            {
                double irt = Peptides[i].Irt;
                double wobble = 0.02 * ((i * 7919 % 11) - 5);
                psms.Add(Psm(Peptides[i].Sequence, FileA, 10 + 0.5 * (irt + 10) + wobble, score: 60));
                psms.Add(Psm(Peptides[i].Sequence, FileB, 12 + 0.55 * (irt + 10) - wobble, score: 50));
            }
            psms.Add(Psm(InTheVoid, FileA, 1.0, score: 60));
            psms.Add(Psm(InTheVoid, FileB, 1.0, score: 50));
            var task = TaskWithLibraries(libraryPath);
            task.IrtPredictor = predictor;
            task.Parameters.AllSpectralMatches = psms;
            task.FileSpecificParameters = new List<(string, CommonParameters)>
            {
                (FileA, new CommonParameters(dissociationType: DissociationType.CID))
            };
            return task;
        }

        private PostSearchAnalysisTask TaskWithLibraries(params string[] libraries) => LibraryUpdateTask(_folder, libraries);

        internal static PostSearchAnalysisTask LibraryUpdateTask(string folder, params string[] libraries)
        {
            var task = new PostSearchAnalysisTask { CommonParameters = SearchParameters };
            task.Parameters = new PostSearchAnalysisParameters
            {
                SearchParameters = new SearchParameters { UpdateSpectralLibrary = true },
                AllSpectralMatches = new List<SpectralMatch>(),
                DatabaseFilenameList = new[] { "proteins.fasta" }.Concat(libraries).Select(p => new DbForTask(p, false)).ToList(),
                // Opened, as the search task gives it: a library already in memory must not get in the way of its update
                SpectralLibrary = new SpectralLibrary(libraries.Where(MslFileTypeHandler.IsMslFile).Where(File.Exists).ToList()),
                OutputFolder = folder,
                SearchTaskId = "test",
                SearchTaskResults = new MyTaskResults(task)
            };
            return task;
        }

        /// <summary>A confident, resolved PSM of <paramref name="sequence"/> at <paramref name="minutes"/> in <paramref name="file"/>, with five fragments.</summary>
        private static SpectralMatch Psm(string sequence, string file, double minutes, double score)
        {
            var peptide = new Protein(sequence, "accession")
                .Digest(SearchParameters.DigestionParams, new List<Omics.Modifications.Modification>(), new List<Omics.Modifications.Modification>())
                .First(p => p.BaseSequence == sequence);
            var matched = Fragments(peptide, 5);
            var scan = new MsDataScan(
                massSpectrum: new MzSpectrum(matched.Select(m => m.Mz).ToArray(), matched.Select(_ => 100.0).ToArray(), false),
                oneBasedScanNumber: 1, msnOrder: 2, isCentroid: true, polarity: Polarity.Positive,
                retentionTime: minutes, scanWindowRange: new MzRange(50, 2000), scanFilter: "FTMS + p NSI",
                mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: 1000, injectionTime: null,
                noiseData: null, nativeId: "scan=1");
            var psm = new PeptideSpectralMatch(peptide, 0, score, 0,
                new Ms2ScanWithSpecificMass(scan, peptide.MonoisotopicMass.ToMz(Charge), Charge, file, SearchParameters),
                SearchParameters, matched);
            psm.ResolveAllAmbiguities();
            psm.SetFdrValues(1, 0, 0, 1, 0, 0, 0, 0);
            return psm;
        }

        private static List<MatchedFragmentIon> Fragments(Omics.IBioPolymerWithSetMods peptide, int count)
        {
            var products = new List<Product>();
            peptide.Fragment(DissociationType.HCD, FragmentationTerminus.Both, products);
            return products.Take(count).Select(p => new MatchedFragmentIon(p, p.ToMz(1), 100, 1)).ToList();
        }

        private static double PredictedIrt(string sequence)
        {
            if (sequence == NeverMeasured)
                return 42.0;
            return Peptides.Concat(TimedInTheLibrary).Where(p => p.Sequence == sequence).Select(p => p.Irt).DefaultIfEmpty(double.NaN).First();
        }

        /// <summary>
        /// <paramref name="count"/> distinct tryptic peptides of 8-18 residues (no K, R or P inside, no C), with iRT
        /// spread evenly from -10 to 120: enough to calibrate a file (100 anchors) in every third of it.
        /// </summary>
        private static List<(string, double)> SearchPeptides(int count)
        {
            const string residues = "ADEFGHILMNQSTVWY";
            var peptides = new List<(string, double)>();
            var seen = new HashSet<string>();
            uint x = 12345;
            while (peptides.Count < count)
            {
                var sequence = new StringBuilder();
                for (int i = 0; i < 7 + peptides.Count % 11; i++)
                {
                    x = x * 1664525 + 1013904223;
                    sequence.Append(residues[(int)(x >> 24) % residues.Length]);
                }
                sequence.Append('K');
                if (seen.Add(sequence.ToString()))
                    peptides.Add((sequence.ToString(), -10 + 130.0 * peptides.Count / (count - 1)));
            }
            return peptides;
        }
    }
    /// <summary>
    /// The .msl update against the live Koina service: Prosit 2025 puts the Biognosys iRT peptides in their
    /// published order. ExternalService, so it runs in its own CI job; skipped (ExternalServiceTestHelper) when Koina
    /// does not answer. Its own fixture, so the category does not pull the offline tests out of the required job.
    /// </summary>
    [TestFixture]
    [Category("ExternalService")]
    [Category("Koina")]
    [NonParallelizable]
    [ExcludeFromCodeCoverage]
    public class MslLibraryUpdateLiveTests
    {
        private static readonly (string Sequence, double Irt)[] BiognosysIrt =
        {
            ("LGGNEQVTR", -24.92), ("GAGSSEPVTGLDAK", 0.00), ("VEATFGVDESNAK", 12.39), ("YILAGVENSK", 19.79),
            ("TPVISGGPYEYR", 28.71), ("DGLDAASYYAPVR", 42.26), ("ADVTPADFSEWSK", 54.62), ("GTFIIDPGGVIR", 70.52),
            ("LFLQFGAQGSPFLK", 100.00),
        };

        [Test]
        public Task Prosit2025_PutsTheIrtPeptidesInTheirOrder() => ExternalServiceTestHelper.RunAsync("Koina", () =>
        {
            string folder = Path.Combine(TestContext.CurrentContext.TestDirectory, "MslLibraryUpdateLive");
            if (Directory.Exists(folder))
                Directory.Delete(folder, true);
            Directory.CreateDirectory(folder);
            try
            {
                string path = Path.Combine(folder, "library.msl");
                MslLibrary.Save(path, BiognosysIrt.Select(p => MslLibraryUpdateTests.Entry(p.Sequence, ions: 4)).ToList());
                var task = MslLibraryUpdateTests.LibraryUpdateTask(folder, path);

                task.UpdateSpectralLibrary();

                // Skipped only when Koina could not be reached or failed on its side (mzLib's KoinaServiceException).
                // Any other failure of a step, such as a request Koina refuses, is a regression and fails here.
                string summary = task.Parameters.SearchTaskResults.ToString();
                string[] unavailable = { nameof(HttpRequestException), nameof(KoinaServiceException), nameof(TaskCanceledException) };
                if (unavailable.Any(name => summary.Contains($": {name}: ")))
                    throw new ExternalServiceUnavailableException(summary);
                Assert.That(summary, Does.Contain("Prosit_2025_irt_40PTM"));
                using var library = MslLibrary.Load(Directory.GetFiles(folder, "updateSpectralLibrary_*").Single());
                var times = library.GetAllEntries().ToDictionary(e => e.FullSequence, e => e.RetentionTime);
                // Prosit 2025's iRT is its own scale, not Biognosys's (on 2026-11-24 it gave LGGNEQVTR -11.1,
                // GAGSSEPVTGLDAK 24.2, LFLQFGAQGSPFLK 137.2), so only the peptides' order is checked.
                var predicted = BiognosysIrt.Select(p => times[p.Sequence]).ToList();
                Assert.That(predicted, Is.All.Not.NaN);
                Assert.That(predicted, Is.Ordered.Ascending, string.Join("; ", predicted));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
            return Task.CompletedTask;
        });
    }
}
