using EngineLayer;
using EngineLayer.DatabaseLoading;
using MassSpectrometry;
using Nett;
using NUnit.Framework;
using Omics;
using Omics.Fragmentation;
using Omics.Modifications;
using Omics.SpectralMatch;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Quantification;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Reflection;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// Covers the handoff from MetaMorpheus to mzLib's <see cref="QuantificationEngine"/> for isobaric
    /// (TMT/iTRAQ) searches: a TMT search that finds a TmtDesign.txt beside its spectra files must roll
    /// reporter ion intensities up to peptides and protein groups, not merely report them per PSM.
    /// </summary>
    [TestFixture]
    public static class MultiplexQuantificationTests
    {
        private static readonly string[] Tmt11Channels =
            { "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C" };

        /// <summary>
        /// TMT11 on lysine and on the peptide N-terminus, fixed as a TMT search fixes them. Only a peptide that carries
        /// the label is quantified by its channels, so the hand-built matches below are digested with it.
        /// </summary>
        private static readonly List<Modification> Tmt11Labels = GlobalVariables.AllModsKnown
            .Where(m => m.ModificationType == "Multiplex Label" && m.IdWithMotif is "TMT11 on K" or "TMT11 on X")
            .ToList();

        /// <summary>The staged spectra file's name without extension, which every sample column carries.</summary>
        private const string StagedMzmlName = "VA084TQ_6";

        /// <summary>A channel the design annotates but leaves the Sample Name blank.</summary>
        private const int BlankNameChannel = 3;

        /// <summary>A channel the design leaves out entirely.</summary>
        private const int UnannotatedChannel = 10;

        /// <summary>
        /// The column label of channel <paramref name="channel"/> under <see cref="WriteTmtDesign"/>'s design:
        /// mzLib labels a named channel {sample}_{file}_{channel}, and a channel with no name, blank or
        /// unannotated, keeps {file}_{channel}.
        /// </summary>
        private static string ChannelColumnLabel(int channel) =>
            channel == BlankNameChannel || channel == UnannotatedChannel
                ? $"{StagedMzmlName}_{Tmt11Channels[channel]}"
                : $"Sample{channel + 1}_{StagedMzmlName}_{Tmt11Channels[channel]}";

        /// <summary>
        /// Writes a TmtDesign.txt beside <paramref name="stagedMzmlPath"/> annotating the channels of the
        /// TMT11 plex as study samples, alternating between two conditions. One channel's Sample Name is
        /// blank and one channel has no row, so both unnamed forms reach the real writers.
        /// </summary>
        private static void WriteTmtDesign(string dataFolder, string stagedMzmlPath)
        {
            var rows = Tmt11Channels
                .Select((tag, i) => (tag, i))
                .Where(c => c.i != UnannotatedChannel)
                .Select(c =>
                    $"{stagedMzmlPath}\tPlex1\t{(c.i == BlankNameChannel ? "" : $"Sample{c.i + 1}")}\t{c.tag}\tCond{(c.i % 2 == 0 ? "A" : "B")}\t{c.i / 2 + 1}\t1\t1\tstudy sample");

            File.WriteAllLines(
                Path.Combine(dataFolder, GlobalVariables.TmtExperimentalDesignFileName),
                new[] { TmtExperimentalDesign.Header }.Concat(rows));
        }

        private static void RunTmtSearch(string stagedMzmlPath, string outputFolder, bool doParsimony = true,
            bool doLabelFreeQuantification = false)
        {
            var searchTask = Toml.ReadFile<SearchTask>(
                Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\TMT-Task1-SearchTaskconfig.toml"),
                MetaMorpheusTask.tomlConfig);

            // The stock TMT toml leaves parsimony off, and multiplex quantification rolls up to protein
            // groups, so there would be nothing to quantify onto. Turning it on is what a user doing
            // protein-level TMT would do.
            searchTask.SearchParameters.DoParsimony = doParsimony;
            // The toml turns label-free quantification off; the search task window turns it on whenever any
            // quantification is chosen, multiplex included.
            searchTask.SearchParameters.DoLabelFreeQuantification = doLabelFreeQuantification;

            var taskList = new List<(string, MetaMorpheusTask)> { ("search", searchTask) };
            string fasta = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\mouseTmt.fasta");

            new EverythingRunnerEngine(
                taskList,
                new List<string> { stagedMzmlPath },
                new List<DbForTask> { new DbForTask(fasta, false) },
                outputFolder).Run();
        }

        /// <summary>
        /// Stages the TMT mzML in a private folder so a design file can be written beside it without
        /// touching the shared TMT_test data directory.
        /// </summary>
        private static string StageMzml(string dataFolder)
        {
            Directory.CreateDirectory(dataFolder);
            string staged = Path.Combine(dataFolder, "VA084TQ_6.mzML");
            File.Copy(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\VA084TQ_6.mzML"), staged);
            return staged;
        }

        /// <summary>
        /// The step this whole pipeline existed to reach: a TMT search now writes per-channel peptide and
        /// protein tables, instead of stopping at reporter ion columns in the .psmtsv.
        /// </summary>
        [Test]
        public static void TmtSearchWithDesignFile_WritesPerChannelPeptideAndProteinTables()
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "TmtMultiplexQuant");
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);

            try
            {
                string stagedMzml = StageMzml(dataFolder);
                WriteTmtDesign(dataFolder, stagedMzml);

                RunTmtSearch(stagedMzml, outputFolder);

                string searchOut = Path.Combine(outputFolder, "search");

                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.RawFileName)), Is.True,
                    "the reloadable PSM-level snapshot must be written");
                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.PeptideFileName)), Is.True);

                string proteinPath = Path.Combine(searchOut, QuantificationWriter.ProteinGroupFileName);
                Assert.That(File.Exists(proteinPath), Is.True, "the per-channel protein table must be written");

                var proteinLines = File.ReadAllLines(proteinPath);
                Assert.That(proteinLines, Has.Length.GreaterThan(1), "at least one protein group must be quantified");

                var header = proteinLines[0].Split('\t');
                Assert.That(header[0], Is.EqualTo("Protein Group"));
                Assert.That(header.Length, Is.EqualTo(1 + Tmt11Channels.Length),
                    "one column per TMT11 channel, even for channels the design left unannotated");

                // By identity, not by count and distinctness. Counting and de-duplicating passes just as
                // happily on a design rotated by one channel, which is the desync worth catching: the
                // values would still look plausible and would be under the wrong sample.
                for (int channel = 0; channel < Tmt11Channels.Length; channel++)
                {
                    Assert.That(header[1 + channel], Is.EqualTo(ChannelColumnLabel(channel)),
                        "column order must follow the plex's channel order, not merely be distinct");
                }

                var firstRow = proteinLines[1].Split('\t').Skip(1).Select(double.Parse).ToList();
                Assert.That(firstRow, Has.Count.EqualTo(Tmt11Channels.Length));
                Assert.That(firstRow.Any(v => v > 0), Is.True, "a quantified protein group must carry a value");

                // The design the results were produced under travels with them.
                Assert.That(File.Exists(Path.Combine(searchOut, GlobalVariables.TmtExperimentalDesignFileName)), Is.True);

                AssertPeptideValuesAreTheSumOfTheirRawValues(searchOut);
                AssertProteinTableKeepsItsColumnsAndGainsChannelIntensities(searchOut);
                AssertQuantifiedGroupsAreTheGroupsTheProteinTableShows(searchOut, proteinLines);

                // How the quantities were made travels with them too.
                string methods = File.ReadAllText(Path.Combine(searchOut, QuantificationMethods.FileName));
                Assert.That(methods, Does.Contain("## Isobaric quantification (TMT11)"));
                Assert.That(methods, Does.Contain("names the samples of 1 plex in 1 spectra file, 11 channels each."));
                Assert.That(methods, Does.Not.Contain("Label-free"));
            }
            finally
            {
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        /// <summary>
        /// Checks the roll-up arithmetic AND the channel alignment that the whole handoff rests on: each
        /// peptide's value in a given column must be the sum of that peptide's PSM values in the matching
        /// reporter column of the raw snapshot.
        /// </summary>
        /// <remarks>
        /// A positional comparison is valid here because the run has one spectra file, so the peptide
        /// matrix's columns are that file's channels in ascending reporter m/z -- the same order
        /// <c>Reporter_1..Reporter_n</c> are written in.
        ///
        /// It does NOT catch a desync between MetaMorpheus's intensity array and the design's
        /// ISampleInfo array: this compares index j on one side to index j on the other, so a design
        /// rotated by a channel agrees with itself and the totals still balance. The header assertion
        /// in the caller, which names the channel each column must belong to, is what catches that.
        /// </remarks>
        private static void AssertPeptideValuesAreTheSumOfTheirRawValues(string searchOut)
        {
            var rawLines = File.ReadAllLines(Path.Combine(searchOut, QuantificationWriter.RawFileName));
            var rawHeader = rawLines[0].Split('\t');
            int fullSequenceColumn = System.Array.IndexOf(rawHeader, "FullSequence");
            int firstReporterColumn = System.Array.IndexOf(rawHeader, "Reporter_1");
            Assert.That(firstReporterColumn, Is.GreaterThan(0), "the raw file must carry reporter columns");

            var expectedByPeptide = new Dictionary<string, double[]>();
            foreach (var line in rawLines.Skip(1))
            {
                var cells = line.Split('\t');
                string sequence = cells[fullSequenceColumn];
                if (!expectedByPeptide.TryGetValue(sequence, out var totals))
                {
                    totals = new double[Tmt11Channels.Length];
                    expectedByPeptide[sequence] = totals;
                }
                for (int channel = 0; channel < Tmt11Channels.Length; channel++)
                {
                    totals[channel] += double.Parse(cells[firstReporterColumn + channel]);
                }
            }

            var peptideLines = File.ReadAllLines(Path.Combine(searchOut, QuantificationWriter.PeptideFileName));
            Assert.That(peptideLines, Has.Length.GreaterThan(1), "at least one peptide must be quantified");
            var peptideHeader = peptideLines[0].Split('\t');
            Assert.That(peptideHeader, Has.Length.EqualTo(1 + Tmt11Channels.Length));

            // The peptide table is renamed too, so check its headers by name as the protein table's
            // are, not only by count.
            for (int channel = 0; channel < Tmt11Channels.Length; channel++)
            {
                Assert.That(peptideHeader[1 + channel], Is.EqualTo(ChannelColumnLabel(channel)),
                    "the peptide table must name each channel as the protein table does");
            }

            int compared = 0;
            foreach (var line in peptideLines.Skip(1))
            {
                var cells = line.Split('\t');
                if (!expectedByPeptide.TryGetValue(cells[0], out var expected)) continue;

                for (int channel = 0; channel < Tmt11Channels.Length; channel++)
                {
                    Assert.That(double.Parse(cells[1 + channel]), Is.EqualTo(expected[channel]).Within(1e-6),
                        $"peptide {cells[0]}, channel {Tmt11Channels[channel]}");
                }
                compared++;
            }

            Assert.That(compared, Is.GreaterThan(0), "no peptide in the peptide table was found in the raw table");
        }

        /// <summary>
        /// AllProteinGroups.tsv must come out of a quantified run with MORE columns than an unquantified
        /// one, not fewer.
        /// </summary>
        /// <remarks>
        /// The engine delivers its results by assigning IntensitiesBySample and SamplesForQuantification
        /// on each group, and both setters clear the cached SampleGroupResults. MetaMorpheus's copy of the
        /// protein header reads that cache without rebuilding it, unlike mzLib's base header, so before
        /// the analysis repopulated it the file silently lost its SpectralCount_ and CountOccupancy_
        /// columns and never gained the Intensity_ ones -- with every remaining column unchanged, which is
        /// why nothing else here noticed.
        /// </remarks>
        private static void AssertProteinTableKeepsItsColumnsAndGainsChannelIntensities(string searchOut)
        {
            var lines = File.ReadAllLines(Path.Combine(searchOut, "AllProteinGroups.tsv"));
            Assert.That(lines, Has.Length.GreaterThan(1), "at least one protein group must be written");

            var header = lines[0].Split('\t');

            for (int channel = 0; channel < Tmt11Channels.Length; channel++)
            {
                string label = ChannelColumnLabel(channel);
                Assert.That(header, Contains.Item($"SpectralCount_{label}"),
                    "the count columns must survive quantification");
                Assert.That(header, Contains.Item($"CountOccupancy_{label}"),
                    "the occupancy columns must survive quantification");
                Assert.That(header, Contains.Item($"Intensity_{label}"),
                    "the per-channel intensity columns the parameters comment promises must appear");
            }

            foreach (var line in lines.Skip(1))
            {
                Assert.That(line.Split('\t'), Has.Length.EqualTo(header.Length),
                    "every row must carry the columns the header advertises");
            }
        }

        /// <summary>
        /// The quantification tables and the protein table must agree about which groups exist. The PSMs
        /// handed to the engine are filtered to targets below threshold, so handing it every group put
        /// rows in ProteinGroupQuantification.tsv -- decoys, groups above the q-value threshold -- that
        /// AllProteinGroups.tsv suppresses.
        /// </summary>
        private static void AssertQuantifiedGroupsAreTheGroupsTheProteinTableShows(string searchOut, string[] proteinQuantLines)
        {
            var written = File.ReadAllLines(Path.Combine(searchOut, "AllProteinGroups.tsv"))
                .Skip(1)
                .Select(line => line.Split('\t')[0])
                .ToList();

            var quantified = proteinQuantLines.Skip(1).Select(line => line.Split('\t')[0]).ToList();

            Assert.That(quantified, Is.EquivalentTo(written),
                "the quantified groups must be exactly the groups AllProteinGroups.tsv shows");
        }

        /// <summary>
        /// The individual-file protein tables must keep their count columns on a multi-file TMT run.
        /// </summary>
        /// <remarks>
        /// Every other end-to-end test here searches ONE spectra file, so the individual-file branch is
        /// never entered. It needs more than one raw file and WriteIndividualFiles on -- the ordinary
        /// shape of a multi-plex or fractionated TMT experiment -- and without it the tables came out
        /// with no SpectralCount_ or CountOccupancy_ columns at all, well-formed and two columns short.
        ///
        /// The columns here are per SPECTRA FILE, not per channel, and that is deliberate: a subset
        /// group describes exactly one file, and a reporter channel has no spectral count of its own.
        /// The combined table's per-channel columns are asserted separately by
        /// <see cref="AssertProteinTableKeepsItsColumnsAndGainsChannelIntensities"/>.
        /// </remarks>
        [Test]
        public static void TwoFileTmtSearch_IndividualFileProteinTablesKeepTheirCountColumns()
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "TmtMultiplexQuantTwoFile");
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);
            Directory.CreateDirectory(dataFolder);

            try
            {
                string source = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\VA084TQ_6.mzML");
                var stagedNames = new[] { "TmtFileA", "TmtFileB" };
                var stagedPaths = stagedNames.Select(name =>
                {
                    string staged = Path.Combine(dataFolder, name + ".mzML");
                    File.Copy(source, staged);
                    return staged;
                }).ToList();

                // One plex per file: each file is its own labelling experiment, so its channels carry
                // their own samples. Sample names are unique across the design, which Read enforces.
                var rows = stagedPaths.SelectMany((path, file) => Tmt11Channels.Select((tag, i) =>
                    $"{path}\tPlex{file + 1}\tSample{stagedNames[file]}{i + 1}\t{tag}\tCond{(i % 2 == 0 ? "A" : "B")}\t{i / 2 + 1}\t1\t1\tstudy sample"));
                File.WriteAllLines(
                    Path.Combine(dataFolder, GlobalVariables.TmtExperimentalDesignFileName),
                    new[] { TmtExperimentalDesign.Header }.Concat(rows));

                var searchTask = Toml.ReadFile<SearchTask>(
                    Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\TMT-Task1-SearchTaskconfig.toml"),
                    MetaMorpheusTask.tomlConfig);
                searchTask.SearchParameters.DoParsimony = true;
                searchTask.SearchParameters.WriteIndividualFiles = true;

                new EverythingRunnerEngine(
                    new List<(string, MetaMorpheusTask)> { ("search", searchTask) },
                    stagedPaths,
                    new List<DbForTask>
                    {
                        new DbForTask(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\mouseTmt.fasta"), false)
                    },
                    outputFolder).Run();

                string individualFolder = Path.Combine(outputFolder, "search", "Individual File Results");
                foreach (string name in stagedNames)
                {
                    string table = Path.Combine(individualFolder, name + "_ProteinGroups.tsv");
                    Assert.That(File.Exists(table), Is.True, $"{name} must get its own protein table");

                    var lines = File.ReadAllLines(table);
                    var header = lines[0].Split('\t');

                    // By identity, not by count: a table carrying the OTHER file's column would also
                    // have one of each, and would be describing a file these rows are not about.
                    Assert.That(header.Where(h => h.StartsWith("SpectralCount_")),
                        Is.EqualTo(new[] { $"SpectralCount_{name}" }),
                        "the individual-file table must carry this file's spectral count column");
                    Assert.That(header.Where(h => h.StartsWith("CountOccupancy_")),
                        Is.EqualTo(new[] { $"CountOccupancy_{name}" }),
                        "the individual-file table must carry this file's count occupancy column");

                    // A subset group holds one file's PSMs and no channel, so there is no per-file
                    // intensity for it to report -- an Intensity_ column here would be empty by
                    // construction.
                    Assert.That(header.Any(h => h.StartsWith("Intensity_")), Is.False,
                        "an individual-file table has no per-file intensity to report");

                    foreach (var line in lines.Skip(1))
                    {
                        Assert.That(line.Split('\t'), Has.Length.EqualTo(header.Length),
                            "every row must carry the columns the header advertises");
                    }
                }
            }
            finally
            {
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        /// <summary>
        /// Quantification is additive, not a replacement: the reporter ion columns that were the only
        /// TMT output before must still be in the .psmtsv, and the protein table's channel columns must
        /// agree with them in number.
        /// </summary>
        [Test]
        public static void TmtSearchWithDesignFile_LeavesThePsmtsvReporterColumnsIntact()
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "TmtMultiplexQuantPsmtsv");
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);

            try
            {
                string stagedMzml = StageMzml(dataFolder);
                WriteTmtDesign(dataFolder, stagedMzml);

                RunTmtSearch(stagedMzml, outputFolder);

                string searchOut = Path.Combine(outputFolder, "search");
                var psmtsvHeader = File.ReadLines(Path.Combine(searchOut, "AllPeptides.psmtsv")).First().Trim().Split('\t');

                Assert.That(psmtsvHeader[^Tmt11Channels.Length..], Is.EquivalentTo(Tmt11Channels),
                    "the per-PSM reporter ion columns must survive");
            }
            finally
            {
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        /// <summary>
        /// A TMT search's peptide tables carry peptide-level q-values, as every other search's do, so the rows that pass
        /// the 1% filter are the peptides results.txt counts. The multiplex writer used to drop the peptide-level flag and
        /// write each peptide's best PSM's PSM-level values instead: on PXD034564, 44,037 target rows passed against
        /// results.txt's 43,114. Two copies of one file give every peptide two PSMs, so PSM-level values show.
        /// </summary>
        [Test]
        public static void TmtSearch_PeptideTablesCarryPeptideLevelQValues()
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "TmtPeptideLevelQValues");
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);

            try
            {
                string first = StageMzml(dataFolder);
                string second = Path.Combine(dataFolder, "VA084TQ_6_copy.mzML");
                File.Copy(first, second);

                var searchTask = Toml.ReadFile<SearchTask>(
                    Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\TMT-Task1-SearchTaskconfig.toml"),
                    MetaMorpheusTask.tomlConfig);
                searchTask.SearchParameters.WriteIndividualFiles = true; // the per-file peptide tables go through the same writer
                new EverythingRunnerEngine(
                    new List<(string, MetaMorpheusTask)> { ("search", searchTask) },
                    new List<string> { first, second },
                    new List<DbForTask> { new DbForTask(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\mouseTmt.fasta"), false) },
                    outputFolder).Run();

                string searchOut = Path.Combine(outputFolder, "search");
                var results = File.ReadAllLines(Path.Combine(searchOut, "results.txt"));

                AssertPeptideTableMatchesItsSummaryLine(Path.Combine(searchOut, "AllPeptides.psmtsv"),
                    results, "All target peptides with ");
                foreach (string fileName in new[] { first, second }.Select(Path.GetFileNameWithoutExtension))
                {
                    AssertPeptideTableMatchesItsSummaryLine(Path.Combine(searchOut, "Individual File Results", fileName + "_Peptides.psmtsv"),
                        results, fileName + " - Target peptides with ");
                }
            }
            finally
            {
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        private static void AssertPeptideTableMatchesItsSummaryLine(string peptideTable, string[] results, string summaryPrefix)
        {
            // e.g. "All target peptides with pep q-value <= 0.01: 123"; the filter named is the one the count used
            string summary = results.SingleOrDefault(l => l.StartsWith(summaryPrefix))
                ?? throw new AssertionException($"no \"{summaryPrefix}\" line in results.txt:{Environment.NewLine}{string.Join(Environment.NewLine, results)}");
            string filter = summary[summaryPrefix.Length..summary.IndexOf(" <= ")];
            double threshold = double.Parse(summary[(summary.IndexOf(" <= ") + 4)..summary.LastIndexOf(':')], System.Globalization.CultureInfo.InvariantCulture);
            int reported = int.Parse(summary[(summary.LastIndexOf(':') + 1)..]);

            var lines = File.ReadAllLines(peptideTable);
            var header = lines[0].Split('\t');
            int label = Array.IndexOf(header, "Decoy/Contaminant/Target");
            int cumulativeTarget = Array.IndexOf(header, "Cumulative Target");
            var rows = lines.Skip(1).Select(l => l.Split('\t')).ToList();
            double Value(string[] row, string column) =>
                double.Parse(row[Array.IndexOf(header, column)], System.Globalization.CultureInfo.InvariantCulture);
            Func<string[], bool> passes = filter switch
            {
                "pep q-value" => r => Value(r, "PEP_QValue") <= threshold,
                "q-value notch" => r => Value(r, "QValue Notch") <= threshold,
                "q-value" => r => Value(r, "QValue") <= threshold && Value(r, "QValue Notch") <= threshold,
                _ => throw new AssertionException($"unknown filter in \"{summary}\""),
            };

            int passing = rows.Count(r => r[label] == "T" && passes(r));
            Assert.That(reported, Is.GreaterThan(0), $"{Path.GetFileName(peptideTable)}: the search must find peptides");
            Assert.That(passing, Is.EqualTo(reported),
                $"{Path.GetFileName(peptideTable)}: its rows passing 1% must be the peptides results.txt counts");
            // a peptide-level cumulative count counts peptides, so it can never exceed the peptides written
            Assert.That(rows.Max(r => int.Parse(r[cumulativeTarget])), Is.LessThanOrEqualTo(rows.Count),
                $"{Path.GetFileName(peptideTable)}: its cumulative target count must count peptides, not PSMs");
        }

        /// <summary>
        /// A TMT search with no design file is still a legitimate search — there is simply no
        /// channel-to-sample mapping to quantify against. It must complete and still write the
        /// reporter ion columns, without any quantification files appearing.
        /// </summary>
        [Test]
        public static void TmtSearchWithoutDesignFile_StillSucceedsAndWritesNoQuantTables()
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "TmtMultiplexNoDesign");
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);

            try
            {
                string stagedMzml = StageMzml(dataFolder);   // deliberately no TmtDesign.txt beside it

                RunTmtSearch(stagedMzml, outputFolder);

                string searchOut = Path.Combine(outputFolder, "search");
                Assert.That(File.Exists(Path.Combine(searchOut, "AllPeptides.psmtsv")), Is.True,
                    "the search itself must still complete");
                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.ProteinGroupFileName)), Is.False);
                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.RawFileName)), Is.False);
                Assert.That(File.ReadAllText(Path.Combine(searchOut, QuantificationMethods.FileName)),
                    Does.Contain("not done: there was no TmtDesign.txt beside the spectra files"), "says why there is no quantity");
            }
            finally
            {
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        #region Declining to quantify

        // The seven guards in MultiplexQuantificationAnalysis all end the same way -- a warning and an
        // untouched search -- and all but one are reached before the engine is constructed. Driving the
        // method directly, the way PostSearchAnalysisTaskTests drives the other private members of this
        // task, is what makes them testable at all: reaching them through EverythingRunnerEngine would
        // cost a full search each to observe an early return, and three of them (an unreadable design,
        // an unknown multiplex label, a design naming no file in the run) cannot be provoked through
        // the GUI or the toml at all, because both front ends validate the design before the search.

        /// <summary>
        /// Invokes <c>MultiplexQuantificationAnalysis</c> against a hand-built parameter set and returns
        /// the warnings it raised together with the parameters it wrote back into.
        /// </summary>
        private static (List<string> Warnings, PostSearchAnalysisParameters Parameters) RunMultiplexAnalysis(
            List<string> currentRawFileList,
            string outputFolder,
            List<SpectralMatch> allSpectralMatches = null,
            List<ProteinGroup> proteinGroups = null,
            string multiplexModId = "TMT11",
            bool writeDecoys = true,
            bool writeContaminants = true,
            bool writeHighQValuePsms = true)
        {
            var task = new PostSearchAnalysisTask { CommonParameters = new CommonParameters() };
            var parameters = new PostSearchAnalysisParameters
            {
                SearchParameters = new SearchParameters
                {
                    MultiplexModId = multiplexModId,
                    WriteDecoys = writeDecoys,
                    WriteContaminants = writeContaminants,
                    WriteHighQValuePsms = writeHighQValuePsms
                },
                CurrentRawFileList = currentRawFileList,
                AllSpectralMatches = allSpectralMatches ?? new List<SpectralMatch>(),
                OutputFolder = outputFolder,
                SearchTaskId = "MultiplexGuardTest",
                SearchTaskResults = new MyTaskResults(task)
            };

            task.GetType().GetProperty("Parameters").SetValue(task, parameters);
            task.GetType().GetProperty("ProteinGroups", BindingFlags.NonPublic | BindingFlags.Instance)
                .SetValue(task, proteinGroups);

            var warnings = new List<string>();
            EventHandler<StringEventArgs> handler = (o, e) => warnings.Add(e.S);
            MetaMorpheusTask.WarnHandler += handler;
            try
            {
                task.GetType()
                    .GetMethod("MultiplexQuantificationAnalysis", BindingFlags.NonPublic | BindingFlags.Instance)
                    .Invoke(task, null);
            }
            finally
            {
                MetaMorpheusTask.WarnHandler -= handler;
            }

            return (warnings, parameters);
        }

        /// <summary>Creates an empty scratch folder, replacing any left by an earlier run.</summary>
        private static string StageFolder(string name)
        {
            string folder = Path.Combine(TestContext.CurrentContext.TestDirectory, name);
            if (Directory.Exists(folder)) Directory.Delete(folder, true);
            Directory.CreateDirectory(folder);
            return folder;
        }

        /// <summary>
        /// The task output folder these guards write into. It must not be the folder the design lives
        /// in: the analysis archives the design beside the results, and a copy onto itself throws.
        /// </summary>
        private static string StageOutput(string folder)
        {
            string output = Path.Combine(folder, "out");
            Directory.CreateDirectory(output);
            return output;
        }

        /// <summary>
        /// The spectra file path these guards run against. The mzML is never staged, because every guard
        /// below fires before anything opens it -- the design is read from beside the path, not from it.
        /// </summary>
        private static string RawPathIn(string folder) => Path.Combine(folder, "VA084TQ_6.mzML");

        private static void WriteDesign(string folder, IEnumerable<string> rows) =>
            File.WriteAllLines(
                Path.Combine(folder, GlobalVariables.TmtExperimentalDesignFileName),
                new[] { TmtExperimentalDesign.Header }.Concat(rows));

        /// <summary>Rows annotating every TMT11 channel of <paramref name="rawPath"/> as a study sample.</summary>
        private static IEnumerable<string> ValidDesignRows(string rawPath) =>
            Tmt11Channels.Select((tag, i) =>
                $"{rawPath}\tPlex1\tSample{i + 1}\t{tag}\tCond{(i % 2 == 0 ? "A" : "B")}\t{i / 2 + 1}\t1\t1\tstudy sample");

        /// <summary>
        /// With no spectra files there is nothing to look beside for a design and nothing to quantify.
        /// That is not a misconfiguration, so it returns without warning anyone about anything.
        /// </summary>
        [Test]
        public static void NoSpectraFiles_DeclinesWithoutWarning()
        {
            var (warnings, parameters) = RunMultiplexAnalysis(
                new List<string>(), TestContext.CurrentContext.TestDirectory);

            Assert.That(warnings, Is.Empty);
            Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
        }

        /// <summary>
        /// The warning for a missing design has to name the file the user is expected to create. The
        /// end-to-end test covers that no tables appear; this covers that the user is told why.
        /// </summary>
        [Test]
        public static void NoDesignFile_WarnsNamingTheFileItLookedFor()
        {
            string folder = StageFolder("TmtGuardNoDesign");
            try
            {
                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { RawPathIn(folder) }, folder);

                Assert.That(warnings, Has.Exactly(1).Contains(GlobalVariables.TmtExperimentalDesignFileName));
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// The path this guard exists for. Every row parses and every value is legal, but they all name
        /// some other file, so the design describes nothing about this run. Quantifying it would produce
        /// a table of nothing rather than a table of wrong numbers -- which is why it has to be reported
        /// as an error rather than accepted as an empty design.
        /// </summary>
        [Test]
        public static void DesignNamingNoFileInThisRun_WarnsAndSkips()
        {
            string folder = StageFolder("TmtGuardNoMatch");
            try
            {
                WriteDesign(folder, ValidDesignRows(Path.Combine(folder, "SomeOtherRun.mzML")));

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { RawPathIn(folder) }, StageOutput(folder));

                Assert.That(warnings, Has.Count.EqualTo(1),
                    "the read fails before anything is copied, so declining is the only thing to report");
                Assert.That(warnings, Has.Exactly(1).Contains("Error reading TMT design file"));
                Assert.That(warnings, Has.Exactly(1).Contains("name a file in this run"),
                    "the user has to be told the design is pointed at the wrong place");
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);

                // This reports through designErrors like an unparseable design does, so the copy is
                // skipped here too. Said out loud because the reason above stopped being that the
                // design archived cleanly the moment the copy moved below the read.
                Assert.That(File.Exists(Path.Combine(StageOutput(folder), GlobalVariables.TmtExperimentalDesignFileName)),
                    Is.False, "a design that names no file in this run is not archived either");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// A design that does not parse is reported rather than partially applied. A Biological Replicate
        /// of zero is the example because it is a plausible typo rather than a corrupted file.
        /// </summary>
        [Test]
        public static void UnreadableDesign_WarnsAndSkips()
        {
            string folder = StageFolder("TmtGuardBadDesign");
            try
            {
                WriteDesign(folder, new[]
                {
                    $"{RawPathIn(folder)}\tPlex1\tSample1\t126\tCondA\t0\t1\t1\tstudy sample"
                });

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { RawPathIn(folder) }, StageOutput(folder));

                Assert.That(warnings, Has.Count.EqualTo(1));
                Assert.That(warnings, Has.Exactly(1).Contains("Error reading TMT design file"));
                Assert.That(warnings, Has.Exactly(1).Contains("Biological Replicate"));
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);

                // The mirror of NoPsmCarriesReporterIons_WarnsAndSkips, which asserts the positive: a
                // design the search could READ is archived even when it then declines to quantify. One
                // it could not read is not, because the results folder would then advertise a design
                // nothing was quantified under.
                Assert.That(File.Exists(Path.Combine(StageOutput(folder), GlobalVariables.TmtExperimentalDesignFileName)),
                    Is.False, "a design that could not be read must not be archived beside the results");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// The design can be perfect and still not be projectable: without a recognised multiplex label
        /// there are no reporter ion m/z values to order the channels by, and that order is the whole
        /// contract between this design and <c>ISpectralMatch.Intensities</c>. Guessing an order here
        /// would mislabel every channel while leaving the totals plausible, so it declines instead.
        /// </summary>
        [Test]
        public static void UnknownMultiplexLabel_WarnsAndSkips()
        {
            string folder = StageFolder("TmtGuardNoTag");
            try
            {
                WriteDesign(folder, ValidDesignRows(RawPathIn(folder)));

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { RawPathIn(folder) }, StageOutput(folder),
                    multiplexModId: "NotATagWeKnow");

                Assert.That(warnings, Has.Count.EqualTo(1));
                Assert.That(warnings, Has.Exactly(1).Contains("Could not build a quantification design"));
                Assert.That(warnings, Has.Exactly(1).Contains("multiplex label"));
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// A readable, projectable design over a search whose PSMs carry no reporter ions. This is what a
        /// design file left behind from an earlier TMT experiment looks like to a search that found none,
        /// and it must decline rather than write a table of zeroes.
        /// </summary>
        [Test]
        public static void NoPsmCarriesReporterIons_WarnsAndSkips()
        {
            string folder = StageFolder("TmtGuardNoReporterIons");
            try
            {
                WriteDesign(folder, ValidDesignRows(RawPathIn(folder)));

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { RawPathIn(folder) }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch>());

                Assert.That(warnings, Has.Count.EqualTo(1));
                Assert.That(warnings, Has.Exactly(1).Contains("No spectral matches carried reporter ion intensities"));
                Assert.That(File.Exists(Path.Combine(StageOutput(folder), GlobalVariables.TmtExperimentalDesignFileName)),
                    Is.True, "a design it could read is archived beside the results even when it declines to quantify");
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// Failing to archive the design beside the results is an inconvenience, not a reason to abandon
        /// quantification, so the copy is guarded on its own and the method carries on. Asserting the
        /// second warning is the point of the test: it is what proves the copy did not return early.
        /// </summary>
        [Test]
        public static void DesignCopyFailure_WarnsAndKeepsGoing()
        {
            string folder = StageFolder("TmtGuardCopyFails");
            try
            {
                WriteDesign(folder, ValidDesignRows(RawPathIn(folder)));

                // An output folder that was never created: the copy throws, nothing else does.
                string missingOutput = Path.Combine(folder, "no", "such", "folder");

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { RawPathIn(folder) }, missingOutput,
                    allSpectralMatches: new List<SpectralMatch>());

                Assert.That(warnings, Has.Exactly(1).Contains("Could not copy the TMT design file"));
                Assert.That(warnings, Has.Exactly(1).Contains("No spectral matches carried reporter ion intensities"),
                    "a failed copy must not stop the analysis from reaching the next guard");
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// A TMT search set up in the search task window carries DoLabelFreeQuantification = true, because the window
        /// turns it on whenever any quantification is chosen; a task file (the stock TMT toml, PXReprise's) carries
        /// false. Label-free quantification never runs on a multiplex search, so the protein table is named
        /// AllProteinGroups.tsv either way, the name every reader of isobaric output looks for, and no label-free
        /// table is written. Before, the window's search wrote AllQuantifiedProteinGroups.tsv for the same groups.
        /// </summary>
        [TestCase(true)]
        [TestCase(false)]
        public static void TmtSearch_NamesItsProteinTableAllProteinGroupsWhateverTheLabelFreeSwitch(bool doLabelFreeQuantification)
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "TmtMultiplexTableName" + doLabelFreeQuantification);
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);

            try
            {
                string stagedMzml = StageMzml(dataFolder);
                WriteTmtDesign(dataFolder, stagedMzml);

                RunTmtSearch(stagedMzml, outputFolder, doLabelFreeQuantification: doLabelFreeQuantification);

                string searchOut = Path.Combine(outputFolder, "search");
                Assert.That(File.Exists(Path.Combine(searchOut, "AllProteinGroups.tsv")), Is.True);
                Assert.That(File.Exists(Path.Combine(searchOut, "AllQuantifiedProteinGroups.tsv")), Is.False,
                    "label-free quantification did not run, so no table is named for it");
                Assert.That(File.Exists(Path.Combine(searchOut, "AllQuantifiedPeptides.tsv")), Is.False);
                Assert.That(File.Exists(Path.Combine(searchOut, "AllQuantifiedPeaks.tsv")), Is.False);
                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.ProteinGroupFileName)), Is.True,
                    "the search was quantified, and its isobaric tables say so");
                AssertProteinTableKeepsItsColumnsAndGainsChannelIntensities(searchOut);
            }
            finally
            {
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        /// <summary>
        /// The one guard that cannot be reached without a real search, and the one a user is most likely
        /// to hit: multiplex quantification rolls up to protein groups, and the stock
        /// TMT-Task1-SearchTaskconfig.toml leaves parsimony off. A design file and reporter ions are
        /// both present here -- there is simply nothing to roll up onto -- so the search must finish
        /// normally and write no quantification tables.
        /// </summary>
        [Test]
        public static void TmtSearchWithoutParsimony_WarnsAndWritesNoQuantTables()
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "TmtMultiplexNoParsimony");
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);

            var warnings = new List<string>();
            EventHandler<StringEventArgs> handler = (o, e) => warnings.Add(e.S);
            MetaMorpheusTask.WarnHandler += handler;
            try
            {
                string stagedMzml = StageMzml(dataFolder);
                WriteTmtDesign(dataFolder, stagedMzml);

                RunTmtSearch(stagedMzml, outputFolder, doParsimony: false);

                string searchOut = Path.Combine(outputFolder, "search");
                Assert.That(File.Exists(Path.Combine(searchOut, "AllPeptides.psmtsv")), Is.True,
                    "the search itself must still complete");
                Assert.That(warnings, Has.Some.Contains("Multiplex quantification needs protein groups"));
                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.ProteinGroupFileName)), Is.False);
                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.PeptideFileName)), Is.False);
                Assert.That(File.Exists(Path.Combine(searchOut, QuantificationWriter.RawFileName)), Is.False);
            }
            finally
            {
                MetaMorpheusTask.WarnHandler -= handler;
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        /// <summary>
        /// One sequence in two indistinguishable proteins, which parsimony puts in one group: calmodulin's case
        /// (P0DP23, P0DP24, P0DP25). Neither TMT fixture can reach it, because every "Shared Peptides" cell in
        /// both fixture databases is empty.
        /// </summary>
        /// <remarks>
        /// The match names one candidate per protein. Until smith-chem-wisc/mzLib#1463, mzLib compared those as
        /// objects and dropped the match as ambiguous, and it read "unique" from the group's own unique set, which is
        /// left empty here: that set was parsimony's database-level list, empty for every group of indistinguishable
        /// proteins. The group got no value, and this test pinned the warning that said so. Now the sequence is one
        /// peptide, unique to the one group that lists it, which is how the protein table labels it too.
        /// </remarks>
        [Test]
        public static void PeptideInTwoIndistinguishableProteins_QuantifiesTheirGroup()
        {
            string folder = StageFolder("TmtGuardSharedPeptide");
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var proteinA = new Protein("PEPTIDEKPEPTIDER", "PROTEINA", "ORGANISM");
                var proteinB = new Protein("PEPTIDEKPEPTIDER", "PROTEINB", "ORGANISM");
                var digestionParams = new DigestionParams();
                var fromA = proteinA.Digest(digestionParams, Tmt11Labels, new List<Modification>()).First();
                var fromB = proteinB.Digest(digestionParams, Tmt11Labels, new List<Modification>()).First();

                var psm = SharedPeptidePsm(rawPath, fromA, fromB);

                // Unique peptides is deliberately empty: the two proteins are indistinguishable, so the
                // sequence belongs to the group without being unique to either protein in it.
                var group = new ProteinGroup(
                    new HashSet<IBioPolymer> { proteinA, proteinB },
                    new HashSet<IBioPolymerWithSetMods> { fromA, fromB },
                    new HashSet<IBioPolymerWithSetMods>())
                {
                    AllPsmsBelowOnePercentFDR = new HashSet<ISpectralMatch> { psm }
                };

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { group });

                var results = parameters.MultiplexQuantificationResults;
                Assert.That(results, Is.Not.Null);
                Assert.That(results.AmbiguousSpectralMatchesExcluded, Is.Zero,
                    "one sequence in two proteins is one peptide, not an ambiguous match");
                Assert.That(warnings, Has.None.Contains("left out of multiplex quantification"));
                Assert.That(results.PeptideIntensities.Keys.Select(p => p.FullSequence), Is.EqualTo(new[] { fromA.FullSequence }),
                    "one peptide row for the sequence, not one per protein");
                Assert.That(results.ProteinIntensities[group].Values, Has.Some.GreaterThan(0),
                    "the group's own unique set is empty, so only a group-level reading of unique reaches it");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// PEPTIDEK is in two proteins that form two groups. One group is written; the other is above the
        /// q-value threshold and is not. Uniqueness is judged among every group of the search, written or not,
        /// so PEPTIDEK is shared, and with shared peptides off it gives the written group nothing. Judged among
        /// the written groups alone it would look unique to the one that is shown, because the group it shares
        /// with is hidden. The protein table's Unique Peptides column is judged among every group too, so the
        /// column and the values agree.
        /// </summary>
        [Test]
        public static void PeptideAlsoListedByAnUnwrittenGroup_IsSharedNotUnique()
        {
            string folder = StageFolder("TmtGuardSharedWithUnwrittenGroup");
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var proteinA = new Protein("PEPTIDEKPEPTIDER", "PROTEINA", "ORGANISM");
                var proteinB = new Protein("PEPTIDEKWWWWR", "PROTEINB", "ORGANISM");
                var fromA = FirstPeptideOf(proteinA);
                var fromB = FirstPeptideOf(proteinB);
                Assume.That(fromB.FullSequence, Is.EqualTo(fromA.FullSequence));
                var psm = SharedPeptidePsm(rawPath, fromA, fromB);

                var written = GroupOf(proteinA, new[] { fromA }, new[] { psm }, qValue: 0);
                var unwritten = GroupOf(proteinB, new[] { fromB }, new[] { psm }, qValue: 0.5);

                var (_, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { written, unwritten },
                    writeHighQValuePsms: false);

                var results = parameters.MultiplexQuantificationResults;
                Assert.That(results, Is.Not.Null);
                Assert.That(results.ProteinIntensities.Keys, Is.EquivalentTo(new[] { written }), "only the written group is quantified");
                Assert.That(results.ProteinIntensities[written].Values, Has.None.GreaterThan(0),
                    "PEPTIDEK is shared with the unwritten group, so it does not count toward the written one");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// The user's case under TMT: one protein, oxidation on M3 or on M5 explains the spectrum equally well. The
        /// match is unique to the protein's group, so its reporter ions count for that group, as one peptide row
        /// standing for both sites (mzLib's LocalizationAmbiguousPeptide). Before, every match without one full
        /// sequence was filtered out here, and the group got nothing from it. It is quantified beside a match of one full
        /// sequence, as in most searches, and alone, when it is the run's only quantifiable match.
        /// </summary>
        [TestCase(true)]
        [TestCase(false)]
        public static void MatchAmbiguousOnlyInModificationSite_QuantifiesItsGroup(bool besideAMatchOfOneFullSequence)
        {
            string folder = StageFolder("TmtLocalizationAmbiguous" + besideAMatchOfOneFullSequence);
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var protein = new Protein("ACMDMEKGGGR", "PROTEINA", "ORGANISM");
                var at3 = OxidizedAt(protein, 3);
                var at5 = OxidizedAt(protein, 5);
                var psm = SharedPeptidePsm(rawPath, at3, at5);
                Assume.That(psm.FullSequence, Is.Null, "two full sequences match the scan");
                Assume.That(psm.BaseSequence, Is.EqualTo("ACMDMEK"));

                var group = GroupOf(protein, new[] { at3, at5 }, new[] { psm });

                // A search usually has peptides of one full sequence too. Alone, the run has none, which mzLib before
                // 1.0.600 refused ("No modified biopolymers (peptides) provided for quantification").
                var otherPeptide = FirstPeptideOf(new Protein("PEPTIDEKPEPTIDER", "PROTEINC", "ORGANISM"));
                var other = ReporterIonPsm(rawPath, otherPeptide, scanNumber: 2);
                var otherGroup = GroupOf((Protein)otherPeptide.Parent, new[] { otherPeptide }, new[] { other });

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: besideAMatchOfOneFullSequence ? new List<SpectralMatch> { psm, other } : new List<SpectralMatch> { psm },
                    proteinGroups: besideAMatchOfOneFullSequence ? new List<ProteinGroup> { group, otherGroup } : new List<ProteinGroup> { group });

                Assert.That(warnings, Has.None.Contains("did not run"));
                var results = parameters.MultiplexQuantificationResults;
                Assert.That(results, Is.Not.Null, "the match reaches quantification");
                Assert.That(results.AmbiguousSpectralMatchesExcluded, Is.Zero);
                Assert.That(warnings, Has.None.Contains("left out of multiplex quantification"));
                var row = results.PeptideIntensities.Keys.OfType<LocalizationAmbiguousPeptide>().Single();
                Assert.That(results.PeptideIntensities.Keys.Select(p => p.FullSequence), Has.None.EqualTo(at3.FullSequence),
                    "no row of its own for a site seen only in the ambiguous match");
                Assert.That(row.FullSequence.Split('|'), Is.EquivalentTo(new[] { at3.FullSequence, at5.FullSequence }),
                    "named by both sites, claiming neither");
                Assert.That(results.ProteinIntensities[group].Values, Has.Some.GreaterThan(0));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// Control: ACMDMEK is in two proteins that are two groups. A match ambiguous in site could be either group's,
        /// so it stays out, as in label-free quantification.
        /// </summary>
        [Test]
        public static void MatchAmbiguousInSiteAcrossTwoGroups_IsLeftOut()
        {
            string folder = StageFolder("TmtLocalizationAmbiguousTwoGroups");
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var proteinA = new Protein("ACMDMEKGGGR", "PROTEINA", "ORGANISM");
                var proteinB = new Protein("ACMDMEKWWWR", "PROTEINB", "ORGANISM");
                var candidates = new[] { OxidizedAt(proteinA, 3), OxidizedAt(proteinA, 5), OxidizedAt(proteinB, 3), OxidizedAt(proteinB, 5) };
                var ambiguous = AmbiguousPsm(rawPath, candidates);
                var unique = ReporterIonPsm(rawPath, FirstPeptideOf(new Protein("PEPTIDEKPEPTIDER", "PROTEINC", "ORGANISM")), scanNumber: 2);

                var groupA = GroupOf(proteinA, candidates.Take(2), new[] { ambiguous });
                var groupB = GroupOf(proteinB, candidates.Skip(2), new[] { ambiguous });
                var (_, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { ambiguous, unique },
                    proteinGroups: new List<ProteinGroup> { groupA, groupB, GroupOf((Protein)unique.GetIdentifiedBioPolymersWithSetMods().First().Parent, unique.GetIdentifiedBioPolymersWithSetMods(), new[] { unique }) });

                var results = parameters.MultiplexQuantificationResults;
                Assert.That(results.PeptideIntensities.Keys.OfType<LocalizationAmbiguousPeptide>(), Is.Empty);
                Assert.That(results.ProteinIntensities[groupA].Values, Has.None.GreaterThan(0));
                Assert.That(results.ProteinIntensities[groupB].Values, Has.None.GreaterThan(0));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// A search whose protein groups are all suppressed from AllProteinGroups.tsv has nothing to
        /// quantify onto. Quantifying anyway would fill ProteinGroupQuantification.tsv with groups the
        /// protein table does not show -- the disagreement the writer's own predicate was adopted to
        /// prevent -- so the whole analysis declines rather than writing a table of held-back groups.
        /// </summary>
        [Test]
        public static void NoProteinGroupPassesTheOutputFilters_WarnsAndSkips()
        {
            string folder = StageFolder("TmtGuardNoWritableGroup");
            try
            {
                string rawPath = RawPathIn(folder);
                string output = StageOutput(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var protein = new Protein("PEPTIDEK", "PROTEINA", "ORGANISM");
                var peptide = FirstPeptideOf(protein);
                var psm = ReporterIonPsm(rawPath, peptide);

                // Above the q-value threshold, with high-q-value output off: one setting away from a
                // search that writes this group, which is what makes it a group a user actually meets.
                var group = GroupOf(protein, new[] { peptide }, new[] { psm }, qValue: 0.5);

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, output,
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { group },
                    writeHighQValuePsms: false);

                Assert.That(warnings, Has.Exactly(1).Contains("No protein group survived the filters"));
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
                Assert.That(File.Exists(Path.Combine(output, QuantificationWriter.ProteinGroupFileName)), Is.False,
                    "declining must leave no quantification table behind");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// The groups held back from quantification still have to carry this run's channel columns.
        /// AllProteinGroups.tsv writes ONE header, from the first group, and then a row per group, so a
        /// quantified group and a suppressed one that disagree about their columns produce a file whose
        /// rows do not line up with its header -- and which group sorts first is not something this
        /// method controls.
        /// </summary>
        /// <remarks>
        /// A decoy group with decoy output turned off is the case every real search produces the moment
        /// a user unticks the box, and neither TMT fixture reaches it: with the default settings every
        /// group passes the writer's predicate, so every group is quantified and none is held back.
        /// </remarks>
        [Test]
        public static void GroupsHeldBackFromQuantification_KeepTheColumnsTheQuantifiedGroupsHave()
        {
            string folder = StageFolder("TmtGuardHeldBackGroup");
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var target = new Protein("PEPTIDEK", "PROTEINA", "ORGANISM");
                var targetPeptide = FirstPeptideOf(target);
                var psm = ReporterIonPsm(rawPath, targetPeptide);
                var quantified = GroupOf(target, new[] { targetPeptide }, new[] { psm });

                var decoy = new Protein("PEPTIDEK", "DECOY_PROTEINA", "ORGANISM", isDecoy: true);
                var decoyPeptide = FirstPeptideOf(decoy);
                var heldBack = GroupOf(decoy, new[] { decoyPeptide }, System.Array.Empty<SpectralMatch>());

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { quantified, heldBack },
                    writeDecoys: false);

                var results = parameters.MultiplexQuantificationResults;
                Assert.That(results, Is.Not.Null, "the target group is quantifiable, so the run must succeed");
                Assert.That(results.ProteinIntensities.Keys, Is.EquivalentTo(new[] { quantified }),
                    "the decoy group must not reach the engine at all");

                Assert.That(heldBack.SamplesForQuantification, Is.EquivalentTo(results.Samples),
                    "a group the engine never saw still has to describe this run's channels");
                Assert.That(heldBack.IntensitiesBySample, Is.Empty,
                    "and has to describe them with no values, rather than with measured zeroes");

                Assert.That(heldBack.GetTabSeparatedHeader(), Is.EqualTo(quantified.GetTabSeparatedHeader()),
                    "the header is written once, from whichever group sorts first, so both must agree on it");
                foreach (var group in new[] { quantified, heldBack })
                {
                    Assert.That(group.ToString().Split('\t'),
                        Has.Length.EqualTo(group.GetTabSeparatedHeader().Split('\t').Length),
                        "every row must carry the columns its own header advertises");
                }
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// The contaminant switch has to reach the PSM filter and the protein-group filter together. It
        /// governs what AllProteinGroups.tsv shows, and quantifying a wider set than that wrote
        /// contaminant peptides into RawQuantification.tsv and PeptideQuantification.tsv while their
        /// groups were missing from ProteinGroupQuantification.tsv -- three tables disagreeing about
        /// whether contaminants are part of this search.
        /// </summary>
        /// <remarks>
        /// Both directions are asserted because the default is on: with the box ticked a contaminant is
        /// quantified like anything else, and only the unticked run may drop it. Neither TMT fixture can
        /// reach either case -- no contaminant is in the fixture databases -- so this is the only place
        /// the behaviour is pinned.
        /// </remarks>
        [TestCase(true)]
        [TestCase(false)]
        public static void ContaminantMatches_AreQuantifiedOnlyWhenTheirGroupsAreWritten(bool writeContaminants)
        {
            string folder = StageFolder("TmtGuardContaminants" + writeContaminants);
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var target = new Protein("PEPTIDEK", "PROTEINA", "ORGANISM");
                var targetPeptide = FirstPeptideOf(target);
                var targetPsm = ReporterIonPsm(rawPath, targetPeptide);
                var targetGroup = GroupOf(target, new[] { targetPeptide }, new[] { targetPsm });

                var contaminant = new Protein("PEPTIDERPEPTIDEK", "CONTAMINANTA", "ORGANISM", isContaminant: true);
                var contaminantPeptide = FirstPeptideOf(contaminant);
                var contaminantPsm = ReporterIonPsm(rawPath, contaminantPeptide, scanNumber: 2);
                var contaminantGroup = GroupOf(contaminant, new[] { contaminantPeptide }, new[] { contaminantPsm });

                Assert.That(contaminantPsm.IsContaminant, Is.True, "the fixture only means anything if the match is flagged");
                Assert.That(contaminantGroup.IsContaminant, Is.True, "and so is the group the writer filters on");

                var (_, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { targetPsm, contaminantPsm },
                    proteinGroups: new List<ProteinGroup> { targetGroup, contaminantGroup },
                    writeContaminants: writeContaminants);

                var results = parameters.MultiplexQuantificationResults;
                Assert.That(results, Is.Not.Null, "the target group is quantifiable either way, so the run must succeed");

                Assert.That(results.ProteinIntensities.Keys, Is.EquivalentTo(writeContaminants
                        ? new[] { targetGroup, contaminantGroup }
                        : new[] { targetGroup }),
                    "the groups quantified must be exactly the groups AllProteinGroups.tsv will show");
                Assert.That(results.PeptideIntensities.Keys.Contains(contaminantPeptide), Is.EqualTo(writeContaminants),
                    "the peptide table has to agree with the protein table about contaminants");

                Assert.That(results.ProteinIntensities.Keys, Does.Contain(targetGroup),
                    "the contaminant switch must not touch the target half of the search");
                Assert.That(results.PeptideIntensities.Keys, Does.Contain(targetPeptide));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// The guard that reports an empty quantifiable set has to name the filter that emptied it. With
        /// contaminants excluded and every reporter-bearing match a contaminant, "no spectral matches
        /// carried reporter ion intensities" blames the data for what a setting one line above removed --
        /// and the user's fix is a checkbox, not another search.
        /// </summary>
        [Test]
        public static void EveryReporterIonMatchIsAContaminant_NamesTheFilterRatherThanTheData()
        {
            string folder = StageFolder("TmtGuardAllContaminant");
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var contaminant = new Protein("PEPTIDEK", "CONTAMINANTA", "ORGANISM", isContaminant: true);
                var peptide = FirstPeptideOf(contaminant);
                var psm = ReporterIonPsm(rawPath, peptide);
                var group = GroupOf(contaminant, new[] { peptide }, new[] { psm });

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { group },
                    writeContaminants: false);

                Assert.That(warnings, Has.Exactly(1).Contains("was a contaminant"));
                Assert.That(warnings, Has.None.Contains("No spectral matches carried reporter ion intensities"),
                    "the matches did carry them; the contaminant filter is what removed them");
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// The same guard when the only contaminant match could not be quantified even with contaminants written: it
        /// carries no reporter ions, its candidates differ in their modifications and not only in where they sit, or it
        /// carries no multiplex label. The contaminant filter did not empty the set, so the warning must not blame it.
        /// Each case stops the guard's quantifiability check at a different step.
        /// </summary>
        [TestCase("no reporter ions")]
        [TestCase("ambiguous in its modifications")]
        [TestCase("no multiplex label")]
        public static void TheOnlyContaminantMatchIsUnquantifiableAnyway_TheWarningDoesNotBlameTheFilter(string why)
        {
            string folder = StageFolder("TmtGuardContaminantAnyway" + why.Replace(" ", ""));
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var contaminant = new Protein("ACMDMEKGGGR", "CONTAMINANTA", "ORGANISM", isContaminant: true);
                var labelled = FirstPeptideOf(contaminant);
                SpectralMatch psm;
                IBioPolymerWithSetMods[] peptides;
                switch (why)
                {
                    case "no reporter ions":
                        psm = ReporterIonPsm(rawPath, labelled, withReporterIons: false);
                        peptides = new[] { labelled };
                        Assert.That(psm.IsobaricMassTagReporterIonIntensities, Is.Null);
                        break;
                    case "ambiguous in its modifications":
                        var oxidized = OxidizedAt(contaminant, 3);
                        psm = AmbiguousPsm(rawPath, labelled, oxidized);
                        peptides = new[] { labelled, oxidized };
                        Assert.That(psm.FullSequence, Is.Null, "two full sequences match the scan");
                        Assert.That(psm.BaseSequence, Is.EqualTo("ACMDMEK"), "so the filter keeps it");
                        Assert.That(LocalizationAmbiguousPeptide.SiteFreeIdentityOrNull(psm), Is.Null,
                            "the candidates differ in their modifications, not only in where they sit");
                        break;
                    default:
                        var unlabelled = contaminant
                            .Digest(new DigestionParams(), new List<Modification>(), new List<Modification>())
                            .First();
                        psm = ReporterIonPsm(rawPath, unlabelled);
                        peptides = new[] { unlabelled };
                        Assert.That(unlabelled.AllModsOneIsNterminus, Is.Empty);
                        break;
                }
                Assert.That(psm.IsContaminant, Is.True);

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { GroupOf(contaminant, peptides, new[] { psm }) },
                    writeContaminants: false);

                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
                Assert.That(warnings, Has.Exactly(1).Contains("Skipping multiplex quantification"));
                Assert.That(warnings, Has.None.Contains("was a contaminant"),
                    "writing contaminants would not have quantified this match either");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// mzLib's engine reports a refusal rather than throwing, and this analysis has to pass that on:
        /// a run that produced nothing must not be stored as results for the writers to read.
        /// </summary>
        /// <remarks>
        /// Every guard above this one fires first in a real search, so the refusal is provoked directly,
        /// with the input the parameters comment names -- no output directory -- over matches whose file
        /// paths are bare names, which is the one case the engine's own fallback refuses to guess from.
        /// The failed design copy asserted alongside it is that same missing folder seen once more, and
        /// it proves the analysis reached the engine rather than stopping at the copy.
        /// </remarks>
        [Test]
        public static void EngineRefusesTheInputs_WarnsAndStoresNoResults()
        {
            string folder = StageFolder("TmtGuardEngineRefuses");
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var protein = new Protein("PEPTIDEK", "PROTEINA", "ORGANISM");
                var peptide = FirstPeptideOf(protein);
                var psm = ReporterIonPsm("VA084TQ_6.mzML", peptide);   // a bare name, not a path
                var group = GroupOf(protein, new[] { peptide }, new[] { psm });

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, outputFolder: null,
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { group });

                Assert.That(warnings, Has.Exactly(1).Contains("Could not copy the TMT design file"));
                Assert.That(warnings, Has.Exactly(1).Contains("Multiplex quantification did not run"));
                Assert.That(warnings, Has.Exactly(1).Contains("OutputDirectory"),
                    "the engine's own summary is what tells a user which input it refused");
                Assert.That(parameters.MultiplexQuantificationResults, Is.Null,
                    "a refused run must not be stored, or the writers read a result that never happened");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// A match whose scan never had reporter ions extracted is left out rather than quantified as a
        /// row of nothing. Both matches here are targets below threshold, so MetaMorpheus's own PSM
        /// filter keeps both and the reporter ion test is the only thing that separates them.
        /// </summary>
        [Test]
        public static void MatchWithoutReporterIons_IsLeftOutOfQuantification()
        {
            string folder = StageFolder("TmtGuardMixedReporterIons");
            try
            {
                string rawPath = RawPathIn(folder);
                string output = StageOutput(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var protein = new Protein("PEPTIDEKPEPTIDER", "PROTEINA", "ORGANISM");
                var peptides = protein
                    .Digest(new DigestionParams(), Tmt11Labels, new List<Modification>())
                    .Cast<IBioPolymerWithSetMods>()
                    .ToList();
                var withReporters = peptides.First(p => p.BaseSequence == "PEPTIDEK");
                var withoutReporters = peptides.First(p => p.BaseSequence == "PEPTIDER");

                var quantifiable = ReporterIonPsm(rawPath, withReporters);
                var unquantifiable = ReporterIonPsm(rawPath, withoutReporters, withReporterIons: false, scanNumber: 2);
                Assert.That(unquantifiable.IsobaricMassTagReporterIonIntensities, Is.Null,
                    "the fixture only means anything if this match really carries no reporter ions");

                var group = GroupOf(protein, peptides, new[] { quantifiable, unquantifiable });

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, output,
                    allSpectralMatches: new List<SpectralMatch> { quantifiable, unquantifiable },
                    proteinGroups: new List<ProteinGroup> { group });

                Assert.That(parameters.MultiplexQuantificationResults, Is.Not.Null,
                    "one match carries reporter ions, so the run must still happen");
                Assert.That(parameters.MultiplexQuantificationResults.PeptideIntensities.Keys,
                    Is.EquivalentTo(new[] { withReporters }),
                    "only the match that carried reporter ions may reach the peptide table");

                var rawLines = File.ReadAllLines(Path.Combine(output, QuantificationWriter.RawFileName));
                int sequenceColumn = System.Array.IndexOf(rawLines[0].Split('\t'), "FullSequence");
                Assert.That(rawLines.Skip(1).Select(line => line.Split('\t')[sequenceColumn]),
                    Is.EqualTo(new[] { quantifiable.FullSequence }),
                    "and the per-PSM snapshot must show that same one match");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// A match whose peptide carries no label is left out, though its scan has reporter ion intensities: a peptide
        /// without the label releases no reporter ions, so the values are a co-isolated peptide's. On a real TMT search
        /// such peptides are protein N-termini acetylated before labelling, with no lysine (227 of PXD034564's 1% PSMs).
        /// Both matches here are targets below threshold with reporter ions, so the label is the only difference.
        /// The count is said in a warning and in results.txt, because the .psmtsv still shows the match's reporter
        /// columns.
        /// </summary>
        [Test]
        public static void MatchWithoutTheLabel_IsLeftOutOfQuantificationAndCounted()
        {
            string folder = StageFolder("TmtGuardUnlabelled");
            try
            {
                string rawPath = RawPathIn(folder);
                string output = StageOutput(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var protein = new Protein("PEPTIDEKPEPTIDER", "PROTEINA", "ORGANISM");
                var labelled = protein
                    .Digest(new DigestionParams(), Tmt11Labels, new List<Modification>())
                    .First(p => p.BaseSequence == "PEPTIDEK");
                var unlabelled = protein
                    .Digest(new DigestionParams(), new List<Modification>(), new List<Modification>())
                    .First(p => p.BaseSequence == "PEPTIDER");
                Assert.That(unlabelled.AllModsOneIsNterminus, Is.Empty,
                    "the fixture only means anything if this peptide really carries no label");

                var quantifiable = ReporterIonPsm(rawPath, labelled);
                var unquantifiable = ReporterIonPsm(rawPath, unlabelled, scanNumber: 2);
                Assert.That(unquantifiable.IsobaricMassTagReporterIonIntensities, Is.Not.Empty,
                    "and if its scan really carries reporter ion intensities");

                var group = GroupOf(protein, new IBioPolymerWithSetMods[] { labelled, unlabelled },
                    new[] { quantifiable, unquantifiable });

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, output,
                    allSpectralMatches: new List<SpectralMatch> { quantifiable, unquantifiable },
                    proteinGroups: new List<ProteinGroup> { group });

                Assert.That(parameters.MultiplexQuantificationResults, Is.Not.Null,
                    "one match carries the label, so the run must still happen");
                Assert.That(parameters.MultiplexQuantificationResults.PeptideIntensities.Keys,
                    Is.EquivalentTo(new[] { labelled }),
                    "only the labelled match may reach the peptide table");

                var rawLines = File.ReadAllLines(Path.Combine(output, QuantificationWriter.RawFileName));
                int sequenceColumn = System.Array.IndexOf(rawLines[0].Split('\t'), "FullSequence");
                Assert.That(rawLines.Skip(1).Select(line => line.Split('\t')[sequenceColumn]),
                    Is.EqualTo(new[] { quantifiable.FullSequence }),
                    "and the per-PSM snapshot must show that same one match");

                const string count = "1 spectral match(es) carried reporter ion intensities but no multiplex label";
                Assert.That(warnings, Has.One.Contains(count));
                Assert.That(parameters.SearchTaskResults.ToString(), Does.Contain(count),
                    "the count reaches results.txt too");
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// When every match with reporter ions lacks the label -- a TMT search run without the label as a fixed
        /// modification looks like this -- nothing is quantified, and the warning names the label rather than saying
        /// that no match carried reporter ions, which would be untrue.
        /// </summary>
        [Test]
        public static void NoMatchCarriesTheLabel_WarnsNamingTheLabelAndSkips()
        {
            string folder = StageFolder("TmtGuardNoLabel");
            try
            {
                string rawPath = RawPathIn(folder);
                WriteDesign(folder, ValidDesignRows(rawPath));

                var protein = new Protein("PEPTIDEKPEPTIDER", "PROTEINA", "ORGANISM");
                var peptide = protein
                    .Digest(new DigestionParams(), new List<Modification>(), new List<Modification>())
                    .First();
                var psm = ReporterIonPsm(rawPath, peptide);

                var (warnings, parameters) = RunMultiplexAnalysis(
                    new List<string> { rawPath }, StageOutput(folder),
                    allSpectralMatches: new List<SpectralMatch> { psm },
                    proteinGroups: new List<ProteinGroup> { GroupOf(protein, new[] { peptide }, new[] { psm }) });

                Assert.That(parameters.MultiplexQuantificationResults, Is.Null);
                Assert.That(warnings, Has.One.Contains("but none carried a multiplex label modification"));
                Assert.That(warnings, Has.None.Contains("No spectral matches carried reporter ion intensities"));
            }
            finally
            {
                Directory.Delete(folder, true);
            }
        }

        /// <summary>
        /// One PSM carrying TMT11 reporter ions whose sequence was found in two proteins. Both candidates
        /// are kept -- equal scores, reportAllAmbiguity -- and its BaseSequence is not ambiguous to
        /// MetaMorpheus's filter, so it passes includeAmbiguous: false and reaches the engine.
        /// </summary>
        private static SpectralMatch SharedPeptidePsm(string rawPath, IBioPolymerWithSetMods fromA, IBioPolymerWithSetMods fromB)
        {
            var scan = ReporterIonScan(rawPath);

            SpectralMatch psm = new PeptideSpectralMatch(fromA, 0, 10, 0, scan, new CommonParameters(), new List<MatchedFragmentIon>());
            psm.AddOrReplace(fromB, 10, 0, true, new List<MatchedFragmentIon>());
            psm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);
            psm.ResolveAllAmbiguities();
            return psm;
        }

        /// <summary>One PSM carrying TMT11 reporter ions whose scan every candidate matches with the same score.</summary>
        private static SpectralMatch AmbiguousPsm(string rawPath, params IBioPolymerWithSetMods[] candidates)
        {
            var scan = ReporterIonScan(rawPath);
            SpectralMatch psm = new PeptideSpectralMatch(candidates[0], 0, 10, 0, scan, new CommonParameters(), new List<MatchedFragmentIon>());
            foreach (var candidate in candidates.Skip(1))
            {
                psm.AddOrReplace(candidate, 10, 0, true, new List<MatchedFragmentIon>());
            }
            psm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);
            psm.ResolveAllAmbiguities();
            return psm;
        }

        /// <summary>
        /// Residues 1-7 of <paramref name="protein"/> (ending in K) with an oxidation (formula O) on residue
        /// <paramref name="residue"/> of the peptide, and TMT11 on its N-terminus and its lysine, as a TMT search fixes them:
        /// only a labelled match is quantified by its channels.
        /// </summary>
        private static IBioPolymerWithSetMods OxidizedAt(Protein protein, int residue)
        {
            ModificationMotif.TryGetMotif("M", out var motif);
            var oxidation = new Modification(_originalId: "Oxidation", _modificationType: "Test", _target: motif,
                _locationRestriction: "Anywhere.", _chemicalFormula: Chemistry.ChemicalFormula.ParseFormula("O"));
            var mods = new Dictionary<int, Modification>
            {
                { 1, Tmt11Labels.Single(m => m.IdWithMotif == "TMT11 on X") },
                { residue + 1, oxidation },
                { 8, Tmt11Labels.Single(m => m.IdWithMotif == "TMT11 on K") },
            };
            return new PeptideWithSetModifications(protein, new DigestionParams(), 1, 7, Omics.Digestion.CleavageSpecificity.Full, "", 0,
                mods, 0);
        }

        /// <summary>The first peptide <paramref name="protein"/> digests to under default settings.</summary>
        private static IBioPolymerWithSetMods FirstPeptideOf(Protein protein) =>
            protein.Digest(new DigestionParams(), Tmt11Labels, new List<Modification>()).First();

        /// <summary>
        /// A protein group over one protein, with every one of its peptides unique to it.
        /// </summary>
        private static ProteinGroup GroupOf(Protein protein, IEnumerable<IBioPolymerWithSetMods> peptides,
            IEnumerable<SpectralMatch> psms, double qValue = 0)
        {
            var peptideSet = new HashSet<IBioPolymerWithSetMods>(peptides);
            return new ProteinGroup(
                new HashSet<IBioPolymer> { protein },
                peptideSet,
                new HashSet<IBioPolymerWithSetMods>(peptideSet))
            {
                AllPsmsBelowOnePercentFDR = new HashSet<ISpectralMatch>(psms),
                QValue = qValue
            };
        }

        /// <summary>
        /// One unambiguous PSM on <paramref name="peptide"/>, target and below threshold, whose scan
        /// carries TMT11 reporter ions unless <paramref name="withReporterIons"/> says otherwise.
        /// </summary>
        private static SpectralMatch ReporterIonPsm(string rawPath, IBioPolymerWithSetMods peptide,
            bool withReporterIons = true, int scanNumber = 1)
        {
            var scan = ReporterIonScan(rawPath, scanNumber, withReporterIons);
            SpectralMatch psm = new PeptideSpectralMatch(peptide, 0, 10, 0, scan, new CommonParameters(), new List<MatchedFragmentIon>());
            psm.SetFdrValues(1, 0, 0.0, 1, 0, 0.0, 0, 0.0);
            psm.ResolveAllAmbiguities();
            return psm;
        }

        /// <summary>
        /// An MS2 scan whose spectrum is the TMT11 reporter ion region, with the intensities extracted
        /// onto it as a search would -- or left unextracted, which is what a match carrying no reporter
        /// ions looks like from here.
        /// </summary>
        /// <remarks>
        /// Extraction has to happen before the PSM is built: the spectral match copies the array off the
        /// scan in its constructor.
        /// </remarks>
        private static Ms2ScanWithSpecificMass ReporterIonScan(string rawPath, int scanNumber = 1, bool withReporterIons = true)
        {
            IsobaricMassTag.TryGetIsobaricMassTag("TMT11", GlobalVariables.AllModsKnown, out var tag);
            double[] reporterMzs = tag.ReporterIonMzs.ToArray();
            double[] reporterIntensities = Enumerable.Range(1, reporterMzs.Length).Select(i => 1000.0 * i).ToArray();

            var dataScan = new MsDataScan(
                new MzSpectrum(reporterMzs, reporterIntensities, false),
                oneBasedScanNumber: scanNumber, msnOrder: 2, isCentroid: true,
                polarity: Polarity.Positive, retentionTime: 10.0,
                scanWindowRange: null, scanFilter: "f",
                mzAnalyzer: MZAnalyzerType.Orbitrap, totalIonCurrent: reporterIntensities.Sum(),
                injectionTime: 1.0, noiseData: null, nativeId: $"scan={scanNumber}",
                selectedIonMz: 500.0, selectedIonChargeStateGuess: 2,
                selectedIonIntensity: 1, isolationMZ: 500.0, isolationWidth: 2,
                dissociationType: DissociationType.HCD, oneBasedPrecursorScanNumber: null,
                selectedIonMonoisotopicGuessMz: 500.0);

            var scan = new Ms2ScanWithSpecificMass(dataScan, 500.0, 2, rawPath, new CommonParameters());
            if (withReporterIons)
            {
                scan.SetIsobaricMassTagReporterIonIntensities(tag);
            }

            return scan;
        }

        #endregion

        #region The kit, resolved through mzLib's IsobaricMassTag

        /// <summary>
        /// A search asked for multiplex quantification with a modification that names no kit stops with an error
        /// naming it, before any spectrum is searched, rather than quantifying against a guessed kit.
        /// </summary>
        [Test]
        public static void ASearchWithAMultiplexModificationThatNamesNoKitStops()
        {
            string folder = StageFolder("MultiplexUnknownKit");
            try
            {
                var task = new SearchTask
                {
                    SearchParameters = new SearchParameters { DoMultiplexQuantification = true, MultiplexModId = "NotAKit" }
                };
                string spectra = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\PrunedDbSpectra.mzml");
                string database = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\DbForPrunedDb.fasta");

                Assert.That(() => task.RunTask(folder, new List<DbForTask> { new DbForTask(database, false) }, new List<string> { spectra }, "unknownKit"),
                    Throws.InstanceOf<MetaMorpheusException>().With.Message.EqualTo("Could not find isobaric mass tag with the name NotAKit"));
            }
            finally
            {
                if (Directory.Exists(folder)) Directory.Delete(folder, true);
            }
        }

        /// <summary>Writes the reporter-ion PSM table's header for a multiplex modification, with no PSMs.</summary>
        private static string ReporterIonHeader(string multiplexModId)
        {
            string folder = StageFolder("ReporterIonHeader");
            string path = Path.Combine(folder, "psms.psmtsv");
            var task = new PostSearchAnalysisTask { CommonParameters = new CommonParameters() };
            task.GetType().GetProperty("Parameters").SetValue(task, new PostSearchAnalysisParameters
            {
                SearchParameters = new SearchParameters { MultiplexModId = multiplexModId }
            });

            task.GetType().GetMethod("WritePsmPlusMultiplexIons", BindingFlags.NonPublic | BindingFlags.Instance)
                .Invoke(task, new object[] { new List<SpectralMatch>(), path, false });

            string header = File.ReadLines(path).First();
            Directory.Delete(folder, true);
            return header;
        }

        /// <summary>
        /// The header names one column per channel of the kit, in reporter m/z order. A modification that names no kit
        /// gets no reporter columns rather than another kit's: a search stops before this point, so this guards only
        /// a caller that skipped the search's check.
        /// </summary>
        [Test]
        public static void TheReporterIonHeaderNamesTheKitsChannelsAndNoOtherKits()
        {
            string psmHeader = SpectralMatch.GetTabSeparatedHeader().Trim();

            Assert.That(ReporterIonHeader("TMT6"), Is.EqualTo(psmHeader + "\t126\t127\t128\t129\t130\t131"));
            Assert.That(ReporterIonHeader("NotAKit"), Is.EqualTo(psmHeader + "\t"));
        }

        #endregion

        #region Numbering gaps

        /// <summary>
        /// Two files of one plex as fractions 1 and 3, and as fractions 1 and 2. The gapped design used to
        /// be refusable only in the GUI (the parser never checked); it is quantified, warned about in the
        /// log and in results.txt, and every quantification table is the same as for the contiguous
        /// numbering: isobaric quantification does not read the fraction number.
        /// </summary>
        [Test]
        public static void TmtFractionGap_IsQuantifiedAsNumberedAndWarned()
        {
            var gapped = RunTwoFractionTmtSearch("TmtFractionGapGapped", secondFraction: 3);
            var contiguous = RunTwoFractionTmtSearch("TmtFractionGapContiguous", secondFraction: 2);

            string expected = "Plex Plex1: fractions 1, 3, quantified as numbered; fraction 2 is not in the design.";
            Assert.That(gapped.Warnings, Has.Some.StartWith(expected));
            Assert.That(gapped.ResultsTxt, Does.Contain(expected), "the warning is recorded in results.txt too");
            Assert.That(contiguous.Warnings, Has.None.Contain("not in the design"));

            foreach (string table in new[] { QuantificationWriter.PeptideFileName, QuantificationWriter.ProteinGroupFileName })
            {
                Assert.That(gapped.Tables[table], Has.Length.GreaterThan(1), table + " must quantify something");
                Assert.That(gapped.Tables[table], Is.EqualTo(contiguous.Tables[table]), table);
            }
        }

        private static (List<string> Warnings, string ResultsTxt, Dictionary<string, string[]> Tables) RunTwoFractionTmtSearch(string rootName, int secondFraction)
        {
            string root = Path.Combine(TestContext.CurrentContext.TestDirectory, rootName);
            string dataFolder = Path.Combine(root, "data");
            string outputFolder = Path.Combine(root, "out");
            if (Directory.Exists(root)) Directory.Delete(root, true);
            Directory.CreateDirectory(dataFolder);

            var warnings = new List<string>();
            EventHandler<StringEventArgs> handler = (o, e) => warnings.Add(e.S);
            MetaMorpheusTask.WarnHandler += handler;
            try
            {
                string source = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\VA084TQ_6.mzML");
                var fractions = new[] { ("TmtFracA", 1), ("TmtFracB", secondFraction) };
                var stagedPaths = fractions.Select(f =>
                {
                    string staged = Path.Combine(dataFolder, f.Item1 + ".mzML");
                    File.Copy(source, staged);
                    return staged;
                }).ToList();

                // One plex, two fractions: the fractions repeat the plex's channel-to-sample map.
                var rows = fractions.SelectMany((f, file) => Tmt11Channels.Select((tag, i) =>
                    $"{stagedPaths[file]}\tPlex1\tSample{i + 1}\t{tag}\tCond{(i % 2 == 0 ? "A" : "B")}\t{i / 2 + 1}\t{f.Item2}\t1\tstudy sample"));
                File.WriteAllLines(
                    Path.Combine(dataFolder, GlobalVariables.TmtExperimentalDesignFileName),
                    new[] { TmtExperimentalDesign.Header }.Concat(rows));

                var searchTask = Toml.ReadFile<SearchTask>(
                    Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\TMT-Task1-SearchTaskconfig.toml"),
                    MetaMorpheusTask.tomlConfig);
                searchTask.SearchParameters.DoParsimony = true;

                new EverythingRunnerEngine(
                    new List<(string, MetaMorpheusTask)> { ("search", searchTask) },
                    stagedPaths,
                    new List<DbForTask> { new DbForTask(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TMT_test\mouseTmt.fasta"), false) },
                    outputFolder).Run();

                string searchOut = Path.Combine(outputFolder, "search");
                var tables = new[] { QuantificationWriter.PeptideFileName, QuantificationWriter.ProteinGroupFileName }
                    .ToDictionary(t => t, t => File.ReadAllLines(Path.Combine(searchOut, t)));
                return (warnings, File.ReadAllText(Path.Combine(searchOut, "results.txt")), tables);
            }
            finally
            {
                MetaMorpheusTask.WarnHandler -= handler;
                if (Directory.Exists(root)) Directory.Delete(root, true);
            }
        }

        #endregion
    }
}
