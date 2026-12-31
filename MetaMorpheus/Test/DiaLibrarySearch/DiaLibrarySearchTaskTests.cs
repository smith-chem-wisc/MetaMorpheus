#nullable enable
using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Net.Http;
using System.Text.RegularExpressions;
using System.Threading;
using System.Threading.Tasks;
using EngineLayer;
using EngineLayer.DatabaseLoading;
using EngineLayer.Util;
using MassSpectrometry;
using Nett;
using Newtonsoft.Json;
using Newtonsoft.Json.Linq;
using NUnit.Framework;
using Omics.Digestion;
using Omics.SpectralMatch.MslSpectralLibrary;
using PredictionClients.Koina.Client;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using Readers;
using Readers.SpectralLibrary;
using TaskLayer;
using Transcriptomics.Digestion;

namespace Test.DiaLibrarySearch;

/// <summary>
/// M7 slice 1 (design/M7.md): the DIA library search as a MetaMorpheus task. It reads and writes TOML like every task,
/// takes the library as a database (`-d library.msl`) with no FASTA, loads DIA scans with every peak, and reports the
/// headline count PXReprise reads from results.txt.
/// </summary>
[TestFixture]
[ExcludeFromCodeCoverage]
public class DiaLibrarySearchTaskTests
{
    private string _directory = "";

    [OneTimeSetUp]
    public void SetUp()
    {
        _directory = Path.Combine(TestContext.CurrentContext.TestDirectory, "DiaLibrarySearchTaskTests");
        Directory.CreateDirectory(_directory);
    }

    [OneTimeTearDown]
    public void TearDown()
    {
        Directory.Delete(_directory, true);
    }

    /// <summary>Writes a synthetic run as mzML and its library as .msl, as a user would hand them to the task.</summary>
    /// <param name="accessions">
    /// Gives each target the protein accession P00000, P00001, ... and its decoy DECOY_ and the same, as mzLib's library
    /// builder names a decoy protein.
    /// </param>
    /// <param name="edit">Changes the library's entries before it is written (the run's scans stay as built).</param>
    private (string Mzml, string Library, SyntheticDiaRun Run) WriteInputs(string name, double noisePeaksPerScan = 60,
        Func<Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry, double>? abundance = null, bool accessions = false,
        Action<List<Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry>>? edit = null)
    {
        var run = SyntheticDiaRun.Build(300, entry => !entry.IsDecoy && SyntheticDiaRun.Bucket(entry, 4) != 0, withMs1: true, noisePeaksPerScan: noisePeaksPerScan,
            abundance: abundance);
        if (accessions)
        {
            // Build adds each target, then its decoy
            for (int i = 0; i < run.Library.Count; i += 2)
            {
                run.Library[i].ProteinAccession = $"P{i / 2:D5}";
                run.Library[i + 1].ProteinAccession = $"DECOY_P{i / 2:D5}";
            }
        }
        edit?.Invoke(run.Library);
        string folder = Path.Combine(_directory, name);
        Directory.CreateDirectory(folder);
        string mzml = Path.Combine(folder, name + ".mzML");
        MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new GenericMsDataFile(AsWritten(run.Scans), new SourceFile("no nativeID format", "mzML format", null, null, null)), mzml, false);
        return (mzml, run.WriteLibrary(folder), run);
    }

    /// <summary>
    /// The scans as a converter writes a DIA run: each MS2 names the window centre as its selected ion and the cycle's MS1
    /// as its precursor scan (the mzML writer requires a selected ion).
    /// </summary>
    private static MsDataScan[] AsWritten(MsDataScan[] scans)
    {
        int? lastMs1 = null;
        return scans.Select(scan =>
        {
            if (scan.MsnOrder == 1)
            {
                lastMs1 = scan.OneBasedScanNumber;
                return scan;
            }
            return new MsDataScan(scan.MassSpectrum, scan.OneBasedScanNumber, scan.MsnOrder, scan.IsCentroid, scan.Polarity, scan.RetentionTime,
                scan.ScanWindowRange, scan.ScanFilter, scan.MzAnalyzer, scan.TotalIonCurrent, scan.InjectionTime, scan.NoiseData, scan.NativeId,
                selectedIonMz: scan.IsolationMz, isolationMZ: scan.IsolationMz, isolationWidth: scan.IsolationWidth,
                dissociationType: scan.DissociationType, oneBasedPrecursorScanNumber: lastMs1);
        }).ToArray();
    }

    /// <summary>The task's settings survive a TOML write and read, and the default task is a DIA library search.</summary>
    [Test]
    public void TheTaskRoundTripsThroughToml()
    {
        var task = new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters
        {
            FragmentTolerancePpm = 15, Ms1TolerancePpm = 4, ClassifierSeed = 3,
            LibraryPrecursorCharges = [2, 3, 4], LibraryNce = 30, LibraryDecoys = DiaLibraryDecoys.Reversed,
            DoParsimony = false, ProteinGroupsFromLibrary = true,
        })
        {
            CommonParameters = new CommonParameters(filterThreshold: 0.05,
                digestionParams: new Proteomics.ProteolyticDigestion.DigestionParams(minPeptideLength: 14, maxPeptideLength: 20)),
        };
        string path = Path.Combine(_directory, "DiaLibrarySearchTask.toml");
        Toml.WriteFile(task, path, MetaMorpheusTask.tomlConfig);

        var read = Toml.ReadFile<DiaLibrarySearchTask>(path, MetaMorpheusTask.tomlConfig);

        Assert.That(read.TaskType, Is.EqualTo(MyTask.DiaLibrarySearch));
        Assert.That(read.Parameters.FragmentTolerancePpm, Is.EqualTo(15));
        Assert.That(read.Parameters.Ms1TolerancePpm, Is.EqualTo(4));
        Assert.That(read.Parameters.ClassifierSeed, Is.EqualTo(3));
        Assert.That(read.Parameters.LibraryPrecursorCharges, Is.EqualTo(new[] { 2, 3, 4 }));
        Assert.That(read.Parameters.LibraryNce, Is.EqualTo(30));
        Assert.That(read.Parameters.LibraryDecoys, Is.EqualTo(DiaLibraryDecoys.Reversed));
        var defaults = new DiaLibrarySearchTaskParameters();
        Assert.That(defaults.LibraryPrecursorCharges, Is.EqualTo(new[] { 2, 3 }), "the benchmark libraries' charges");
        Assert.That(defaults.LibraryNce, Is.EqualTo(27));
        Assert.That(defaults.LibraryDecoys, Is.EqualTo(DiaLibraryDecoys.Permuted));
        Assert.That(File.ReadAllText(path), Does.Contain("LibraryPrecursorCharges = [2, 3, 4]"), "an int list in TOML, as LocalFdrCategories is a list");
        Assert.That(read.Parameters.DoParsimony, Is.False);
        Assert.That(new DiaLibrarySearchTaskParameters().DoParsimony, Is.True, "protein inference is on by default, as in the other searches");
        Assert.That(read.Parameters.ProteinGroupsFromLibrary, Is.True);
        Assert.That(new DiaLibrarySearchTaskParameters().ProteinGroupsFromLibrary, Is.False, "parsimony stays the default");
        Assert.That(read.CommonParameters.FilterThreshold, Is.EqualTo(0.05), "the search's one threshold");
        Assert.That((read.CommonParameters.DigestionParams.MinLength, read.CommonParameters.DigestionParams.MaxLength), Is.EqualTo((14, 20)),
            "the search's peptide lengths, which the library's precursors are kept to");
        Assert.That(new DiaLibrarySearchTask().CommonParameters.FilterThreshold, Is.EqualTo(0.01));
        Assert.That(typeof(DiaLibrarySearchTaskParameters).GetProperty("QValueThreshold"), Is.Null,
            "no second threshold: precursors, peptides, protein evidence and protein groups all use FilterThreshold");
        Assert.That(new DiaLibrarySearchTask().CommonParameters, Is.Not.Null);
    }

    /// <summary>
    /// The engine's parameters come from the task's, with everything a user cannot set left at the engine's (benchmarked)
    /// defaults.
    /// </summary>
    [Test]
    public void TheEngineParametersFollowTheTasks()
    {
        var engine = new DiaLibrarySearchTaskParameters { FragmentTolerancePpm = 15, Ms1TolerancePpm = 4, ClassifierSeed = 3 }.ToEngineParameters();
        var defaults = new EngineLayer.DiaLibrarySearch.DiaLibrarySearchParameters();

        Assert.That(engine.FragmentTolerancePpm, Is.EqualTo(15));
        Assert.That(engine.Ms1TolerancePpm, Is.EqualTo(4));
        Assert.That(engine.ClassifierSeed, Is.EqualTo(3));
        Assert.That(engine with { FragmentTolerancePpm = defaults.FragmentTolerancePpm, Ms1TolerancePpm = defaults.Ms1TolerancePpm, ClassifierSeed = 0 },
            Is.EqualTo(defaults));
        Assert.That(new DiaLibrarySearchTaskParameters().ToEngineParameters(), Is.EqualTo(defaults));
    }

    /// <summary>
    /// The search's peptide lengths (CommonParameters' DigestionParams; MinPeptideLength and MaxPeptideLength in TOML) apply
    /// to the library as the search task's digestion applies them to a protein database: a precursor whose base sequence is
    /// shorter or longer is not searched, and results.txt says how many were left out. Every synthetic peptide has 13
    /// residues; half the pairs, target and decoy alike, are made 16 and a quarter 22 before the library is written. The run
    /// is built first, so a renamed planted precursor still elutes.
    /// </summary>
    [Test]
    public void PrecursorsOutsideTheSearchsPeptideLengthsAreNotSearched()
    {
        // Lengthens a sequence before its last residue (a target's K, or the first residue of the target a decoy reverses)
        static string Lengthen(string sequence, int length) => sequence[..^1] + new string('A', length - sequence.Length) + sequence[^1..];
        var (mzml, library, run) = WriteInputs("lengths", edit: entries =>
        {
            // Build adds each target, then its decoy
            for (int i = 0; i < entries.Count; i += 2)
            {
                int length = (i / 2 % 4) switch { 0 or 2 => 16, 1 => 22, _ => 13 };
                foreach (var entry in new[] { entries[i], entries[i + 1] })
                    entry.FullSequence = entry.BaseSequence = Lengthen(entry.BaseSequence, length);
            }
        });
        string Search(string name, CommonParameters commonParameters)
        {
            string output = Path.Combine(_directory, "lengths", name);
            Directory.CreateDirectory(output);
            new DiaLibrarySearchTask { CommonParameters = commonParameters }.RunTask(output, [new DbForTask(library, false)], [mzml], "Task1");
            return output;
        }
        int[] ReportedLengths(string output)
        {
            var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
            table.LoadResults();
            return table.Results.Select(r => r.FullSequence.Length).Distinct().ToArray();
        }

        string everything = Search("defaults", new CommonParameters());
        string within = Search("14to20", new CommonParameters(digestionParams: new Proteomics.ProteolyticDigestion.DigestionParams(minPeptideLength: 14, maxPeptideLength: 20)));

        Assert.That(ReportedLengths(everything), Is.SupersetOf(new[] { 13, 16, 22 }), "by default every length here is searched");
        Assert.That(ReportedLengths(within), Is.EquivalentTo(new[] { 16 }));
        int outside = run.Library.Count(e => e.BaseSequence.Length is < 14 or > 20);
        Assert.That(outside, Is.EqualTo(run.Library.Count / 2));
        Assert.That(File.ReadAllText(Path.Combine(within, "results.txt")),
            Does.Contain($"Library precursors outside the search's peptide lengths (14 to 20 residues), not searched: {outside} of {run.Library.Count}"));
        Assert.That(File.ReadAllText(Path.Combine(everything, "results.txt")), Does.Not.Contain("peptide lengths"));
    }

    /// <summary>
    /// The precursors the search's peptide lengths keep, by library index, read from each entry's base sequence. An entry
    /// with no base sequence is searched, since its length is unknown. When the lengths leave nothing out there is no mask,
    /// so a library within them is searched exactly as before; with no maximum, results.txt names the minimum alone.
    /// </summary>
    [Test]
    public void ThePeptideLengthsKeepPrecursorsByTheirBaseSequence()
    {
        var run = SyntheticDiaRun.Build(3, _ => false);
        run.Library[0].BaseSequence = "PEPTIDEK";
        run.Library[1].BaseSequence = "PEPTIDEPEPTIDEPEPTIK";
        run.Library[2].BaseSequence = "";
        // Each limit is kept: 9 and 19 residues
        run.Library[3].BaseSequence = "PEPTIDEKK";
        run.Library[4].BaseSequence = "PEPTIDEPEPTIDEPEPTI";
        string folder = Path.Combine(_directory, "lengthmask");
        Directory.CreateDirectory(folder);
        using var library = DiaLibrarySearchTask.OpenLibrary(run.WriteLibrary(folder));

        var (searched, outside) = DiaLibrarySearchTask.SearchedByLength(library,
            new Proteomics.ProteolyticDigestion.DigestionParams(minPeptideLength: 9, maxPeptideLength: 19));
        Assert.That(searched, Is.EqualTo(new[] { false, false, true, true, true, true }));
        Assert.That(outside, Is.EqualTo(2));

        Assert.That(DiaLibrarySearchTask.SearchedByLength(library, new Proteomics.ProteolyticDigestion.DigestionParams()), Is.EqualTo(((bool[]?)null, 0)));
        Assert.That(DiaLibrarySearchTask.OutsideTheLengths(new Proteomics.ProteolyticDigestion.DigestionParams(minPeptideLength: 9), 2, 6),
            Is.EqualTo("Library precursors outside the search's peptide lengths (at least 9 residues), not searched: 2 of 6"));
    }

    /// <summary>
    /// No peak trimming or filtering on DIA input (user, 2026-09-30): the task keeps every MS1 and MS2 peak, although
    /// CommonParameters' default trims MS2 to the top 200 peaks per window, which would bite on this run.
    /// </summary>
    [Test]
    public void DiaScansAreLoadedWithEveryPeak()
    {
        var (mzml, _, _) = WriteInputs("untrimmed", noisePeaksPerScan: 3000);
        var all = MsDataFileReader.GetDataFile(mzml).LoadAllStaticData().GetAllScansList();

        var loaded = DiaLibrarySearchTask.LoadScans(mzml);

        Assert.That(loaded.Select(s => s.MassSpectrum.Size), Is.EqualTo(all.Select(s => s.MassSpectrum.Size)));
        var trimmed = new MyFileManager(true).LoadFile(mzml, new CommonParameters()).GetAllScansList();
        Assert.That(trimmed.Sum(s => s.MassSpectrum.Size), Is.LessThan(all.Sum(s => s.MassSpectrum.Size)), "the default filter would have trimmed");
    }

    /// <summary>
    /// The task searches a run against a library with no FASTA, end to end, and results.txt carries the headline PXReprise
    /// reads: the target precursors at q &lt;= 0.01, per run and in total. Most planted targets are found and few others.
    /// </summary>
    [Test]
    public void TheTaskSearchesARunAgainstALibraryEndToEnd()
    {
        var (count, results, run, matches) = RunTheTask("endtoend");

        Assert.That(count, Is.EqualTo(DiaLibrarySearchTask.CountPassingTargets(matches, 0.01)), "the headline is the engine's count");
        int planted = run.Library.Count(e => !e.IsDecoy && run.PlantedSequences.Contains(e.FullSequence));
        Assert.That(count, Is.InRange(planted * 8 / 10, planted * 11 / 10));
        Assert.That(results, Does.Contain("endtoend.mzML: " + count + " target precursors with q-value <= 0.01"));
    }

    /// <summary>
    /// Several runs (M7 slice 3, PLAN D4): each row carries its run's q-value and the global one (best score across the runs,
    /// then target-decoy competition); a row is reported when both pass; the headline counts distinct precursors, not rows.
    /// </summary>
    [Test]
    public void SeveralRunsShareAGlobalQValue()
    {
        string folder = Path.Combine(_directory, "tworuns");
        Directory.CreateDirectory(folder);
        string WriteRun(string name, Func<Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry, bool> plant, out SyntheticDiaRun run)
        {
            run = SyntheticDiaRun.Build(300, plant, withMs1: true, noisePeaksPerScan: 1500);
            string mzml = Path.Combine(folder, name + ".mzML");
            MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new GenericMsDataFile(AsWritten(run.Scans), new SourceFile("no nativeID format", "mzML format", null, null, null)), mzml, false);
            return mzml;
        }
        string a = WriteRun("runA", e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, out var runA);
        string b = WriteRun("runB", e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 3) != 0, out _);
        string library = runA.WriteLibrary(folder);
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);

        new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [a, b], "Task1");

        // The same per-run searches by hand, and the global q-values over them
        using var msl = Readers.SpectralLibrary.MslLibrary.Load(library);
        var parameters = new DiaLibrarySearchTaskParameters().ToEngineParameters();
        var byRun = new[] { a, b }.Select(path =>
        {
            var scans = DiaLibrarySearchTask.LoadScans(path);
            var calibration = EngineLayer.DiaLibrarySearch.DiaIrtSelfCalibration.Calibrate(scans, msl, parameters, new CommonParameters());
            return ((EngineLayer.DiaLibrarySearch.DiaLibrarySearchResults)new EngineLayer.DiaLibrarySearch.DiaLibrarySearchEngine(scans, msl,
                calibration.Model, calibration.ApplyTo(parameters), new CommonParameters(), [], []).Run()).Matches;
        }).ToArray();
        var global = EngineLayer.DiaLibrarySearch.DiaPrecursorFdr.GlobalQValues(byRun);

        var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        table.LoadResults();
        Assert.That(table.Results.Select(r => r.FileName).Distinct(), Is.EquivalentTo(new[] { "runA.mzML", "runB.mzML" }));
        var expected = new[] { ("runA.mzML", byRun[0]), ("runB.mzML", byRun[1]) }
            .SelectMany(r => r.Item2.Where(m => !m.IsDecoy && m.QValue <= 0.01 && global[(m.FullSequence, m.Charge)] <= 0.01)
                .Select(m => (File: r.Item1, m.FullSequence, m.Charge, Run: m.QValue, Global: global[(m.FullSequence, m.Charge)])))
            .ToList();
        Assert.That(table.Results.Select(r => (File: r.FileName, r.FullSequence, Charge: r.PrecursorCharge, Run: r.QValuePrecursorRun, Global: r.QValuePrecursorGlobal)),
            Is.EquivalentTo(expected));
        Assert.That(table.Results.Any(r => r.QValuePrecursorGlobal != r.QValuePrecursorRun), "the global level is not the run's");

        string results = File.ReadAllText(Path.Combine(output, "results.txt"));
        int distinct = expected.Select(e => (e.FullSequence, e.Charge)).Distinct().Count();
        Assert.That(distinct, Is.LessThan(expected.Count), "some precursors are reported in both runs");
        Assert.That(results, Does.Contain("All target precursors with q-value <= 0.01: " + distinct));
        Assert.That(results, Does.Contain("runA.mzML: " + expected.Count(e => e.File == "runA.mzML") + " target precursors"));
    }

    /// <summary>
    /// DiaIrtCalibration.tsv (D12): each run's calibration anchors, so a bad fit can be seen. One row per anchor: the run,
    /// its apex in minutes, its library iRT, the calibrated iRT at that apex and the residual; as many rows as anchors.
    /// </summary>
    [Test]
    public void TheTaskWritesEachRunsCalibration()
    {
        var (mzml, library, _) = WriteInputs("calibration");
        string output = Path.Combine(_directory, "calibration", "output", "Task1");
        Directory.CreateDirectory(output);
        new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [mzml], "Task1");

        var lines = File.ReadAllLines(Path.Combine(output, "DiaIrtCalibration.tsv"));
        Assert.That(lines[0].Split('\t'), Is.EqualTo(new[] { "File Name", "AnchorRtMin", "LibraryIrt", "CalibratedIrt", "ResidualIrt" }));

        using var msl = Readers.SpectralLibrary.MslLibrary.Load(library);
        var calibration = EngineLayer.DiaLibrarySearch.DiaIrtSelfCalibration.Calibrate(DiaLibrarySearchTask.LoadScans(mzml), msl,
            new DiaLibrarySearchTaskParameters().ToEngineParameters(), new CommonParameters());
        Assert.That(lines.Length - 1, Is.EqualTo(calibration.Anchors.Count).And.GreaterThan(0));
        for (int i = 0; i < calibration.Anchors.Count; i++)
        {
            var cells = lines[i + 1].Split('\t');
            var (rt, irt) = calibration.Anchors[i];
            double calibrated = calibration.Model.ToIrt(rt).Value;
            Assert.That(cells[0], Is.EqualTo("calibration.mzML"));
            Assert.That(double.Parse(cells[1], System.Globalization.CultureInfo.InvariantCulture), Is.EqualTo(rt.Value));
            Assert.That(double.Parse(cells[2], System.Globalization.CultureInfo.InvariantCulture), Is.EqualTo(irt.Value));
            Assert.That(double.Parse(cells[3], System.Globalization.CultureInfo.InvariantCulture), Is.EqualTo(calibrated));
            Assert.That(double.Parse(cells[4], System.Globalization.CultureInfo.InvariantCulture), Is.EqualTo(irt.Value - calibrated).Within(1e-9));
        }
    }

    /// <summary>
    /// DiaCalibrationSummary.tsv: what each run's calibration settled on, one row per run, so a record of the search can say
    /// which window and tolerances it searched with (PXReprise DIA-Q6). The anchors and rounds; the residual SD in iRT and
    /// the iRT half-window it sets; the MS1 offset applied (its median over the retention time) and its residual spread; and
    /// the MS1 and fragment tolerances the search used.
    /// </summary>
    [Test]
    public void TheTaskWritesEachRunsCalibrationSummary()
    {
        var (mzml, library, _) = WriteInputs("summary");
        string output = Path.Combine(_directory, "summary", "output", "Task1");
        Directory.CreateDirectory(output);
        new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [mzml], "Task1");

        var lines = File.ReadAllLines(Path.Combine(output, "DiaCalibrationSummary.tsv"));
        Assert.That(lines[0].Split('\t'), Is.EqualTo(new[] { "File Name", "Anchors", "Rounds", "ResidualSdIrt", "IrtHalfWindow",
            "Ms1OffsetPpm", "Ms1SpreadPpm", "Ms1TolerancePpm", "FragmentTolerancePpm" }));
        Assert.That(lines, Has.Length.EqualTo(2), "one row per run");

        using var msl = Readers.SpectralLibrary.MslLibrary.Load(library);
        var parameters = new DiaLibrarySearchTaskParameters().ToEngineParameters();
        var calibration = EngineLayer.DiaLibrarySearch.DiaIrtSelfCalibration.Calibrate(DiaLibrarySearchTask.LoadScans(mzml), msl, parameters, new CommonParameters());
        Assert.That(calibration.Ms1Offset, Is.Not.Null, "the synthetic run calibrates over several rounds, so it has an MS1 offset to report");
        var cells = lines[1].Split('\t');
        double Cell(int i) => double.Parse(cells[i], System.Globalization.CultureInfo.InvariantCulture);
        Assert.That(cells[0], Is.EqualTo("summary.mzML"));
        Assert.That(int.Parse(cells[1]), Is.EqualTo(calibration.AnchorCount).And.GreaterThan(0));
        Assert.That(int.Parse(cells[2]), Is.EqualTo(calibration.Rounds));
        Assert.That(Cell(3), Is.EqualTo(calibration.Model.ResidualSd));
        Assert.That(Cell(4), Is.EqualTo(calibration.IrtHalfWindow));
        Assert.That(Cell(5), Is.EqualTo(calibration.Ms1Offset!.MedianOffsetPpm));
        Assert.That(Cell(6), Is.EqualTo(calibration.Ms1Offset!.ResidualSpreadPpm));
        Assert.That(Cell(7), Is.EqualTo(calibration.ApplyTo(parameters).EffectiveMs1TolerancePpm));
        Assert.That(Cell(8), Is.EqualTo(parameters.FragmentTolerancePpm));
    }

    /// <summary>
    /// A summary cell with nothing to report is left empty rather than written as NaN: no MS1 offset (a single-round
    /// calibration), or one with no measured spread.
    /// </summary>
    [Test]
    public void ACalibrationSummaryLeavesWhatWasNotMeasuredEmpty()
    {
        var model = Chromatography.RetentionTimeCalibration.IrtCalibration.Line((new MzLibUtil.RtMinutes(1), new MzLibUtil.Irt(0)), (new MzLibUtil.RtMinutes(10), new MzLibUtil.Irt(100)));
        var single = new EngineLayer.DiaLibrarySearch.DiaIrtCalibration(model, 12.5, 600);
        var header = DiaLibrarySearchTask.CalibrationSummaryHeader.Split('\t');
        int offset = Array.IndexOf(header, "Ms1OffsetPpm"), spread = Array.IndexOf(header, "Ms1SpreadPpm");
        var row = DiaLibrarySearchTask.CalibrationSummaryRow("a.mzML", single, new DiaLibrarySearchTaskParameters().ToEngineParameters()).Split('\t');
        Assert.That(row, Has.Length.EqualTo(header.Length));
        Assert.That(row[offset], Is.Empty, "no MS1 offset");
        Assert.That(row[spread], Is.Empty, "no MS1 offset, so no spread");

        var constant = single with { Ms1Offset = EngineLayer.DiaLibrarySearch.Ms1OffsetModel.Constant(1.5) };
        row = DiaLibrarySearchTask.CalibrationSummaryRow("a.mzML", constant, new DiaLibrarySearchTaskParameters().ToEngineParameters()).Split('\t');
        Assert.That(double.Parse(row[offset], System.Globalization.CultureInfo.InvariantCulture), Is.EqualTo(1.5), "a constant offset");
        Assert.That(row[spread], Is.Empty, "a constant offset has no measured spread");
    }

    /// <summary>
    /// AllDiaPrecursors.tsv (M7 slice 2) is written through mzLib's DiaPrecursorFile, in the schema agreed with dataRepo: one
    /// row per target precursor at the threshold, so its rows are the headline; the run key verbatim; each row's apex scan,
    /// retention in minutes and iRT, and quantity; and, with no contaminant database, "contaminants: not assessed". Beside it,
    /// QuantificationMethods.md says how its quantities were made, and counts its rows.
    /// </summary>
    [Test]
    public void TheTaskWritesThePrecursorTable()
    {
        var (count, _, run, matches) = RunTheTask("table");
        string path = Path.Combine(_directory, "table", "output", "Task1", "AllDiaPrecursors.tsv");

        var table = new DiaPrecursorFile(path);
        table.LoadResults();

        Assert.That(table.ContaminantsAssessed, Is.False);
        Assert.That(table.Results.Count, Is.EqualTo(count));
        var bySequence = matches.Where(m => !m.IsDecoy).ToDictionary(m => (m.FullSequence, m.Charge));
        foreach (var row in table.Results)
        {
            var match = bySequence[(row.FullSequence, row.PrecursorCharge)];
            Assert.That(row.FileName, Is.EqualTo("table.mzML"));
            Assert.That(row.Label, Is.EqualTo("T"));
            Assert.That(row.QValuePrecursorRun, Is.EqualTo(match.QValue).And.LessThanOrEqualTo(0.01));
            Assert.That(row.QValuePrecursorGlobal, Is.EqualTo(row.QValuePrecursorRun), "one run: global is the run's");
            Assert.That(row.ApexScanNumber, Is.EqualTo(match.ApexScanNumber).And.GreaterThan(0));
            Assert.That(row.ApexRtMin, Is.EqualTo(match.ApexRt.Value));
            Assert.That(row.ApexIrt, Is.EqualTo(match.ApexIrt.Value));
            Assert.That(row.LibraryIrt, Is.EqualTo(match.LibraryIrt.Value));
            Assert.That(row.PrecursorMz, Is.EqualTo(match.PrecursorMz));
            Assert.That(row.Score, Is.EqualTo(match.Score));
            // One run, every scored fragment: the quantity is the unselected sum, as float areas, wherever it is a value
            Assert.That(row.QuantityState, Is.Not.Null);
            Assert.That(row.PrecursorQuantity is null, Is.EqualTo(row.QuantityState != PrecursorQuantityKind.Value));
            if (row.QuantityState == PrecursorQuantityKind.Value)
                Assert.That(row.PrecursorQuantity, Is.EqualTo(match.Quantity).Within(1e-5).Percent);
            Assert.That(row.QuantityFloor, Is.EqualTo(EngineLayer.DiaLibrarySearch.DiaLibrarySearchEngine.QuantityFloor));
            Assert.That(row.Ms1QuantityState, Is.Not.Null);
            Assert.That(row.Ms1Quantity is null, Is.EqualTo(row.Ms1QuantityState != PrecursorQuantityKind.Value));
            var entry = run.Library.Single(e => e.FullSequence == row.FullSequence && e.ChargeState == row.PrecursorCharge);
            Assert.That(row.BaseSequence, Is.EqualTo(entry.BaseSequence));
            Assert.That(row.ProteinAccession, Is.EqualTo(entry.ProteinAccession ?? ""), "no accession is an empty cell");
        }
        Assert.That(table.Results.Count(r => r.QuantityState == PrecursorQuantityKind.Value), Is.GreaterThan(0.9 * count), "planted precursors are measured");
        Assert.That(table.Results.Count(r => r.Ms1QuantityState == PrecursorQuantityKind.Value), Is.GreaterThan(0.9 * count), "and their M0 elutes");

        string methods = File.ReadAllText(Path.Combine(Path.GetDirectoryName(path)!, QuantificationMethods.FileName));
        Assert.That(methods, Does.Contain($"**What was quantified.** {count.ToString("N0", CultureInfo.InvariantCulture)} target precursor rows at a q-value of at most 0.01"));
        Assert.That(methods, Does.Contain("the one spectra file is its own sample.").And.Contain(".msl`, given to the search."));
        Assert.That(methods, Does.Contain($"`Quantity State` holds {table.Results.Count(r => r.QuantityState == PrecursorQuantityKind.Value).ToString("N0", CultureInfo.InvariantCulture)} `Value`"));
    }

    /// <summary>
    /// AllDiaCoElutingModifiedForms.tsv (the MS1 rule): deamidated copies of planted targets, with their fragments and
    /// retention but a precursor mass the run's MS1 does not hold, match the targets' own peaks. Each one reported is flagged
    /// against the target it copies, nothing else is flagged, and results.txt counts them. The rule only reports: the
    /// copies stay in the precursor table.
    /// </summary>
    [Test]
    public void TheTaskFlagsModifiedFormsThatAreTheirUnmodifiedFormsSignal()
    {
        const string deamidation = "[Common Artifact:Deamidation on N]";
        var (mzml, library, _) = WriteInputs("coeluting", edit: entries =>
        {
            foreach (var target in entries.Where(e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0).Take(8).ToList())
            {
                var copy = new Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry
                {
                    FullSequence = target.FullSequence[..1] + deamidation + target.FullSequence[1..],
                    BaseSequence = target.BaseSequence,
                    PrecursorMz = target.PrecursorMz + 0.984016 / target.ChargeState,
                    ChargeState = target.ChargeState,
                    RetentionTime = target.RetentionTime,
                };
                foreach (var f in target.MatchedFragmentIons)
                    copy.MatchedFragmentIons.Add(new Omics.SpectralMatch.MslSpectralLibrary.MslFragmentIon
                    {
                        Mz = f.Mz, Intensity = f.Intensity, ProductType = f.ProductType, FragmentNumber = f.FragmentNumber,
                        ResiduePosition = f.ResiduePosition, Charge = f.Charge,
                    });
                entries.Add(copy);
            }
        });
        string output = Path.Combine(_directory, "coeluting", "output", "Task1");
        Directory.CreateDirectory(output);
        new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [mzml], "Task1");

        var precursors = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        precursors.LoadResults();
        var reportedCopies = precursors.Results.Where(r => r.FullSequence.Contains(deamidation)).ToList();
        Assert.That(reportedCopies, Is.Not.Empty, "the copies match their targets' peaks and are reported");

        var lines = File.ReadAllLines(Path.Combine(output, "AllDiaCoElutingModifiedForms.tsv"));
        Assert.That(lines[0], Is.EqualTo(EngineLayer.DiaLibrarySearch.DiaCoElutingModifiedForms.Header));
        var flagged = lines.Skip(1).Select(l => l.Split('\t')).ToList();
        Assert.That(flagged.Select(c => (c[1], int.Parse(c[2]))),
            Is.EquivalentTo(reportedCopies.Select(r => (r.FullSequence, r.PrecursorCharge))), "every reported copy, and nothing else");
        foreach (var cells in flagged)
        {
            Assert.That(cells[0], Is.EqualTo("coeluting.mzML"));
            Assert.That(cells[3], Is.EqualTo(cells[1].Replace(deamidation, "")), "its partner is the target it copies");
            Assert.That(double.Parse(cells[5], System.Globalization.CultureInfo.InvariantCulture), Is.LessThanOrEqualTo(0.1));
        }
        string results = File.ReadAllText(Path.Combine(output, "results.txt"));
        Assert.That(results, Does.Contain($"(AllDiaCoElutingModifiedForms.tsv): {flagged.Count} of {precursors.Results.Count} precursor rows"));
    }

    /// <summary>
    /// AllDiaPeptides.tsv (PLAN D4, "peptide, global"; mzLib's DiaPeptideFile): the target peptides at the threshold from a
    /// fresh competition among peptides, each with its best precursor's run and charge, and their count in results.txt.
    /// With no protein database there is no protein-group table and no protein line.
    /// </summary>
    [Test]
    public void TheTaskWritesThePeptideTable()
    {
        var (_, results, run, matches) = RunTheTask("peptides");
        string output = Path.Combine(_directory, "peptides", "output", "Task1");

        var table = new DiaPeptideFile(Path.Combine(output, "AllDiaPeptides.tsv"));
        table.LoadResults();

        var expected = EngineLayer.DiaLibrarySearch.DiaPeptideFdr.Assign(matches).Where(p => !p.IsDecoy && p.QValue <= 0.01).ToList();
        Assert.That(expected, Is.Not.Empty);
        Assert.That(table.ContaminantsAssessed, Is.False);
        Assert.That(table.Results.Select(r => (r.FullSequence, r.Score, r.QValuePeptideGlobal)),
            Is.EquivalentTo(expected.Select(p => (p.FullSequence, p.Score, p.QValue))));
        var precursors = matches.ToDictionary(m => m.PrecursorIndex);
        foreach (var row in table.Results)
        {
            var best = precursors[expected.Single(p => p.FullSequence == row.FullSequence).BestPrecursorIndex];
            Assert.That(row.FileName, Is.EqualTo("peptides.mzML"));
            Assert.That(row.PrecursorCharge, Is.EqualTo(best.Charge));
            Assert.That(row.Label, Is.EqualTo("T"));
            Assert.That(row.BaseSequence, Is.EqualTo(run.Library.First(e => e.FullSequence == row.FullSequence).BaseSequence));
        }
        Assert.That(results, Does.Contain("All target peptides with q-value <= 0.01: " + expected.Count));
        Assert.That(results, Does.Not.Contain("protein groups"));
        Assert.That(File.Exists(Path.Combine(output, "AllDiaProteinGroups.tsv")), Is.False);
    }

    /// <summary>
    /// Given a protein database beside the library, the task writes AllDiaProteinGroups.tsv in MetaMorpheus's protein-group
    /// format (read back by mzLib's protein-group reader): the target groups at the threshold that MetaMorpheus's parsimony
    /// and picked protein FDR infer from the peptides, decoys placed on the decoy proteins the library names. Precursors,
    /// peptides and groups whose proteins are all in the contaminant database are labelled C, and the tables say
    /// contaminants were assessed. With WriteDecoys off, the tables list targets only.
    /// </summary>
    [Test]
    public void GivenAProteinDatabaseTheTaskWritesProteinGroups()
    {
        // Enough noise that decoys find peaks and are scored, as in a real run
        var (mzml, library, run) = WriteInputs("proteins", noisePeaksPerScan: 1500, accessions: true);
        string folder = Path.GetDirectoryName(mzml)!;
        var targets = run.Library.Where(e => !e.IsDecoy).ToList();
        bool IsContaminant(Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry e) => SyntheticDiaRun.Bucket(e, 5) == 0;
        string fasta = WriteFasta(Path.Combine(folder, "proteins.fasta"), targets.Where(e => !IsContaminant(e)));
        string contaminants = WriteFasta(Path.Combine(folder, "contaminants.fasta"), targets.Where(IsContaminant));
        var contaminantAccessions = targets.Where(IsContaminant).Select(e => e.ProteinAccession).ToHashSet();
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var commonParameters = new CommonParameters(listOfModsFixed: new List<(string, string)>());

        new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { WriteDecoys = false }) { CommonParameters = commonParameters }.RunTask(output,
            [new DbForTask(library, false), new DbForTask(fasta, false), new DbForTask(contaminants, true)], [mzml], "Task1");

        // The same inference by hand, on the hand-run engine's peptides
        var scans = DiaLibrarySearchTask.LoadScans(mzml);
        using var msl = Readers.SpectralLibrary.MslLibrary.Load(library);
        var parameters = new DiaLibrarySearchTaskParameters().ToEngineParameters();
        var calibration = EngineLayer.DiaLibrarySearch.DiaIrtSelfCalibration.Calibrate(scans, msl, parameters, commonParameters);
        var matches = ((EngineLayer.DiaLibrarySearch.DiaLibrarySearchResults)new EngineLayer.DiaLibrarySearch.DiaLibrarySearchEngine(scans, msl,
            calibration.Model, calibration.ApplyTo(parameters), commonParameters, [], []).Run()).Matches;
        var peptides = EngineLayer.DiaLibrarySearch.DiaPeptideFdr.Assign(matches);
        var proteins = UsefulProteomicsDatabases.ProteinDbLoader.LoadProteinFasta(fasta, true, UsefulProteomicsDatabases.DecoyType.None, false, out _)
            .Concat(UsefulProteomicsDatabases.ProteinDbLoader.LoadProteinFasta(contaminants, true, UsefulProteomicsDatabases.DecoyType.None, true, out _)).ToList();
        var variable = GlobalVariables.AllModsKnown.Where(m => commonParameters.ListOfModsVariable.Contains((m.ModificationType, m.IdWithMotif))).ToList();
        var decoyAccessions = run.Library.Where(e => e.IsDecoy).ToDictionary(e => e.FullSequence, e => (IReadOnlyList<string>)[e.ProteinAccession]);
        var inference = EngineLayer.DiaLibrarySearch.DiaProteinInference.Infer(peptides, proteins, commonParameters, mzml, [], variable,
            decoyAccessionsOf: s => decoyAccessions.GetValueOrDefault(s));
        var expected = inference.ProteinGroups.Where(g => !g.IsDecoy && g.QValue <= 0.01).ToList();
        Assert.That(expected.Count, Is.GreaterThan(10));
        Assert.That(inference.SpectralMatches.Count(m => m.IsDecoy), Is.GreaterThan(0),
            $"decoys were placed: {peptides.Count(p => p.IsDecoy)} decoy peptides, {inference.UnmappedPeptides} unmapped, {inference.SpectralMatches.Count} matches, " +
            $"{peptides.Where(p => p.IsDecoy).Count(p => decoyAccessions.ContainsKey(p.FullSequence))} decoys with accessions");

        string groupsPath = Path.Combine(output, "AllDiaProteinGroups.tsv");
        var groups = FileReader.ReadFile<ProteinGroupFromTsvFile>(groupsPath).Results;
        Assert.That(groups.Select(g => (g.ProteinGroupName, g.QValue, g.DecoyContaminantTarget)),
            Is.EquivalentTo(expected.Select(g => (g.ProteinGroupName, g.QValue, g.IsContaminant ? "C" : "T"))));
        Assert.That(groups.Where(g => g.DecoyContaminantTarget == "C").Select(g => g.ProteinGroupName), Is.Not.Empty.And.All.Matches<string>(contaminantAccessions.Contains));
        string results = File.ReadAllText(Path.Combine(output, "results.txt"));
        Assert.That(results, Does.Contain("All target protein groups with q-value <= 0.01: " + groups.Count));

        var precursorTable = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        precursorTable.LoadResults();
        var peptideTable = new DiaPeptideFile(Path.Combine(output, "AllDiaPeptides.tsv"));
        peptideTable.LoadResults();
        Assert.That(precursorTable.ContaminantsAssessed && peptideTable.ContaminantsAssessed);
        foreach (var (accession, label) in precursorTable.Results.Select(r => (r.ProteinAccession, r.Label)).Concat(peptideTable.Results.Select(r => (r.ProteinAccession, r.Label))))
            Assert.That(label, Is.EqualTo(contaminantAccessions.Contains(accession) ? "C" : "T"), accession);
        Assert.That(peptideTable.Results.Count(r => r.Label == "C"), Is.GreaterThan(0));
    }

    /// <summary>
    /// Given a protein database, the precursors and peptides are also written in the search task's own format, which mzLib's
    /// psmtsv reader reads without a warning. The rows are the DIA tables' rows, with the same scores and q-values, and they
    /// fill what those lack: the protein's name, gene, organism and the peptide's place in it, and the fragments seen at the
    /// apex scan, whose mass errors are within the search's tolerance. The fragments also fill the protein groups' fragment
    /// sequence coverage. With no database there are no proteins to list, so neither table is written.
    /// </summary>
    [Test]
    public void GivenAProteinDatabaseTheTaskAlsoWritesTheSearchTasksTables()
    {
        // Enough noise that decoys find peaks and are scored, as in a real run
        var (mzml, library, run) = WriteInputs("searchtables", noisePeaksPerScan: 1500, accessions: true);
        string folder = Path.GetDirectoryName(mzml)!;
        string fasta = WriteFasta(Path.Combine(folder, "proteins.fasta"), run.Library.Where(e => !e.IsDecoy));
        string Search(string name, params string[] databases)
        {
            string output = Directory.CreateDirectory(Path.Combine(folder, name, "Task1")).FullName;
            new DiaLibrarySearchTask().RunTask(output, databases.Select(d => new DbForTask(d, false)).ToList(), [mzml], "Task1");
            return output;
        }

        string output = Search("output", library, fasta);

        var (precursors, precursorTable) = SearchTablesHoldTheDiaTablesRows(output);
        Assert.That(precursors.Select(r => r.Score), Is.Ordered.Descending);

        // The synthetic library's m/z are not its sequences' masses, so the precursor seen is held to the library's m/z
        var libraryMz = precursorTable.Results.ToDictionary(r => (r.FullSequence, r.PrecursorCharge, r.Label), r => r.PrecursorMz);
        foreach (var row in precursors.Where(r => r.DecoyContamTarget == "T"))
        {
            Assert.That(row.Name, Is.EqualTo("Synthetic protein"));
            Assert.That(row.OrganismName, Is.EqualTo("Synthetic"));
            Assert.That(row.GeneName, Does.Contain("G" + row.Accession));
            Assert.That(row.StartAndEndResiduesInParentSequence, Is.EqualTo($"[1 to {row.BaseSeq.Length}]"));
            Assert.That(row.MatchedIons, Is.Not.Empty);
            Assert.That(row.PrecursorMz, Is.EqualTo(libraryMz[(row.FullSequence, row.PrecursorCharge, "T")]).Within(0.01), "within the MS1 tolerance");
        }
        var cells = File.ReadLines(Path.Combine(output, "AllDiaPrecursors.psmtsv")).Select(line => line.Split('\t')).ToList();
        Assert.That(cells[0], Is.SupersetOf(EngineLayer.SpectralMatch.GetTabSeparatedHeader().Split('\t')), "the search task's columns");
        int ppm = Array.IndexOf(cells[0], SpectrumMatchFromTsvHeader.MatchedIonMassDiffPpm);
        var ionErrors = cells.Skip(1).SelectMany(row => Regex.Matches(row[ppm], @":(-?[\d.]+)").Select(m => double.Parse(m.Groups[1].Value, CultureInfo.InvariantCulture))).ToList();
        Assert.That(ionErrors, Is.Not.Empty.And.All.InRange(-20.1, 20.1), "each ion's error is from its own mass");

        var groups = File.ReadLines(Path.Combine(output, "AllDiaProteinGroups.tsv")).Select(line => line.Split('\t')).ToList();
        int coverage = Array.IndexOf(groups[0], "Fragment Sequence Coverage");
        Assert.That(groups.Skip(1).Count(row => row[coverage].Any(char.IsUpper)), Is.GreaterThan(groups.Count / 2));

        Assert.That(Directory.GetFiles(Search("libraryOnly", library), "*.psmtsv"), Is.Empty);
    }

    /// <summary>The tables in the search task's format are read by mzLib without a warning, and hold the DIA tables' rows, run by run.</summary>
    private static (List<PsmFromTsv> Precursors, DiaPrecursorFile Table) SearchTablesHoldTheDiaTablesRows(string output)
    {
        var precursors = SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(output, "AllDiaPrecursors.psmtsv"), out var warnings);
        Assert.That(warnings, Is.Empty);
        var precursorTable = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        precursorTable.LoadResults();
        Assert.That(precursorTable.Results.Count, Is.GreaterThan(50));
        Assert.That(precursors.Select(r => (r.FileNameWithoutExtension, r.FullSequence, r.PrecursorCharge, r.DecoyContamTarget, r.Ms2ScanNumber, r.QValue, r.Score)),
            Is.EquivalentTo(precursorTable.Results.Select(r => (Path.GetFileNameWithoutExtension(r.FileName), r.FullSequence, r.PrecursorCharge, r.Label, r.ApexScanNumber,
                Math.Round(r.QValuePrecursorGlobal, 6), Math.Round(r.Score, 3)))));

        var peptides = SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(output, "AllDiaPeptides.psmtsv"), out warnings);
        Assert.That(warnings, Is.Empty);
        var peptideTable = new DiaPeptideFile(Path.Combine(output, "AllDiaPeptides.tsv"));
        peptideTable.LoadResults();
        Assert.That(peptides.Select(r => (r.FullSequence, r.PrecursorCharge, r.DecoyContamTarget, r.QValue)),
            Is.EquivalentTo(peptideTable.Results.Select(r => (r.FullSequence, r.PrecursorCharge, r.Label, Math.Round(r.QValuePeptideGlobal, 6)))));
        return (precursors, precursorTable);
    }

    /// <summary>
    /// A peptide passes over all the runs, and its best precursor can fail in its own: a run of a few peptides passes none
    /// alone, its lowest q-value being one over its targets (here about 120, at a threshold of 1 in 200). AllDiaPeptides.psmtsv
    /// lists those peptides as AllDiaPeptides.tsv does, each with the ions of its apex scan.
    /// </summary>
    [Test]
    public void APeptideWhoseBestPrecursorFailsInItsOwnRunIsInBothPeptideTables()
    {
        string folder = Directory.CreateDirectory(Path.Combine(_directory, "smallrun")).FullName;
        var proteins = Proteins(600);
        var entries = PredictFrom(proteins, new CannedProsit(), out _);
        bool InSmall(MslLibraryEntry e) => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 20) == 0;
        var large = SyntheticDiaRun.Plant(entries, e => !e.IsDecoy && !InSmall(e), noisePeaksPerScan: 1500, withMs1: true);
        var small = SyntheticDiaRun.Plant(entries, InSmall, seed: 43, noisePeaksPerScan: 1500, withMs1: true);

        string output = SearchRuns(folder, "search", new CannedProsit(), WriteProteins(folder, proteins), [WriteRun(folder, "large", large), WriteRun(folder, "small", small)],
            commonParameters: new CommonParameters(filterThreshold: 0.005));

        var (precursors, _) = SearchTablesHoldTheDiaTablesRows(output);
        Assert.That(precursors.Count(r => r.FileNameWithoutExtension == "small"), Is.Zero, "the small run passes nothing alone");
        var fromSmall = SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(output, "AllDiaPeptides.psmtsv"), out _).Where(r => r.FileNameWithoutExtension == "small").ToList();
        Assert.That(fromSmall, Is.Not.Empty);
        Assert.That(fromSmall.Count(r => r.MatchedIons.Count > 0), Is.GreaterThan(fromSmall.Count / 2));
    }

    /// <summary>Two runs saved under one name in two folders each keep their own apex scans, for the precursors and for the peptides.</summary>
    [Test]
    public void TwoRunsOfOneFileNameKeepTheirOwnApexScans()
    {
        string folder = Directory.CreateDirectory(Path.Combine(_directory, "onename")).FullName;
        var proteins = Proteins(150);
        var entries = PredictFrom(proteins, new CannedProsit(), out _);
        string Run(string day, int bucket, int seed) => WriteRun(Path.Combine(folder, day), "sample",
            SyntheticDiaRun.Plant(entries, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, bucket) != 0, seed: seed, noisePeaksPerScan: 1500, withMs1: true));

        string output = SearchRuns(folder, "search", new CannedProsit(), WriteProteins(folder, proteins), [Run("day1", 4, 42), Run("day2", 3, 43)]);

        var (precursors, table) = SearchTablesHoldTheDiaTablesRows(output);
        Assert.That(table.Results.GroupBy(r => (r.FullSequence, r.PrecursorCharge, r.Label)).Count(g => g.Select(r => r.ApexScanNumber).Distinct().Count() > 1), Is.GreaterThan(0),
            "some precursors pass in both runs, at different scans");
        var peptides = SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(output, "AllDiaPeptides.psmtsv"), out _);
        var seen = precursors.Select(r => (r.FullSequence, r.PrecursorCharge, r.Ms2ScanNumber, r.Score)).ToHashSet();
        var keys = precursors.Select(r => (r.FullSequence, r.PrecursorCharge, r.Score)).ToHashSet();
        Assert.That(peptides.Where(p => keys.Contains((p.FullSequence, p.PrecursorCharge, p.Score))).Select(p => (p.FullSequence, p.PrecursorCharge, p.Ms2ScanNumber, p.Score)),
            Is.Not.Empty.And.All.Matches<(string, int, int, double)>(seen.Contains), "a peptide's scan is its best precursor's");
    }

    /// <summary>
    /// With WriteContaminants off, a target that a contaminant shares is still a target (label T), so the tables in the search
    /// task's format list it, as the DIA tables do. One whose proteins are all contaminants is in neither.
    /// </summary>
    [Test]
    public void ATargetSharedWithAContaminantIsListedWithContaminantsOff()
    {
        static bool Shared(MslLibraryEntry e) => SyntheticDiaRun.Bucket(e, 5) == 0;
        static bool Contaminant(MslLibraryEntry e) => SyntheticDiaRun.Bucket(e, 5) == 1;
        var (mzml, library, run) = WriteInputs("sharedcontaminants", noisePeaksPerScan: 1500, accessions: true, edit: entries =>
        {
            foreach (var entry in entries.Where(e => !e.IsDecoy && Shared(e)))
                entry.ProteinAccession += "|CON" + entry.ProteinAccession;
        });
        string folder = Path.GetDirectoryName(mzml)!;
        var targets = run.Library.Where(e => !e.IsDecoy).ToList();
        // Each database names its own of a shared entry's two proteins
        foreach (var entry in targets.Where(Shared))
            entry.ProteinAccession = entry.ProteinAccession.Split('|')[1];
        string contaminants = WriteFasta(Path.Combine(folder, "contaminants.fasta"), targets.Where(e => Shared(e) || Contaminant(e)));
        foreach (var entry in targets.Where(Shared))
            entry.ProteinAccession = entry.ProteinAccession["CON".Length..];
        string fasta = WriteFasta(Path.Combine(folder, "proteins.fasta"), targets.Where(e => !Contaminant(e)));
        string output = Directory.CreateDirectory(Path.Combine(folder, "output", "Task1")).FullName;

        new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { WriteContaminants = false }) { CommonParameters = new CommonParameters(listOfModsFixed: new List<(string, string)>()) }
            .RunTask(output, [new DbForTask(library, false), new DbForTask(fasta, false), new DbForTask(contaminants, true)], [mzml], "Task1");

        var precursorTable = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        precursorTable.LoadResults();
        var peptideTable = new DiaPeptideFile(Path.Combine(output, "AllDiaPeptides.tsv"));
        peptideTable.LoadResults();
        var shared = targets.Where(Shared).Select(e => e.FullSequence).ToHashSet();
        var contaminantOnly = targets.Where(Contaminant).Select(e => e.FullSequence).ToHashSet();
        Assert.That(precursorTable.Results.Count(r => shared.Contains(r.FullSequence)), Is.GreaterThan(0));
        Assert.That(precursorTable.Results.Count(r => contaminantOnly.Contains(r.FullSequence)), Is.Zero);
        Assert.That(SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(output, "AllDiaPrecursors.psmtsv"), out _).Select(r => (r.FullSequence, r.PrecursorCharge, r.Ms2ScanNumber)),
            Is.EquivalentTo(precursorTable.Results.Select(r => (r.FullSequence, r.PrecursorCharge, r.ApexScanNumber))));
        Assert.That(SpectrumMatchTsvReader.ReadPsmTsv(Path.Combine(output, "AllDiaPeptides.psmtsv"), out _).Select(r => r.FullSequence),
            Is.EquivalentTo(peptideTable.Results.Select(r => r.FullSequence)));
    }

    /// <summary>
    /// With DoParsimony off the task infers no protein groups: it writes no AllDiaProteinGroups.tsv and no protein-group
    /// line in results.txt. The protein databases still load, so contaminants keep their C labels, and the precursor and
    /// peptide tables are the same as with it on.
    /// </summary>
    [Test]
    public void WithParsimonyOffTheTaskWritesNoProteinGroupsAndTheSameTables()
    {
        var (mzml, library, run) = WriteInputs("noparsimony", noisePeaksPerScan: 1500, accessions: true);
        string folder = Path.GetDirectoryName(mzml)!;
        var targets = run.Library.Where(e => !e.IsDecoy).ToList();
        bool IsContaminant(Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry e) => SyntheticDiaRun.Bucket(e, 5) == 0;
        string fasta = WriteFasta(Path.Combine(folder, "proteins.fasta"), targets.Where(e => !IsContaminant(e)));
        string contaminants = WriteFasta(Path.Combine(folder, "contaminants.fasta"), targets.Where(IsContaminant));
        string Search(string name, bool doParsimony)
        {
            string output = Path.Combine(folder, name, "Task1");
            Directory.CreateDirectory(output);
            new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { DoParsimony = doParsimony }) { CommonParameters = new CommonParameters(listOfModsFixed: new List<(string, string)>()) }
                .RunTask(output, [new DbForTask(library, false), new DbForTask(fasta, false), new DbForTask(contaminants, true)], [mzml], "Task1");
            return output;
        }

        string on = Search("on", true), off = Search("off", false);

        Assert.That(File.Exists(Path.Combine(on, "AllDiaProteinGroups.tsv")), "with it on, the same inputs give groups");
        Assert.That(File.Exists(Path.Combine(off, "AllDiaProteinGroups.tsv")), Is.False);
        Assert.That(File.ReadAllText(Path.Combine(off, "results.txt")), Does.Not.Contain("protein groups"));
        foreach (string table in new[] { "AllDiaPrecursors.tsv", "AllDiaPeptides.tsv" })
            Assert.That(File.ReadAllText(Path.Combine(off, table)), Is.EqualTo(File.ReadAllText(Path.Combine(on, table))), table);
        var peptideTable = new DiaPeptideFile(Path.Combine(off, "AllDiaPeptides.tsv"));
        peptideTable.LoadResults();
        Assert.That(peptideTable.ContaminantsAssessed);
        Assert.That(peptideTable.Results.Count(r => r.Label == "C"), Is.GreaterThan(0), "the databases still load, so contaminants are labelled");
    }

    /// <summary>
    /// The tables list decoys and contaminants as the search task does (SearchParameters.WriteDecoys and WriteContaminants,
    /// both on by default). A decoy that passes the threshold is a D row with its run and global q-values. A contaminant is a
    /// C row, or no row with WriteContaminants off. results.txt counts targets, contaminants among them, either way. The
    /// threshold is wide, so that decoys pass it in this clean run.
    /// </summary>
    [Test]
    public void TheTablesListDecoysAndContaminantsAsTheSearchTaskDoes()
    {
        var (mzml, library, run) = WriteInputs("decoyrows", noisePeaksPerScan: 1500, accessions: true);
        string folder = Path.GetDirectoryName(mzml)!;
        var targets = run.Library.Where(e => !e.IsDecoy).ToList();
        bool IsContaminant(Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry e) => SyntheticDiaRun.Bucket(e, 5) == 0;
        string fasta = WriteFasta(Path.Combine(folder, "proteins.fasta"), targets.Where(e => !IsContaminant(e)));
        string contaminants = WriteFasta(Path.Combine(folder, "contaminants.fasta"), targets.Where(IsContaminant));
        const double threshold = 0.2;
        string Search(bool writeContaminants)
        {
            string output = Path.Combine(folder, $"contaminants{writeContaminants}", "Task1");
            Directory.CreateDirectory(output);
            new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { WriteContaminants = writeContaminants })
            {
                CommonParameters = new CommonParameters(listOfModsFixed: new List<(string, string)>(), filterThreshold: threshold)
            }.RunTask(output, [new DbForTask(library, false), new DbForTask(fasta, false), new DbForTask(contaminants, true)], [mzml], "Task1");
            return output;
        }
        string all = Search(writeContaminants: true), noContaminants = Search(writeContaminants: false);
        var precursors = new DiaPrecursorFile(Path.Combine(all, "AllDiaPrecursors.tsv"));
        precursors.LoadResults();
        var peptides = new DiaPeptideFile(Path.Combine(all, "AllDiaPeptides.tsv"));
        peptides.LoadResults();
        var groups = FileReader.ReadFile<ProteinGroupFromTsvFile>(Path.Combine(all, "AllDiaProteinGroups.tsv")).Results;

        var decoys = precursors.Results.Where(r => r.Label == "D").ToList();
        Assert.That(decoys, Is.Not.Empty);
        Assert.That(decoys.All(r => r.QValuePrecursorRun <= threshold && r.QValuePrecursorGlobal <= threshold));
        Assert.That(peptides.Results.Count(r => r.Label == "D"), Is.GreaterThan(0));
        Assert.That(groups.Count(g => g.DecoyContaminantTarget == "D"), Is.GreaterThan(0));
        Assert.That(precursors.Results.Count(r => r.Label == "C"), Is.GreaterThan(0));
        int targetPrecursors = precursors.Results.Where(r => r.Label is "T" or "C").Select(r => (r.FullSequence, r.PrecursorCharge)).Distinct().Count();
        int targetPeptides = peptides.Results.Count(r => r.Label is "T" or "C");
        int targetGroups = groups.Count(g => g.DecoyContaminantTarget is "T" or "C");

        var precursorsWithout = new DiaPrecursorFile(Path.Combine(noContaminants, "AllDiaPrecursors.tsv"));
        precursorsWithout.LoadResults();
        var peptidesWithout = new DiaPeptideFile(Path.Combine(noContaminants, "AllDiaPeptides.tsv"));
        peptidesWithout.LoadResults();
        var groupsWithout = FileReader.ReadFile<ProteinGroupFromTsvFile>(Path.Combine(noContaminants, "AllDiaProteinGroups.tsv")).Results;
        Assert.That(precursorsWithout.Results.Select(r => r.Label).Concat(peptidesWithout.Results.Select(r => r.Label))
            .Concat(groupsWithout.Select(g => g.DecoyContaminantTarget)), Has.None.EqualTo("C"));
        Assert.That(precursorsWithout.Results.Count(r => r.Label == "D"), Is.EqualTo(decoys.Count));

        foreach (string output in new[] { all, noContaminants })
        {
            string results = File.ReadAllText(Path.Combine(output, "results.txt"));
            Assert.That(results, Does.Contain($"All target precursors with q-value <= {threshold}: {targetPrecursors}"));
            Assert.That(results, Does.Contain($"All target peptides with q-value <= {threshold}: {targetPeptides}"));
            Assert.That(results, Does.Contain($"All target protein groups with q-value <= {threshold}: {targetGroups}"));
        }
    }

    /// <summary>
    /// The task opens every library index-only, whatever its size. Reading entries on demand costs a search no time it
    /// would notice, and a full load keeps several times the file in memory: 7.1 GB against 1.1 GB for a 2 GB library
    /// (results/msl_in_dia).
    /// </summary>
    [Test]
    public void TheTaskOpensEveryLibraryIndexOnly()
    {
        var (_, library, run) = WriteInputs("indexOnly");

        using var opened = DiaLibrarySearchTask.OpenLibrary(library);

        Assert.That(opened.IsIndexOnly, Is.True);
        Assert.That(opened.PrecursorCount, Is.EqualTo(run.Library.Count));
    }

    /// <summary>
    /// A library whose retention times are run minutes (.msl rt_is_calibrated) is refused before any run is read. The
    /// search calibrates each run onto library iRT, so it would read minutes as iRT without a word.
    /// </summary>
    [Test]
    public void ALibraryInRunMinutesIsRefused()
    {
        var (mzml, library, run) = WriteInputs("runMinutes", edit: entries => entries[0].RtIsCalibrated = true);
        string output = Path.Combine(_directory, "runMinutes", "output", "Task1");
        Directory.CreateDirectory(output);

        var refusal = Assert.Throws<MetaMorpheusException>(() => DiaLibrarySearchTask.OpenLibrary(library));
        Assert.That(refusal!.Message, Does.Contain($"1 of {run.Library.Count}").And.Contain("iRT"));
        Assert.That(() => new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [mzml], "Task1"),
            Throws.InstanceOf<MetaMorpheusException>().With.Message.Contains("iRT"));
    }

    /// <summary>
    /// The Decoy/Contaminant/Target label is mzLib's (DecoyContaminantTargetLabel). An entrapment precursor (.msl flag bit 3)
    /// is ET, or ED for a decoy, ahead of D and C. A target whose proteins are all contaminants is C. Any other is T.
    /// </summary>
    [TestCase(false, false, "P1", "T")]
    [TestCase(true, false, "DECOY_P1", "D")]
    [TestCase(false, true, "Random_P1", "ET")]
    [TestCase(true, true, "DECOY_Random_P1", "ED")]
    [TestCase(false, false, "C1", "C")]
    [TestCase(false, false, "C1|P1", "T")]
    [TestCase(false, true, "C1", "ET")]
    public void TheLabelIsMzLibsWithEntrapment(bool isDecoy, bool isEntrapment, string accession, string label) =>
        Assert.That(DiaLibrarySearchTask.Label(isDecoy, isEntrapment, accession, new HashSet<string> { "C1" }), Is.EqualTo(label));

    /// <summary>
    /// Entrapment precursors in the library (.msl flag bit 3, set by mzLib's library builder) are searched as targets and
    /// labelled ET in the precursor and peptide tables, so an entrapment check can read the task's output as it is.
    /// </summary>
    [Test]
    public void EntrapmentPrecursorsAreLabelledEtInTheTables()
    {
        static bool IsEntrapment(Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry e) => SyntheticDiaRun.Bucket(e, 5) == 1;
        var (mzml, library, run) = WriteInputs("entrapment", edit: entries =>
        {
            foreach (var e in entries.Where(IsEntrapment))
                e.IsEntrapment = true;
        });
        string output = Path.Combine(_directory, "entrapment", "output", "Task1");
        Directory.CreateDirectory(output);

        new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [mzml], "Task1");

        var precursors = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        precursors.LoadResults();
        var peptides = new DiaPeptideFile(Path.Combine(output, "AllDiaPeptides.tsv"));
        peptides.LoadResults();
        var entryOf = run.Library.Where(e => !e.IsDecoy).ToDictionary(e => e.FullSequence + "/" + e.ChargeState);
        foreach (var (sequence, charge, label) in precursors.Results.Select(r => (r.FullSequence, r.PrecursorCharge, r.Label))
            .Concat(peptides.Results.Select(r => (r.FullSequence, r.PrecursorCharge, r.Label))))
            Assert.That(label, Is.EqualTo(IsEntrapment(entryOf[sequence + "/" + charge]) ? "ET" : "T"), sequence);
        Assert.That(precursors.Results.Count(r => r.Label == "ET"), Is.GreaterThan(0));
        Assert.That(peptides.Results.Count(r => r.Label == "ET"), Is.GreaterThan(0));
    }

    /// <summary>
    /// A library whose decoys name no protein gives protein FDR no decoys, so every group would pass. The task warns and
    /// writes no protein-group table rather than q-values with no decoy evidence; the peptide table is still written.
    /// </summary>
    [Test]
    public void ALibraryWhoseDecoysNameNoProteinWritesNoProteinGroups()
    {
        var (mzml, library, run) = WriteInputs("noDecoyProteins", noisePeaksPerScan: 1500);
        string folder = Path.GetDirectoryName(mzml)!;
        string fasta = WriteFasta(Path.Combine(folder, "proteins.fasta"), run.Library.Where(e => !e.IsDecoy));
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var warnings = new List<string>();
        EventHandler<StringEventArgs> onWarn = (_, e) => warnings.Add(e.S);
        MetaMorpheusTask.WarnHandler += onWarn;
        try
        {
            new DiaLibrarySearchTask { CommonParameters = new CommonParameters(listOfModsFixed: new List<(string, string)>()) }
                .RunTask(output, [new DbForTask(library, false), new DbForTask(fasta, false)], [mzml], "Task1");
        }
        finally
        {
            MetaMorpheusTask.WarnHandler -= onWarn;
        }

        // Decoys were scored, so it is their missing accessions, not their absence, that stops the protein groups
        var warning = warnings.Single(w => w.Contains("No decoy peptide names a decoy protein"));
        Assert.That(int.Parse(Regex.Match(warning, @"of (\d+) decoy peptides scored").Groups[1].Value), Is.GreaterThan(0), warning);
        Assert.That(File.Exists(Path.Combine(output, "AllDiaProteinGroups.tsv")), Is.False);
        Assert.That(File.ReadAllText(Path.Combine(output, "results.txt")), Does.Not.Contain("protein groups"));
        var peptides = new DiaPeptideFile(Path.Combine(output, "AllDiaPeptides.tsv"));
        peptides.LoadResults();
        Assert.That(peptides.Results, Is.Not.Empty);
    }

    /// <summary>
    /// The task's one threshold is the search's FilterThreshold (MetaMorpheus #2982: one identification filter, used at
    /// every step), so protein evidence and the groups written are cut alike (acesnik's #2984 review), and results.txt
    /// says which threshold it used.
    /// </summary>
    [Test]
    public void TheSearchsFilterThresholdIsTheTasksOneThreshold()
    {
        // Enough noise that decoys are scored and some targets fall between 1% and 5%
        var (mzml, library, _) = WriteInputs("threshold5", noisePeaksPerScan: 1500);
        List<double> Run(double threshold, string folder)
        {
            string output = Path.Combine(_directory, "threshold5", folder, "Task1");
            Directory.CreateDirectory(output);
            new DiaLibrarySearchTask { CommonParameters = new CommonParameters(filterThreshold: threshold) }
                .RunTask(output, [new DbForTask(library, false)], [mzml], "Task1");
            Assert.That(File.ReadAllText(Path.Combine(output, "results.txt")),
                Does.Contain($"All target precursors with q-value <= {threshold.ToString(System.Globalization.CultureInfo.InvariantCulture)}: "));
            var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
            table.LoadResults();
            return table.Results.Select(r => Math.Max(r.QValuePrecursorRun, r.QValuePrecursorGlobal)).ToList();
        }

        var atOne = Run(0.01, "one");
        var atFive = Run(0.05, "five");

        Assert.That(atOne, Is.Not.Empty.And.All.LessThanOrEqualTo(0.01));
        Assert.That(atFive, Is.All.LessThanOrEqualTo(0.05));
        Assert.That(atFive.Count(q => q > 0.01), Is.GreaterThan(0), "the fixture has precursors between 1% and 5%");
        Assert.That(atFive.Count, Is.EqualTo(atOne.Count + atFive.Count(q => q > 0.01)));
    }

    /// <summary>
    /// Targets the database does not yield (a modification or cleavage the settings do not allow, or a library built from
    /// another database) are no protein evidence, while their decoys still map by the library's accessions, so the target
    /// side alone shrinks. The task says how many (acesnik's #2984 review), and says so too when none maps at all, rather
    /// than write an empty protein table in silence.
    /// </summary>
    [TestCase(true)]
    [TestCase(false)]
    public void TargetsTheDatabaseDoesNotYieldAreWarnedAbout(bool half)
    {
        string name = half ? "unmappedHalf" : "unmappedAll";
        var (mzml, library, run) = WriteInputs(name, noisePeaksPerScan: 1500, accessions: true);
        string folder = Path.GetDirectoryName(mzml)!;
        var targets = run.Library.Where(e => !e.IsDecoy).ToList();
        string fasta = half
            ? WriteFasta(Path.Combine(folder, "half.fasta"), targets.Where((_, i) => i % 2 == 0))
            : WriteUnrelatedFasta(Path.Combine(folder, "unrelated.fasta"));
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var warnings = new List<string>();
        EventHandler<StringEventArgs> onWarn = (_, e) => warnings.Add(e.S);
        MetaMorpheusTask.WarnHandler += onWarn;
        try
        {
            new DiaLibrarySearchTask { CommonParameters = new CommonParameters(listOfModsFixed: new List<(string, string)>()) }
                .RunTask(output, [new DbForTask(library, false), new DbForTask(fasta, false)], [mzml], "Task1");
        }
        finally
        {
            MetaMorpheusTask.WarnHandler -= onWarn;
        }

        var warning = warnings.Single(w => w.Contains("target peptides map to no protein"));
        var counts = Regex.Match(warning, @"(\d+) of (\d+) target peptides");
        int unmapped = int.Parse(counts.Groups[1].Value), scored = int.Parse(counts.Groups[2].Value);
        Assert.That(unmapped, Is.GreaterThan(0), warning);
        if (half)
            Assert.That(unmapped, Is.LessThan(scored), warning);
        else
            Assert.That(unmapped, Is.EqualTo(scored), warning);
    }

    /// <summary>
    /// One run calibration cannot use (here, one with no DIA MS2 scans) is skipped with a warning naming it and why, and
    /// the other runs are searched and written; results.txt lists the run skipped (acesnik's #2984 review). Only when no
    /// run can be searched does the task fail, naming each run and its reason.
    /// </summary>
    [Test]
    public void ARunCalibrationCannotUseIsSkippedAndTheOthersAreWritten()
    {
        var (mzml, library, run) = WriteInputs("badRun");
        string folder = Path.GetDirectoryName(mzml)!;
        string ms1Only = Path.Combine(folder, "ms1only.mzML");
        MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new GenericMsDataFile(run.Scans.Where(s => s.MsnOrder == 1).ToArray(),
            new SourceFile("no nativeID format", "mzML format", null, null, null)), ms1Only, false);
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var warnings = new List<string>();
        EventHandler<StringEventArgs> onWarn = (_, e) => warnings.Add(e.S);
        MetaMorpheusTask.WarnHandler += onWarn;
        try
        {
            new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [mzml, ms1Only], "Task1");
        }
        finally
        {
            MetaMorpheusTask.WarnHandler -= onWarn;
        }

        Assert.That(warnings.Single(w => w.Contains("ms1only.mzML")), Does.Contain("no DIA MS2 scans"));
        string results = File.ReadAllText(Path.Combine(output, "results.txt"));
        Assert.That(results, Does.Contain("ms1only.mzML: skipped").And.Contain("no DIA MS2 scans"));
        Assert.That(int.Parse(Regex.Match(results, @"All target precursors with q-value <= 0\.01: (\d+)").Groups[1].Value), Is.GreaterThan(0));
        var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        table.LoadResults();
        Assert.That(table.Results.Select(r => r.FileName).Distinct(), Is.EqualTo(new[] { "badRun.mzML" }));
        Assert.That(File.ReadAllLines(Path.Combine(output, "DiaCalibrationSummary.tsv")).Skip(1).Select(l => l.Split('\t')[0]),
            Is.EqualTo(new[] { "badRun.mzML" }));

        string nothingUsable = Path.Combine(folder, "output", "Task2");
        Directory.CreateDirectory(nothingUsable);
        Assert.That(() => new DiaLibrarySearchTask().RunTask(nothingUsable, [new DbForTask(library, false)], [ms1Only], "Task2"),
            Throws.InstanceOf<MetaMorpheusException>().With.Message.Contains("ms1only.mzML").And.Message.Contains("no DIA MS2 scans"));
    }

    /// <summary>A FASTA of one protein no library target comes from.</summary>
    private static string WriteUnrelatedFasta(string path)
    {
        File.WriteAllLines(path, new[] { ">sp|U00001|UNREL_SYNTH Unrelated protein OS=Synthetic OX=1 GN=UNREL", "MWWHHCCYYWWHHCCYYK" });
        return path;
    }

    /// <summary>
    /// With <see cref="DiaLibrarySearchTaskParameters.ProteinGroupsFromLibrary"/>, the task's groups are fixed from every
    /// library entry: its table's target groups equal <see cref="EngineLayer.DiaLibrarySearch.DiaProteinInference"/> given the whole
    /// library, on the hand-run engine's peptides. The first target also names P00001, whose peptides then include all of
    /// P00000's, so P00000 is no group. Five targets (and their decoys) name no protein, and the task says so.
    /// </summary>
    [Test]
    public void WithProteinGroupsFromLibraryTheTaskWritesTheGroupsTheLibraryFixes()
    {
        var (mzml, library, run) = WriteInputs("librarygroups", noisePeaksPerScan: 1500, accessions: true, edit: entries =>
        {
            entries[0].ProteinAccession = "P00000|P00001";
            entries[1].ProteinAccession = "DECOY_P00000|DECOY_P00001";
            for (int i = 10; i < 20; i++)
            {
                entries[i].ProteinAccession = "";
            }
        });
        string folder = Path.GetDirectoryName(mzml)!;
        string fasta = WriteFasta(Path.Combine(folder, "proteins.fasta"), run.Library.Where(e => !e.IsDecoy));
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var commonParameters = new CommonParameters(listOfModsFixed: new List<(string, string)>());
        var warnings = new List<string>();
        EventHandler<StringEventArgs> onWarn = (_, e) => warnings.Add(e.S);
        MetaMorpheusTask.WarnHandler += onWarn;
        try
        {
            new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { ProteinGroupsFromLibrary = true }) { CommonParameters = commonParameters }
                .RunTask(output, [new DbForTask(library, false), new DbForTask(fasta, false)], [mzml], "Task1");
        }
        finally
        {
            MetaMorpheusTask.WarnHandler -= onWarn;
        }
        Assert.That(warnings, Has.Exactly(1).Contains("library entries name no protein"));

        var scans = DiaLibrarySearchTask.LoadScans(mzml);
        using var msl = Readers.SpectralLibrary.MslLibrary.Load(library);
        var parameters = new DiaLibrarySearchTaskParameters().ToEngineParameters();
        var calibration = EngineLayer.DiaLibrarySearch.DiaIrtSelfCalibration.Calibrate(scans, msl, parameters, commonParameters);
        var matches = ((EngineLayer.DiaLibrarySearch.DiaLibrarySearchResults)new EngineLayer.DiaLibrarySearch.DiaLibrarySearchEngine(scans, msl,
            calibration.Model, calibration.ApplyTo(parameters), commonParameters, [], []).Run()).Matches;
        var peptides = EngineLayer.DiaLibrarySearch.DiaPeptideFdr.Assign(matches);
        var proteins = UsefulProteomicsDatabases.ProteinDbLoader.LoadProteinFasta(fasta, true, UsefulProteomicsDatabases.DecoyType.None, false, out _);
        var variable = GlobalVariables.AllModsKnown.Where(m => commonParameters.ListOfModsVariable.Contains((m.ModificationType, m.IdWithMotif))).ToList();
        var libraryProteins = run.Library.Select(e => new EngineLayer.DiaLibrarySearch.LibraryPeptideProteins(e.FullSequence, e.IsDecoy,
            e.ProteinAccession.Split('|', StringSplitOptions.RemoveEmptyEntries))).ToList();
        var expected = EngineLayer.DiaLibrarySearch.DiaProteinInference.Infer(peptides, proteins, commonParameters, mzml, [], variable,
            libraryProteins: libraryProteins).ProteinGroups.Where(g => !g.IsDecoy && g.QValue <= 0.01).ToList();
        Assert.That(expected.Count, Is.GreaterThan(10));

        var groups = FileReader.ReadFile<ProteinGroupFromTsvFile>(Path.Combine(output, "AllDiaProteinGroups.tsv")).Results;
        Assert.That(groups.Where(g => !g.IsDecoy).Select(g => (g.ProteinGroupName, g.QValue)), Is.EquivalentTo(expected.Select(g => (g.ProteinGroupName, g.QValue))));
        Assert.That(groups.Select(g => g.ProteinGroupName), Has.None.Contains("P00000"), "P00000's peptides are all P00001's");
    }

    /// <summary>
    /// A FASTA with one protein per library target, its accession the entry's (or one made from its position), so digesting
    /// it yields exactly the library's target peptides.
    /// </summary>
    private static string WriteFasta(string path, IEnumerable<Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry> targets)
    {
        File.WriteAllLines(path, targets.SelectMany((e, i) =>
        {
            string accession = string.IsNullOrEmpty(e.ProteinAccession) ? $"Q{i:D5}" : e.ProteinAccession;
            return new[] { $">sp|{accession}|{accession}_SYNTH Synthetic protein OS=Synthetic OX=1 GN=G{accession}", e.BaseSequence };
        }));
        return path;
    }

    /// <summary>
    /// The headline counts targets at the q-value threshold, not every target scored, and never a decoy (whose q is NaN).
    /// </summary>
    [Test]
    public void TheHeadlineCountsOnlyTargetsPassingTheThreshold()
    {
        static EngineLayer.DiaLibrarySearch.DiaPrecursorMatch Match(bool decoy, double q) =>
            new(0, "PEPTIDE", 2, 400, decoy, new MzLibUtil.Irt(0), new MzLibUtil.RtMinutes(1), new MzLibUtil.Irt(0), 1, [], q);

        var matches = new[] { Match(false, 0.001), Match(false, 0.01), Match(false, 0.02), Match(true, double.NaN), Match(true, 0.0) };

        Assert.That(DiaLibrarySearchTask.CountPassingTargets(matches, 0.01), Is.EqualTo(2));
        Assert.That(DiaLibrarySearchTask.CountPassingTargets(matches, 0.05), Is.EqualTo(3));
        Assert.That(DiaLibrarySearchTask.PassingTargets(matches, 0.01), Is.EqualTo(new[] { matches[0], matches[1] }), "the table's rows");
    }

    /// <summary>A run's passing target is reported only when its global q-value passes too (PLAN D4).</summary>
    [Test]
    public void ARunsPassingTargetIsReportedOnlyWhenItPassesGlobally()
    {
        static EngineLayer.DiaLibrarySearch.DiaPrecursorMatch Match(int index, double q) =>
            new(index, "PEPTIDE" + index, 2, 400, false, new MzLibUtil.Irt(0), new MzLibUtil.RtMinutes(1), new MzLibUtil.Irt(0), 1, [], q);
        var runPassing = new[] { Match(1, 0.001), Match(2, 0.005), Match(3, 0.009) };
        var global = new Dictionary<(string, int), double> { [("PEPTIDE1", 2)] = 0.002, [("PEPTIDE2", 2)] = 0.03, [("PEPTIDE3", 2)] = 0.01 };

        Assert.That(DiaLibrarySearchTask.Reported(runPassing, global, 0.01), Is.EqualTo(new[] { runPassing[0], runPassing[2] }));
    }

    private static EngineLayer.DiaLibrarySearch.DiaPrecursorMatch Quantifiable(int index, float[]? areas, float[]? correlations, int[]? ions = null) =>
        new(index, "PEPTIDEK", 2, 500, false, new MzLibUtil.Irt(10), new MzLibUtil.RtMinutes(5), new MzLibUtil.Irt(10), 1, [1.0], QValue: 0.001)
        {
            FragmentAreas = areas,
            FragmentCorrelations = correlations,
            FragmentIndices = ions,
        };

    /// <summary>
    /// Each run scores its own top fragments by its own calibrated intensities, so the f-th scored fragment can be a different
    /// ion in each run. The fragments are lined up by library ion before they are chosen: here run 0 scored ion 3 where run 1
    /// scored ion 4, so by slot the two would sum different ions (70 and 1030), and by ion both sum ions 0, 2 and 5.
    /// </summary>
    [Test]
    public void FragmentsAreLinedUpByLibraryIonAcrossRuns()
    {
        var runs = new List<IReadOnlyList<EngineLayer.DiaLibrarySearch.DiaPrecursorMatch>>
        {
            new[] { Quantifiable(7, [10, 100, 20, 40, 7], [0.9f, 0.1f, 0.8f, 0.95f, 0.5f], [0, 1, 2, 3, 5]) },
            new[] { Quantifiable(7, [10, 100, 20, 1000, 9], [0.9f, 0.1f, 0.8f, 0.95f, 0.5f], [0, 1, 2, 4, 5]) },
        };

        var quantified = DiaLibrarySearchTask.QuantifyAcrossRuns(runs, new EngineLayer.DiaLibrarySearch.DiaLibrarySearchParameters(QuantityFragmentCount: 3));

        Assert.That(QuantityOf(quantified, 0, 0), Is.EqualTo(new PrecursorQuantity(37, PrecursorQuantityKind.Value, 0)));
        Assert.That(QuantityOf(quantified, 1, 0), Is.EqualTo(new PrecursorQuantity(39, PrecursorQuantityKind.Value, 0)));
        Assert.That(quantified[0][0] with { Ms2Quantity = null }, Is.EqualTo(runs[0][0]), "nothing else changes");
    }

    private static PrecursorQuantity QuantityOf(List<List<EngineLayer.DiaLibrarySearch.DiaPrecursorMatch>> runs, int run, int item) =>
        runs[run][item].Ms2Quantity ?? throw new AssertionException($"run {run}, item {item} has no quantity");

    /// <summary>
    /// By default every scored fragment is summed, as MetaMorpheus 1.1.16 did, leaving out the areas that are no measurement.
    /// Fewer than three measured fragments is nothing looked at; silence across the peak is below the floor; and a target
    /// that was never read for its quantity is nothing looked at.
    /// </summary>
    [Test]
    public void EachKindOfQuantity()
    {
        var runs = new List<IReadOnlyList<EngineLayer.DiaLibrarySearch.DiaPrecursorMatch>>
        {
            new[]
            {
                Quantifiable(1, [10, float.NaN, 20, 30], [0.9f, 0.9f, 0.9f, 0.9f]),
                Quantifiable(2, [10, float.NaN, float.NaN, 5], [0.9f, 0.9f, 0.9f, 0.9f]),
                Quantifiable(3, [0, 0, 0], [0.9f, 0.9f, 0.9f]),
                Quantifiable(4, null, null),
            },
        };

        var quantified = DiaLibrarySearchTask.QuantifyAcrossRuns(runs, new EngineLayer.DiaLibrarySearch.DiaLibrarySearchParameters());

        Assert.That(QuantityOf(quantified, 0, 0), Is.EqualTo(new PrecursorQuantity(60, PrecursorQuantityKind.Value, 0)));
        Assert.That(QuantityOf(quantified, 0, 1).Kind, Is.EqualTo(PrecursorQuantityKind.NotLooked));
        Assert.That(QuantityOf(quantified, 0, 2).Kind, Is.EqualTo(PrecursorQuantityKind.BelowFloor));
        Assert.That(QuantityOf(quantified, 0, 3).Kind, Is.EqualTo(PrecursorQuantityKind.NotLooked));
        Assert.That(quantified[0].Select(m => m.Ms2Quantity!.Value.Value).Skip(1), Is.All.NaN, "never 0");
    }

    /// <summary>
    /// With a correlation gate, a chosen fragment correlating below it in a run counts as not measured there, so each run
    /// sums the chosen fragments that pass in it.
    /// </summary>
    [Test]
    public void AFragmentBelowTheGateIsNotMeasuredInThatRun()
    {
        var runs = new List<IReadOnlyList<EngineLayer.DiaLibrarySearch.DiaPrecursorMatch>>
        {
            new[] { Quantifiable(5, [1, 2, 3, 4], [0.9f, 0.9f, 0.9f, 0.3f]) },
            new[] { Quantifiable(5, [1, 2, 3, 4], [0.9f, 0.9f, 0.4f, 0.9f]) },
        };

        var quantified = DiaLibrarySearchTask.QuantifyAcrossRuns(runs, new EngineLayer.DiaLibrarySearch.DiaLibrarySearchParameters(QuantityCorrelationGate: 0.5));

        Assert.That(QuantityOf(quantified, 0, 0).Value, Is.EqualTo(6));
        Assert.That(QuantityOf(quantified, 1, 0).Value, Is.EqualTo(7));
    }

    /// <summary>
    /// A row of AllDiaPrecursors.tsv carries each quantity with its kind and floor, MS2 and MS1 apart, and reads back so: a
    /// blank cell for every kind of nothing, never 0. A match never quantified is nothing looked at.
    /// </summary>
    [Test]
    public void ARowCarriesEachQuantitysKindAndFloor()
    {
        var run = SyntheticDiaRun.Build(3, entry => !entry.IsDecoy);
        using var library = Readers.SpectralLibrary.MslLibrary.Load(run.WriteLibrary(_directory));
        var match = Quantifiable(0, null, null);
        var matches = new[]
        {
            match with { Ms2Quantity = new PrecursorQuantity(123.5, PrecursorQuantityKind.Value, 0), Ms1Quantity = new PrecursorQuantity(double.NaN, PrecursorQuantityKind.BelowFloor, 2.5) },
            match with { Ms2Quantity = new PrecursorQuantity(double.NaN, PrecursorQuantityKind.BelowFloor, 0), Ms1Quantity = new PrecursorQuantity(42, PrecursorQuantityKind.Value, 0) },
            match,
        };
        Directory.CreateDirectory(Path.Combine(_directory, "kinds"));
        string path = Path.Combine(_directory, "kinds", "AllDiaPrecursors.tsv");

        new DiaPrecursorFile(path, matches.Select(m => DiaLibrarySearchTask.PrecursorRow(m, "a.mzML", library, 0.001)).ToList(), false).WriteResults(path);
        var table = new DiaPrecursorFile(path);
        table.LoadResults();

        var rows = table.Results;
        Assert.That(rows.Select(r => r.PrecursorQuantity), Is.EqualTo(new double?[] { 123.5, null, null }));
        Assert.That(rows.Select(r => r.QuantityState), Is.EqualTo(new PrecursorQuantityKind?[] { PrecursorQuantityKind.Value, PrecursorQuantityKind.BelowFloor, PrecursorQuantityKind.NotLooked }));
        Assert.That(rows.Select(r => r.QuantityFloor), Is.EqualTo(new double?[] { 0, 0, 0 }));
        Assert.That(rows.Select(r => r.Ms1Quantity), Is.EqualTo(new double?[] { null, 42, null }));
        Assert.That(rows.Select(r => r.Ms1QuantityState), Is.EqualTo(new PrecursorQuantityKind?[] { PrecursorQuantityKind.BelowFloor, PrecursorQuantityKind.Value, PrecursorQuantityKind.NotLooked }));
        Assert.That(rows.Select(r => r.Ms1QuantityFloor), Is.EqualTo(new double?[] { 2.5, 0, 0 }));
    }

    /// <summary>
    /// Runs the task on a synthetic run, and the same pipeline by hand on the same files. Returns the headline count,
    /// results.txt, the run, and the hand-run engine's matches.
    /// </summary>
    private (int Count, string Results, SyntheticDiaRun Run, List<EngineLayer.DiaLibrarySearch.DiaPrecursorMatch> Matches) RunTheTask(string name,
        Func<Omics.SpectralMatch.MslSpectralLibrary.MslLibraryEntry, double>? abundance = null)
    {
        var (mzml, library, run) = WriteInputs(name, abundance: abundance);
        string output = Path.Combine(_directory, name, "output", "Task1");
        Directory.CreateDirectory(output);

        new DiaLibrarySearchTask().RunTask(output, [new DbForTask(library, false)], [mzml], "Task1");

        string results = File.ReadAllText(Path.Combine(output, "results.txt"));
        var headline = Regex.Match(results, @"All target precursors with q-value <= 0\.01: (\d+)");
        Assert.That(headline.Success, results);

        var scans = DiaLibrarySearchTask.LoadScans(mzml);
        using var msl = Readers.SpectralLibrary.MslLibrary.Load(library);
        var parameters = new DiaLibrarySearchTaskParameters().ToEngineParameters();
        var calibration = EngineLayer.DiaLibrarySearch.DiaIrtSelfCalibration.Calibrate(scans, msl, parameters, new CommonParameters());
        var matches = ((EngineLayer.DiaLibrarySearch.DiaLibrarySearchResults)new EngineLayer.DiaLibrarySearch.DiaLibrarySearchEngine(scans, msl,
            calibration.Model, calibration.ApplyTo(parameters), new CommonParameters(), [], []).Run()).Matches;
        return (int.Parse(headline.Groups[1].Value), results, run, matches);
    }

    /// <summary>
    /// The runner refuses a search with no protein database, but a DIA library search needs only its library: a .msl alone
    /// must reach the task.
    /// </summary>
    [Test]
    public void TheRunnerAcceptsALibraryAloneForTheDiaTask()
    {
        var (mzml, library, _) = WriteInputs("runner");
        string output = Path.Combine(_directory, "runner", "output");
        var warnings = new List<string>();
        EventHandler<StringEventArgs> onWarn = (_, e) => warnings.Add(e.S);
        EverythingRunnerEngine.WarnHandler += onWarn;
        try
        {
            new EverythingRunnerEngine([("Task1", new DiaLibrarySearchTask())], [mzml], [new DbForTask(library, false)], output).Run();
        }
        finally
        {
            EverythingRunnerEngine.WarnHandler -= onWarn;
        }

        Assert.That(warnings, Has.None.Contains("No protein database"));
        Assert.That(File.Exists(Path.Combine(output, "Task1", "results.txt")));
    }

    /// <summary>
    /// Koina answered from memory, the same in every build: each peptide's fragments and iRT come from a seed its sequence
    /// gives, so a library predicted here and one the task predicts are the same library.
    /// </summary>
    internal sealed class CannedProsit
    {
        /// <summary>Thrown by every request instead of an answer, as Koina's client would throw it.</summary>
        public Exception? Failure { get; set; }
        public int Calls;
        /// <summary>Every value every request sent, by input name: peptide_sequences, precursor_charges, collision_energies, ...</summary>
        public ConcurrentDictionary<string, ConcurrentBag<JToken>> Sent { get; } = new();
        public FakeIntensity Intensity { get; }
        public FakeIrt Irt { get; }

        public CannedProsit()
        {
            Intensity = new FakeIntensity(this);
            Irt = new FakeIrt(this);
        }

        /// <summary>The residues of a peptide as Koina is sent it, modifications and terminal marks left out.</summary>
        public static string Residues(string koinaSequence) => Regex.Replace(koinaSequence, @"\[[^\]]*\]|-", "");

        private static Random SeededBy(string text) => new(text.Aggregate(17, (h, c) => unchecked(h * 31 + c)));

        private static string Numbers(IEnumerable<double> values) => string.Join(",", values.Select(v => v.ToString("F4", CultureInfo.InvariantCulture)));

        private Task<string> Answer(Dictionary<string, object> request, Func<string[], string> outputs)
        {
            Interlocked.Increment(ref Calls);
            if (Failure is not null)
                throw Failure;
            var inputs = JObject.Parse(JsonConvert.SerializeObject(request))["inputs"]!;
            foreach (var input in inputs)
                foreach (var value in input["data"]!)
                    Sent.GetOrAdd(input["name"]!.ToString(), _ => []).Add(value);
            var peptides = inputs[0]!["data"]!.Select(t => t.ToString()).ToArray();
            return Task.FromResult("{\"outputs\":[" + outputs(peptides) + "]}");
        }

        public sealed class FakeIntensity(CannedProsit owner) : Prosit2025Intensity40PTM
        {
            private static readonly string[] Ions = ["y3+1", "y4+1", "y5+1", "y6+1", "y7+1", "y8+1", "b3+1", "b4+1"];

            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken cancellationToken) =>
                owner.Answer(request, peptides =>
                {
                    int n = peptides.Length, k = Ions.Length;
                    string annotations = string.Join(",", Enumerable.Repeat(string.Join(",", Ions.Select(i => $"\"{i}\"")), n));
                    string mz = Numbers(peptides.SelectMany(p => { var r = SeededBy(p); return Ions.Select(_ => 200 + 1200 * r.NextDouble()); }));
                    string intensities = Numbers(peptides.SelectMany(p => { var r = SeededBy(p + "/intensity"); return Ions.Select(_ => 0.1 + 0.9 * r.NextDouble()); }));
                    return $"{{\"name\":\"annotation\",\"datatype\":\"BYTES\",\"shape\":[{n},{k}],\"data\":[{annotations}]}}," +
                        $"{{\"name\":\"mz\",\"datatype\":\"FP32\",\"shape\":[{n},{k}],\"data\":[{mz}]}}," +
                        $"{{\"name\":\"intensities\",\"datatype\":\"FP32\",\"shape\":[{n},{k}],\"data\":[{intensities}]}}";
                });
        }

        public sealed class FakeIrt(CannedProsit owner) : Prosit2025iRT40PTM
        {
            protected override Task<string> SendInferenceRequestAsync(string modelName, Dictionary<string, object> request, CancellationToken cancellationToken) =>
                owner.Answer(request, peptides =>
                    $"{{\"name\":\"irt\",\"datatype\":\"FP32\",\"shape\":[{peptides.Length}],\"data\":[{Numbers(peptides.Select(p => -15 + 130 * SeededBy(p + "/irt").NextDouble()))}]}}");
        }
    }

    /// <summary>
    /// Proteins of two tryptic pieces each, P00000, P00001, ...: random residues with no K, R, C or M inside (so the task's
    /// default carbamidomethyl and oxidation never apply), each piece ending in K.
    /// </summary>
    private static List<Protein> Proteins(int count, int seed = 7, int pieceLength = 12)
    {
        var random = new Random(seed);
        const string residues = "ADEFGHILNPQSTVWY";
        string Piece(int length) => new string(Enumerable.Range(0, length - 1).Select(_ => residues[random.Next(residues.Length)]).ToArray()) + "K";
        return Enumerable.Range(0, count).Select(i => new Protein(Piece(pieceLength) + Piece(pieceLength), $"P{i:D5}")).ToList();
    }

    private static string WriteProteins(string folder, IEnumerable<Protein> proteins)
    {
        string path = Path.Combine(folder, "proteins.fasta");
        File.WriteAllLines(path, proteins.SelectMany(p => new[] { $">sp|{p.Accession}|{p.Accession}_HUMAN Protein {p.Accession} OS=Homo sapiens OX=9606 GN=G{p.Accession} PE=1 SV=1", p.BaseSequence }));
        return path;
    }

    private static string WriteRunMzml(string folder, SyntheticDiaRun run)
    {
        string mzml = Path.Combine(folder, "run.mzML");
        MzmlMethods.CreateAndWriteMyMzmlWithCalibratedSpectra(new GenericMsDataFile(AsWritten(run.Scans), new SourceFile("no nativeID format", "mzML format", null, null, null)), mzml, false);
        return mzml;
    }

    private static List<MslLibraryEntry> PredictFrom(IReadOnlyList<Protein> proteins, CannedProsit models, out PredictionClients.SpectralLibraryGeneration.MslLibraryBuildResult result,
        CommonParameters? commonParameters = null, DiaLibrarySearchTaskParameters? parameters = null) =>
        DiaLibrarySearchTask.PredictLibraryEntries(proteins, commonParameters ?? new CommonParameters(), parameters ?? new DiaLibrarySearchTaskParameters(), parameters?.LibraryDecoys ?? DiaLibraryDecoys.Permuted, [], [],
            models.Intensity, models.Irt, out result);

    /// <param name="onWarning">Called with each warning as it is given, while the action is still running.</param>
    private static List<string> WarningsOf(Action action, Action<string>? onWarning = null)
    {
        var warnings = new List<string>();
        EventHandler<StringEventArgs> warned = (_, e) => { warnings.Add(e.S); onWarning?.Invoke(e.S); };
        MetaMorpheusTask.WarnHandler += warned;
        try
        {
            action();
        }
        finally
        {
            MetaMorpheusTask.WarnHandler -= warned;
        }
        return warnings;
    }

    /// <summary>
    /// End to end: given a FASTA and no library, the task predicts one from the proteins (targets and permuted decoys), says
    /// so before it starts, writes it as DiaPredictedLibrary.msl beside its tables, searches the run against it, infers
    /// protein groups from the decoys' accessions, and says in results.txt what it built and with which models.
    /// </summary>
    [Test]
    public void WithProteinsAndNoLibraryTheTaskPredictsOneAndSearchesIt()
    {
        string folder = Path.Combine(_directory, "predicted");
        Directory.CreateDirectory(folder);
        var proteins = Proteins(150);
        string fasta = WriteProteins(folder, proteins);
        // The library the task will predict, predicted here too, so the run can be planted from it
        var expected = PredictFrom(proteins, new CannedProsit(), out var expectedResult);
        var run = SyntheticDiaRun.Plant(expected, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true);
        string mzml = WriteRunMzml(folder, run);
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var models = new CannedProsit();
        int callsAtNotice = -1;

        var warnings = WarningsOf(() => new DiaLibrarySearchTask { PredictionModels = () => (models.Intensity, models.Irt) }
            .RunTask(output, [new DbForTask(fasta, false)], [mzml], "Task1"),
            onWarning: w => { if (w == DiaLibrarySearchTask.PredictedLibraryNotice) callsAtNotice = models.Calls; });

        Assert.That(warnings, Has.Some.Contains("No .msl library was given, so one is predicted from the protein databases, complete with targets and decoys"),
            "the user is told that a library is being made and what it holds");
        Assert.That(callsAtNotice, Is.Zero, "and is told before the long network step: Koina has not yet been asked");
        string libraryPath = Path.Combine(output, DiaLibrarySearchTask.PredictedLibraryFileName);
        Assert.That(File.Exists(libraryPath));
        using var library = MslLibrary.Load(libraryPath);
        var entries = Enumerable.Range(0, library.PrecursorCount).Select(i => library.GetEntry(i, includeFragments: false)!).ToList();
        Assert.That(entries.Select(e => (e.FullSequence, e.ChargeState, e.IsDecoy)), Is.EquivalentTo(expected.Select(e => (e.FullSequence, e.ChargeState, e.IsDecoy))),
            "the task predicts the library predicted here");
        var accessions = proteins.Select(p => p.Accession).ToHashSet();
        Assert.That(entries.Where(e => !e.IsDecoy).SelectMany(e => e.ProteinAccession.Split('|')).Distinct(), Is.SubsetOf(accessions));
        var decoys = entries.Where(e => e.IsDecoy).ToList();
        Assert.That(decoys, Is.Not.Empty);
        Assert.That(decoys, Has.None.Matches<MslLibraryEntry>(e => e.IsEntrapment), "a permuted decoy is a decoy, not entrapment");
        Assert.That(decoys.SelectMany(e => e.ProteinAccession.Split('|')).Select(a => Regex.Match(a, @"^DECOY_(P\d{5})_f1$")),
            Has.All.Matches<Match>(m => m.Success && accessions.Contains(m.Groups[1].Value)), "each decoy names its owner's permuted decoy protein");

        string results = File.ReadAllText(Path.Combine(output, "results.txt"));
        Assert.That(results, Does.Contain($"Library: {DiaLibrarySearchTask.PredictedLibraryFileName}, predicted from the protein databases (150 proteins), " +
            $"complete with targets and decoys: {expectedResult.TargetPrecursors} target and {expectedResult.DecoyPrecursors} permuted decoy precursors"));
        Assert.That(results, Does.Contain(models.Intensity.ModelName).And.Contain(models.Irt.ModelName).And.Contain(HTTP.ModelsURL));
        int found = int.Parse(Regex.Match(results, @"All target precursors with q-value <= 0\.01: (\d+)").Groups[1].Value);
        int planted = run.Library.Count(e => !e.IsDecoy && run.PlantedSequences.Contains(e.FullSequence)
            && e.PrecursorMz >= SyntheticDiaRun.FirstWindowLowMz && e.PrecursorMz < SyntheticDiaRun.FirstWindowLowMz + SyntheticDiaRun.WindowCount * SyntheticDiaRun.WindowWidth);
        Assert.That(found, Is.InRange(planted * 7 / 10, planted * 11 / 10), "most planted targets are found, few others");
        Assert.That(File.Exists(Path.Combine(output, "AllDiaProteinGroups.tsv")), "the decoys name decoy proteins, so protein groups are inferred");
    }

    /// <summary>
    /// With a library given, PredictProteinsNotInLibrary predicts the database proteins the library names no target of,
    /// complete with decoys, puts their times on the library's iRT scale, merges them into the library (written as
    /// DiaLibraryWithPredictedProteins.msl) and searches both, so those proteins' peptides are found. A protein named in a
    /// |-joined accession is in the library, one named only by a decoy is not, and where both libraries hold an entry the
    /// given one is kept. Off, its default, or with no protein the library lacks, the library is searched as given and Koina
    /// is never asked.
    /// </summary>
    [Test]
    public void PredictProteinsNotInLibraryAddsTheProteinsTheLibraryLacks()
    {
        string folder = Path.Combine(_directory, "notinlibrary");
        Directory.CreateDirectory(folder);
        var proteins = Proteins(150);
        // P00100 also holds P00000's first peptide, so that peptide is predicted again
        string sharedPeptide = proteins[0].BaseSequence[..12];
        proteins[100] = new Protein(sharedPeptide + proteins[100].BaseSequence[12..], proteins[100].Accession);
        string fasta = WriteProteins(folder, proteins);
        var everything = PredictFrom(proteins, new CannedProsit(), out _);
        var run = SyntheticDiaRun.Plant(everything, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true);
        string mzml = WriteRunMzml(folder, run);
        // The library holds the first 100 proteins. One of its targets also names P00101, as a shared peptide does, and one
        // of its decoys names P00102 with no prefix, so the 49 others are only in the FASTA
        var lacked = proteins.Skip(100).Select(p => p.Accession).Where(a => a != "P00101").ToHashSet();
        string given = Path.Combine(folder, "given.msl");
        var givenEntries = PredictFrom(proteins.Take(100).ToList(), new CannedProsit(), out var givenResult);
        givenEntries.First(e => !e.IsDecoy && e.ProteinAccession == "P00001").ProteinAccession += "|P00101";
        givenEntries.First(e => e.IsDecoy).ProteinAccession = "P00102";
        // The given library is on another iRT scale than the model's, as one on the Biognosys kit's scale or from another
        // tool is, and a .msl does not say which
        static double OtherScale(double modelIrt) => 0.8 * modelIrt - 20;
        foreach (var e in givenEntries)
            e.RetentionTime = OtherScale(e.RetentionTime);
        MslLibrary.Save(given, givenEntries);
        string Search(bool predict, CannedProsit models, string name, params string[] databases)
        {
            string output = Path.Combine(folder, name, "Task1");
            Directory.CreateDirectory(output);
            new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { PredictProteinsNotInLibrary = predict }) { PredictionModels = () => (models.Intensity, models.Irt) }
                .RunTask(output, databases.Select(d => new DbForTask(d, false)).ToList(), [mzml], "Task1");
            return output;
        }
        List<string> Accessions(string output)
        {
            var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
            table.LoadResults();
            return table.Results.Where(r => r.Label == "T").SelectMany(r => r.ProteinAccession.Split('|')).ToList();
        }

        var on = new CannedProsit();
        string withLacked = Search(predict: true, on, "on", given, fasta);
        string merged = Path.Combine(withLacked, DiaLibrarySearchTask.LibraryWithPredictedProteinsFileName);
        Assert.That(File.Exists(merged));
        var modelIrt = everything.DistinctBy(e => e.FullSequence).ToDictionary(e => e.FullSequence, e => e.RetentionTime);
        using (var library = MslLibrary.LoadIndexOnly(merged))
        {
            var entries = Enumerable.Range(0, library.PrecursorCount).Select(i => library.GetEntry(i, includeFragments: false)!).ToList();
            var targets = entries.Where(e => !e.IsDecoy).ToList();
            Assert.That(targets.SelectMany(e => e.ProteinAccession.Split('|')).Distinct(), Is.EquivalentTo(proteins.Select(p => p.Accession)),
                "the given library's proteins and the 49 it lacked");
            Assert.That(library.DecoyCount, Is.GreaterThan(givenResult.DecoyPrecursors), "the lacked proteins came with their decoys");
            Assert.That(targets.Where(e => e.FullSequence == sharedPeptide).Select(e => e.ProteinAccession), Is.Not.Empty.And.All.EqualTo("P00000"),
                "where both libraries hold an entry, the given one is kept");
            var givenSequences = givenEntries.Select(e => e.FullSequence).ToHashSet();
            var predicted = entries.Where(e => !givenSequences.Contains(e.FullSequence) && modelIrt.ContainsKey(e.FullSequence)).ToList();
            Assert.That(predicted.Count(e => !e.IsDecoy), Is.GreaterThan(50));
            Assert.That(predicted.Select(e => e.RetentionTime - OtherScale(modelIrt[e.FullSequence])), Has.All.InRange(-0.05, 0.05),
                "the predicted proteins' times are put on the given library's scale");
        }
        Assert.That(Accessions(withLacked).Count(lacked.Contains), Is.GreaterThan(0), "the lacked proteins' peptides are found");
        Assert.That(File.ReadAllText(Path.Combine(withLacked, "results.txt")), Does.Contain("given.msl, as given, with the 49 protein-database proteins it names no target of predicted")
            .And.Contain("their iRT put on the library's scale by a fit to "));

        var off = new CannedProsit();
        string asGiven = Search(predict: false, off, "off", given, fasta);
        Assert.That(off.Calls, Is.Zero, "Koina is not asked");
        Assert.That(File.Exists(Path.Combine(asGiven, DiaLibrarySearchTask.LibraryWithPredictedProteinsFileName)), Is.False);
        Assert.That(Accessions(asGiven), Has.None.Matches<string>(lacked.Contains));

        var nothingLacked = new CannedProsit();
        string libraryOnly = Search(predict: true, nothingLacked, "libraryOnly", given);
        string ownProteins = Search(predict: true, nothingLacked, "ownProteins", given, WriteProteins(Directory.CreateDirectory(Path.Combine(folder, "own")).FullName, proteins.Take(100)));
        Assert.That(nothingLacked.Calls, Is.Zero, "with no database, or no protein the library lacks, Koina is not asked");
        Assert.That(new[] { libraryOnly, ownProteins }.Select(o => File.Exists(Path.Combine(o, DiaLibrarySearchTask.LibraryWithPredictedProteinsFileName))), Has.All.False);
    }

    /// <summary>
    /// The fit onto a given library's iRT scale uses only the targets with a time on both sides: one the model cannot
    /// predict, or one the library holds no time for, is left out rather than failing the fit. Too few for a fit (20):
    /// PredictProteinsNotInLibrary is refused with what to do, not run with two scales in one library.
    /// </summary>
    [Test]
    public void PredictedTimesArePutOnTheLibraryScaleFromTimesBothSidesHaveOrRefused()
    {
        // The library's scale is 2 x the model's + 5; PEPTIDE3K has no time in the library, and the model cannot time PEPTIDE7K
        var libraryIrt = Enumerable.Range(0, 30).ToDictionary(i => $"PEPTIDE{i}K", i => i == 3 ? double.NaN : 2.0 * i + 5);
        Func<IReadOnlyList<string>, IReadOnlyList<double>> model =
            sequences => sequences.Select(s => s == "PEPTIDE7K" ? double.NaN : double.Parse(s[7..^1], CultureInfo.InvariantCulture)).ToList();
        var entries = new List<MslLibraryEntry> { new() { RetentionTime = 10 }, new() { RetentionTime = double.NaN } };
        var map = DiaLibrarySearchTask.PutOntoLibraryIrt(entries, libraryIrt, model);
        Assert.That(map.AnchorCount, Is.EqualTo(28));
        Assert.That(entries[0].RetentionTime, Is.EqualTo(25).Within(0.01));
        Assert.That(entries[1].RetentionTime, Is.NaN, "an entry with no time keeps none");

        var tooFew = libraryIrt.Take(21).ToDictionary(kv => kv.Key, kv => kv.Value);
        var e = Assert.Throws<MetaMorpheusException>(() => DiaLibrarySearchTask.PutOntoLibraryIrt([], tooFew, model));
        Assert.That(e!.Message, Does.Contain("cannot be put on its iRT scale").And.Contain("Turn it off to search the library as given"));
    }

    /// <summary>
    /// The library's digestion stops at the longest peptide the models take (30 for Prosit 2025), though MetaMorpheus's
    /// default maximum length is unlimited: nothing longer is asked of Koina or counted as not predicted.
    /// </summary>
    [Test]
    public void NoPeptideLongerThanTheModelsTakeIsAskedFor()
    {
        var models = new CannedProsit();

        var entries = PredictFrom(Proteins(5, pieceLength: 20), models, out var result);

        Assert.That(models.Sent["peptide_sequences"].Select(p => CannedProsit.Residues(p.ToString())).Max(p => p.Length), Is.EqualTo(20), "the 40-residue joins of two pieces are not digested");
        Assert.That(result.NotPredicted, Is.Zero);
        Assert.That(entries.Where(e => !e.IsDecoy).Select(e => e.BaseSequence.Length).Distinct(), Is.EqualTo(new[] { 20 }));
    }

    /// <summary>
    /// The library's collision energy, precursor charges and fragmentation reach Koina as the search sets them, none of
    /// them the defaults (NCE 27, charges 2 and 3, HCD): a value dropped on the way would go unseen, and mzLib sends HCD
    /// for a fragmentation it is not given.
    /// </summary>
    [Test]
    public void TheEnergyChargesAndFragmentationReachKoina()
    {
        var models = new CannedProsit();

        PredictFrom(Proteins(5), models, out _, commonParameters: new CommonParameters(dissociationType: DissociationType.CID),
            parameters: new DiaLibrarySearchTaskParameters { LibraryNce = 30, LibraryPrecursorCharges = [2, 3, 4] });

        Assert.Multiple(() =>
        {
            Assert.That(models.Sent["collision_energies"].Select(v => (double)v).Distinct(), Is.EqualTo(new[] { 30.0 }));
            Assert.That(models.Sent["precursor_charges"].Select(v => (int)v).Distinct().Order(), Is.EqualTo(new[] { 2, 3, 4 }));
            Assert.That(models.Sent["fragmentation_types"].Select(v => (string)v!).Distinct(), Is.EqualTo(new[] { "CID" }));
        });
    }

    /// <summary>Reversed decoys, for a digestion the permuter refuses: mzLib's DECOY_ and the target's accession.</summary>
    [Test]
    public void ReversedDecoysCanBeAskedFor()
    {
        var entries = PredictFrom(Proteins(5), new CannedProsit(), out var result, parameters: new DiaLibrarySearchTaskParameters { LibraryDecoys = DiaLibraryDecoys.Reversed });

        var decoys = entries.Where(e => e.IsDecoy).ToList();
        Assert.That(decoys, Is.Not.Empty);
        Assert.That(decoys.Select(e => e.ProteinAccession), Has.All.Matches<string>(a => Regex.IsMatch(a, @"^DECOY_P\d{5}$")));
        Assert.That(result.DecoyPrecursors, Is.EqualTo(decoys.Count));
    }

    /// <summary>
    /// A contaminant protein is a target of the library too, and gets a permuted decoy like any other (the permuter itself
    /// refuses a contaminant, so the task hands it a plain copy).
    /// </summary>
    [Test]
    public void AContaminantGetsAPermutedDecoyToo()
    {
        var proteins = Proteins(3);
        proteins.Add(new Protein(Proteins(1, seed: 11)[0].BaseSequence, "Q99999", isContaminant: true));

        var entries = PredictFrom(proteins, new CannedProsit(), out _);

        Assert.That(entries.Where(e => !e.IsDecoy).Select(e => e.ProteinAccession), Does.Contain("Q99999"));
        Assert.That(entries.Where(e => e.IsDecoy).Select(e => e.ProteinAccession), Does.Contain("DECOY_Q99999_f1"));
    }

    /// <summary>A digestion the permuter cannot pair (here a semi-specific one) is refused before Koina is asked, saying what to set instead.</summary>
    [Test]
    public void ADigestionThePermuterRefusesSaysToUseReversedDecoys()
    {
        var models = new CannedProsit();
        var semi = new CommonParameters(digestionParams: new DigestionParams(searchModeType: CleavageSpecificity.Semi));

        var e = Assert.Throws<MetaMorpheusException>(() => PredictFrom(Proteins(3), models, out _, commonParameters: semi))!;

        Assert.That(e.Message, Does.Contain("LibraryDecoys = \"Reversed\""));
        Assert.That(models.Calls, Is.Zero);
    }

    /// <summary>Writes a run as &lt;name&gt;.mzML in a folder of its own, with the settings file a user puts beside it when lines are given.</summary>
    private static string WriteRun(string folder, string name, SyntheticDiaRun run, params string[] ownSettings)
    {
        string own = Directory.CreateDirectory(Path.Combine(folder, name)).FullName;
        string mzml = Path.Combine(own, name + ".mzML");
        File.Move(WriteRunMzml(own, run), mzml);
        if (ownSettings.Length > 0)
            File.WriteAllLines(Path.ChangeExtension(mzml, ".toml"), ownSettings);
        return mzml;
    }

    /// <summary>Searches runs against one database, Koina answered by <paramref name="models"/>, and returns the output folder.</summary>
    private static string SearchRuns(string folder, string name, CannedProsit models, string database, string[] runs, DiaLibrarySearchTaskParameters? parameters = null,
        CommonParameters? commonParameters = null)
    {
        string output = Path.Combine(folder, name, "Task1");
        Directory.CreateDirectory(output);
        new DiaLibrarySearchTask(parameters ?? new DiaLibrarySearchTaskParameters())
        {
            PredictionModels = () => (models.Intensity, models.Irt), CommonParameters = commonParameters ?? new CommonParameters()
        }.RunTask(output, [new DbForTask(database, false)], runs.ToList(), "Task1");
        return output;
    }

    private static List<(string FullSequence, int Charge, bool IsDecoy)> Precursors(IEnumerable<MslLibraryEntry> entries) =>
        entries.Select(e => (e.FullSequence, e.ChargeState, e.IsDecoy)).ToList();

    private static List<MslLibraryEntry> EntriesOf(string output, string fileName)
    {
        using var library = MslLibrary.LoadIndexOnly(Path.Combine(output, fileName));
        return Enumerable.Range(0, library.PrecursorCount).Select(i => library.GetEntry(i, includeFragments: false)!).ToList();
    }

    /// <summary>
    /// Runs digested differently, each saying so in the toml beside it, are each searched against a library of their own
    /// digestion. From one FASTA, a trypsin run and an elastase run get a library each. The trypsin run's rows are what it
    /// gets searched alone, so neither its library nor its FDR sees the other digestion; the elastase run's peptides are
    /// found; and protein groups are inferred once, from both digestions' peptides. The permuter refuses elastase|P, so that
    /// library alone has reversed decoys, with a warning; a protein's decoys from the two libraries are still one protein's.
    /// </summary>
    [Test]
    public void RunsDigestedDifferentlyEachGetTheirOwnPredictedLibrary()
    {
        string folder = Path.Combine(_directory, "twoproteases");
        Directory.CreateDirectory(folder);
        var proteins = Proteins(150);
        string fasta = WriteProteins(folder, proteins);
        var tryptic = PredictFrom(proteins, new CannedProsit(), out _);
        var elastic = PredictFrom(proteins, new CannedProsit(), out _, new CommonParameters(digestionParams: new DigestionParams("elastase|P", maxMissedCleavages: 15)),
            new DiaLibrarySearchTaskParameters { LibraryDecoys = DiaLibraryDecoys.Reversed });
        string trypsinRun = WriteRun(folder, "trypsinRun", SyntheticDiaRun.Plant(tryptic, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true));
        string elastaseRun = WriteRun(folder, "elastaseRun", SyntheticDiaRun.Plant(elastic, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 40) == 1, withMs1: true),
            "DigestionAgent = \"elastase|P\"", "MaxMissedCleavages = 15");

        string both = "";
        var warnings = WarningsOf(() => both = SearchRuns(folder, "both", new CannedProsit(), fasta, [trypsinRun, elastaseRun]));
        string alone = SearchRuns(folder, "alone", new CannedProsit(), fasta, [trypsinRun]);

        Assert.That(Directory.GetFiles(both, "*.msl").Select(Path.GetFileName), Is.EquivalentTo(new[] { "DiaPredictedLibrary_trypsin.msl", "DiaPredictedLibrary_elastase_P.msl" }));
        Assert.That(Precursors(EntriesOf(both, "DiaPredictedLibrary_trypsin.msl")), Is.EquivalentTo(Precursors(tryptic)));
        Assert.That(Precursors(EntriesOf(both, "DiaPredictedLibrary_elastase_P.msl")), Is.EquivalentTo(Precursors(elastic)));
        Assert.That(Directory.GetFiles(alone, "*.msl").Select(Path.GetFileName), Is.EqualTo(new[] { DiaLibrarySearchTask.PredictedLibraryFileName }),
            "runs that share a digestion share one library, under its usual name");
        Assert.That(warnings, Has.Some.Contains("elastaseRun.mzML (elastase|P): No .msl library was given").And.Some.Contains("DiaPredictedLibrary_elastase_P.msl"));
        var reversedWarnings = warnings.Where(w => w.Contains("Permuted decoys cannot be made")).ToList();
        Assert.That(reversedWarnings, Has.Count.EqualTo(1));
        Assert.That(reversedWarnings[0], Does.StartWith("elastaseRun.mzML (elastase|P): "));

        string[] RowsOf(string output, string run) => File.ReadAllLines(Path.Combine(output, "AllDiaPrecursors.tsv")).Where(line => line.Contains(run)).ToArray();
        Assert.That(RowsOf(both, "trypsinRun"), Is.Not.Empty.And.EqualTo(RowsOf(alone, "trypsinRun")));
        var table = new DiaPrecursorFile(Path.Combine(both, "AllDiaPrecursors.tsv"));
        table.LoadResults();
        var trypticSequences = tryptic.Select(e => e.FullSequence).ToHashSet();
        var elasticFound = table.Results.Where(r => r.FileName.Contains("elastaseRun") && r.Label == "T").Select(r => r.FullSequence).ToHashSet();
        Assert.That(elasticFound, Is.SubsetOf(elastic.Where(e => !e.IsDecoy).Select(e => e.FullSequence)));
        Assert.That(elasticFound.Count(s => !trypticSequences.Contains(s)), Is.GreaterThan(100), "peptides only elastase makes are found");

        string[] groups = File.ReadAllLines(Path.Combine(both, "AllDiaProteinGroups.tsv"));
        var trypticFound = table.Results.Where(r => r.FileName.Contains("trypsinRun") && r.Label == "T").Select(r => r.FullSequence).ToHashSet();
        Assert.That(groups.Count(g => g.Split('\t', '|').Any(trypticFound.Contains) && g.Split('\t', '|').Any(s => elasticFound.Contains(s) && !trypticSequences.Contains(s))),
            Is.GreaterThan(20), "one protein group holds its peptides from both digestions");

        string results = File.ReadAllText(Path.Combine(both, "results.txt"));
        Assert.That(results, Does.Contain("trypsinRun.mzML (trypsin): Library: DiaPredictedLibrary_trypsin.msl, predicted from the protein databases (150 proteins)"));
        Assert.That(results, Does.Contain("elastaseRun.mzML (elastase|P): Library: DiaPredictedLibrary_elastase_P.msl, predicted from the protein databases (150 proteins)"));
        Assert.That(Regex.Matches(results, @"(permuted|reversed) decoy precursors").Select(m => m.Groups[1].Value), Is.EqualTo(new[] { "permuted", "reversed" }));
        Assert.That(results, Does.Contain("in 2 groups: trypsinRun.mzML (trypsin); elastaseRun.mzML (elastase|P)."));
        Assert.That(File.ReadAllText(Path.Combine(alone, "results.txt")), Does.Not.Contain("groups: "));

        // With no q-value cut-off, the groups written include the decoys'
        string everyGroup = SearchRuns(folder, "everyGroup", new CannedProsit(), fasta, [trypsinRun, elastaseRun], commonParameters: new CommonParameters(filterThreshold: 1));
        var decoyProteins = FileReader.ReadFile<ProteinGroupFromTsvFile>(Path.Combine(everyGroup, "AllDiaProteinGroups.tsv")).Results
            .Where(g => g.DecoyContaminantTarget == "D").SelectMany(g => g.ProteinGroupName.Split('|')).ToList();
        Assert.That(decoyProteins, Is.Not.Empty.And.Unique.And.All.Match(@"^DECOY_P\d{5}_f1$"), "one decoy protein per target protein, whichever library its decoys are in");
    }

    /// <summary>
    /// Every protease mzLib ships, and custom ones of each kind the permuter cannot serve, gives a library with about a decoy
    /// per target: permuted where that can be done, reversed where it cannot. The custom elastase is the quiet case: it has no
    /// rule the permuter refuses, but it cleaves at so many residues that permuting leaves most peptides without a decoy.
    /// </summary>
    [Test]
    public void AnyProteaseGetsALibraryWithADecoyForAboutEveryTarget()
    {
        (string Name, string Motif, string Specificity)[] customs =
        [
            ("testElastaseWithoutRule", "I|,S|,L|,V|,N|,T|,K|,A|,G|,Y|,Q|,R|,F|,D|", "full"), ("testDibasic", "KR|,RR|", "full"),
            ("testNotBeforeD", "K[D]|,R[D]|", "full"), ("testSemi", "K|,R|", "semi"),
        ];
        string file = Path.Combine(_directory, "customProteases.tsv");
        File.WriteAllLines(file, customs.Select(c => $"{c.Name}\t{c.Motif}\t{c.Specificity}\t\t\t").Prepend("Name\tMotif\tSpecificity\tPSI-MS Accession\tPSI-MS Name\tCleavage Modification"));
        var random = new Random(3);
        var proteins = Enumerable.Range(0, 40).Select(i => new Protein("M" + new string(Enumerable.Range(0, 300).Select(_ => "ACDEFGHIKLMNPQRSTVWY"[random.Next(20)]).ToArray()), $"P{i:D5}")).ToList();
        var reversed = new List<string>();
        try
        {
            ProteaseDictionary.LoadAndMergeCustomProteases(file);
            foreach (var protease in ProteaseDictionary.Dictionary.Values.ToList())
            {
                // Whole proteins and seeds are refused instead: AFileWhoseLibraryCannotBePredictedIsRefusedBeforeKoinaIsAsked
                if (protease.Name is "top-down" or "peptidomics" or "singleN" or "singleC")
                    continue;
                // A protease that cleaves at most residues needs missed cleavages to give a peptide of 7 at all
                var digestion = new DigestionParams(protease.Name, maxMissedCleavages: 8, minPeptideLength: 7, maxPeptideLength: 12);
                var decoys = DiaLibrarySearchTask.CannotPermute(proteins, digestion) is null ? DiaLibraryDecoys.Permuted : DiaLibraryDecoys.Reversed;
                if (decoys == DiaLibraryDecoys.Reversed)
                    reversed.Add(protease.Name);

                var entries = PredictFrom(proteins, new CannedProsit(), out var result, new CommonParameters(digestionParams: digestion),
                    new DiaLibrarySearchTaskParameters { LibraryDecoys = decoys, LibraryPrecursorCharges = [2] });

                // Motifs of several residues are rare in random sequence, too rare to hold a share to
                if (result.TargetPrecursors > 50)
                    Assert.That(result.DecoyPrecursors, Is.GreaterThan(0.8 * result.TargetPrecursors), $"{protease.Name}: {result}");
            }
        }
        finally
        {
            foreach (var (name, _, _) in customs)
                ProteaseDictionary.Dictionary.Remove(name);
        }

        Assert.That(reversed, Is.SupersetOf(customs.Select(c => c.Name)).And.SupersetOf(new[] { "elastase|P", "trypsin|P", "chymotrypsin|P", "Lys-C|P", "non-specific", "StcE" }));
        Assert.That(new[] { "trypsin", "Arg-C", "Asp-N", "Glu-C", "Lys-N" }, Has.None.Matches<string>(reversed.Contains), "what can be permuted still is");
    }

    /// <summary>
    /// A library is predicted for every digestion and fragmentation the files ask for, not only every protease: here one
    /// run allows no missed cleavage and another is CID. The three hold the same run, so what they find in common is counted
    /// and listed as a peptide once.
    /// </summary>
    [Test]
    public void EachDigestionAndFragmentationGetsALibraryAndASharedPeptideIsListedOnce()
    {
        string folder = Path.Combine(_directory, "oneproteasethreelibraries");
        Directory.CreateDirectory(folder);
        var proteins = Proteins(150);
        string fasta = WriteProteins(folder, proteins);
        var run = SyntheticDiaRun.Plant(PredictFrom(proteins, new CannedProsit(), out _), e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true);
        string[] runs = [WriteRun(folder, "plain", run), WriteRun(folder, "noMissed", run, "MaxMissedCleavages = 0"), WriteRun(folder, "cid", run, "DissociationType = \"CID\"")];
        var models = new CannedProsit();

        string output = SearchRuns(folder, "output", models, fasta, runs);

        var plain = EntriesOf(output, "DiaPredictedLibrary_trypsin.msl");
        var noMissed = EntriesOf(output, "DiaPredictedLibrary_trypsin_2.msl");
        var cid = EntriesOf(output, "DiaPredictedLibrary_trypsin_3.msl");
        Assert.That(plain.Select(e => e.BaseSequence.Length).Distinct(), Is.EquivalentTo(new[] { 12, 24 }), "both one-piece and whole proteins");
        Assert.That(noMissed.Select(e => e.BaseSequence.Length).Distinct(), Is.EqualTo(new[] { 12 }));
        Assert.That(cid.Select(e => e.DissociationType).Distinct(), Is.EqualTo(new[] { DissociationType.CID }));
        Assert.That(plain.Concat(noMissed).Select(e => e.DissociationType).Distinct(), Is.EqualTo(new[] { DissociationType.HCD }));
        Assert.That(models.Sent["fragmentation_types"].Select(v => v.ToString()).Distinct(), Is.EquivalentTo(new[] { "HCD", "CID" }));

        var precursorTable = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        precursorTable.LoadResults();
        var targets = precursorTable.Results.Where(r => r.Label == "T").ToList();
        Assert.That(targets.Select(r => r.FileName).Distinct().Count(), Is.EqualTo(3), "every run is searched");
        int distinct = targets.Select(r => (r.FullSequence, r.PrecursorCharge)).Distinct().Count();
        Assert.That(distinct, Is.LessThan(targets.Count));
        Assert.That(File.ReadAllText(Path.Combine(output, "results.txt")), Does.Contain($"All target precursors with q-value <= 0.01: {distinct}\r\n").Or.Contain($"All target precursors with q-value <= 0.01: {distinct}\n"));
        var peptideTable = new DiaPeptideFile(Path.Combine(output, "AllDiaPeptides.tsv"));
        peptideTable.LoadResults();
        Assert.That(peptideTable.Results.Where(r => r.Label == "T").Select(r => r.FullSequence), Is.Not.Empty.And.Unique);
    }

    /// <summary>
    /// Runs that share a protease share their global q-values, whatever else their files set, as in a DDA search. Here one
    /// run's toml sets something that puts it in a group of its own and changes nothing it finds, so every precursor and
    /// peptide row is the one the same runs give without it, its q-values and its quantities too. With a given library, a run
    /// of another protease is given between the two: it does not part them, and its q-values are its own.
    /// </summary>
    [TestCase(true, "MaxMissedCleavages = 3")]
    [TestCase(false, "DissociationType = \"CID\"")]
    public void RunsOfOneProteaseShareTheirGlobalQValues(bool libraryGiven, string ownSetting)
    {
        string folder = Directory.CreateDirectory(Path.Combine(_directory, "oneprotease" + libraryGiven)).FullName;
        var proteins = Proteins(150);
        var entries = PredictFrom(proteins, new CannedProsit(), out _);
        string database = libraryGiven ? Path.Combine(folder, "given.msl") : WriteProteins(folder, proteins);
        if (libraryGiven)
            MslLibrary.Save(database, entries);
        var runA = SyntheticDiaRun.Plant(entries, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, noisePeaksPerScan: 1500, withMs1: true);
        var runB = SyntheticDiaRun.Plant(entries, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 3) != 0, seed: 43, noisePeaksPerScan: 1500, withMs1: true);
        var runC = SyntheticDiaRun.Plant(entries, e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 5) != 0, seed: 44, noisePeaksPerScan: 1500, withMs1: true);
        string Search(string name, params string[] own)
        {
            string runs = Path.Combine(folder, name);
            string[] between = libraryGiven ? [WriteRun(runs, "runC", runC, "DigestionAgent = \"elastase|P\"")] : [];
            return SearchRuns(folder, name, new CannedProsit(), database, [WriteRun(runs, "runA", runA), .. between, WriteRun(runs, "runB", runB, own)]);
        }

        string together = Search("together"), apart = Search("apart", ownSetting);

        string[] Lines(string output, string file) => File.ReadAllLines(Path.Combine(output, file));
        string[] Totals(string output) => Lines(output, "results.txt").Where(line => line.StartsWith("All target ")).ToArray();
        Assert.That(string.Join("\n", Lines(apart, "results.txt")), Does.Contain(
            libraryGiven ? "in 3 groups: runA.mzML (trypsin); runB.mzML (trypsin); runC.mzML (elastase|P)." : "in 2 groups: runA.mzML (trypsin); runB.mzML (trypsin)."));
        Assert.That(string.Join("\n", Lines(apart, "results.txt")), Does.Contain("compare quantities within a group"), "each group chooses its own fragments");
        var table = new DiaPrecursorFile(Path.Combine(together, "AllDiaPrecursors.tsv"));
        table.LoadResults();
        bool OwnQValue(DiaPrecursorFromTsv row) => row.QValuePrecursorGlobal == row.QValuePrecursorRun;
        Assert.That(table.Results.Any(r => r.FileName != "runC.mzML" && r.Label == "T" && !OwnQValue(r)), "q-values over both runs are not one run's");
        var rowsC = table.Results.Where(r => r.FileName == "runC.mzML" && r.Label == "T").ToList();
        Assert.That(rowsC.Count > 0, Is.EqualTo(libraryGiven));
        Assert.That(rowsC.All(OwnQValue), "a protease's only run keeps its own q-values");
        Assert.That(Lines(apart, "AllDiaPrecursors.tsv"), Is.EqualTo(Lines(together, "AllDiaPrecursors.tsv")));
        Assert.That(Lines(apart, "AllDiaPeptides.tsv"), Is.EquivalentTo(Lines(together, "AllDiaPeptides.tsv")));
        Assert.That(Totals(apart), Is.Not.Empty.And.EqualTo(Totals(together)));
        // Given proteins, the tables in the search task's format hold both groups' rows, with the q-values the groups share
        if (!libraryGiven)
            SearchTablesHoldTheDiaTablesRows(apart);
    }

    /// <summary>
    /// A custom protease's name is free text, and two runs can share it and still need a library each. A '/' in it makes no
    /// folder: both libraries are in the task's output folder. A name too long for a path is cut short, and the number that
    /// tells the two libraries apart is kept.
    /// </summary>
    [TestCase("testLys/Arg", 1)]
    [TestCase("testLongName", 25)]
    public void ACustomProteaseOfAnyNameGivesEachLibraryItsOwnFile(string name, int repeats)
    {
        string protease = string.Concat(Enumerable.Repeat(name, repeats));
        string folder = Directory.CreateDirectory(Path.Combine(_directory, "anyname" + repeats)).FullName;
        string custom = Path.Combine(folder, "customProteases.tsv");
        File.WriteAllLines(custom, ["Name\tMotif\tSpecificity\tPSI-MS Accession\tPSI-MS Name\tCleavage Modification", protease + "\tK|,R|\tfull\t\t\t"]);
        var proteins = Proteins(150);
        string fasta = WriteProteins(folder, proteins);
        var run = SyntheticDiaRun.Plant(PredictFrom(proteins, new CannedProsit(), out _), e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true);
        string own = $"DigestionAgent = \"{protease}\"";
        string[] runs = [WriteRun(folder, "plain", run, own), WriteRun(folder, "noMissed", run, own, "MaxMissedCleavages = 0")];
        string output;
        try
        {
            ProteaseDictionary.LoadAndMergeCustomProteases(custom);
            // On a thread of its own, so that a search that never finds a free name fails this test and does not hang the suite
            var search = Task.Run(() => SearchRuns(folder, "output", new CannedProsit(), fasta, runs));
            Assert.That(search.Wait(TimeSpan.FromMinutes(2)), "the search ends (it takes seconds)");
            output = search.Result;
        }
        finally
        {
            ProteaseDictionary.Dictionary.Remove(protease);
        }

        string[] libraries = Directory.GetFiles(output, "*.msl", SearchOption.AllDirectories).OrderBy(l => l.EndsWith("_2.msl")).ToArray();
        Assert.That(libraries.Select(Path.GetDirectoryName), Is.EqualTo(new[] { output, output }), "both are in the output folder itself");
        Assert.That(libraries, Has.All.Length.LessThanOrEqualTo(PathSafety.DefaultMaxPath));
        string whole = "DiaPredictedLibrary_" + protease.Replace('/', '_');
        Assert.That(whole, Does.StartWith(Path.GetFileNameWithoutExtension(libraries[0])));
        Assert.That(libraries[1], Does.EndWith("_2.msl"));
        Assert.That(whole, Does.StartWith(Path.GetFileName(libraries[1])[..^"_2.msl".Length]));
        var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        table.LoadResults();
        Assert.That(table.Results.Where(r => r.Label == "T").Select(r => r.FileName).Distinct().Count(), Is.EqualTo(2), "each run is searched against its own");
    }

    /// <summary>
    /// With a library given, the proteins it lacks are predicted for each digestion, as a whole library is: the Lys-C|P run,
    /// which allows no missed cleavage, gets two pieces of a protein in one peptide only across a KP, and the trypsin run gets
    /// them all. Each run's library holds everything given, and the lacked proteins are found in both runs. Lys-C|P's decoys
    /// are reversed, beside the given library's permuted ones.
    /// </summary>
    [Test]
    public void TheProteinsAGivenLibraryLacksArePredictedForEachDigestion()
    {
        string folder = Directory.CreateDirectory(Path.Combine(_directory, "lackedperdigestion")).FullName;
        var proteins = Proteins(150);
        string fasta = WriteProteins(folder, proteins);
        var run = SyntheticDiaRun.Plant(PredictFrom(proteins, new CannedProsit(), out _), e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true);
        string given = Path.Combine(folder, "given.msl");
        var givenEntries = PredictFrom(proteins.Take(100).ToList(), new CannedProsit(), out _);
        MslLibrary.Save(given, givenEntries);
        var lacked = proteins.Skip(100).Select(p => p.Accession).ToHashSet();
        List<string> runs = [WriteRun(folder, "plain", run), WriteRun(folder, "lysC", run, "Protease = \"Lys-C|P\"", "MaxMissedCleavages = 0")];
        string output = Directory.CreateDirectory(Path.Combine(folder, "output", "Task1")).FullName;
        var models = new CannedProsit();
        var warnings = WarningsOf(() => new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { PredictProteinsNotInLibrary = true }) { PredictionModels = () => (models.Intensity, models.Irt) }
            .RunTask(output, [new DbForTask(given, false), new DbForTask(fasta, false)], runs, "Task1"));

        List<string> TwoPieces(string library)
        {
            var entries = EntriesOf(output, library);
            Assert.That(Precursors(givenEntries), Is.SubsetOf(Precursors(entries)), $"{library}: everything given is kept");
            var added = entries.Where(e => !e.IsDecoy && lacked.Contains(e.ProteinAccession)).Select(e => e.BaseSequence).ToList();
            Assert.That(added.Select(s => s.Length), Has.Some.EqualTo(12), library);
            return added.Where(s => s.Length == 24).ToList();
        }
        Assert.That(TwoPieces("DiaLibraryWithPredictedProteins_trypsin.msl"), Has.Some.Not.Contains("KP"));
        Assert.That(TwoPieces("DiaLibraryWithPredictedProteins_Lys-C_P.msl"), Has.All.Contains("KP"));
        Assert.That(warnings, Has.One.Contains("only the proteins it lacks are predicted for that protease"));
        var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        table.LoadResults();
        Assert.That(table.Results.Where(r => r.Label == "T" && lacked.Contains(r.ProteinAccession)).Select(r => r.FileName).Distinct().Count(), Is.EqualTo(2),
            "the lacked proteins are found in both runs");
    }

    /// <summary>
    /// Where a search's libraries hold both kinds of decoy, a reversed one's protein takes the permuted one's name, so a
    /// protein has one decoy. A given library's own names are kept: permuted already, or with no prefix.
    /// </summary>
    [TestCase("DECOY_P00001", "DECOY_P00001_f1")]
    [TestCase("DECOY_P00001_f1", "DECOY_P00001_f1")]
    [TestCase("DECOY_P00001_f2", "DECOY_P00001_f2")]
    [TestCase("P00001", "P00001")]
    [TestCase("P1", "P1")]
    [TestCase("DECOY_", "DECOY_")]
    public void AReversedDecoyProteinTakesThePermutedOnesName(string accession, string expected)
    {
        Assert.That(DiaLibrarySearchTask.PermutedDecoyAccession(accession), Is.EqualTo(expected));
    }

    /// <summary>
    /// A library is called too large by its size, whatever setting made it so, and by the memory free to build it in. The
    /// task asks before Koina does any work, and the same proteins with more memory free are predicted without a word.
    /// </summary>
    [Test]
    public void ALibraryTooLargeToBuildIsWarnedAboutBeforeKoinaIsAsked()
    {
        const long gb = 1L << 30;
        long large = DiaLibrarySearchTask.LargeLibraryPrecursors / 4;
        Assert.That(DiaLibrarySearchTask.LibrarySizeWarning(large - 1, charges: 2, 1000 * gb), Is.Null, "two charges, each with a decoy: four precursors a peptide");
        Assert.That(DiaLibrarySearchTask.LibrarySizeWarning(large, charges: 2, 1000 * gb), Does.Contain("about 20 million precursors").And.Contain("4 hours").And.Not.Contain("likely to fail"));
        Assert.That(DiaLibrarySearchTask.LibrarySizeWarning(large - 1, charges: 3, 1000 * gb), Is.Not.Null);
        Assert.That(DiaLibrarySearchTask.LibrarySizeWarning(1_000_000, charges: 2, 4 * gb), Does.Contain("4 GB free").And.Contain("likely to fail"));
        Assert.That(DiaLibrarySearchTask.LibrarySizeWarning(1_000_000, charges: 2, freeBytes: 0), Is.Null, "memory that cannot be read is not taken for none");

        string folder = Directory.CreateDirectory(Path.Combine(_directory, "toolarge")).FullName;
        var proteins = Proteins(150);
        string fasta = WriteProteins(folder, proteins);
        string mzml = WriteRun(folder, "run", SyntheticDiaRun.Plant(PredictFrom(proteins, new CannedProsit(), out _), e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true));
        List<string> Warnings(string name, long free)
        {
            var models = new CannedProsit();
            string output = Directory.CreateDirectory(Path.Combine(folder, name, "Task1")).FullName;
            int callsWhenWarned = 0;
            var warnings = WarningsOf(() => new DiaLibrarySearchTask { PredictionModels = () => (models.Intensity, models.Irt), FreeMemory = () => free }
                .RunTask(output, [new DbForTask(fasta, false)], [mzml], "Task1"), onWarning: w => { if (w.Contains("will be large")) callsWhenWarned = models.Calls; });
            Assert.That(callsWhenWarned, Is.Zero);
            return warnings;
        }
        Assert.That(Warnings("little", free: 1_000_000), Has.One.Contains("will be large"));
        Assert.That(Warnings("plenty", free: 1000 * gb), Has.None.Contains("will be large"));
    }

    private static string ProseOf(string output) => File.ReadAllText(Path.Combine(output, "AutoGeneratedManuscriptProse.txt"));

    /// <summary>
    /// The manuscript prose says what a reader needs to repeat a search from a FASTA: each library and how it was predicted,
    /// the settings each file was searched with (its own, where it has them, not the task's), the database's size, what the
    /// results are held to, a run that could not be searched, and the papers behind the prediction. mzLib still reads the
    /// spectra files from it.
    /// </summary>
    [Test]
    public void TheManuscriptProseDescribesASearchThatPredictsItsLibraries()
    {
        string folder = Directory.CreateDirectory(Path.Combine(_directory, "prose")).FullName;
        var proteins = Proteins(150);
        string fasta = WriteProteins(folder, proteins);
        var run = SyntheticDiaRun.Plant(PredictFrom(proteins, new CannedProsit(), out _), e => !e.IsDecoy && SyntheticDiaRun.Bucket(e, 4) != 0, withMs1: true);
        var nothing = SyntheticDiaRun.Build(20, _ => false);
        string[] runs = [WriteRun(folder, "plain", run), WriteRun(folder, "tight", run, "ProductMassTolerance = \"±12.0000 PPM\""), WriteRun(folder, "noMissed", run, "MaxMissedCleavages = 0"),
            WriteRun(folder, "empty", nothing)];

        string output = SearchRuns(folder, "output", new CannedProsit(), fasta, runs);

        string prose = ProseOf(output);
        Assert.That(prose, Does.Contain("Library: DiaPredictedLibrary_trypsin.msl, predicted from the protein databases (150 proteins)").And.Contain("Library: DiaPredictedLibrary_trypsin_2.msl"));
        Assert.That(prose, Does.Contain("plain.mzML, tight.mzML, empty.mzML (trypsin): protease = trypsin; maximum missed cleavages = 2; minimum peptide length = 7; maximum peptide length = unspecified; "));
        Assert.That(prose, Does.Contain("noMissed.mzML (trypsin): protease = trypsin; maximum missed cleavages = 0; "));
        Assert.That(prose, Does.Contain("fixed modifications = Carbamidomethyl on C").And.Contain("variable modifications = Oxidation on M; ").And.Contain("dissociation type = HCD; "));
        Assert.That(prose, Does.Contain("precursor mass tolerance = ±5.0000 PPM; product mass tolerance = ±20.0000 PPM (plain.mzML, empty.mzML); precursor mass tolerance = ±5.0000 PPM; product mass tolerance = ±12.0000 PPM (tight.mzML). "));
        Assert.That(prose, Does.Contain("The combined search database contained 150 non-decoy protein entries including 0 contaminant sequences. "));
        Assert.That(prose, Does.Contain("Precursors are reported at a q-value of at most 0.01 both in their run and across the runs, and peptides"));
        Assert.That(prose, Does.Contain("Protein groups were inferred by parsimony"));
        Assert.That(prose, Does.Contain("empty.mzML could not be searched: "));
        foreach (string doi in new[] { "10.1038/s41592-019-0426-7", "10.1101/2025.11.07.687302", "10.1038/s41467-025-64870-5" })
            Assert.That(prose, Does.Contain("https://doi.org/" + doi));
        Assert.That(Readers.InternalResults.MetaMorpheusProseFile.LocateInDirectory(output)!.SpectraFilePaths, Is.EqualTo(runs));
    }

    /// <summary>
    /// With a library given and no proteins, the prose claims nothing the search did not use: no protease, modifications,
    /// protein groups or prediction papers. The library is named with its SHA-256, as every database is.
    /// </summary>
    [Test]
    public void TheManuscriptProseOfAGivenLibraryNamesItByItsContent()
    {
        var (mzml, library, _) = WriteInputs("givenprose");

        string prose = ProseOf(SearchRuns(Path.GetDirectoryName(mzml)!, "output", new CannedProsit(), library, [mzml]));

        Assert.That(prose, Does.Contain($"Library: {Path.GetFileName(library)}, as given: ").And.Contain("The following search settings were used: minimum peptide length = 7; "));
        Assert.That(prose, Does.Contain("across the runs, and peptides").And.Not.Contain("protease = ").And.Not.Contain("modifications = ").And.Not.Contain("Protein groups were").And.Not.Contain("doi.org"));
        string sha = Convert.ToHexString(System.Security.Cryptography.SHA256.HashData(File.ReadAllBytes(library))).ToLowerInvariant();
        Assert.That(prose, Does.Contain($"(SHA-256 {sha}, {new FileInfo(library).Length} bytes)"));
    }

    /// <summary>
    /// A digestion or fragmentation one file sets that no library can be predicted for is refused before Koina is asked for
    /// any library, rather than after the other files' libraries have been predicted.
    /// </summary>
    [TestCase("DissociationType = \"ETD\"", "ETD")]
    [TestCase("DigestionAgent = \"singleN\"", "seeds")]
    [TestCase("MinPeptideLength = 31", "gives no peptide")]
    public void AFileWhoseLibraryCannotBePredictedIsRefusedBeforeKoinaIsAsked(string ownSetting, string said)
    {
        string folder = Directory.CreateDirectory(Path.Combine(_directory, "refused" + said.Length)).FullName;
        string fasta = WriteProteins(folder, Proteins(5));
        var run = SyntheticDiaRun.Build(20, _ => true);
        string[] runs = [WriteRun(folder, "plain", run), WriteRun(folder, "own", run, ownSetting)];
        var models = new CannedProsit();

        var e = Assert.Throws<MetaMorpheusException>(() => SearchRuns(folder, "output", models, fasta, runs))!;

        Assert.That(e.Message, Does.Contain(said));
        Assert.That(models.Calls, Is.Zero);
    }

    /// <summary>
    /// A file's own product and precursor mass tolerances take the place of the task's FragmentTolerancePpm and
    /// Ms1TolerancePpm for that file alone, in its calibration and its search. The engine's tolerances are in ppm, so one in
    /// daltons is refused, not ignored.
    /// </summary>
    [Test]
    public void AFilesOwnTolerancesAreUsedForThatFile()
    {
        var (mzml, library, run) = WriteInputs("owntolerances");
        string folder = Path.GetDirectoryName(mzml)!;
        string own = WriteRun(folder, "own", run, "ProductMassTolerance = \"±12.0000 PPM\"", "PrecursorMassTolerance = \"±7.0000 PPM\"");

        string output = SearchRuns(folder, "output", new CannedProsit(), library, [mzml, own]);

        var rows = File.ReadAllLines(Path.Combine(output, "DiaCalibrationSummary.tsv")).Skip(1).Select(line => line.Split('\t')).ToDictionary(cells => cells[0], cells => (Ms1: cells[7], Fragment: cells[8]));
        Assert.That(rows["owntolerances.mzML"], Is.EqualTo(("5", "20")));
        Assert.That(rows["own.mzML"], Is.EqualTo(("7", "12")));
        // The same file searched with those tolerances on the task
        File.Delete(Path.ChangeExtension(own, ".toml"));
        string onTheTask = SearchRuns(folder, "onTheTask", new CannedProsit(), library, [own], new DiaLibrarySearchTaskParameters { FragmentTolerancePpm = 12, Ms1TolerancePpm = 7 });
        string[] CalibrationOf(string folderOfTask) => File.ReadAllLines(Path.Combine(folderOfTask, "DiaIrtCalibration.tsv")).Where(line => line.StartsWith("own.mzML")).ToArray();
        Assert.That(CalibrationOf(output), Is.Not.Empty.And.EqualTo(CalibrationOf(onTheTask)));

        string daltons = WriteRun(folder, "daltons", run, "ProductMassTolerance = \"±0.5000 Absolute\"");
        var e = Assert.Throws<MetaMorpheusException>(() => SearchRuns(folder, "refused", new CannedProsit(), library, [daltons]))!;
        Assert.That(e.Message, Does.Contain("daltons.mzML").And.Contain("ppm"));
    }

    /// <summary>
    /// A given library is searched as it is, but a file's own peptide lengths keep its precursors for that file alone, and a
    /// file whose own protease is not the task's is warned about, since the library's peptides do not change with it.
    /// </summary>
    [Test]
    public void WithALibraryAFilesOwnPeptideLengthsApplyToItAndItsOwnProteaseIsWarnedAbout()
    {
        var (mzml, library, run) = WriteInputs("ownlengths", edit: entries =>
        {
            // Build adds each target, then its decoy; every other pair is lengthened to 16, before its K
            for (int i = 0; i < entries.Count; i += 4)
                foreach (var entry in new[] { entries[i], entries[i + 1] })
                    entry.FullSequence = entry.BaseSequence = entry.BaseSequence[..^1] + new string('A', 16 - entry.BaseSequence.Length) + entry.BaseSequence[^1..];
        });
        string folder = Path.GetDirectoryName(mzml)!;
        string own = WriteRun(folder, "own", run, "MinPeptideLength = 16", "DigestionAgent = \"Glu-C\"");

        string output = "";
        var warnings = WarningsOf(() => output = SearchRuns(folder, "output", new CannedProsit(), library, [mzml, own]));

        var table = new DiaPrecursorFile(Path.Combine(output, "AllDiaPrecursors.tsv"));
        table.LoadResults();
        int[] LengthsOf(string name) => table.Results.Where(r => r.FileName.Contains(name)).Select(r => r.FullSequence.Length).Distinct().ToArray();
        Assert.That(LengthsOf("ownlengths"), Has.Length.GreaterThan(1).And.Contain(16));
        Assert.That(LengthsOf("own.mzML"), Is.EqualTo(new[] { 16 }));
        Assert.That(File.ReadAllText(Path.Combine(output, "results.txt")), Does.Contain("own.mzML (Glu-C): Library precursors outside the search's peptide lengths (at least 16 residues)"));
        Assert.That(warnings, Has.Some.Contains("own.mzML (Glu-C)").And.Contains("as it is"));
    }

    /// <summary>
    /// Only the permuter's own refusal says to use reversed decoys. An mzLib failure after the decoys are made (here in the
    /// prediction; in use, a modification mzLib's own dictionary lacks) is not blamed on them: it reaches the user as it is.
    /// </summary>
    [Test]
    public void AnMzLibFailureAfterTheDecoysAreMadeIsNotBlamedOnThem()
    {
        var models = new CannedProsit { Failure = new MzLibUtil.MzLibException("a modification mzLib does not know") };

        var e = Assert.Catch(() => PredictFrom(Proteins(3), models, out _));

        Assert.That(e, Is.SameAs(models.Failure));
    }

    /// <summary>
    /// Koina refusing the inputs wholesale (more than mzLib lets it refuse one by one: here every one) is not reported as a
    /// network failure, though mzLib's refusal is an <see cref="HttpRequestException"/>: it reaches the user as it is, with
    /// the server's reason, and no advice about network access.
    /// </summary>
    [Test]
    public void KoinaRefusingTheInputsIsNotReportedAsTheNetwork()
    {
        var models = new CannedProsit { Failure = new KoinaInputRejectedException("Koina refused the request", "unsupported modification") };

        var e = Assert.Catch(() => PredictFrom(Proteins(30), models, out _));

        Assert.That(e, Is.SameAs(models.Failure));
    }

    /// <summary>
    /// Koina unreachable: nothing is left to search, so the task fails, saying the library needs network access to Koina and
    /// that an .msl library can be given instead, and writes no library.
    /// </summary>
    [Test]
    public void UnreachableKoinaFailsTheTaskSayingWhatItNeeds()
    {
        string folder = Path.Combine(_directory, "unreachable");
        Directory.CreateDirectory(folder);
        string fasta = WriteProteins(folder, Proteins(5));
        string mzml = WriteRunMzml(folder, SyntheticDiaRun.Build(20, _ => true));
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var models = new CannedProsit { Failure = new HttpRequestException("Koina is unreachable") };

        var e = Assert.Throws<MetaMorpheusException>(() =>
            new DiaLibrarySearchTask { PredictionModels = () => (models.Intensity, models.Irt) }.RunTask(output, [new DbForTask(fasta, false)], [mzml], "Task1"))!;

        Assert.That(e.Message, Does.Contain(HTTP.ModelsURL).And.Contain("network").And.Contain(".msl"));
        Assert.That(e.InnerException, Is.InstanceOf<HttpRequestException>());
        Assert.That(File.Exists(Path.Combine(output, DiaLibrarySearchTask.PredictedLibraryFileName)), Is.False);
    }

    /// <summary>
    /// What the model cannot predict for is refused before Koina is asked, read from the model's own limits: fragmentation
    /// other than its own (HCD or CID for Prosit 2025), charges outside its range, a digestion that is not a protease's, and
    /// an energy that is not one.
    /// </summary>
    [TestCase("rna", "protease")]
    [TestCase("nocharges", "charge")]
    [TestCase("charge7", "charge")]
    [TestCase("nce0", "NCE")]
    public void WhatTheModelCannotPredictForIsRefused(string setting, string said)
    {
        var model = new CannedProsit().Intensity;
        var commonParameters = setting switch
        {
            "rna" => new CommonParameters(digestionParams: new RnaDigestionParams()),
            _ => new CommonParameters(),
        };
        var parameters = setting switch
        {
            "nocharges" => new DiaLibrarySearchTaskParameters { LibraryPrecursorCharges = [] },
            "charge7" => new DiaLibrarySearchTaskParameters { LibraryPrecursorCharges = [2, 7] },
            "nce0" => new DiaLibrarySearchTaskParameters { LibraryNce = 0 },
            _ => new DiaLibrarySearchTaskParameters(),
        };

        Assert.That(DiaLibrarySearchTask.PredictionUnsupported(commonParameters, parameters, model), Does.Contain(said));
        Assert.That(DiaLibrarySearchTask.PredictionUnsupported(new CommonParameters(), new DiaLibrarySearchTaskParameters(), model), Is.Null, "the defaults can be predicted");
        Assert.That(DiaLibrarySearchTask.PredictionUnsupported(new CommonParameters(dissociationType: DissociationType.CID), new DiaLibrarySearchTaskParameters(), model), Is.Null);
    }

    /// <summary>The task refuses an unpredictable search before asking Koina, and says to give it an .msl library instead.</summary>
    [Test]
    public void TheTaskRefusesAnUnpredictableSearchBeforeAskingKoina()
    {
        string folder = Path.Combine(_directory, "etd");
        Directory.CreateDirectory(folder);
        string fasta = WriteProteins(folder, Proteins(5));
        string mzml = WriteRunMzml(folder, SyntheticDiaRun.Build(20, _ => true));
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var models = new CannedProsit();
        var task = new DiaLibrarySearchTask { CommonParameters = new CommonParameters(dissociationType: DissociationType.ETD), PredictionModels = () => (models.Intensity, models.Irt) };

        var e = Assert.Throws<MetaMorpheusException>(() => task.RunTask(output, [new DbForTask(fasta, false)], [mzml], "Task1"))!;

        Assert.That(e.Message, Does.Contain("ETD").And.Contain(".msl"));
        Assert.That(models.Calls, Is.Zero);
    }

    /// <summary>With neither a library nor proteins to predict one from, the task says it needs one or the other.</summary>
    [Test]
    public void WithNeitherALibraryNorProteinsTheTaskSaysWhatItNeeds()
    {
        string folder = Path.Combine(_directory, "nothing");
        Directory.CreateDirectory(folder);
        string mzml = WriteRunMzml(folder, SyntheticDiaRun.Build(20, _ => true));
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);

        var e = Assert.Throws<MetaMorpheusException>(() => new DiaLibrarySearchTask().RunTask(output, [], [mzml], "Task1"))!;

        Assert.That(e.Message, Does.Contain(".msl").And.Contain("protein database"));
    }

    /// <summary>
    /// Given a library, the task predicts nothing, whatever protein database comes with it, and results.txt says so: only
    /// the library's spectra are searched, and the protein database adds none.
    /// </summary>
    [Test]
    public void WithALibraryNothingIsPredicted()
    {
        string folder = Path.Combine(_directory, "given");
        Directory.CreateDirectory(folder);
        var run = SyntheticDiaRun.Build(100, e => !e.IsDecoy, withMs1: true);
        string mzml = WriteRunMzml(folder, run);
        string library = run.WriteLibrary(folder);
        string fasta = WriteProteins(folder, Proteins(5));
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var models = new CannedProsit { Failure = new HttpRequestException("Koina is unreachable") };

        new DiaLibrarySearchTask { PredictionModels = () => (models.Intensity, models.Irt) }
            .RunTask(output, [new DbForTask(library, false), new DbForTask(fasta, false)], [mzml], "Task1");

        Assert.That(models.Calls, Is.Zero);
        Assert.That(File.Exists(Path.Combine(output, DiaLibrarySearchTask.PredictedLibraryFileName)), Is.False);
        string results = File.ReadAllText(Path.Combine(output, "results.txt"));
        Assert.That(results, Does.Not.Contain(DiaLibrarySearchTask.PredictedLibraryFileName));
        Assert.That(results, Does.Contain($"Library: {Path.GetFileName(library)}, as given: {run.Library.Count(e => !e.IsDecoy)} target and {run.Library.Count(e => e.IsDecoy)} decoy precursors. " +
            "Only its spectra are searched; the protein databases add none."));
    }

    /// <summary>
    /// A library with no decoys gives the search nothing to estimate an FDR from. It is refused once, before any run is
    /// calibrated (not run by run, as each calibration found it), saying what to give instead. PredictProteinsNotInLibrary
    /// does not get it past: the decoys predicted with the added proteins are theirs, and say nothing of the given targets.
    /// It is refused before Koina is asked.
    /// </summary>
    [TestCase(false)]
    [TestCase(true)]
    public void ALibraryWithoutDecoysIsRefusedOnceSayingWhatToGiveInstead(bool predictProteinsNotInLibrary)
    {
        string folder = Path.Combine(_directory, "nodecoys" + predictProteinsNotInLibrary);
        Directory.CreateDirectory(folder);
        var run = SyntheticDiaRun.Build(50, _ => true, withDecoys: false);
        string mzml = WriteRunMzml(folder, run);
        string library = run.WriteLibrary(folder);
        string output = Path.Combine(folder, "output", "Task1");
        Directory.CreateDirectory(output);
        var models = new CannedProsit();
        var task = new DiaLibrarySearchTask(new DiaLibrarySearchTaskParameters { PredictProteinsNotInLibrary = predictProteinsNotInLibrary })
            { PredictionModels = () => (models.Intensity, models.Irt) };
        var databases = new List<DbForTask> { new(library, false) };
        if (predictProteinsNotInLibrary)
            databases.Add(new DbForTask(WriteProteins(folder, Proteins(20)), false));
        MetaMorpheusException? e = null;

        var warnings = WarningsOf(() => e = Assert.Throws<MetaMorpheusException>(() => task.RunTask(output, databases, [mzml], "Task1")));

        Assert.That(e!.Message, Does.Contain($"{Path.GetFileName(library)} holds no decoys").And.Contain("protein database"));
        Assert.That(models.Calls, Is.Zero, "refused before Koina is asked");
        Assert.That(warnings, Has.None.Contains("is skipped"), "refused once, not run by run");
    }
}

/// <summary>
/// Live: a small library through the real Prosit 2025 models on Koina, with the task's default modifications
/// (carbamidomethyl on C fixed, oxidation on M variable), so MetaMorpheus's own modifications are shown to reach Prosit.
/// Skipped when Koina cannot be reached.
/// </summary>
[TestFixture]
[Category("ExternalService")]
[Category("Koina")]
[ExcludeFromCodeCoverage]
public class DiaPredictedLibraryLiveTests
{
    [Test]
    public void ASmallLibraryIsPredictedThroughKoina()
    {
        var (intensity, irt) = DiaLibrarySearchTask.KoinaModels();
        var fixedModifications = GlobalVariables.AllModsKnown.Where(m => m.IdWithMotif == "Carbamidomethyl on C" && m.ModificationType == "Common Fixed").Take(1).ToList();
        var variableModifications = GlobalVariables.AllModsKnown.Where(m => m.IdWithMotif == "Oxidation on M" && m.ModificationType == "Common Variable").Take(1).ToList();
        List<MslLibraryEntry> entries;
        PredictionClients.SpectralLibraryGeneration.MslLibraryBuildResult result;
        try
        {
            entries = DiaLibrarySearchTask.PredictLibraryEntries([new Protein("MSLPDKAGTCVLVEGDRPYVLNSR", "P1")], new CommonParameters(), new DiaLibrarySearchTaskParameters(), DiaLibraryDecoys.Permuted,
                fixedModifications, variableModifications, intensity, irt, out result);
        }
        catch (MetaMorpheusException e) when (e.InnerException is (HttpRequestException and not KoinaInputRejectedException) or OperationCanceledException)
        {
            // Koina refusing what MetaMorpheus sends is the failure this test is here to catch, not an outage
            Assert.Ignore($"Koina unavailable: {e.Message}");
            return;
        }

        Assert.That(fixedModifications, Has.Count.EqualTo(1));
        Assert.That(result.TargetPrecursors, Is.GreaterThan(0));
        Assert.That(entries.Where(e => !e.IsDecoy), Has.All.Matches<MslLibraryEntry>(e => e.MatchedFragmentIons.Count > 0 && double.IsFinite(e.RetentionTime)));
        Assert.That(entries.Where(e => !e.IsDecoy && e.BaseSequence == "AGTCVLVEGDR").Select(e => e.FullSequence), Has.All.Contain("Carbamidomethyl").And.Not.Empty,
            "MetaMorpheus's carbamidomethyl reaches Prosit");
        Assert.That(entries.Where(e => !e.IsDecoy && e.BaseSequence.StartsWith("MSLPDK")).Select(e => e.FullSequence), Has.Some.Contain("Oxidation"),
            "and its variable oxidation");
        Assert.That(entries.Where(e => e.IsDecoy).Select(e => e.ProteinAccession), Has.All.StartWith("DECOY_P1_f1"));
    }
}
