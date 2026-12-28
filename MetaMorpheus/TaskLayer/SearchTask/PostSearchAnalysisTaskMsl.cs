using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;
using Chromatography.RetentionTimeCalibration;
using EngineLayer;
using MassSpectrometry;
using MzLibUtil;
using Omics.SpectralMatch.MslSpectralLibrary;
using PredictionClients.Koina.Client;
using PredictionClients.Koina.SupportedModels.RetentionTimeModels;
using PredictionClients.SpectralLibraryGeneration;
using Readers.SpectralLibrary;

namespace TaskLayer
{
    /// <summary>
    /// Updates an <c>.msl</c> spectral library as <c>.msl</c>, with every time it adds on the library's own scale.
    ///
    /// The <c>.msp</c> update stores each spectrum's scan time in minutes, which means nothing outside the
    /// run it came from. Here every step is mzLib's (1.0.600):
    /// <list type="number">
    ///   <item>Spectra: <see cref="MslLibrary.UpdateAndSave"/> with the search's best spectrum per precursor and
    ///   no time, so it decides only which spectrum to keep and keeps each time and its status.</item>
    ///   <item>Times: <see cref="MslLibrary.UpdateRetentionTimesAndSave"/> with every confident PSM, grouped by
    ///   raw file. Each file is calibrated against Prosit 2025's predictions, and its times then fill, confirm or
    ///   challenge the stored ones.</item>
    ///   <item>Predicted times: <see cref="MslPredictedRetentionTimes.Assign"/> in
    ///   <see cref="MslPredictedIrtMode.FillMissing"/> mode, for entries that have never been measured.</item>
    /// </list>
    /// A library with decoys is not updated (<see cref="WhyNotUpdated"/>).
    /// Steps 2 and 3 work on the iRT scale the library's times are already on (<see cref="MslTimeScale"/>): Prosit 2025's,
    /// the Biognosys kit's, another tool's. A library with no times takes Prosit's. Run minutes are no scale, as each run
    /// has its own, so a library that holds any is given no times: it never ends up holding two scales.
    /// Steps 2 and 3 ask Koina, a third-party web service. Each either finishes or writes nothing, so when
    /// Koina fails the library written is the one the last finished step left, the search keeps all its other
    /// results, and results.txt says what happened. The search's times did not go in, so the same files can
    /// update the library again. The library keeps no record of which files it has seen, so a file that did
    /// update it must not be fed to it twice.
    /// </summary>
    public partial class PostSearchAnalysisTask
    {
        /// <summary>Sequences sent to the iRT predictor in one call; Stop is checked between calls.</summary>
        internal const int MslPredictionChunkSize = 5_000;

        /// <summary>At most this many of the library's timed targets are predicted to find the scale its times are on.</summary>
        private const int MslScaleTargets = 1_000;

        /// <summary>
        /// Stands in for the Koina iRT predictor when set, so tests can run the <c>.msl</c> update without the
        /// network: iRT for each full sequence given, in order, NaN where there is none. Null in production.
        /// </summary>
        internal Func<IReadOnlyList<string>, IReadOnlyList<double>> IrtPredictor { get; set; }

        /// <summary>
        /// The spectral library to update as <c>.msl</c>: the one library given, when it is an <c>.msl</c>.
        /// Null otherwise, and the update writes <c>.msp</c> as before.
        /// </summary>
        internal string SingleMslLibraryPath()
        {
            var libraries = (Parameters.DatabaseFilenameList ?? new List<EngineLayer.DatabaseLoading.DbForTask>())
                .Where(p => p.IsSpectralLibrary).Select(p => p.FilePath).ToList();
            if (libraries.Count == 1 && MslFileTypeHandler.IsMslFile(libraries[0]))
                return libraries[0];
            if (libraries.Any(MslFileTypeHandler.IsMslFile))
                Warn($"An .msl library is updated as .msl only when it is the one spectral library given; these {libraries.Count} libraries are written together as .msp.");
            return null;
        }

        /// <summary>
        /// Updates the <c>.msl</c> library at <paramref name="libraryPath"/> from <paramref name="psms"/> (the
        /// search's confident target PSMs) and writes it to the output folder. Returns its path, or null when
        /// Stop was pressed or the library is one that is not updated.
        /// </summary>
        internal string UpdateMslLibrary(string libraryPath, IReadOnlyList<SpectralMatch> psms)
        {
            if (WhyNotUpdated(libraryPath) is string why)
            {
                Warn(why);
                Parameters.SearchTaskResults.AddTaskSummaryText(why);
                return null;
            }
            Status("Updating the .msl spectral library...", Parameters.SearchTaskId);
            var report = new MslUpdateReport();
            string stamp = DateTime.Now.ToString("yyyy-MM-dd-HH-mm-ss", CultureInfo.InvariantCulture);
            string outputPath = Path.Combine(Parameters.OutputFolder, $"updateSpectralLibrary_{stamp}.msl");
            string spectraPath = Path.Combine(Parameters.OutputFolder, $"updateSpectralLibrary_{stamp}_spectra.msl.partial");
            string timesPath = Path.Combine(Parameters.OutputFolder, $"updateSpectralLibrary_{stamp}_times.msl.partial");
            try
            {
                // 1. Spectra. The best match per precursor, as the .msp update picks it, without its time.
                // UpdateAndSave keeps it only when it has more matched ions than the library's spectrum, so a tie
                // keeps the library's; the .msp update gives a tie to the search.
                Dictionary<(string, int), SpectralMatch> best = psms
                    .Where(p => p.BioPolymerWithSetModsMonoisotopicMass.HasValue)
                    .GroupBy(p => (p.FullSequence, p.ScanPrecursorCharge))
                    .ToDictionary(g => g.Key, g => g.MaxBy(p => p.Score));
                var spectra = best.Values.Select(p =>
                {
                    var spectrum = p.ToLibrarySpectrum();
                    spectrum.RetentionTime = null;
                    return spectrum;
                }).ToList();

                Dictionary<(string, int), MslLibraryEntry> before;
                using (var library = MslLibrary.Load(libraryPath))
                {
                    before = EntriesFor(library.GetAllEntries(), best.Keys);
                    report.Spectra = library.UpdateAndSave(spectra, spectraPath);
                }
                string current = spectraPath;

                // 2. Times, and 3. predicted times for entries never measured: both from Koina's predictions.
                Func<IReadOnlyList<string>, IReadOnlyList<double>> predictIrt = null;
                MslTimeScale scale = null;
                if (GlobalVariables.AnalyteType != AnalyteType.Peptide)
                    report.TimesNotUpdated = $"Prosit predicts peptides, and this is a {GlobalVariables.AnalyteType} search";
                else
                {
                    predictIrt = MslIrtPredictor(report);
                    var runs = psms
                        .GroupBy(p => p.FullFilePath)
                        .Select(g => new MslRunObservations(Path.GetFileNameWithoutExtension(g.Key),
                            g.Select(p => new MslRunPsm(p.FullSequence, p.BaseSequence, p.ScanPrecursorCharge, p.ScanRetentionTime)).ToList()))
                        .ToList();
                    try
                    {
                        using var library = MslLibrary.Load(current);
                        var targets = library.GetAllEntries().ToList();
                        scale = MslTimeScale.Of(targets, predictIrt, out string reason);
                        if (scale is null)
                        {
                            report.TimesNotUpdated = reason;
                            Warn($"No retention times, measured or predicted, were added to the library: {reason}. " +
                                "The spectra were updated, and the library keeps the times it had.");
                        }
                        else
                        {
                            report.Scale = scale;
                            predictIrt = scale.Convert(predictIrt);
                            var predictLongPeptideIrt = LongPeptideIrtPredictor(KnownIrt(targets), report);
                            Status("Updating library retention times...", Parameters.SearchTaskId);
                            report.Times = library.UpdateRetentionTimesAndSave(runs, predictIrt, timesPath, predictLongPeptideIrt, scale.Options);
                            current = timesPath;
                        }
                    }
                    catch (OperationCanceledException) when (GlobalVariables.StopLoops)
                    {
                        return null;
                    }
                    catch (Exception e)
                    {
                        report.TimesNotUpdated = $"{e.GetType().Name}: {e.Message}";
                        Warn($"The library's retention times were not updated: {report.TimesNotUpdated}. The spectra were; " +
                            "this search's times did not go in, so these files can update the library again.");
                    }
                }
                if (GlobalVariables.StopLoops)
                    return null;

                List<MslLibraryEntry> entries;
                using (var library = MslLibrary.Load(current))
                    entries = library.GetAllEntries().ToList();

                // A predictor that just failed is not asked again: an outage would cost its timeout twice.
                if (predictIrt is not null && report.PredictorFailed)
                    report.PredictionsNotGiven = "the predictor was unavailable";
                else if (predictIrt is not null && scale is null)
                    report.PredictionsNotGiven = "the scale of the library's own times is not known";
                else if (predictIrt is not null)
                {
                    try
                    {
                        // Chronologer is mapped with the times step 2 just gave, not the ones it started from.
                        entries = MslPredictedRetentionTimes.Assign(entries, predictIrt, MslPredictedIrtMode.FillMissing,
                            out var predicted, LongPeptideIrtPredictor(KnownIrt(entries), report));
                        report.Predicted = predicted;
                    }
                    catch (OperationCanceledException) when (GlobalVariables.StopLoops)
                    {
                        return null;
                    }
                    catch (Exception e)
                    {
                        report.PredictionsNotGiven = $"{e.GetType().Name}: {e.Message}";
                        Warn($"Entries without a retention time were not given a predicted one: {report.PredictionsNotGiven}. " +
                            "The next update gives them one.");
                    }
                    if (GlobalVariables.StopLoops)
                        return null;
                }

                report.DissociationTypesSet = LabelSearchSpectra(entries, before, best);
                MslLibrary.Save(outputPath, entries);
                FinishedWritingFile(outputPath, new List<string> { Parameters.SearchTaskId });
                Parameters.SearchTaskResults.AddTaskSummaryText(report.Describe(outputPath));
                return outputPath;
            }
            finally
            {
                File.Delete(spectraPath);
                File.Delete(timesPath);
            }
        }

        /// <summary>
        /// Why this library is left as it is, or null when it can be updated. A library with decoys is for DIA searches, which
        /// estimate their false matches from them, and that holds only when targets and decoys were made the same way. The
        /// search has measured targets and no decoys to go with them, and a DIA search could not tell.
        /// </summary>
        private static string WhyNotUpdated(string libraryPath)
        {
            using var library = MslLibrary.LoadIndexOnly(libraryPath);
            return library.DecoyCount == 0 ? null :
                $"The spectral library {Path.GetFileName(libraryPath)} was not updated: it holds {library.DecoyCount} {(library.DecoyCount == 1 ? "decoy" : "decoys")}, " +
                "as a library for DIA searches does, and measured spectra beside its decoys would give those searches false results. " +
                "To keep this search's spectra, update a library without decoys, or write a new one (\"Write spectral library\").";
        }

        /// <summary>
        /// The iRT predictor for both steps: Koina's Prosit 2025 (or <see cref="IrtPredictor"/>). Each full sequence
        /// is asked once per update, and at most <see cref="MslPredictionChunkSize"/> are sent in one call, with Stop
        /// checked between calls. An outage propagates as the predictor throws it.
        /// </summary>
        private Func<IReadOnlyList<string>, IReadOnlyList<double>> MslIrtPredictor(MslUpdateReport report)
        {
            Func<IReadOnlyList<string>, IReadOnlyList<double>> predict = IrtPredictor;
            if (predict is null)
            {
                // As many requests in flight as the spectral-angle step allows (MaxConcurrentPredictionRequests).
                var model = new Prosit2025iRT40PTM(maxNumberOfBatchesPerRequest: MaxConcurrentPredictionRequests);
                report.Model = $"{model.ModelName} at {HTTP.ModelsURL}";
                predict = MslPredictedRetentionTimes.FromKoina(model);
            }

            var known = new Dictionary<string, double>(StringComparer.Ordinal);
            return sequences =>
            {
                var needed = sequences.Where(s => !known.ContainsKey(s)).Distinct(StringComparer.Ordinal).ToList();
                foreach (string[] chunk in needed.Chunk(MslPredictionChunkSize))
                {
                    if (GlobalVariables.StopLoops)
                        throw new OperationCanceledException("Stop was pressed.");
                    Status($"Predicting retention times for {needed.Count} peptides...", Parameters.SearchTaskId);
                    IReadOnlyList<double> values;
                    try
                    {
                        values = predict(chunk);
                        if (values is null || values.Count != chunk.Length)
                            throw new InvalidOperationException(
                                $"The iRT predictor returned {values?.Count.ToString() ?? "null"} values for {chunk.Length} sequences.");
                    }
                    catch
                    {
                        // Failed, or answered wrongly: either way it is not asked again in this update
                        report.PredictorFailed = true;
                        throw;
                    }
                    for (int i = 0; i < chunk.Length; i++)
                    {
                        known[chunk[i]] = double.IsFinite(values[i]) ? values[i] : double.NaN;
                        report.Requested++;
                        if (!double.IsFinite(values[i]))
                            report.WithoutPrediction++;
                    }
                }
                return sequences.Select(s => known[s]).ToArray();
            };
        }

        /// <summary>
        /// Chronologer, run locally and mapped onto the iRT of <paramref name="knownIrt"/>, for unmodified peptides of
        /// 31-50 residues (beyond Prosit's 30). It is fitted only when such a peptide needs it. When it cannot be
        /// (fewer than 20 known peptides) or fails, those peptides have no prediction, and the report says why.
        /// </summary>
        private static Func<IReadOnlyList<string>, IReadOnlyList<double>> LongPeptideIrtPredictor(
            Dictionary<string, double> knownIrt, MslUpdateReport report)
        {
            Func<IReadOnlyList<string>, IReadOnlyList<double>> fitted = null;
            bool failed = false;
            return sequences =>
            {
                try
                {
                    if (fitted is null && !failed)
                    {
                        fitted = MslPredictedRetentionTimes.ChronologerOnIrtScale(knownIrt);
                        report.LongPeptidePredictorUsed = true;
                    }
                    if (fitted is not null)
                        return fitted(sequences);
                }
                catch (Exception e)
                {
                    failed = true;
                    report.LongPeptidePredictorNotUsed = $"{e.GetType().Name}: {e.Message}";
                }
                return Enumerable.Repeat(double.NaN, sequences.Count).ToArray();
            };
        }

        /// <summary>Each target's iRT, by full sequence: what Chronologer is mapped onto the library's scale with.</summary>
        private static Dictionary<string, double> KnownIrt(IEnumerable<MslLibraryEntry> entries)
        {
            var known = new Dictionary<string, double>(StringComparer.Ordinal);
            foreach (var e in entries)
                if (!e.RtIsCalibrated && double.IsFinite(e.RetentionTime))
                    known.TryAdd(e.FullSequence, e.RetentionTime);
            return known;
        }

        /// <summary>
        /// The iRT scale a library's times are on, as a curve from the predictor's iRT to the library's. An <c>.msl</c> does
        /// not record whose iRT it holds, so the curve is fitted to the library's own times against the predictor's for the
        /// same peptides.
        /// </summary>
        private sealed class MslTimeScale
        {
            /// <summary>Predicted iRT to library time; null when the library is on the predictor's scale.</summary>
            private IrtCalibrationModel _fromPredicted;

            /// <summary>For results.txt; null when the library is on the predictor's scale.</summary>
            public string Description { get; private init; }

            /// <summary>
            /// mzLib's thresholds, which are in Prosit 2025's iRT, in the library's units: each distance is stretched as the
            /// scale is. The defaults when the library is on the predictor's scale.
            /// </summary>
            public MslRetentionTimeUpdateOptions Options { get; private init; } = new();

            /// <summary>The predictor with its values on the library's scale.</summary>
            public Func<IReadOnlyList<string>, IReadOnlyList<double>> Convert(Func<IReadOnlyList<string>, IReadOnlyList<double>> predictIrt) =>
                _fromPredicted is null ? predictIrt : sequences => predictIrt(sequences)
                    .Select(irt => double.IsFinite(irt) ? _fromPredicted.ToIrt(new RtMinutes(irt)).Value : double.NaN).ToArray();

            /// <summary>
            /// The scale of these targets' times; the predictor's when none has a time. Null, with the reason, when any is in
            /// run minutes, when they follow no single scale, or when too few can be predicted to tell.
            /// </summary>
            public static MslTimeScale Of(IReadOnlyList<MslLibraryEntry> targets,
                Func<IReadOnlyList<string>, IReadOnlyList<double>> predictIrt, out string reason)
            {
                reason = null;
                var timed = targets.Where(e => double.IsFinite(e.RetentionTime)).ToList();
                if (timed.Count == 0)
                    return new MslTimeScale();
                int minutes = timed.Count(e => e.RtIsCalibrated);
                if (minutes > 0)
                {
                    reason = $"{minutes} of the library's {timed.Count} times {(minutes == 1 ? "is" : "are")} in run minutes, which mean nothing outside the run they came from. " +
                        "For the library to take new times, clear them, or replace them with predicted iRT (mzLib's MslPredictedRetentionTimes, ReplaceAll)";
                    return null;
                }

                // At most MslScaleTargets of them, spread over the sequences in order
                var predictable = timed.DistinctBy(e => e.FullSequence)
                    .Where(e => e.BaseSequence.Length <= MslPredictedRetentionTimes.MaximumIrtPredictorLength)
                    .OrderBy(e => e.FullSequence, StringComparer.Ordinal).ToList();
                int stride = predictable.Count / MslScaleTargets + 1;
                var asked = predictable.Where((_, i) => i % stride == 0).ToList();
                IReadOnlyList<double> predicted = predictIrt(asked.Select(e => e.FullSequence).ToList());
                var pairs = asked.Select((e, i) => (Predicted: predicted[i], Stored: e.RetentionTime))
                    .Where(p => double.IsFinite(p.Predicted)).OrderBy(p => p.Predicted).ToList();

                // As many as mzLib asks of a raw file. A curve through fewer can be tens of iRT off.
                var defaults = new MslRetentionTimeUpdateOptions();
                if (pairs.Count < defaults.MinimumAnchors)
                {
                    reason = $"only {pairs.Count} of the library's timed targets have a predicted iRT, and {defaults.MinimumAnchors} are needed to find the scale its times are on";
                    return null;
                }
                // The predicted iRT goes in the "minutes" slot, as in mzLib's ChronologerOnIrtScale
                IrtCalibrationModel curve = IrtCalibration.Fit(pairs.Select(p => (new RtMinutes(p.Predicted), new Irt(p.Stored))).ToList(),
                    new IrtCalibrationOptions(MinimumBinShare: 0));
                double InLibrary(double irt) => curve.ToIrt(new RtMinutes(irt)).Value;

                // The same limit as for a raw file: times that scatter more than this about the curve are not on it. Checked
                // before the scale is taken for Prosit's, as two scales mixed can average out to it.
                int first = (int)(0.05 * (pairs.Count - 1)), last = (int)(0.95 * (pairs.Count - 1));
                double low = pairs[first].Predicted, high = pairs[last].Predicted;
                double lowTime = InLibrary(low), highTime = InLibrary(high);
                double stretch = (highTime - lowTime) / (high - low);
                if (!(curve.ResidualSd <= defaults.MaxResidualSd * stretch))
                {
                    reason = "the library's times follow no single iRT scale";
                    return null;
                }

                // On the predictor's scale when the curve stays, all through the middle 90% of the targets, as close to the
                // predicted time as mzLib asks of two times that agree
                if (pairs.Skip(first).Take(last - first + 1).All(p => Math.Abs(InLibrary(p.Predicted) - p.Predicted) <= defaults.AgreementTolerance))
                    return new MslTimeScale();
                return new MslTimeScale
                {
                    _fromPredicted = curve,
                    Description = string.Create(CultureInfo.InvariantCulture,
                        $"a predicted iRT of {low:F0} is {lowTime:F0} there, and {high:F0} is {highTime:F0}"),
                    Options = defaults with
                    {
                        MaxResidualSd = defaults.MaxResidualSd * stretch,
                        AgreementTolerance = defaults.AgreementTolerance * stretch,
                        StrongDisagreement = defaults.StrongDisagreement * stretch,
                        PredictionTolerance = defaults.PredictionTolerance * stretch,
                        LongPeptidePredictionTolerance = defaults.LongPeptidePredictionTolerance * stretch,
                        DoublePeakGap = defaults.DoublePeakGap * stretch,
                        StreakSpan = defaults.StreakSpan * stretch,
                        PredictionOffsetByLength = defaults.PredictionOffsetByLength.Select(o => o * stretch).ToArray(),
                        TiebreakFarFromPrediction = defaults.TiebreakFarFromPrediction * stretch,
                        TiebreakNearPrediction = defaults.TiebreakNearPrediction * stretch,
                    },
                };
            }
        }

        /// <summary>The library's target entries for <paramref name="keys"/>, before the update.</summary>
        private static Dictionary<(string, int), MslLibraryEntry> EntriesFor(IEnumerable<MslLibraryEntry> entries,
            IEnumerable<(string, int)> keys)
        {
            var wanted = keys.ToHashSet();
            var found = new Dictionary<(string, int), MslLibraryEntry>();
            foreach (var e in entries)
                if (wanted.Contains((e.FullSequence, e.ChargeState)))
                    found.TryAdd((e.FullSequence, e.ChargeState), e);
            return found;
        }

        /// <summary>
        /// Gives each spectrum this search added or replaced the dissociation type of its raw file, which
        /// <see cref="MslLibrary.UpdateAndSave"/> leaves unknown, and its proteins when the library names none for it, as a new
        /// library has them; a spectrum the library kept keeps its own. A spectrum is this search's when the library had none
        /// for its precursor, or had a different one. Returns how many were given a type, not counting Unknown.
        /// </summary>
        private int LabelSearchSpectra(List<MslLibraryEntry> entries, Dictionary<(string, int), MslLibraryEntry> before,
            Dictionary<(string, int), SpectralMatch> best)
        {
            int set = 0;
            foreach (var entry in entries)
            {
                var key = (entry.FullSequence, entry.ChargeState);
                if (!best.TryGetValue(key, out var psm))
                    continue;
                if (before.TryGetValue(key, out var original) && SameFragments(entry, original))
                    continue;
                if (string.IsNullOrEmpty(entry.ProteinAccession))
                    entry.ProteinAccession = ProteinAccessionsOf(psm);
                entry.DissociationType = DissociationTypeOf(psm.FullFilePath);
                if (entry.DissociationType != DissociationType.Unknown)
                    set++;
            }
            return set;
        }

        private static bool SameFragments(MslLibraryEntry a, MslLibraryEntry b)
        {
            if (a.MatchedFragmentIons.Count != b.MatchedFragmentIons.Count)
                return false;
            for (int i = 0; i < a.MatchedFragmentIons.Count; i++)
                if (a.MatchedFragmentIons[i].Mz != b.MatchedFragmentIons[i].Mz
                    || a.MatchedFragmentIons[i].Intensity != b.MatchedFragmentIons[i].Intensity)
                    return false;
            return true;
        }

        /// <summary>
        /// The dissociation type a raw file was searched with. Unknown for Autodetect, which is decided per scan and
        /// not recorded on a PSM, and for Custom, which names no type.
        /// </summary>
        private DissociationType DissociationTypeOf(string rawFilePath)
        {
            var parameters = FileSpecificParameters?.FirstOrDefault(f => f.FileName == rawFilePath).Parameters ?? CommonParameters;
            return parameters.DissociationType is DissociationType.Autodetect or DissociationType.Custom
                ? DissociationType.Unknown
                : parameters.DissociationType;
        }

        /// <summary>The proteins of a match, as an <c>.msl</c> library names them.</summary>
        private static string ProteinAccessionsOf(SpectralMatch psm) => string.Join('|', psm.BestMatchingBioPolymersWithSetMods
            .Select(h => h.SpecificBioPolymer.Parent.Accession).Distinct());

        /// <summary>What the <c>.msl</c> update did, for results.txt.</summary>
        private sealed class MslUpdateReport
        {
            public string Model = "a substitute predictor";
            public MslUpdateResult Spectra;
            public MslTimeScale Scale;
            public MslRetentionTimeUpdateResult Times;
            public string TimesNotUpdated;
            public MslPredictedIrtResult Predicted;
            public string PredictionsNotGiven;
            public string LongPeptidePredictorNotUsed;
            public int Requested, WithoutPrediction, DissociationTypesSet;
            public bool PredictorFailed, LongPeptidePredictorUsed;

            public string Describe(string outputPath)
            {
                var text = new StringBuilder();
                text.Append($"Spectral library updated as .msl: {Path.GetFileName(outputPath)}. Spectra: {Spectra.AddedCount} added, " +
                    $"{Spectra.ReplacedCount} replaced, {Spectra.RetainedCount} kept; {DissociationTypesSet} given their file's dissociation type. It holds no decoys, so a DIA library search refuses it.");

                if (Times is not null)
                {
                    var notCalibrated = Times.Runs.Where(r => !r.Calibrated).ToList();
                    text.Append($" Retention times (iRT from {Model}): {Times.Runs.Count - notCalibrated.Count} of {Times.Runs.Count} files calibrated");
                    if (notCalibrated.Count > 0)
                        text.Append(" (not: " + string.Join(", ", notCalibrated.Select(r => $"{r.RunName}, {r.Gate}")) + ")");
                    text.Append($"; {Times.Filled + Times.FilledChallenged} filled, {Times.Confirmed} confirmed, {Times.Challenged} challenged, " +
                        $"{Times.ReplacedSecondStrike + Times.ReplacedTiebreak} replaced" +
                        (Times.OnlyConfirmations ? "; this search disagreed with the library too often, so it only confirmed times" : "") + ".");
                    if (notCalibrated.Count < Times.Runs.Count)
                        text.Append(" Do not update this library with the same files again: it does not record them, and their times would confirm themselves.");
                }
                else
                    text.Append($" Retention times not updated: {TimesNotUpdated}.");

                if (Scale?.Description is not null && (Times is not null || Predicted is not null))
                    text.Append($" The times added were converted to the library's own iRT scale ({Scale.Description}).");

                if (Predicted is not null)
                    text.Append($" Predicted times given to {Predicted.FromIrtPredictor + Predicted.FromLongPeptidePredictor} " +
                        $"entries never measured; {Predicted.NoPrediction} have none.");
                else if (PredictionsNotGiven is not null)
                    text.Append($" No predicted times given: {PredictionsNotGiven}.");

                if (Requested > 0)
                    text.Append($" {Requested} peptides sent to the predictor, {WithoutPrediction} without a prediction.");
                if (LongPeptidePredictorNotUsed is not null && !LongPeptidePredictorUsed)
                    text.Append($" Chronologer (peptides of 31-50 residues) not used: {LongPeptidePredictorNotUsed}.");
                return text.ToString();
            }
        }
    }
}
