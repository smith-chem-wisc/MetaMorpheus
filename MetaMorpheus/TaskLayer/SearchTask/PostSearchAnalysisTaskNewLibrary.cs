using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using Chromatography.RetentionTimePrediction;
using Chromatography.RetentionTimePrediction.Chronologer;
using EngineLayer;
using MassSpectrometry;
using Omics;
using Omics.SequenceConversion;
using Omics.SpectralMatch.MslSpectralLibrary;
using Omics.SpectrumMatch;
using Readers.SpectralLibrary;

namespace TaskLayer
{
    /// <summary>
    /// Writes a search's new spectral library as .msp, .msl or both (<see cref="SearchParameters.SpectralLibraryFormat"/>),
    /// with its scan times or with iRT (<see cref="SearchParameters.SpectralLibraryRetentionTime"/>). Both files hold the
    /// same spectra and the same times: the search's measured targets, with no decoys. A DIA library search therefore refuses
    /// the .msl, and rightly: beside measured spectra, no decoy recipe tried gave an honest FDR.
    /// </summary>
    public partial class PostSearchAnalysisTask
    {
        /// <summary>
        /// Stands in for the local Chronologer when set, so tests can give the iRT they expect: one for each full sequence
        /// given, in order, NaN where there is none. Null in production.
        /// </summary>
        internal Func<IReadOnlyList<string>, IReadOnlyList<double>> BiognosysIrtPredictor { get; set; }

        /// <summary>Writes the library of <paramref name="best"/>, the best match of each precursor among <paramref name="psms"/>.</summary>
        private void WriteNewSpectralLibrary(IReadOnlyList<SpectralMatch> best, IEnumerable<SpectralMatch> psms)
        {
            var format = Parameters.SearchParameters.SpectralLibraryFormat;
            if (format != SpectralLibraryFormat.Msp && GlobalVariables.AnalyteType == AnalyteType.Oligo)
            {
                Warn("An .msl library cannot hold negative charges, which RNA matches often have, so this RNA search writes its spectral library as .msp.");
                format = SpectralLibraryFormat.Msp;
            }
            string name = "SpectralLibrary_" + DateTime.Now.ToString("yyyy-MM-dd-HH-mm-ss", CultureInfo.InvariantCulture);
            List<LibrarySpectrum> spectra = best.Select(p => p.ToLibrarySpectrum()).ToList();
            string times = "experimental, in minutes";
            Dictionary<(string, int), MslLibraryEntry> calibrated = null;
            if (Parameters.SearchParameters.SpectralLibraryRetentionTime == SpectralLibraryRetentionTime.BiognosysIrt)
                calibrated = CalibrateOntoBiognosysIrt(spectra, psms, out times);
            else
                spectra.ForEach(s => s.RetentionTimeIsIrt = false);

            if (format != SpectralLibraryFormat.Msl)
                File.WriteAllLines(Path.Combine(Parameters.OutputFolder, name + ".msp"), spectra.Select(s => s.ToString()));
            if (format != SpectralLibraryFormat.Msp)
            {
                var entries = spectra.Select((s, i) =>
                {
                    var entry = MslLibraryEntry.FromLibrarySpectrum(s);
                    entry.Source = MslFormat.SourceType.Empirical;
                    entry.DissociationType = SearchedDissociationType(best[i].FullFilePath);
                    if (calibrated is not null && calibrated.TryGetValue((s.Sequence, s.ChargeState), out var timed))
                    {
                        entry.RtStatus = timed.RtStatus;
                        entry.RtStruckByPrediction = timed.RtStruckByPrediction;
                    }
                    entry.ProteinAccession = string.Join('|', best[i].BestMatchingBioPolymersWithSetMods
                        .Select(h => h.SpecificBioPolymer.Parent.Accession).Distinct());
                    return entry;
                }).ToList();
                string path = Path.Combine(Parameters.OutputFolder, name + ".msl");
                MslLibrary.Save(path, entries);
                FinishedWritingFile(path, new List<string> { Parameters.SearchTaskId });
            }
            string written = format switch
            {
                SpectralLibraryFormat.Msp => ".msp",
                SpectralLibraryFormat.Msl => ".msl",
                _ => ".msp and .msl"
            };
            Parameters.SearchTaskResults.AddTaskSummaryText($"Spectral library written as {written}: {spectra.Count} spectra. Retention times: {times}." +
                (format == SpectralLibraryFormat.Msp ? "" : " The .msl holds no decoys, so a DIA library search refuses it."));
        }

        /// <summary>
        /// Gives each spectrum its precursor's measured time on the Biognosys kit's iRT scale, or none, and returns the entries
        /// the times came from.
        /// <para>
        /// mzLib calibrates each raw file on its own, against a Chronologer mapped onto the kit's scale
        /// (<see cref="ChronologerRetentionTimePredictor.CreatePtmOnIrtScale"/>, run locally), and takes the median over the files. A prediction is
        /// only the ruler: none is written. A precursor with no trustworthy measured time (eluting in the void, at two places,
        /// or only in a file that could not be calibrated) has no time.
        /// </para>
        /// </summary>
        private Dictionary<(string, int), MslLibraryEntry> CalibrateOntoBiognosysIrt(List<LibrarySpectrum> spectra,
            IEnumerable<SpectralMatch> psms, out string times)
        {
            spectra.ForEach(s => s.RetentionTime = null);
            if (GlobalVariables.AnalyteType != AnalyteType.Peptide)
            {
                times = $"none, as iRT is for peptides and this is a {GlobalVariables.AnalyteType} search";
                Warn($"The spectral library was written without retention times: iRT is for peptides, and this is a {GlobalVariables.AnalyteType} search.");
                return null;
            }

            Status("Calibrating the spectral library's retention times onto Biognosys iRT...", Parameters.SearchTaskId);
            string stem = Path.Combine(Parameters.OutputFolder, $"SpectralLibrary_{Guid.NewGuid():N}");
            string untimedPath = stem + "_spectra.msl.partial", timedPath = stem + "_times.msl.partial";
            try
            {
                MslLibrary.Save(untimedPath, spectra.Select(s => MslLibraryEntry.FromLibrarySpectrum(s)).ToList());
                var runs = psms.GroupBy(p => p.FullFilePath)
                    .Select(g => new MslRunObservations(Path.GetFileNameWithoutExtension(g.Key),
                        g.Select(p => new MslRunPsm(p.FullSequence, p.BaseSequence, p.ScanPrecursorCharge, p.ScanRetentionTime)).ToList()))
                    .ToList();
                var predict = BiognosysIrtPredictor ?? ChronologerBiognosysIrt;
                MslRetentionTimeUpdateResult result;
                using (var untimed = MslLibrary.Load(untimedPath))
                    result = untimed.UpdateRetentionTimesAndSave(runs, predict, timedPath, predict, BiognosysIrtOptions);

                Dictionary<(string, int), MslLibraryEntry> calibrated;
                using (var timed = MslLibrary.Load(timedPath))
                    calibrated = timed.GetAllEntries().ToDictionary(e => (e.FullSequence, e.ChargeState));
                int withTime = 0;
                foreach (var spectrum in spectra)
                {
                    double irt = calibrated[(spectrum.Sequence, spectrum.ChargeState)].RetentionTime;
                    if (!double.IsFinite(irt))
                        continue;
                    spectrum.RetentionTime = irt;
                    spectrum.RetentionTimeIsIrt = true;
                    withTime++;
                }

                var notCalibrated = result.Runs.Where(r => !r.Calibrated).Select(r => $"{r.RunName}, {r.Gate}").ToList();
                string files = $"{result.Runs.Count - notCalibrated.Count} of {result.Runs.Count} files calibrated" +
                    (notCalibrated.Count > 0 ? $" (not: {string.Join("; ", notCalibrated)})" : "");
                times = $"Biognosys iRT; {files}; {withTime} spectra have a time and {spectra.Count - withTime} have none";
                if (notCalibrated.Count > 0)
                    Warn($"Spectral library, Biognosys iRT: {files}. Spectra identified only in a file that was not calibrated have no retention time.");
                return calibrated;
            }
            finally
            {
                File.Delete(untimedPath);
                File.Delete(timedPath);
            }
        }

        /// <summary>
        /// mzLib's thresholds, without its corrections for peptide length: those were measured on Prosit 2025's errors.
        /// </summary>
        private static readonly MslRetentionTimeUpdateOptions BiognosysIrtOptions = new() { PredictionOffsetByLength = new double[5] };

        /// <summary>Chronologer on the Biognosys kit's iRT scale, for each full sequence; NaN for a peptide it cannot take.</summary>
        private IReadOnlyList<double> ChronologerBiognosysIrt(IReadOnlyList<string> fullSequences)
        {
            var asked = fullSequences.Distinct(StringComparer.Ordinal)
                .Select(s => new SequenceToPredict(s, IBioPolymerWithSetMods.GetBaseSequenceFromFullSequence(s))).ToList();
            // ReturnNull: a modification the model does not know gives no prediction, not the unmodified peptide's
            using var chronologer = ChronologerRetentionTimePredictor.CreatePtmOnIrtScale(SequenceConversionHandlingMode.ReturnNull);
            var irt = chronologer.PredictRetentionTimeEquivalents(asked, Math.Max(1, CommonParameters.MaxThreadsToUsePerFile))
                .ToDictionary(r => r.Peptide.FullSequence, r => r.PredictedValue ?? double.NaN, StringComparer.Ordinal);
            return fullSequences.Select(s => irt[s]).ToArray();
        }

        /// <summary>A peptide as a retention-time predictor needs it: only its sequences.</summary>
        private sealed record SequenceToPredict(string FullSequence, string BaseSequence) : IRetentionPredictable
        {
            public double MonoisotopicMass => 0;
            public string FullSequenceWithMassShifts => FullSequence;
        }

        /// <summary>
        /// The dissociation type a raw file was searched with. Unknown for Autodetect, which is decided per scan and not
        /// recorded on a match, and for Custom, which names no type.
        /// </summary>
        private DissociationType SearchedDissociationType(string rawFilePath)
        {
            var parameters = FileSpecificParameters?.FirstOrDefault(f => f.FileName == rawFilePath).Parameters ?? CommonParameters;
            return parameters.DissociationType is DissociationType.Autodetect or DissociationType.Custom
                ? DissociationType.Unknown
                : parameters.DissociationType;
        }
    }
}
