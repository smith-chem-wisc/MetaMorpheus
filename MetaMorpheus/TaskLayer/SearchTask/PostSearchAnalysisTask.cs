using Easy.Common.Extensions;
using EngineLayer;
using Omics.BioPolymerGroup;
using Omics.SpectralMatch;
using Quantification.Strategies;
using Quantification;
using EngineLayer.FdrAnalysis;
using EngineLayer.HistogramAnalysis;
using EngineLayer.Localization;
using EngineLayer.ModificationAnalysis;
using FlashLFQ;
using MassSpectrometry;
using MathNet.Numerics.Distributions;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using EngineLayer.DatabaseLoading;
using MzLibUtil;
using Omics.Digestion;
using Omics.BioPolymer;
using Omics.Modifications;
using Omics.SpectrumMatch;
using EngineLayer.SpectrumMatch;
using EngineLayer.Util;
using Omics.Fragmentation;
using MassSpectrometry.MzSpectra;
using PredictionClients.Koina.AbstractClasses;
using PredictionClients.Koina.Client;
using PredictionClients.Koina.SupportedModels.FragmentIntensityModels;
using PredictionClients.LocalModels;
using PredictionClients.Koina.Util;
using Readers.SpectralLibrary;
using ProteinGroup = FlashLFQ.ProteinGroup;

namespace TaskLayer
{
    // partial so the SDRF adapter can live in its own file (PostSearchAnalysisTaskSdrf.cs) rather
    // than adding another ~200 lines to a class that is already 1,700.
    public partial class PostSearchAnalysisTask : MetaMorpheusTask
    {
        /// <summary>
        /// The value of mzIdentML's Enzyme/@semiSpecific for a search: true when SearchModeType is Semi or the protease is
        /// itself semi-specific. mzIdentML defines semiSpecific as exactly one terminus following the enzyme rules, so a
        /// fully specific and a non-specific (SearchModeType None) search are both false.
        /// </summary>
        public static bool IsSemiSpecificForMzIdentMl(IDigestionParams digestionParams) =>
            digestionParams.SearchModeType == CleavageSpecificity.Semi
            || (digestionParams.SearchModeType == CleavageSpecificity.Full && digestionParams.DigestionAgent.CleavageSpecificity == CleavageSpecificity.Semi);

        public PostSearchAnalysisParameters Parameters { get; set; }
        private List<EngineLayer.ProteinGroup> ProteinGroups { get; set; }

        public override string OutputFolder => Parameters?.OutputFolder;

        /// <summary>
        /// Used for storage of results for writing to Results.tsv. It is explained in the method ConstructResultsDictionary()
        /// </summary>
        private Dictionary<(string, string), string> ResultsDictionary { get; set; }
        /// <summary>
        /// Used for storage of results for writing digestion product counts to a .tsv. 
        /// </summary>
        internal IDictionary<(string Accession, string BaseSeqeunce), int> DigestionCountDictionary { get; set; }
        public PostSearchAnalysisTask()
            : base(MyTask.Search)
        {
        }

        public MyTaskResults Run()
        {
            // Stop loop if canceled
            if (GlobalVariables.StopLoops) { return Parameters.SearchTaskResults; }

            if (Parameters.SearchParameters.MassDiffAcceptorType == MassDiffAcceptorType.ModOpen
                || Parameters.SearchParameters.MassDiffAcceptorType == MassDiffAcceptorType.Open
                || Parameters.SearchParameters.MassDiffAcceptorType == MassDiffAcceptorType.Custom
                )
            {
                // This only makes sense if there is a mass difference that you want to localize. No use for exact and missed monoisotopic mass searches.
                Parameters.SearchParameters.DoLocalizationAnalysis = true;
            }
            else
            {
                Parameters.SearchParameters.DoLocalizationAnalysis = false;
            }

            //update all psms with peptide info
            if (Parameters.SearchParameters.SearchType != SearchType.NonSpecific) //if it hasn't been done already
            {
                Parameters.AllSpectralMatches = Parameters.AllSpectralMatches.Where(psm => psm != null).ToList();
                Parameters.AllSpectralMatches.ForEach(psm => psm.ResolveAllAmbiguities());
                // The GroupBy statement below gets rid of duplicate PSMs that can occur when the same peptides is matched to the same spectrum multiple times,
                // just with slightly different precursor masses.
                Parameters.AllSpectralMatches = Parameters.AllSpectralMatches.OrderByDescending(b => b)
                    .GroupBy(b => (b.FullFilePath, b.ScanNumber, b.BioPolymerWithSetModsMonoisotopicMass)).Select(b => b.First()).ToList();
                ComputeSpectrumSimilarity(Parameters.SpectralLibrary);
                CalculatePsmAndPeptideFdr(Parameters.AllSpectralMatches);
                DisambiguateSpectralMatches();
            }
            else if (Parameters.SearchParameters.UsePredictedSpectraForSpectralAngle)
            {
                // Semi- and non-specific searches run FDR inside the search engine, before this task, so
                // there is no point at which a predicted angle could still reach PEP.
                SkipPredictedSpectralAngles("semi- and non-specific searches compute FDR before post-search analysis");
            }
            ConstructResultsDictionary();
            DoMassDifferenceLocalizationAnalysis();
            ProteinAnalysis();
            RecordSdrfProvenance();
            QuantificationAnalysis();

            ReportProgress(new ProgressEventArgs(100, "Done!", new List<string> { Parameters.SearchTaskId, "Individual Spectra Files" }));

            HistogramAnalysis();
            WritePsmResults();
            WritePeptideResults();
            if (Parameters.CurrentRawFileList.Count > 1 && (Parameters.SearchParameters.WriteIndividualFiles
                                                            || Parameters.SearchParameters.WriteMzId ||
                                                            Parameters.SearchParameters.WritePepXml))
            {
                // create individual files subdirectory
                Directory.CreateDirectory(Parameters.IndividualResultsOutputFolder);
                if (Parameters.SearchParameters.WriteIndividualFiles)
                {
                    // The individual tables re-run FDR file by file on the shared spectral matches. Their
                    // per-file values must not outlive them: every later stage reads the whole-search FDR.
                    using (FdrInfoSnapshot.Take(Parameters.AllSpectralMatches))
                    {
                        WriteIndividualPsmResults();
                        WriteIndividualPeptideResults();
                    }
                }
            }
            WriteProteinResults();
            AddResultsTotalsToAllResultsTsv();
            if (Parameters.SearchParameters.WritePrunedDatabase)
                WritePrunedDatabase(Parameters.AllSpectralMatches, Parameters.BioPolymerList, Parameters.SearchParameters.ModsToWriteSelection, Parameters.DatabaseFilenameList, Parameters.OutputFolder, Parameters.SearchTaskId);

            if (Parameters.SearchParameters.WriteSpectralLibrary)
            {
                SpectralLibraryGeneration();
            }

            if(Parameters.SearchParameters.UpdateSpectralLibrary)
            {
                UpdateSpectralLibrary();
            }
          
            if (Parameters.SearchParameters.WriteDigestionProductCountFile)
            {
                WriteDigestionCountByProtein();
                WriteDigestionCountHistogram();
            }

            if (WritesSdrf)
            {
                WriteSdrf();
            }

            WriteFlashLFQResults();
            WriteQuantificationMethods();

            if (Parameters.BioPolymerList.Any((p => p.AppliedSequenceVariations.Count > 0)))
            {
                // The variant tables re-run FDR on the variant matches alone. Their values must not outlive them:
                // the truncation search (AddTruncations) reads the whole-search FDR from these matches.
                using (FdrInfoSnapshot.Take(Parameters.AllSpectralMatches))
                {
                    WriteVariantResults();
                }
            }

            CompressIndividualFileResults();
            return Parameters.SearchTaskResults;
        }

        protected override MyTaskResults RunSpecific(string OutputFolder, List<DbForTask> dbFilenameList, List<string> currentRawFileList, string taskId, FileSpecificParameters[] fileSettingsList)
        {
            MyTaskResults = new MyTaskResults(this);
            return null;
        }

        /// <summary>
        /// Computes spectral contrast angles for PSMs that don't yet have one, when the search opts in
        /// with SearchParameters.UsePredictedSpectraForSpectralAngle (default off).
        /// For each PSM, we use a real library spectrum when available; otherwise we
        /// request a predicted spectrum from Prosit and use that. PSMs we can't score
        /// for any reason are left with SpectralAngle = -1 (the sentinel).
        ///
        /// Turning this on changes q-values. SpectralAngle and HasSpectralAngle are PEP features, and
        /// without a spectral library every PSM otherwise trains PEP at the -1 sentinel.
        /// </summary>
        internal void ComputeSpectrumSimilarity(SpectralLibrary spectralLibrary)
        {
            // Off means this does nothing at all, so a default search is untouched by the feature.
            if (!Parameters.SearchParameters.UsePredictedSpectraForSpectralAngle)
                return;

            if (UnsupportedForPrositHcd() is string reason)
            {
                SkipPredictedSpectralAngles(reason);
                return;
            }

            _predictionReport = new PredictionReport();
            var psmsToScore = GetSpectralMatchesWithoutComputedSpectralAngle();
            if (psmsToScore.Count > 0)
            {
                // Build a combined lookup: real library spectra take precedence, predicted
                // spectra fill in the gaps.
                var lookup = BuildCombinedSpectrumLookup(psmsToScore, spectralLibrary);

                foreach (var psm in psmsToScore)
                {
                    var key = (psm.FullSequence, psm.ScanPrecursorCharge);
                    psm.SpectralAngle = lookup.TryGetValue(key, out var spectrum)
                        ? SpectralAngleByAnnotation(psm.MatchedFragmentIons, spectrum.MatchedFragmentIons)
                        : -1;

                    if (psm.SpectralAngle >= 0)
                        _predictionReport.Scored++;
                }
            }
            _predictionReport.Considered = psmsToScore.Count;

            Log($"Supplemental spectral angles assigned to {_predictionReport.Scored} of {psmsToScore.Count} {GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s", new List<string> { Parameters.SearchTaskId });
            Parameters.SearchTaskResults.AddTaskSummaryText(_predictionReport.ToString());
        }

        /// <summary>
        /// Why Prosit 2020 HCD cannot score this search, or null if it can. The model predicts b and y ions
        /// of peptides under beam-type fragmentation, so anything else would be scored against ions it
        /// never predicts: an ETD search's c and z ions never pair, and every PSM would get a confident
        /// looking 0 that PEP reads as real. Oligos would also be sent to Koina as if they were peptides.
        /// </summary>
        private string UnsupportedForPrositHcd()
        {
            if (GlobalVariables.AnalyteType != AnalyteType.Peptide)
                return $"Prosit predicts peptides, and this is a {GlobalVariables.AnalyteType} search";

            // Autodetect and LowCID are refused too: the first is decided per scan, which a PSM does not
            // record, and the second stores binned XCorr intensities that no prediction resembles.
            var dissociationTypes = new[] { CommonParameters.DissociationType }
                .Concat(FileSpecificParameters?.Select(f => f.Parameters.DissociationType) ?? Enumerable.Empty<DissociationType>())
                .Distinct()
                .ToList();
            var unsupported = dissociationTypes.Where(d => d != DissociationType.HCD && d != DissociationType.CID).ToList();
            if (unsupported.Count > 0)
                return $"Prosit 2020 predicts HCD spectra, and this search uses {string.Join(", ", unsupported)}";

            if (dissociationTypes.Contains(DissociationType.CID))
                Warn("Predicted spectral angles come from an HCD model; on CID spectra they are an approximation.");
            return null;
        }

        /// <summary>The flag is on but this search cannot use it: say so, both now and in results.txt.</summary>
        private void SkipPredictedSpectralAngles(string reason)
        {
            string message = $"Predicted spectral angles were requested but not computed: {reason}.";
            Warn(message);
            Parameters.SearchTaskResults.AddTaskSummaryText(message);
        }

        /// <summary>
        /// Normalized spectral contrast angle between a PSM's matched ions and a library or predicted
        /// spectrum, with ions paired by annotation (type, number, charge, neutral loss) rather than by m/z.
        /// Both sides are already annotated, so pairing needs no tolerance: the experimental ions were
        /// accepted at the search's own product tolerance, and on low-resolution data their m/z can sit far
        /// enough from the predicted m/z that an m/z pairing would score the mass error instead of the
        /// intensities.
        ///
        /// Otherwise this follows the spectral-library search angle (SpectralLibrarySearchFunction):
        /// square-root intensities, and every library ion counts, with an unobserved one at intensity 0,
        /// while experimental ions the library lacks are ignored. Unlike that path there is no 300 m/z floor.
        ///
        /// Returns -1, the "not computed" sentinel, when the library spectrum has no ions.
        /// </summary>
        internal static double SpectralAngleByAnnotation(List<MatchedFragmentIon> experimental, List<MatchedFragmentIon> library)
        {
            if (library == null || library.Count == 0)
                return -1;

            // First wins: MatchFragmentIons adds the directly matched ions before any complementary ions,
            // so a directly observed intensity is not replaced by one derived from the complement.
            var observed = new Dictionary<IonAnnotation, double>();
            foreach (var ion in experimental)
                observed.TryAdd(IonAnnotation.Of(ion), ion.Intensity);

            var experimentalIntensities = new double[library.Count];
            var libraryIntensities = new double[library.Count];
            for (int i = 0; i < library.Count; i++)
            {
                libraryIntensities[i] = Math.Sqrt(Math.Max(0, library[i].Intensity));
                experimentalIntensities[i] = observed.TryGetValue(IonAnnotation.Of(library[i]), out double intensity)
                    ? Math.Sqrt(Math.Max(0, intensity))
                    : 0;
            }

            // Clamped: proportional vectors can give a cosine a hair above 1, and Acos of that is NaN.
            double cosine = Math.Clamp(SpectralSimilarity.CosineOfAlignedVectors(experimentalIntensities, libraryIntensities), -1, 1);
            return 1 - 2 * Math.Acos(cosine) / Math.PI;
        }

        /// <summary>What identifies a fragment ion independently of where it was measured.</summary>
        private readonly record struct IonAnnotation(ProductType ProductType, int FragmentNumber,
            ProductType? SecondaryProductType, int SecondaryFragmentNumber, int Charge, double NeutralLoss)
        {
            public static IonAnnotation Of(MatchedFragmentIon ion) => new(
                ion.NeutralTheoreticalProduct.ProductType, ion.NeutralTheoreticalProduct.FragmentNumber,
                ion.NeutralTheoreticalProduct.SecondaryProductType, ion.NeutralTheoreticalProduct.SecondaryFragmentNumber,
                ion.Charge, Math.Round(ion.NeutralTheoreticalProduct.NeutralLoss, 2));
        }

        /// <summary>
        /// What the predicted-angle step did, for results.txt. With the flag on, q-values depend on which model
        /// predicted and, for Koina's, on whether it answered, so two runs of the same data can differ; this is the
        /// record that explains why.
        /// </summary>
        private sealed class PredictionReport
        {
            public string Model;
            /// <summary>Where the model ran.</summary>
            public string Source = Koina;
            public static readonly string Koina = $"at {HTTP.ModelsURL}";
            public int Considered, FromLibrary, Requested, Predicted, Rejected, Scored;
            public string Failure;

            public override string ToString() =>
                $"Predicted spectral angles: model {Model ?? "none called"} {Source}; "
                + $"{Considered} spectral matches without an angle, {FromLibrary} spectral library entries available; "
                + $"{Requested} peptide/charge pairs requested, {Predicted} predicted, {Rejected} rejected by the model"
                + (Failure == null ? "" : $", request failed ({Failure})")
                + $"; {Scored} angles assigned.";
        }

        private PredictionReport _predictionReport = new();

        /// <summary>
        /// Builds a (FullSequence, Charge) -> LibrarySpectrum map by merging two
        /// sources in priority order:
        ///   1. the real spectral library (if provided), for any PSM whose
        ///      (sequence, charge) is present there;
        ///   2. Prosit-predicted spectra for the remaining PSMs.
        /// Predictions are only requested for what the library doesn't cover, which
        /// keeps API traffic and runtime down.
        /// </summary>
        internal Dictionary<(string, int), LibrarySpectrum> BuildCombinedSpectrumLookup(
            List<SpectralMatch> psmsToScore,
            SpectralLibrary spectralLibrary)
        {
            var lookup = new Dictionary<(string, int), LibrarySpectrum>();

            // 1. Harvest whatever the real library can give us, keyed by (seq, charge).
            //    Duplicates in the library collapse to the first occurrence.
            if (spectralLibrary != null)
            {
                // SearchTask closes the library before post-search analysis runs, unless the run is
                // updating it (SearchTask.cs, "if (spectralLibrary != null && UpdateSpectralLibrary
                // == false)"). Reading it here therefore hits a closed file on an ordinary search
                // with a supplied library, so treat that as "the library has nothing more to give"
                // rather than losing the whole search to an ObjectDisposedException.
                try
                {
                    foreach (var spectrum in spectralLibrary.GetAllLibrarySpectra())
                    {
                        var key = (spectrum.Sequence, spectrum.ChargeState);
                        if (!lookup.ContainsKey(key))
                            lookup[key] = spectrum;
                    }
                }
                catch (ObjectDisposedException)
                {
                    lookup.Clear();
                }
            }
            _predictionReport.FromLibrary = lookup.Count;

            // 2. Figure out which PSMs the library didn't cover and predict only those.
            //    Deduplicate on (FullSequence, PrecursorCharge) — different CEs for the
            //    same peptide/charge would otherwise spawn redundant API calls.
            var needsPrediction = BuildPredictionInputs(psmsToScore, lookup);
            if (needsPrediction.Count == 0 || GlobalVariables.StopLoops)
                return lookup;

            // 3. Run the predictions and merge the results in. Koina is a third-party web service,
            //    and an outage, a timeout or a malformed response must cost the angles, not a search
            //    that has already finished. This runs before FDR, so a throw here would lose every
            //    output file.
            _predictionReport.Requested = needsPrediction.Count;
            List<LibrarySpectrum> predictedSpectra;
            try
            {
                predictedSpectra = (SpectrumPredictor ?? ChoosePredictor())(needsPrediction.Values.ToList());
            }
            catch (Exception e)
            {
                _predictionReport.Failure = $"{e.GetType().Name}: {e.Message}";
                Warn($"Predicted spectra were unavailable, so {GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s without a library spectrum keep a spectral angle of -1. {_predictionReport.Failure}");
                return lookup;
            }

            // The call cannot be interrupted, so a Stop pressed while it ran takes effect here.
            if (GlobalVariables.StopLoops)
                return lookup;

            _predictionReport.Predicted = predictedSpectra.Count;
            MergePredictedSpectra(predictedSpectra, lookup);
            return lookup;
        }

        /// <summary>
        /// Stands in for <see cref="PredictWithProsit"/> when set, so tests can exercise what happens
        /// around the remote call - a service failure, or spectra coming back - without the network.
        /// Null in production.
        /// </summary>
        internal Func<List<FragmentIntensityPredictionInput>, List<LibrarySpectrum>> SpectrumPredictor { get; set; }

        /// <summary>
        /// The remote call. Inputs Prosit cannot take (an unsupported modification, a charge above 6,
        /// a peptide longer than 30) are dropped by the model before the request is sent and come back
        /// with no spectrum; they are counted in a warning rather than silently lost.
        /// </summary>
        private List<LibrarySpectrum> PredictWithProsit(List<FragmentIntensityPredictionInput> inputs)
        {
            var model = new Prosit2020IntensityHCD(
                modHandlingMode: Omics.SequenceConversion.SequenceConversionHandlingMode.ReturnNull,
                fragmentIonMappingMode: FragmentIonMappingMode.MapToInputFullSequence,
                maxNumberOfBatchesPerRequest: MaxConcurrentPredictionRequests);
            _predictionReport.Model = model.ModelName;
            model.Predict(inputs);
            return LibrarySpectraFrom(model);
        }

        /// <summary>
        /// The same prediction from the weights on this computer, with no request to anyone: Prosit 2025 40PTM as the
        /// Smith lab fine-tuned it (<see cref="LocalModelWeights.VersionDoi"/>). Preferred over
        /// <see cref="PredictWithProsit"/> when the weights are there, because it predicts the modified and
        /// isobarically labelled peptides Prosit 2020 refuses, and because its answers -- and so the q-values that
        /// depend on them -- do not vary with whether a web service replied.
        /// </summary>
        private List<LibrarySpectrum> PredictLocally(List<FragmentIntensityPredictionInput> inputs)
        {
            var model = new Prosit2026MetaMorpheusPTM(LocalModelWeights.FilePath)
            {
                ModHandlingMode = Omics.SequenceConversion.SequenceConversionHandlingMode.ReturnNull,
                FragmentIonMappingMode = FragmentIonMappingMode.MapToInputFullSequence,
            };
            _predictionReport.Model = model.ModelName;
            _predictionReport.Source = $"on this computer, weights https://doi.org/{LocalModelWeights.VersionDoi}";
            // This model needs the fragmentation type, which Prosit 2020 does not take, and refuses an input without it.
            // Always HCD, as Koina's is: the warning for a CID search says so.
            model.Predict(inputs.Select(i => i with { FragmentationType = nameof(DissociationType.HCD) }).ToList());
            return LibrarySpectraFrom(model);
        }

        /// <summary>
        /// Which prediction the search will use: the local weights when they are present and are the ones this build
        /// is pinned to, otherwise Koina. Koina also stands in when the local model throws: Torch's native library does
        /// not load on every platform, and one peptide's modification can fail the conversion to library spectra.
        /// Said in results.txt either way, since the two give different angles.
        /// </summary>
        private Func<List<FragmentIntensityPredictionInput>, List<LibrarySpectrum>> ChoosePredictor()
        {
            var state = LocalModelWeights.Check(out string problem);
            if (state == LocalModelWeights.State.Ready)
            {
                string newer = LocalModelWeights.NewerVersionOnZenodo();
                if (newer != null)
                {
                    Warn($"A newer version of the prediction weights is published ({newer}); this build is pinned to "
                        + $"https://doi.org/{LocalModelWeights.VersionDoi} and will keep using it.");
                }
                return inputs =>
                {
                    try
                    {
                        return PredictLocally(inputs);
                    }
                    catch (Exception e)
                    {
                        Exception cause = e.GetBaseException();
                        string failure = $"the local model failed ({cause.GetType().Name}: {cause.Message.Trim()}).";
                        Warn($"Predicted spectral angles will come from Koina rather than the local model: {failure}");
                        Parameters.SearchTaskResults.AddTaskSummaryText($"The local prediction weights were not used: {failure}");
                        _predictionReport.Source = PredictionReport.Koina;
                        return PredictWithProsit(inputs);
                    }
                };
            }

            string fetch = " Run MetaMorpheus once with --downloadPredictionWeights to fetch them; they are kept per user, "
                + "so every later version that uses the same weights finds them.";
            Warn($"Predicted spectral angles will come from Koina rather than the local model. {problem}{fetch}");
            Parameters.SearchTaskResults.AddTaskSummaryText(
                $"The local prediction weights were not used: {problem}");
            return PredictWithProsit;
        }

        /// <summary>
        /// How many requests go to Koina at once. mzLib's default sends every batch of a request
        /// together, about 60 simultaneous POSTs for a 60,000-peptide search, to a public academic
        /// service; and one failed batch fails the whole call, so fewer in flight is also fewer ways
        /// to lose the batches that did succeed.
        /// </summary>
        internal const int MaxConcurrentPredictionRequests = 4;

        /// <summary>
        /// Library spectra from a model that has run. Inputs Prosit rejected come back with no
        /// intensities and are counted rather than silently lost. Separate from the request so the
        /// conversion - including a modified FullSequence mapped back through
        /// FragmentIonMappingMode.MapToInputFullSequence - can be tested without the network.
        /// </summary>
        internal List<LibrarySpectrum> LibrarySpectraFrom(FragmentIntensityModel model)
        {
            int rejected = model.Predictions.Count(p => p.FragmentIntensities == null);
            _predictionReport.Rejected = rejected;
            if (rejected > 0)
                Warn($"Prosit could not predict {rejected} of {model.Predictions.Count} peptide/charge pairs (unsupported sequence, modification or charge); those keep a spectral angle of -1.");

            return model.GenerateLibrarySpectraFromPredictions(new double?[model.Predictions.Count], out _);
        }

        /// <summary>
        /// Files predicted spectra into the lookup. The model is built with
        /// FragmentIonMappingMode.MapToInputFullSequence, so each spectrum already comes back under
        /// the FullSequence it was requested with - the same key the PSMs query with.
        ///
        /// Real library entries already in the lookup win: a measured spectrum beats a predicted one.
        /// </summary>
        internal static void MergePredictedSpectra(
            IEnumerable<LibrarySpectrum> predictedSpectra,
            Dictionary<(string, int), LibrarySpectrum> lookup)
        {
            foreach (var spectrum in predictedSpectra)
            {
                var key = (spectrum.Sequence, spectrum.ChargeState);
                if (!lookup.ContainsKey(key))
                    lookup[key] = spectrum;
            }
        }

        /// <summary>
        /// Which PSMs the library did not cover, as one prediction request each. Deduplicated on
        /// (FullSequence, PrecursorCharge), deliberately not on collision energy: the lookup that
        /// scores PSMs is keyed the same way, as the spectral library is. The prediction is made at the
        /// energy of the first PSM for that key, and the PSMs arrive sorted best first, so it is the
        /// best-scoring PSM's energy. In a multi-file run acquired at different NCEs, every file is
        /// scored against the prediction at that one energy.
        ///
        /// Separate from the request itself so it can be unit tested. Everything here is a pure
        /// function of the PSMs and the library lookup; only the Predict call that consumes it
        /// needs the network.
        /// </summary>
        internal static Dictionary<(string, int), FragmentIntensityPredictionInput> BuildPredictionInputs(
            List<SpectralMatch> psmsToScore,
            Dictionary<(string, int), LibrarySpectrum> lookup)
        {
            var needsPrediction = new Dictionary<(string, int), FragmentIntensityPredictionInput>();
            foreach (var psm in psmsToScore)
            {
                var key = (psm.FullSequence, psm.ScanPrecursorCharge);
                if (lookup.ContainsKey(key) || needsPrediction.ContainsKey(key))
                    continue;

                needsPrediction[key] = new FragmentIntensityPredictionInput(
                    FullSequence: psm.FullSequence,
                    PrecursorCharge: psm.ScanPrecursorCharge,
                    CollisionEnergy: ResolveCollisionEnergy(psm),
                    InstrumentType: null,
                    FragmentationType: null);
            }

            return needsPrediction;
        }

        /// <summary>
        /// The collision energy to predict at: the scan's recorded HCD energy, which every PSM already
        /// carries as CollisionalEnergy. Prosit needs a number, so 30 - a mid-range HCD energy rather
        /// than a meaningful default - stands in when the scan did not record one.
        /// </summary>
        internal static int ResolveCollisionEnergy(SpectralMatch psm) =>
            psm.CollisionalEnergy is double energy
                ? (int)Math.Round(energy)
                : 30;

        internal List<SpectralMatch> GetSpectralMatchesWithoutComputedSpectralAngle()
        {
            // SpectralAngle < 0 is the "not computed" sentinel; 0 is a legitimate
            // (terrible) score and must not trigger recomputation.
            return Parameters.AllSpectralMatches
                .Where(psm => psm.FullSequence != null && psm.SpectralAngle < 0)
                .ToList();
        }
        /// <summary>
        /// Calculate estimated false-discovery rate (FDR) for peptide spectral matches (PSMs)
        /// </summary>
        private void CalculatePsmAndPeptideFdr(List<SpectralMatch> psms, string analysisType = "PSM", bool doPep = true)
        {
            // TODO: because FDR is done before parsimony, if a PSM matches to a target and a decoy protein, there may be conflicts between how it's handled in parsimony and the FDR engine here
            // for example, here it may be treated as a decoy PSM, where as in parsimony it will be determined by the parsimony algorithm which is agnostic of target/decoy assignments
            // this could cause weird PSM FDR issues

            Status($"Estimating {GlobalVariables.AnalyteType.GetSpectralMatchLabel()} FDR...", Parameters.SearchTaskId);
            new FdrAnalysisEngine(psms, Parameters.NumNotches, CommonParameters, this.FileSpecificParameters,
                    new List<string> { Parameters.SearchTaskId }, analysisType: analysisType, doPEP: doPep, outputFolder: Parameters.OutputFolder,
                    iterativePepTraining: Parameters.SearchParameters.IterativePepTraining).Run();

            Status($"Done estimating {GlobalVariables.AnalyteType.GetSpectralMatchLabel()} FDR!", Parameters.SearchTaskId);
        }
        private void DisambiguateSpectralMatches()
        {
            try
            {
                Status($"Disambiguating {GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s...", Parameters.SearchTaskId);
                var disambiguationEngine = new DisambiguationEngine(Parameters.AllSpectralMatches, CommonParameters, this.FileSpecificParameters, new List<string> { Parameters.SearchTaskId });

                // should modify in place the spectral matches. 
                var disambiguationResults = (DisambiguationEngineResults)disambiguationEngine.Run();

                Status($"Done disambiguating {GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s!", Parameters.SearchTaskId);
            }
            catch (Exception e)
            {
                EngineCrashed("Disambiguation", e);
            }
        }

        private void ProteinAnalysis()
        {
            if (!Parameters.SearchParameters.DoParsimony)
            {
                return;
            }

            Status($"Constructing {GlobalVariables.AnalyteType.GetBioPolymerLabel().ToLower()} groups...", Parameters.SearchTaskId);

            //if SILAC, modify the proteins to appear only light (we want a protein sequence to look like PROTEINK instead of PROTEINa)
            if (Parameters.SearchParameters.SilacLabels != null && Parameters.AllSpectralMatches.First() is PeptideSpectralMatch)
            {
                Parameters.AllSpectralMatches = SilacConversions.UpdateProteinSequencesToLight(Parameters.AllSpectralMatches.Cast<PeptideSpectralMatch>().ToList(), Parameters.SearchParameters.SilacLabels);
                foreach (SpectralMatch psm in Parameters.AllSpectralMatches)
                {
                    psm.ResolveAllAmbiguities();
                }
            }

            // run parsimony
            int ambiguousBeforeParsimony = Parameters.AllSpectralMatches.Count(p => p.FullSequence == null);
            ProteinParsimonyResults proteinAnalysisResults = (ProteinParsimonyResults)(new ProteinParsimonyEngine(Parameters.AllSpectralMatches, Parameters.SearchParameters.ModPeptidesAreDifferent, CommonParameters, this.FileSpecificParameters, new List<string> { Parameters.SearchTaskId }).Run());

            // Parsimony trims each match to its parsimonious proteins, which can resolve a match that was ambiguous (no full
            // sequence) when the peptide-level FDR picked each peptide's best-scoring match. A resolved match that now scores
            // best is its peptide's row in the result files and the match protein FDR reads, but it carries no peptide-level
            // values (FdrInfo's unset 2). Recalculate the q-values from the PEPs already trained, as DisambiguationEngine
            // does after it removes hypotheses. Not for a semi- or non-specific search: its engine computed FDR separately
            // for each FDR category (NonSpecificEnzymeSearchEngine.ResolveFdrCategorySpecificPsms), and recalculating over
            // the pooled matches would replace those values.
            if (Parameters.SearchParameters.SearchType != SearchType.NonSpecific
                && Parameters.AllSpectralMatches.Count(p => p.FullSequence == null) < ambiguousBeforeParsimony)
            {
                CalculatePsmAndPeptideFdr(Parameters.AllSpectralMatches, doPep: false);
            }

            // score protein groups and calculate FDR
            ProteinScoringAndFdrResults proteinScoringAndFdrResults = (ProteinScoringAndFdrResults)new ProteinScoringAndFdrEngine(
                proteinAnalysisResults.ProteinGroups,
                Parameters.AllSpectralMatches,
                Parameters.SearchParameters.NoOneHitWonders,
                Parameters.SearchParameters.ModPeptidesAreDifferent,
                mergeIndistinguishableProteinGroups: true,
                CommonParameters,
                this.FileSpecificParameters,
                new List<string> { Parameters.SearchTaskId }
                ).Run();

            ProteinGroups = proteinScoringAndFdrResults.SortedAndScoredProteinGroups;

            Status($"Done constructing {GlobalVariables.AnalyteType.GetBioPolymerLabel().ToLower()} groups!", Parameters.SearchTaskId);
        }

        /// <summary>
        /// The modifications a match's own may be swapped for when localizing: the variable ones and every one annotated
        /// in the databases (from GPTMD or UniProt). Without the annotated ones, a search of a GPTMD database never weighs
        /// an annotated phosphotyrosine against the phosphoserine it reported.
        /// </summary>
        public static List<Modification> PlaceableModifications(IEnumerable<Modification> variableModifications,
            IEnumerable<Omics.IBioPolymer> bioPolymers)
        {
            return variableModifications
                .Concat(bioPolymers.SelectMany(p => p.OneBasedPossibleLocalizedModifications.Values.SelectMany(mods => mods)))
                .Distinct()
                .ToList();
        }

        private void DoMassDifferenceLocalizationAnalysis()
        {
            try
            {
                bool localizeMassDifferences = Parameters.SearchParameters.DoLocalizationAnalysis;
                bool computeProbabilities = Parameters.SearchParameters.DoLocalizationProbabilities;
                if (localizeMassDifferences || computeProbabilities)
                {
                    Status(localizeMassDifferences ? "Running mass-difference localization analysis..." : "Collecting localization evidence...", Parameters.SearchTaskId);
                    List<Modification> placeable = computeProbabilities
                        ? PlaceableModifications(Parameters.VariableModifications, Parameters.BioPolymerList)
                        : null;
                    for (int spectraFileIndex = 0;
                         spectraFileIndex < Parameters.CurrentRawFileList.Count;
                         spectraFileIndex++)
                    {
                        var origDataFile = Parameters.CurrentRawFileList[spectraFileIndex];
                        CommonParameters combinedParams = SetAllFileSpecificCommonParams(CommonParameters,
                            Parameters.FileSettingsList[spectraFileIndex], origDataFile);
                        Status("Running mass-difference localization analysis...",
                            new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", origDataFile });
                        MsDataFile myMsDataFile = Parameters.MyFileManager.LoadFile(origDataFile, combinedParams);
                        new LocalizationEngine(
                                Parameters.AllSpectralMatches.Where(b => b.FullFilePath.Equals(origDataFile)).ToList(),
                                myMsDataFile, combinedParams, this.FileSpecificParameters,
                                new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", origDataFile },
                                localizeMassDifferences,
                                // every arrangement of a match's modifications, each swappable for a variable or database one
                                placeableModifications: placeable,
                                siteRule: Parameters.SearchParameters.LocalizationSiteRule)
                            {
                                KeepMassDifferenceEvidence = computeProbabilities,
                                UseLowResToleranceForIonTraps = computeProbabilities && Parameters.SearchParameters.LocalizeIonTrapScansSeparately
                            }
                            .Run();
                        Parameters.MyFileManager.DoneWithFile(origDataFile);
                        ReportProgress(new ProgressEventArgs(100, "Done with localization analysis!",
                            new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", origDataFile }));
                    }
                }

                if (computeProbabilities)
                {
                    // confident by the search's own identification filter, so the matches learned from and ranked are
                    // the ones the search reports
                    FilteredPsms identified = FilteredPsms.Filter(Parameters.AllSpectralMatches, CommonParameters,
                        includeDecoys: false, includeContaminants: true, includeAmbiguous: true, includeAmbiguousMods: true);
                    new LocalizationProbabilityEngine(Parameters.AllSpectralMatches, CommonParameters, this.FileSpecificParameters,
                            new List<string> { Parameters.SearchTaskId }, identified.PassesThreshold)
                        {
                            ModelPerScanType = Parameters.SearchParameters.LocalizeIonTrapScansSeparately,
                            LearnFromModifiedMatches = true,
                            LearnSitePrior = Parameters.SearchParameters.LearnLocalizationPrior,
                            LikelihoodExponent = Parameters.SearchParameters.LocalizationLikelihoodExponent,
                            CoElutionWindow = Parameters.SearchParameters.LocalizationCoElutionWindow
                        }
                        .Run();
                }

                // count different modifications observed
                new ModificationAnalysisEngine(Parameters.AllSpectralMatches, CommonParameters,
                    this.FileSpecificParameters, new List<string> { Parameters.SearchTaskId }).Run();
            }
            catch (Exception e)
            {
                EngineCrashed("ModificationLocalization", e);
            }
        }

        /// <summary>
        /// Records in results.txt the SDRF this search read (the task's <see cref="SearchParameters.InputSdrfPath"/>, else the
        /// SDRF beside the run's spectra files), by full path and sha256, and, when the run wrote the experimental design from
        /// the SDRF beside the spectra files, which SDRF and how its condition was built (<see cref="SdrfForRun.Provenance"/>;
        /// QuantProject, ruled 2026-11-07 and 2026-11-11). A reader of the results then knows what the grouping was read
        /// from, and which part of it the user stated rather than the SDRF.
        /// </summary>
        private void RecordSdrfProvenance()
        {
            string input = InputSdrfPath;
            if (!string.IsNullOrWhiteSpace(input))
            {
                string fullPath = Path.GetFullPath(input.Trim());
                string line;
                try
                {
                    line = $"Input SDRF: {fullPath} (sha256 {SdrfDesignMarker.Sha256Of(fullPath)}).";
                }
                catch (Exception e) when (e is IOException or UnauthorizedAccessException)
                {
                    line = $"Input SDRF: {fullPath}, which could not be read: {e.Message}";
                }
                Parameters.SearchTaskResults.AddTaskSummaryText(line);
            }

            if (!string.IsNullOrWhiteSpace(Parameters.RunSdrf?.Provenance))
            {
                Parameters.SearchTaskResults.AddTaskSummaryText(Parameters.RunSdrf.Provenance);
            }
        }

        /// <summary>
        /// Runs isobaric (TMT/iTRAQ) quantification through mzLib's <see cref="QuantificationEngine"/>.
        /// </summary>
        /// <remarks>
        /// Before this existed, multiplex quantification stopped at the PSM level: reporter-ion
        /// intensities were extracted during the search and written as extra columns in the .psmtsv, and
        /// nothing rolled them up to peptides or proteins. This is the step that closes that gap.
        ///
        /// The three inputs the engine needs are now satisfied directly, with no .psmtsv round trip:
        /// <see cref="SpectralMatch"/> implements <c>ISpectralMatch</c> (its <c>Intensities</c> are the
        /// reporter-ion intensities), <see cref="ProteinGroup"/> implements <c>IBioPolymerGroup</c>, and
        /// <see cref="TmtExperimentalDesign.ToMzLibDesign"/> projects TmtDesign.txt onto
        /// <c>IExperimentalDesign</c>.
        ///
        /// Nothing here is fatal. A missing or unreadable design file leaves the search exactly as it
        /// was — the reporter-ion columns still reach the .psmtsv — because a TMT search without a
        /// channel-to-sample mapping is a legitimate thing to run.
        /// </remarks>
        private void MultiplexQuantificationAnalysis()
        {
            if (Parameters.CurrentRawFileList.IsNullOrEmpty())
            {
                return;
            }

            string designDirectory = Directory.GetParent(Parameters.CurrentRawFileList.First())?.FullName;
            string tmtDesignPath = designDirectory == null
                ? null
                : Path.Combine(designDirectory, GlobalVariables.TmtExperimentalDesignFileName);

            if (tmtDesignPath == null || !File.Exists(tmtDesignPath))
            {
                Warn($"No {GlobalVariables.TmtExperimentalDesignFileName} found next to the spectra files, so " +
                     "reporter ion intensities were written per PSM but not quantified per channel.");
                _quantificationNotDone = $"there was no {GlobalVariables.TmtExperimentalDesignFileName} beside the spectra files, so the reporter intensities are in the .psmtsv files only";
                return;
            }

            Status("Quantifying multiplex channels...", Parameters.SearchTaskId);

            var tmtFiles = TmtExperimentalDesign.Read(tmtDesignPath, Parameters.CurrentRawFileList, out var designErrors);
            if (designErrors.Any())
            {
                Warn("Error reading TMT design file: " + designErrors.First() + ". Skipping multiplex quantification");
                _quantificationNotDone = $"{GlobalVariables.TmtExperimentalDesignFileName} could not be read (" + designErrors.First().TrimEnd('.') + ")";
                return;
            }

            // quantified as numbered; said now and in results.txt
            foreach (string warning in TmtExperimentalDesign.GetWarningsInDesign(tmtFiles))
            {
                Warn(warning);
                Parameters.SearchTaskResults.AddTaskSummaryText(warning);
            }

            // Copy the design into the output folder, as the label-free path does for ExperimentalDesign,
            // so a result folder records the design it was quantified under. AFTER the read, not before:
            // a design that could not be parsed was not quantified under anything, and archiving it
            // anyway left it in the results folder and announced it through FinishedWritingFile while
            // this method was on its way out.
            try
            {
                string copiedDesign = Path.Combine(Parameters.OutputFolder, Path.GetFileName(tmtDesignPath));
                File.Copy(tmtDesignPath, copiedDesign, overwrite: true);
                FinishedWritingFile(copiedDesign, new List<string> { Parameters.SearchTaskId });
            }
            catch (Exception e)
            {
                // Named, not swallowed: a user whose archive failed can act on "access is denied" and
                // can do nothing with "could not copy".
                Warn("Could not copy the TMT design file to the search task output: " + e.Message +
                     ". That's ok, the search will continue");
            }

            IsobaricMassTag.TryGetIsobaricMassTag(Parameters.SearchParameters.MultiplexModId, GlobalVariables.AllModsKnown, out var tag);
            var experimentalDesign = TmtExperimentalDesign.ToMzLibDesign(tmtFiles, tag, out var projectionErrors, out var projectionWarnings);
            if (experimentalDesign == null || projectionErrors.Any())
            {
                Warn("Could not build a quantification design from the TMT design file: " +
                     (projectionErrors.FirstOrDefault() ?? "unknown error") + ". Skipping multiplex quantification");
                _quantificationNotDone = $"no design could be built from {GlobalVariables.TmtExperimentalDesignFileName} (" + (projectionErrors.FirstOrDefault() ?? "unknown error").TrimEnd('.') + ")";
                return;
            }
            foreach (var warning in projectionWarnings)
                Warn(warning);

            // includeAmbiguous: false is the unambiguous filter the design calls for. A PSM that could be
            // more than one peptide would otherwise have its channel intensities credited to whichever
            // candidate happened to sort first. A PSM ambiguous only in where its modifications sit is kept here
            // and decided once the groups are known, below: it is one peptide whatever the site.
            //
            // includeContaminants follows WriteContaminants, the same switch ProteinGroupIsWritten reads
            // below. Passing true unconditionally made the quantified set wider than the written set at
            // the PSM and peptide levels but not the protein level: with the box unticked, contaminant
            // peptides appeared in RawQuantification.tsv and PeptideQuantification.tsv while their
            // groups were absent from ProteinGroupQuantification.tsv.
            FilteredPsms FilterMatches(bool includeContaminants) => FilteredPsms.Filter(
                Parameters.AllSpectralMatches,
                CommonParameters,
                includeDecoys: false,
                includeContaminants: includeContaminants,
                includeAmbiguous: false,
                includeAmbiguousMods: true,
                includeHighQValuePsms: false);

            static bool CarriesReporterIons(SpectralMatch psm) =>
                psm.IsobaricMassTagReporterIonIntensities is { Length: > 0 };

            // Reporter ions come from the label. Intensities are read at the reporter m/z of every scan, so a
            // peptide that carries no label -- a protein N-terminus acetylated before labelling, with no
            // lysine -- has values too, and they are the signal of whatever was co-isolated with it.
            // Quantifying such a match credits that signal to its peptide and protein. It is asked only of a
            // match with one sequence, or with candidates that differ only in where their modifications sit
            // (IsOnePeptide), so every candidate it names carries the same modifications.
            static bool CarriesMultiplexLabel(SpectralMatch psm) =>
                psm.GetIdentifiedBioPolymersWithSetMods().All(peptide => peptide.AllModsOneIsNterminus.Values
                    .Any(mod => mod.ModificationType == "Multiplex Label"));

            // A PSM ambiguous in its full sequence is kept only when it is ambiguous in nothing but where its
            // modifications sit (mzLib quantifies it as a LocalizationAmbiguousPeptide); different peptides, or
            // different modifications, stay out as before.
            static bool IsOnePeptide(SpectralMatch psm) =>
                psm.FullSequence != null || LocalizationAmbiguousPeptide.SiteFreeIdentityOrNull(psm) != null;

            static bool IsQuantifiable(SpectralMatch psm) =>
                CarriesReporterIons(psm) && IsOnePeptide(psm) && CarriesMultiplexLabel(psm);

            var filteredPsms = FilterMatches(Parameters.SearchParameters.WriteContaminants);

            var withReporterIons = filteredPsms.Where(CarriesReporterIons).Where(IsOnePeptide).ToList();
            var quantifiablePsms = withReporterIons.Where(CarriesMultiplexLabel).ToList();
            int unlabelledPsms = withReporterIons.Count - quantifiablePsms.Count;

            if (quantifiablePsms.Count == 0)
            {
                // Name the filter that emptied the set. With the contaminant box unticked, every
                // reporter-bearing match in a run can be a contaminant, and the plain wording then
                // blames the data for what the filter above removed. Asked only on the way out, so a
                // run that quantifies never pays for the second filter.
                bool contaminantsCarriedThemAll = unlabelledPsms == 0
                    && !Parameters.SearchParameters.WriteContaminants
                    && FilterMatches(includeContaminants: true).Any(IsQuantifiable);

                Warn(unlabelledPsms > 0
                    ? $"{unlabelledPsms} spectral match(es) carried reporter ion intensities, but none carried a " +
                      "multiplex label modification, so none can be quantified by its channels. Is the label set " +
                      "as a fixed modification? Skipping multiplex quantification"
                    : contaminantsCarriedThemAll
                    ? "Every spectral match that carried reporter ion intensities was a contaminant, and " +
                      "contaminants are not being written. Skipping multiplex quantification"
                    : "No spectral matches carried reporter ion intensities. Skipping multiplex quantification");
                _quantificationNotDone = unlabelledPsms > 0 ? "no spectral match with reporter ions carried the label"
                    : contaminantsCarriedThemAll ? "every spectral match with reporter ions was a contaminant, and contaminants are not written"
                    : "no spectral match carried reporter ions";
                return;
            }

            if (ProteinGroups.IsNullOrEmpty())
            {
                Warn("Multiplex quantification needs protein groups, which this search did not produce " +
                     "(parsimony may be off). Skipping multiplex quantification");
                _quantificationNotDone = "it needs protein groups, and this search made none (parsimony may be off)";
                return;
            }

            // Quantify only the groups that AllProteinGroups.tsv will actually show. The PSMs above are
            // filtered to targets below threshold; leaving the groups unfiltered put rows in
            // ProteinGroupQuantification.tsv -- decoy groups, and groups above the q-value threshold --
            // that the protein table suppresses, so the two files disagreed about which groups exist.
            // The predicate is the writer's own, so the two cannot drift apart.
            double proteinQValueThreshold = ProteinGroupQValueThreshold(filteredPsms);
            var quantifiableProteinGroups = ProteinGroups
                .Where(proteinGroup => ProteinGroupIsWritten(proteinGroup, proteinQValueThreshold))
                .ToList();

            if (quantifiableProteinGroups.Count == 0)
            {
                Warn("No protein group survived the filters that decide what reaches AllProteinGroups.tsv, " +
                     "so there is nothing to quantify onto. Skipping multiplex quantification");
                _quantificationNotDone = "no protein group passed the filters of the protein group table";
                return;
            }

            // A localization-ambiguous PSM is unique to the one group all its candidates belong to and counts for it,
            // as in label-free quantification; one whose candidates span groups, or belong to none, would be credited
            // by guessing which group it measured, so it is left out. Judged among every group, as the engine judges
            // uniqueness.
            var groupsOfPsm = new Dictionary<SpectralMatch, int>();
            foreach (var proteinGroup in ProteinGroups)
            {
                foreach (var psm in proteinGroup.AllPsmsBelowOnePercentFDR.Cast<SpectralMatch>().Where(psm => psm.FullSequence == null))
                {
                    groupsOfPsm[psm] = groupsOfPsm.GetValueOrDefault(psm) + 1;
                }
            }
            quantifiablePsms.RemoveAll(psm => psm.FullSequence == null && groupsOfPsm.GetValueOrDefault(psm) != 1);

            // The peptide rows of single sequences. mzLib builds the localization-ambiguous rows from the PSMs
            // themselves; listing their candidates here would add an empty row for each site.
            var peptides = quantifiablePsms
                .Where(psm => psm.FullSequence != null)
                .SelectMany(psm => psm.GetIdentifiedBioPolymersWithSetMods())
                .Distinct()
                .ToList();

            var quantParameters = new QuantificationParameters
            {
                // Deliberately conservative: sum reporter intensities up to peptides and proteins and
                // normalize nothing. Every strategy mzLib offers -- reference-channel normalization in
                // particular, which this design file can already describe via its Sample Type column --
                // is a user-facing choice, and none of them should start applying themselves silently.
                SpectralMatchNormalizationStrategy = new NoNormalization(),
                SpectralMatchToPeptideRollUpStrategy = new SumRollUp(),
                PeptideNormalizationStrategy = new NoNormalization(),
                CollapseStrategy = new NoCollapse(),
                CollapseAggregationStrategy = new SumAggregation(),
                PeptideToProteinRollUpStrategy = new SumRollUp(),
                ProteinNormalizationStrategy = new NoNormalization(),

                // The same switch the label-free path reads, and the same GUI checkbox, which is labelled
                // for quantification rather than for LFQ. Off by default, so a protein group left with no
                // unique peptides quantifies to nothing -- the existing label-free behaviour, not
                // something the isobaric path should decide differently on its own.
                UseSharedPeptidesForProteinQuant = Parameters.SearchParameters.UseSharedPeptidesForLFQ,

                // Set explicitly. Left empty, the engine falls back to writing beside the spectra files,
                // which is right for a caller that has no output folder of its own and wrong for a task
                // that does.
                OutputDirectory = Parameters.OutputFolder,
                WriteRawInformation = true,
                WritePeptideInformation = true,
                WriteProteinInformation = true
            };

            // Every group of the search, written or not, decides whether a peptide is unique: a peptide that a group
            // above the q-value threshold also lists is shared, though only the written groups are quantified. A group
            // left out of the table must not make a peptide it shares look unique to the group that is shown.
            var engine = new QuantificationEngine(
                quantParameters,
                experimentalDesign,
                quantifiablePsms.Cast<ISpectralMatch>().ToList(),
                peptides,
                quantifiableProteinGroups.Cast<IBioPolymerGroup>().ToList(),
                ProteinGroups.Cast<IBioPolymerGroup>().ToList());

            var results = engine.Run();

            if (!results.Success)
            {
                Warn("Multiplex quantification did not run: " + results.Summary);
                _quantificationNotDone = "the quantification engine did not run (" + results.Summary.TrimEnd('.') + ")";
                return;
            }

            Parameters.MultiplexQuantificationResults = results;
            _multiplexFacts = new MultiplexQuantificationFacts
            {
                Tag = tag?.TagType.ToString() ?? Parameters.SearchParameters.MultiplexModId,
                Channels = tag?.ChannelLabels.Count ?? 0,
                Files = tmtFiles.Count,
                Plexes = tmtFiles.Select(file => file.Plex).Distinct().Count(),
                Filter = FilteredPsms.Describe(CommonParameters),
                SpectralMatches = quantifiablePsms.Count,
                Unlabelled = unlabelledPsms,
                SharedPeptides = Parameters.SearchParameters.UseSharedPeptidesForLFQ,
                ContaminantsWritten = Parameters.SearchParameters.WriteContaminants,
            };

            // The engine drops any match it cannot attribute to exactly one full sequence, and counts them
            // rather than throwing. Reported here because the loss is otherwise invisible: the peptide and
            // protein tables simply total less than the per-PSM reporter columns while the raw table looks
            // perfectly healthy. One sequence found in several proteins is one peptide to the engine
            // (smith-chem-wisc/mzLib#1463), and the filter above already removes matches with two different
            // sequences, so this count is expected to be zero; the warning stays as a guard.
            if (results.AmbiguousSpectralMatchesExcluded > 0)
            {
                Warn($"{results.AmbiguousSpectralMatchesExcluded} spectral match(es) were left out of " +
                     "multiplex quantification because they did not identify exactly one full sequence, so the " +
                     "peptide and protein tables total less than the reporter ion columns in the .psmtsv");
            }

            // Said now and in results.txt: the .psmtsv still shows these matches' reporter columns, so without
            // the count the tables look as if they lost them.
            if (unlabelledPsms > 0)
            {
                string unlabelled = $"{unlabelledPsms} spectral match(es) carried reporter ion intensities but no " +
                    "multiplex label modification, and were left out of multiplex quantification: a peptide without " +
                    "the label releases no reporter ions, so their values came from co-isolated peptides";
                Warn(unlabelled);
                Parameters.SearchTaskResults.AddTaskSummaryText(unlabelled);
            }

            // Rebuild the per-group column schema the engine's write-back invalidated: assigning
            // IntensitiesBySample and SamplesForQuantification clears the cached SampleGroupResults, and
            // this copy of the protein header reads that cache without rebuilding it, unlike mzLib's base
            // header. Left alone, AllProteinGroups.tsv loses its SpectralCount_ and CountOccupancy_
            // columns and never gains the Intensity_ ones this method exists to produce. Same fix, and the
            // same reason, as the label-free path's loop.
            //
            // The groups held back above are given this run's channels with no values, so that the header
            // and every row agree on the columns however the groups happen to sort. The engine hands every
            // group it received a dictionary -- empty when nothing was measured -- so a null one is
            // exactly a group that was held back.
            foreach (var proteinGroup in ProteinGroups)
            {
                if (proteinGroup.IntensitiesBySample == null)
                {
                    proteinGroup.SamplesForQuantification = results.Samples.ToList();
                    proteinGroup.IntensitiesBySample = new Dictionary<ISampleInfo, double>();
                }

                // A site modified in any sample group is reported as 0/N wherever another group covers it unmodified
                proteinGroup.ReportSitesSeenModifiedInAnySampleGroup();
                proteinGroup.PopulateSampleGroupResults();
            }

            foreach (string writtenFile in results.WrittenFiles.Where(f => f != null))
            {
                FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId });
            }
        }

        /// <summary>
        /// The q-value threshold a protein group is held to for output: the threshold of the identification filter the
        /// PSMs were filtered under.
        /// </summary>
        private static double ProteinGroupQValueThreshold(FilteredPsms filteredPsms) => filteredPsms.FilterThreshold;

        /// <summary>
        /// True when a protein group will be written to AllProteinGroups.tsv under the current search
        /// parameters. Shared with <see cref="WriteProteinGroupsToTsv"/>, so quantification cannot end up
        /// covering a different set of groups than the protein table shows.
        /// </summary>
        private bool ProteinGroupIsWritten(EngineLayer.ProteinGroup proteinGroup, double qValueThreshold) =>
            (Parameters.SearchParameters.WriteDecoys || !proteinGroup.IsDecoy)
            && (Parameters.SearchParameters.WriteContaminants || !proteinGroup.IsContaminant)
            && (Parameters.SearchParameters.WriteHighQValuePsms || proteinGroup.QValue <= qValueThreshold);

        /// <summary>
        /// The peptide name each localization-ambiguous identity was quantified under this run (site-free identity, see
        /// <see cref="SpectralMatch.GetSiteFreeIdentity"/>, to the candidates' full sequences joined by '|'). Empty until
        /// label-free quantification has run.
        /// </summary>
        private Dictionary<string, string> _localizationAmbiguousNames = new();

        /// <summary>What label-free quantification did, for <see cref="QuantificationMethods"/>; null until FlashLFQ is set up.</summary>
        private LabelFreeQuantificationFacts _labelFreeFacts;

        /// <summary>What isobaric quantification did, for <see cref="QuantificationMethods"/>; null unless it ran.</summary>
        private MultiplexQuantificationFacts _multiplexFacts;

        /// <summary>Why quantification was asked for and not done, in words that follow "not done:"; null otherwise.</summary>
        private string _quantificationNotDone;

        /// <summary>
        /// Writes <see cref="QuantificationMethods.FileName"/> beside the quantification tables: how their quantities were made, or
        /// why there are none. Every search asked to quantify writes it, so a folder without it was not written by this version.
        /// </summary>
        private void WriteQuantificationMethods()
        {
            var search = Parameters.SearchParameters;
            if (!search.DoMultiplexQuantification && !search.DoLabelFreeQuantification)
            {
                return;
            }
            bool multiplex = search.DoMultiplexQuantification;
            string text = QuantificationMethods.Text(GlobalVariables.MetaMorpheusVersion, multiplex ? null : _labelFreeFacts,
                multiplex ? null : Parameters.FlashLfqResults, multiplex ? _multiplexFacts : null, _quantificationNotDone);
            string path = Path.Combine(Parameters.OutputFolder, QuantificationMethods.FileName);
            File.WriteAllText(path, text, new UTF8Encoding(false));
            FinishedWritingFile(path, new List<string> { Parameters.SearchTaskId });
        }

        /// <summary>
        /// The sequence label-free quantification knows a match by: its full sequence, or for a localization-ambiguous
        /// match the name of the sites it leaves open. Null for a match that was not quantified.
        /// </summary>
        private string QuantifiedSequence(SpectralMatch psm) =>
            psm.FullSequence
            ?? (psm.IsLocalizationAmbiguous && _localizationAmbiguousNames.TryGetValue(psm.GetSiteFreeIdentity(), out var name) ? name : null);

        private void QuantificationAnalysis()
        {
            try
            {
                // Spectral counts and count-based occupancy need no quantification, so fill them in
                // before every return below and before anything that can throw. Without an experimental
                // design the columns are labelled per spectra file; the label-free path repopulates
                // them with intensities once FlashLFQ has run.
                PopulateCountBasedOccupancy();

                if (Parameters.SearchParameters.DoMultiplexQuantification)
                {
                    List<Modification> multiplexMods = Parameters.FixedModifications.Where(m => m.ModificationType == "Multiplex Label").ToList();
                    if (multiplexMods.IsNotNullOrEmpty())
                    {
                        Parameters.MultiplexModification = multiplexMods.MaxBy(m => m.DiagnosticIons.Count);
                    }

                    MultiplexQuantificationAnalysis();
                    return;
                }

                if (!Parameters.SearchParameters.DoLabelFreeQuantification)
                {
                    return;
                }

                // pass quantification parameters to FlashLFQ
                Status("Quantifying...", Parameters.SearchTaskId);

                foreach (var file in Parameters.CurrentRawFileList)
                {
                    Parameters.MyFileManager.DoneWithFile(file);
                }

                // construct file info for FlashLFQ
                List<SpectraFileInfo> spectraFileInfo;

                // get experimental design info
                string pathToFirstSpectraFile = Directory.GetParent(Parameters.CurrentRawFileList.First()).FullName;
                string assumedExperimentalDesignPath = Path.Combine(pathToFirstSpectraFile, GlobalVariables.ExperimentalDesignFileName);

                if (File.Exists(assumedExperimentalDesignPath))
                {
                    // copy experimental design file to output folder
                    string writtenFile = Path.Combine(Parameters.OutputFolder, Path.GetFileName(assumedExperimentalDesignPath));
                    try
                    {
                        File.Copy(assumedExperimentalDesignPath, writtenFile, overwrite: true);
                        FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId });
                    }
                    catch
                    {
                        Warn("Could not copy Experimental Design file to search task output. That's ok, the search will continue");
                    }

                    spectraFileInfo = ExperimentalDesign.ReadExperimentalDesign(assumedExperimentalDesignPath, Parameters.CurrentRawFileList, out var errors);

                    if (errors.Any())
                    {
                        Warn("Error reading experimental design file: " + errors.First() + ". Skipping quantification");
                        _quantificationNotDone = "ExperimentalDesign.tsv could not be read (" + errors.First().TrimEnd('.') + ")";
                        return;
                    }

                    // quantified as numbered; said now and in results.txt
                    foreach (string warning in ExperimentalDesign.GetWarningsInExperimentalDesign(spectraFileInfo))
                    {
                        Warn(warning);
                        Parameters.SearchTaskResults.AddTaskSummaryText(warning);
                    }
                }
                else if (Parameters.SearchParameters.Normalize)
                {
                    Warn("Could not find experimental design file at " + assumedExperimentalDesignPath + ", which is required for normalization. Skipping quantification");
                    _quantificationNotDone = "normalization needs an ExperimentalDesign.tsv beside the spectra files, and there was none";
                    return;
                }
                else
                {
                    spectraFileInfo = BuildUndefinedExperimentalDesign();
                }

                spectraFileInfo = QuantifyFromUnaveragedSpectra(spectraFileInfo);

                // get PSMs to pass to FlashLFQ. A match ambiguous only in where its modifications sit is kept for now: it
                // is quantified when it belongs to one protein group, which is decided once the groups are known, below.
                // SILAC rebuilds each match from its first candidate, which would give such a match one site it never
                // had, so SILAC keeps quantifying unambiguous matches only.
                var psmsForQuantification = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                    CommonParameters,
                    includeDecoys: Parameters.SearchParameters.MatchBetweenRuns, // Decoys are required for PIP-ECHO, but are not written to the output file
                    includeContaminants: true,
                    includeAmbiguous: false,
                    includeAmbiguousMods: false,
                    includeHighQValuePsms: false,
                    includeLocalizationAmbiguousMods: Parameters.SearchParameters.SilacLabels == null);

                // FlashLFQ needs a mass. The filter above screens on sequence, which does not imply a
                // resolved mass: a NaN residue mass, or two best matches whose mods share an IdWithMotif
                // but not a mass, both leave BioPolymerWithSetModsMonoisotopicMass null.
                int psmsWithoutMass = psmsForQuantification.RemovePsmsWithoutResolvedMass();
                if (psmsWithoutMass > 0)
                {
                    Warn($"{psmsWithoutMass} PSM(s) were excluded from quantification because their monoisotopic mass could not be determined.");
                }

                // Only these peptides will be written to the AllQuantifiedPeptides.tsv output file
                var peptidesForQuantification = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                    CommonParameters,
                    includeDecoys: false,
                    includeContaminants: true,
                    includeAmbiguous: false,
                    includeAmbiguousMods: false,
                    includeHighQValuePsms: false,
                    filterAtPeptideLevel: true);
                var peptideSequencesForQuantification = peptidesForQuantification.Select(p => p.FullSequence).ToList();

                // pass protein group info for each PSM
                var psmToProteinGroups = new Dictionary<SpectralMatch, List<ProteinGroup>>();
                if (ProteinGroups != null && ProteinGroups.Count != 0) //ProteinGroups can be null if parsimony wasn't done, and it can be empty if you're doing the two peptide rule
                {
                    foreach (var proteinGroup in ProteinGroups)
                    {
                        var proteinsOrderedByAccession = proteinGroup.Proteins.OrderBy(p => p.Accession);

                        var flashLfqProteinGroup = new ProteinGroup(proteinGroup.ProteinGroupName,
                            string.Join("|", proteinsOrderedByAccession.Select(p => p.GeneNames.Select(x => x.Item2).FirstOrDefault())),
                            string.Join("|", proteinsOrderedByAccession.Select(p => p.Organism).Distinct()));

                        foreach (var psm in proteinGroup.AllPsmsBelowOnePercentFDR.Cast<SpectralMatch>()
                            .Where(v => v.FullSequence != null || v.IsLocalizationAmbiguous))
                        {
                            if (psmToProteinGroups.TryGetValue(psm, out var flashLfqProteinGroups))
                            {
                                flashLfqProteinGroups.Add(flashLfqProteinGroup);
                            }
                            else
                            {
                                psmToProteinGroups.Add(psm, new List<ProteinGroup> { flashLfqProteinGroup });
                            }
                        }
                    }
                }
                else
                {
                    // if protein groups were not constructed, just use accession numbers
                    var accessionToPg = new Dictionary<string, ProteinGroup>();
                    foreach (var psm in psmsForQuantification)
                    {
                        var proteins = psm.BestMatchingBioPolymersWithSetMods.Select(b => b.SpecificBioPolymer.Parent).Distinct();

                        foreach (var protein in proteins)
                        {
                            if (!accessionToPg.ContainsKey(protein.Accession))
                            {
                                accessionToPg.Add(protein.Accession, new ProteinGroup(protein.Accession, string.Join("|", protein.GeneNames.Select(p => p.Item2).Distinct()), protein.Organism));
                            }

                            if (psmToProteinGroups.TryGetValue(psm, out var proteinGroups))
                            {
                                proteinGroups.Add(accessionToPg[protein.Accession]);
                            }
                            else
                            {
                                psmToProteinGroups.Add(psm, new List<ProteinGroup> { accessionToPg[protein.Accession] });
                            }
                        }
                    }
                }

                // A localization-ambiguous match is unique to the one protein group its candidates belong to, and counts
                // for it, as an unambiguous one does. One whose candidates span groups, or belong to none, could be
                // credited only by guessing which group it measured, so it is left out of quantification. Groups are
                // counted by name: a rescued group listed twice (#2921) gives the match two copies of one group.
                // With "treat modified peptides as different", parsimony builds peptides by full sequence, so such a
                // match joins no group and is always left out there.
                psmsForQuantification.RemoveAmbiguousFullSequences(psm =>
                    psmToProteinGroups.TryGetValue(psm, out var groupsOfThisPsm)
                    && groupsOfThisPsm.Select(group => group.ProteinGroupName).Distinct().Count() == 1);

                // In a file where a positional isomer was identified with its site, that match already measures the
                // feature, and an ambiguous one beside it would make FlashLFQ see two peptides on one peak and zero
                // both (measured on the islet set: 206 values of 153 localized peptides lost). So the ambiguous match is
                // quantified only in files where no isomer was localized. Only an isomer that will be reported counts:
                // one that fails the peptide-level q-value measures nothing in the tables, so the ambiguous match beside
                // it is kept (FlashLFQ gives a shared peak to the peptide it was asked to report). Decoys are never
                // reported, so for them every localized isomer counts, as it does for targets that pass.
                var reportedSequences = new HashSet<string>(peptideSequencesForQuantification);
                var localizedIsomersByFile = new HashSet<(string, string)>(psmsForQuantification
                    .Where(psm => psm.FullSequence != null && (psm.IsDecoy || reportedSequences.Contains(psm.FullSequence)))
                    .Select(psm => (psm.FullFilePath, psm.GetSiteFreeIdentity())));
                psmsForQuantification.RemoveAmbiguousFullSequences(psm =>
                    !localizedIsomersByFile.Contains((psm.FullFilePath, psm.GetSiteFreeIdentity())));

                // Each is quantified as one peptide per base sequence and set of modifications, named by every site its
                // matches leave open, so no site is claimed that the spectra did not settle and two ambiguous matches
                // of one feature are one peptide, not a conflict.
                _localizationAmbiguousNames = psmsForQuantification
                    .Where(psm => psm.FullSequence == null)
                    .GroupBy(psm => psm.GetSiteFreeIdentity())
                    .ToDictionary(isomers => isomers.Key, isomers => string.Join("|", isomers
                        .SelectMany(psm => psm.GetLocalizationCandidates())
                        .Distinct()
                        .OrderBy(sequence => sequence, StringComparer.Ordinal)));

                // Such a peptide is reported only when it passes the peptide-level q-value, as a localized peptide is.
                // The search's peptide-level FDR keys peptides by full sequence, so it gave these none; here each set
                // counts as one peptide beside the full-sequence peptides, and is held to the same cut as the peptides
                // above. The stored FDR values, which the result files are written from, are put back afterwards. As
                // for a localized peptide, a match whose peptide fails still reaches FlashLFQ, which does not report it.
                var siteAmbiguousPeptidesPassing = new HashSet<string>();
                if (_localizationAmbiguousNames.Count > 0)
                {
                    using (FdrInfoSnapshot.Take(Parameters.AllSpectralMatches))
                    {
                        siteAmbiguousPeptidesPassing.UnionWith(FdrAnalysisEngine
                            .CalculateLocalizationAmbiguousPeptideQValues(Parameters.AllSpectralMatches)
                            .Where(peptidesForQuantification.PassesThreshold)
                            .Select(psm => psm.GetSiteFreeIdentity()));
                    }
                }

                peptideSequencesForQuantification.AddRange(psmsForQuantification
                    .Where(psm => psm.FullSequence == null && !psm.IsDecoy && siteAmbiguousPeptidesPassing.Contains(psm.GetSiteFreeIdentity()))
                    .Select(QuantifiedSequence)
                    .Distinct()
                    .OrderBy(sequence => sequence, StringComparer.Ordinal));

                // What is quantified, counted before SILAC makes a copy of each match for every label.
                int quantifiedTargets = psmsForQuantification.Count(psm => !psm.IsDecoy);

                //If SILAC (Pre-Quantification) preparation
                //Setup variables
                List<SilacLabel> allSilacLabels = Parameters.SearchParameters.SilacLabels;
                SilacLabel startLabel = Parameters.SearchParameters.StartTurnoverLabel;
                SilacLabel endLabel = Parameters.SearchParameters.EndTurnoverLabel;
                bool quantifyUnlabeledPeptides = Parameters.ListOfDigestionParams.Any(x => x is DigestionParams { GeneratehUnlabeledProteinsForSilac: true });
                if (Parameters.SearchParameters.SilacLabels != null)
                {
                    bool turnoverWithMultipleLabels = startLabel != null && endLabel != null; //used to check multiple labels
                    //go through all the psms and duplicate them until a psm copy exists for the unlabeled and labeled proteins
                    //The number of psms should roughly increase by a factor of N, where N is the number of labels.
                    //It may not increase exactly by a factor of N if the amino acid(s) that gets labeled doesn't exist in the peptide

                    List<SpectralMatch> silacPsms = new(); //populate with duplicate psms for heavy/light

                    //multiply the psms by the number of labels
                    foreach (PeptideSpectralMatch psm in psmsForQuantification)
                    {
                        //get the original proteinGroup to give to the other psm clones
                        List<ProteinGroup> originalProteinGroups = psmToProteinGroups.ContainsKey(psm) ? psmToProteinGroups[psm] : new List<ProteinGroup>();

                        //see which label, if any, this peptide has
                        string peptideBaseSequence = psm.BaseSequence;
                        SilacLabel observedLabel = SilacConversions.GetRelevantLabelFromBaseSequence(peptideBaseSequence, allSilacLabels); //returns null if no label

                        //if it's not the light form, make a light form to start as a base.
                        PeptideSpectralMatch lightPsm = observedLabel == null ? psm : SilacConversions.GetSilacPsm(psm, observedLabel);

                        //get easy access to values we need for new psm generation
                        string unlabeledBaseSequence = lightPsm.BaseSequence;
                        int notch = psm.BestMatchingBioPolymersWithSetMods.First().Notch;
                        PeptideWithSetModifications pwsm = psm.BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer as PeptideWithSetModifications;

                        //check if turnover or multiplex experiment
                        if (startLabel == null && endLabel == null) //if multiplex
                        {
                            //If we need the light form, then add it
                            if (quantifyUnlabeledPeptides)
                            {
                                silacPsms.Add(lightPsm);
                                if (originalProteinGroups != null)
                                {
                                    psmToProteinGroups[lightPsm] = originalProteinGroups; //add proteingroup info
                                }
                            }
                            //take the unlabeled sequence and modify everything for each label
                            foreach (SilacLabel label in allSilacLabels)
                            {
                                if (!label.Equals(observedLabel)) //if we need to change the psm
                                {
                                    string labeledBaseSequence = SilacConversions.GetLabeledBaseSequence(unlabeledBaseSequence, label);

                                    //check we're not adding a duplicate (happens if none of the heavy amino acids are present in the peptide)
                                    if (!labeledBaseSequence.Equals(unlabeledBaseSequence))
                                    {
                                        PeptideSpectralMatch labeledPsm = SilacConversions.GetLabeledPsm(psm, notch, pwsm, labeledBaseSequence);
                                        if (originalProteinGroups != null)
                                        {
                                            psmToProteinGroups[labeledPsm] = originalProteinGroups; //add proteingroup info
                                        }
                                        silacPsms.Add(labeledPsm);
                                    }
                                }
                                else
                                {
                                    silacPsms.Add(psm);
                                }
                            }
                        }
                        else //if turnover
                        {
                            //if it's possible that mixtures exist, then multiple labels must be removed
                            if (turnoverWithMultipleLabels)
                            {
                                observedLabel = SilacConversions.GetRelevantLabelFromBaseSequence(unlabeledBaseSequence, allSilacLabels); //returns null if no label
                                lightPsm = observedLabel == null ? lightPsm : SilacConversions.GetSilacPsm(lightPsm, observedLabel);
                                unlabeledBaseSequence = lightPsm.BaseSequence;
                            }

                            //Convert everything to the startLabel
                            string startLabeledBaseSequence = SilacConversions.GetLabeledBaseSequence(unlabeledBaseSequence, startLabel);

                            //Convert everything to the endLabel
                            string endLabeledBaseSequence = SilacConversions.GetLabeledBaseSequence(unlabeledBaseSequence, endLabel);

                            //figure out which residues can be changed
                            List<int> differentResidues = new();
                            List<char> startUniqueResidues = new();
                            List<char> endUniqueResidues = new();
                            for (int i = 0; i < startLabeledBaseSequence.Length; i++)
                            {
                                char startChar = startLabeledBaseSequence[i];
                                char endChar = endLabeledBaseSequence[i];
                                if (startChar != endChar)
                                {
                                    differentResidues.Add(i);
                                    startUniqueResidues.Add(startChar);
                                    endUniqueResidues.Add(endChar);
                                }
                            }

                            //create missed cleavage combinations (only create HL; don't make HL and LH or FlashLFQ freaks at the ambiguity)
                            List<string> labeledBaseSequences = new() { startLabeledBaseSequence };
                            string sequenceToModify = startLabeledBaseSequence;
                            for (int i = 0; i < differentResidues.Count; i++)
                            {
                                char[] charArray = sequenceToModify.ToCharArray();
                                charArray[differentResidues[i]] = endUniqueResidues[i];
                                sequenceToModify = string.Concat(charArray);
                                labeledBaseSequences.Add(sequenceToModify);
                            }
                            //add them
                            foreach (string sequence in labeledBaseSequences)
                            {
                                PeptideSpectralMatch labeledPsm = SilacConversions.GetLabeledPsm(psm, notch, pwsm, sequence);
                                silacPsms.Add(labeledPsm);
                                psmToProteinGroups[labeledPsm] = originalProteinGroups; //add proteingroup info
                            }
                        }
                    }
                    //update the list for FlashLFQ
                    silacPsms.ForEach(x => x.ResolveAllAmbiguities()); //update the monoisotopic mass
                    psmsForQuantification.SetSilacFilteredPsms(silacPsms);

                    // SetSilacFilteredPsms replaces the list wholesale, so the guard above ran against
                    // PSMs that no longer exist. These were rebuilt from synthesised labeled sequences
                    // after it, and ResolveAllAmbiguities can still leave the mass null, so screen again
                    // rather than letting a null-mass PSM reach FlashLFQ by the back door.
                    int silacPsmsWithoutMass = psmsForQuantification.RemovePsmsWithoutResolvedMass();
                    if (silacPsmsWithoutMass > 0)
                    {
                        Warn($"{silacPsmsWithoutMass} SILAC PSM(s) were excluded from quantification because their monoisotopic mass could not be determined.");
                    }
                }

                //group psms by file
                var psmsGroupedByFile = psmsForQuantification.GroupBy(p => p.FullFilePath);

                // some PSMs may not have protein groups (if 2 peptides are required to construct a protein group, some PSMs will be left over)
                // the peptides should still be quantified but not considered for protein quantification
                var undefinedPg = new ProteinGroup("UNDEFINED", "", "");
                foreach (var psm in psmsForQuantification)
                {
                    if (!psmToProteinGroups.ContainsKey(psm))
                    {
                        psmToProteinGroups.Add(psm, new List<ProteinGroup> { undefinedPg });
                    }
                }

                // pass PSM info to FlashLFQ
                var flashLFQIdentifications = new List<Identification>();
                foreach (var spectraFile in psmsGroupedByFile)
                {
                    var rawfileinfo = spectraFileInfo.First(p => p.FullFilePathWithExtension.Equals(spectraFile.Key));

                    foreach (var psm in spectraFile)
                    {


                        flashLFQIdentifications.Add(
                            new Identification(
                                fileInfo: rawfileinfo,
                                psm.BaseSequence,
                                QuantifiedSequence(psm),
                                psm.BioPolymerWithSetModsMonoisotopicMass.Value,
                                psm.ScanRetentionTime,
                                psm.ScanPrecursorCharge,
                                psmToProteinGroups[psm],
                                optionalChemicalFormula: GlobalVariables.AnalyteType == AnalyteType.Oligo ? psm.BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer.ThisChemicalFormula : null,
                                psmScore: psm.Score,
                                qValue: psmsForQuantification.GetFilterValue(psm),
                                decoy: psm.IsDecoy,
                                // lets FlashLFQ keep match-between-runs within a digestion agent, while
                                // normalization and protein quantification still span every file
                                digestionAgentName: psm.DigestionParams.DigestionAgentName()));
                    }
                }

                // run FlashLFQ
                var flashLfqEngine = new FlashLfqEngine(
                    allIdentifications: flashLFQIdentifications,
                    normalize: Parameters.SearchParameters.Normalize,
                    ppmTolerance: Parameters.SearchParameters.QuantifyPpmTol,
                    matchBetweenRunsPpmTolerance: Parameters.SearchParameters.QuantifyPpmTol,  // If these tolerances are not equivalent, then MBR will falsely classify peptides found in the initial search as MBR peaks
                    rnaMode: GlobalVariables.AnalyteType == AnalyteType.Oligo,
                    matchBetweenRuns: Parameters.SearchParameters.MatchBetweenRuns,
                    matchBetweenRunsFdrThreshold: Parameters.SearchParameters.MbrFdrThreshold,
                    useSharedPeptidesForProteinQuant: Parameters.SearchParameters.UseSharedPeptidesForLFQ,
                    peptideSequencesToQuantify: Parameters.SearchParameters.SilacLabels == null ? peptideSequencesForQuantification : null, // Silac is doing it's own thing, no need to pass in peptide sequences
                    silent: true,
                    maxThreads: CommonParameters.MaxThreadsToUsePerFile);

                _labelFreeFacts = new LabelFreeQuantificationFacts
                {
                    Settings = flashLfqEngine.FlashParams,
                    Files = spectraFileInfo,
                    DesignFromFile = File.Exists(assumedExperimentalDesignPath),
                    Filter = FilteredPsms.Describe(CommonParameters),
                    SpectralMatches = quantifiedTargets,
                    Parsimony = Parameters.SearchParameters.DoParsimony,
                    ModifiedPeptidesAreDifferent = Parameters.SearchParameters.ModPeptidesAreDifferent,
                    NoOneHitWonders = Parameters.SearchParameters.NoOneHitWonders,
                    SilacLabels = (allSilacLabels ?? new List<SilacLabel>()).Append(startLabel).Append(endLabel).Where(label => label != null)
                        .Select(label => label.OriginalAminoAcid + " labelled with " + label.LabelChemicalFormula + " (" + label.MassDifference + " Da)").ToList(),
                    ContaminantsWritten = Parameters.SearchParameters.WriteContaminants,
                };

                // FlashLFQ reads an empty list of peptides to report as "report every identified peptide". When no peptide
                // passes the peptide-level q-value there is nothing to report, so FlashLFQ is not run, as when nothing
                // was identified; otherwise every peptide that failed would be reported. SILAC passes no list.
                bool noPeptidePasses = Parameters.SearchParameters.SilacLabels == null && peptideSequencesForQuantification.Count == 0;
                if (noPeptidePasses && flashLFQIdentifications.Any())
                {
                    Warn("No peptide passed the peptide-level q-value, so none was quantified.");
                    _quantificationNotDone = "no peptide passed the peptide-level threshold";
                }
                else if (flashLFQIdentifications.Any())
                {
                    Parameters.FlashLfqResults = flashLfqEngine.Run();
                }

                // Both are assigned unconditionally, even when FlashLFQ produced nothing: the columns are
                // built per group, so a group that skipped assignment would emit a different set from the
                // rest and the single header would stop describing every row.
                if (ProteinGroups != null)
                {
                    var searchedFiles = new HashSet<string>(Parameters.CurrentRawFileList, StringComparer.OrdinalIgnoreCase);

                    foreach (var proteinGroup in ProteinGroups)
                    {
                        proteinGroup.SearchedSpectraFilePaths = searchedFiles;
                        proteinGroup.FilesForQuantification = spectraFileInfo;

                        var intensities = new Dictionary<SpectraFileInfo, double>();
                        foreach (var spectraFile in spectraFileInfo)
                        {
                            intensities.Add(spectraFile,
                                Parameters.FlashLfqResults?.ProteinGroups.TryGetValue(proteinGroup.ProteinGroupName, out var flashLfqProteinGroup) == true
                                    ? flashLfqProteinGroup.GetIntensity(spectraFile)
                                    : 0);
                        }
                        proteinGroup.IntensitiesByFile = intensities;
                    }
                }

                //Silac stuff for post-quantification
                if (Parameters.SearchParameters.SilacLabels != null && Parameters.AllSpectralMatches.First() is PeptideSpectralMatch) //if we're doing silac
                {
                    SilacConversions.SilacConversionsPostQuantification(allSilacLabels, startLabel, endLabel, spectraFileInfo, ProteinGroups, Parameters.ListOfDigestionParams,
                        Parameters.FlashLfqResults, Parameters.AllSpectralMatches.Cast<PeptideSpectralMatch>().ToList(), Parameters.SearchParameters.ModsToWriteSelection, quantifyUnlabeledPeptides);
                }

                // Populate SampleGroupResults AFTER all quant-state mutation (including SILAC
                // re-labeling) so every PG carries the same dynamic-column schema for the writer.
                // Built here rather than before the SILAC block above: SILAC rewrites the spectra-file
                // list and reassigns peptides between files, so a map keyed off the pre-conversion
                // files would no longer match the samples the protein groups now carry.
                bool quantifiedPeptidesAvailable = DistributeQuantifiedIntensities(psmsForQuantification);

                if (ProteinGroups != null)
                {
                    foreach (var proteinGroup in ProteinGroups)
                    {
                        proteinGroup.HasPeptideLevelQuantification = quantifiedPeptidesAvailable;
                        proteinGroup.ReportSitesSeenModifiedInAnySampleGroup();
                        proteinGroup.PopulateSampleGroupResults();
                    }
                }
            }
            catch (Exception e)
            {
                try
                {
                    PopulateCountBasedOccupancy();
                }
                catch (Exception resetException)
                {
                    Warn("Could not restore count-based occupancy after the quantification failure: " + resetException.Message);
                }

                _quantificationNotDone = "it failed (" + e.Message.TrimEnd('.') + ")";
                EngineCrashed("Quantification", e);
            }
        }

        /// <summary>
        /// With <see cref="SearchParameters.QuantifyUnaveragedSpectra"/>, each averaged file of the search is quantified from
        /// the file it was averaged from (<see cref="PostSearchAnalysisParameters.UnaveragedSpectraFiles"/>): FlashLFQ reads
        /// that file's MS1 spectra, and everything else, results and output names included, stays keyed by the averaged file,
        /// which is the file's identity in <see cref="SpectraFileInfo"/>. A source that is no longer on disk is warned about,
        /// and its averaged file quantified from its own spectra. What was done, and each missing source, is said in results.txt.
        /// </summary>
        private List<SpectraFileInfo> QuantifyFromUnaveragedSpectra(List<SpectraFileInfo> spectraFileInfo)
        {
            if (!Parameters.SearchParameters.QuantifyUnaveragedSpectra
                || Parameters.UnaveragedSpectraFiles is not { Count: > 0 } sources)
            {
                return spectraFileInfo;
            }

            var redirected = new List<string>();
            var quantified = new List<SpectraFileInfo>(spectraFileInfo.Count);
            foreach (var file in spectraFileInfo)
            {
                if (!sources.TryGetValue(Path.GetFullPath(file.FullFilePathWithExtension), out string source))
                {
                    quantified.Add(file);
                    continue;
                }

                if (!File.Exists(source))
                {
                    // said in results.txt too: beside redirected files, its intensities come from spectra of another kind
                    string missing = $"{source}, which {Path.GetFileName(file.FullFilePathWithExtension)} was averaged from, could not be found, " +
                         "so it is quantified from its averaged spectra.";
                    Warn(missing);
                    Parameters.SearchTaskResults.AddTaskSummaryText(missing);
                    quantified.Add(file);
                    continue;
                }

                quantified.Add(new SpectraFileInfo(file.FullFilePathWithExtension, file.Condition, file.BiologicalReplicate,
                    file.TechnicalReplicate, file.Fraction)
                {
                    IsReference = file.IsReference,
                    SpectraDataPath = source,
                });
                redirected.Add($"{Path.GetFileName(file.FullFilePathWithExtension)} from {Path.GetFileName(source)}");
            }

            if (redirected.Count > 0)
            {
                Parameters.SearchTaskResults.AddTaskSummaryText(
                    $"Label-free quantification read the un-averaged spectra of {redirected.Count} averaged file(s): " +
                    string.Join("; ", redirected));
            }

            return quantified;
        }

        /// <summary>
        /// Populates spectral counts and count-based occupancy from the PSMs alone, so those columns
        /// survive searches where quantification is switched off, is skipped because the experimental
        /// design could not be read, or fails partway through. The columns are per spectra file rather
        /// than per reporter channel, so multiplex runs get them too: a channel carries no spectral
        /// count of its own, but the file it was measured in does.
        /// </summary>
        private void PopulateCountBasedOccupancy()
        {
            if (ProteinGroups == null)
            {
                return;
            }

            // Every group needs the same file list. Left unset, each group derives its columns from
            // the files its own PSMs came from, so a group absent from one file writes fewer columns
            // than the header, and every static column after them shifts left.
            var spectraFileInfo = BuildUndefinedExperimentalDesign();

            foreach (var proteinGroup in ProteinGroups)
            {
                // Full reset, not just a repopulate: this also runs from the catch below, where some
                // groups may already carry intensities from a partly-finished propagation. Leaving those
                // in place would give them an Intensity_ column the other groups lack.
                proteinGroup.IntensitiesByFile = null;
                proteinGroup.HasPeptideLevelQuantification = false;
                proteinGroup.FilesForQuantification = spectraFileInfo;
                proteinGroup.ReportSitesSeenModifiedInAnySampleGroup();
                proteinGroup.PopulateSampleGroupResults();
            }
        }

        /// <summary>
        /// One <see cref="SpectraFileInfo"/> per raw file with no experimental design applied: no
        /// condition, its own biological replicate, unfractionated. Shared by the count-only path and
        /// by quantification when no design file is present, so the two label their columns alike.
        /// </summary>
        private List<SpectraFileInfo> BuildUndefinedExperimentalDesign()
        {
            var spectraFileInfo = new List<SpectraFileInfo>();

            for (int i = 0; i < Parameters.CurrentRawFileList.Count; i++)
            {
                var file = Parameters.CurrentRawFileList[i];

                // experimental design info passed in here for each spectra file
                spectraFileInfo.Add(new SpectraFileInfo(fullFilePathWithExtension: file, condition: "", biorep: i, fraction: 0, techrep: 0));
            }

            return spectraFileInfo;
        }

        /// <summary>
        /// Credits each quantified peptidoform's FlashLFQ peak area to the spectra that identified it
        /// in that file, split evenly between them, so occupancy weights each feature once rather than
        /// once per spectrum. Peptides identified but never quantified are left out rather than
        /// entering as a measured zero. Returns false when quantification produced no results, which
        /// leaves occupancy count-based.
        /// </summary>
        /// <remarks>
        /// The split is across every filtered PSM of the form, so a protein group holding only some
        /// of them sees a proportional share rather than the whole area. Weighting the forms directly
        /// would avoid that, but the occupancy calculator sums per PSM.
        /// </remarks>
        private bool DistributeQuantifiedIntensities(FilteredPsms psmsForQuantification)
        {
            if (Parameters.FlashLfqResults == null)
            {
                return false;
            }

            // Label-based runs file each channel's area under a spectra file that quantification invented,
            // which no PSM belongs to. Splitting from the real file instead would hand light and heavy
            // identifications a share of the light channel alone. Occupancy stays count-based for SILAC
            // until it has an estimator meant for labelled data.
            if (Parameters.SearchParameters.SilacLabels != null)
            {
                return false;
            }

            // Keyed off the results' own file list, which SILAC rebuilds, so the lookup matches
            // whatever files the peptides are filed under by the time occupancy is computed.
            var filesByPath = new Dictionary<string, SpectraFileInfo>();
            foreach (var file in Parameters.FlashLfqResults.SpectraFiles)
            {
                filesByPath[file.FullFilePathWithExtension] = file;
            }

            foreach (var form in psmsForQuantification
                .Where(p => p.FullSequence != null)
                .GroupBy(p => (p.FullFilePath, p.FullSequence)))
            {
                if (!filesByPath.TryGetValue(form.Key.FullFilePath, out var spectraFile)
                    || !Parameters.FlashLfqResults.PeptideModifiedSequences.TryGetValue(form.Key.FullSequence, out var peptide))
                {
                    continue;
                }

                var detectionType = peptide.GetDetectionType(spectraFile);
                if (detectionType == DetectionType.NotDetected
                    || detectionType == DetectionType.MSMSIdentifiedButNotQuantified)
                {
                    continue;
                }

                double area = peptide.GetIntensity(spectraFile);
                SplitAreaAcrossPsms(form.ToList(), area);
            }

            return true;
        }


        /// <summary>
        /// Splits one peptidoform's quantified area evenly across the spectra that identified it, so that
        /// summing the shares back over those PSMs reconstitutes the area once rather than once per
        /// spectrum. A non-positive area leaves the shares unset, which keeps a form that was identified
        /// but never quantified out of occupancy instead of entering it as a measured zero.
        /// </summary>
        public static void SplitAreaAcrossPsms(IReadOnlyList<SpectralMatch> psms, double area)
        {
            if (area <= 0 || psms.Count == 0)
            {
                return;
            }

            double share = area / psms.Count;
            foreach (var psm in psms)
            {
                psm.QuantifiedIntensityShare = share;
            }
        }

        private void HistogramAnalysis()
        {
            try
            {
                if (Parameters.SearchParameters.DoHistogramAnalysis)
                {
                    var limitedpsms_with_fdr = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                        commonParams: CommonParameters,
                        includeDecoys: false,
                        includeContaminants: true,
                        includeAmbiguous: false,
                        includeHighQValuePsms: false);

                    if (limitedpsms_with_fdr.Any())
                    {
                        Status("Running histogram analysis...", new List<string> { Parameters.SearchTaskId });
                        var myTreeStructure = new BinTreeStructure();
                        myTreeStructure.GenerateBins(limitedpsms_with_fdr.FilteredPsmsList, Parameters.SearchParameters.HistogramBinTolInDaltons, CommonParameters);
                        var writtenFile = Path.Combine(Parameters.OutputFolder, "MassDifferenceHistogram.tsv");
                        WriteTree(myTreeStructure, writtenFile);
                        FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId });
                    }
                }
            }
            catch (Exception e)
            {
                EngineCrashed("HistogramAnalysis", e);
            }
        }

        /// <summary>
        /// Writes PSMs to a .psmtsv file. If multiplex labeling was used (e.g., TMT), the intensities of the diagnostic ions are
        /// included, with each ion being reported in a separate column.
        /// </summary>
        /// <param name="psms">PSMs to be written</param>
        /// <param name="filePath">Full file path, up to and including the filename and extensioh. </param>
        protected void WritePsmsToTsv(IEnumerable<SpectralMatch> psms, string filePath, bool writePeptideLevelResults = false)
        {
            if (Parameters.SearchParameters.DoMultiplexQuantification &&
                Parameters.MultiplexModification != null &&
                psms.Any(p => p.BestMatchingBioPolymersWithSetMods
                    .SelectMany(pwsm => pwsm.SpecificBioPolymer.AllModsOneIsNterminus.Values)
                    .Any(mod => mod.OriginalId.Equals(Parameters.MultiplexModification.OriginalId))))
            {
                WritePsmPlusMultiplexIons(psms, filePath, writePeptideLevelResults);
            }
            else
            {
                WritePsmsToTsv(psms, filePath, Parameters.SearchParameters.ModsToWriteSelection, writePeptideLevelResults,
                    CommonParameters.MaxThreadsToUsePerFile);
            }
        }
        private void WritePsmResults()
        {
            Status($"Writing {GlobalVariables.AnalyteType.GetSpectralMatchLabel()} results...", Parameters.SearchTaskId);
            var psmsForPsmResults = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                CommonParameters,
                includeDecoys: Parameters.SearchParameters.WriteDecoys,
                includeContaminants: Parameters.SearchParameters.WriteContaminants,
                includeAmbiguous: true,
                includeHighQValuePsms: Parameters.SearchParameters.WriteHighQValuePsms);

            // write PSMs; the Percolator file is written from the same sorted list, which it used to sort again the same way
            List<SpectralMatch> sortedPsms = psmsForPsmResults.OrderByDescending(p => p).ToList();
            string writtenFile = Path.Combine(Parameters.OutputFolder, $"All{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s.{GlobalVariables.AnalyteType.GetSpectralMatchExtension()}");
            WritePsmsToTsv(sortedPsms, writtenFile, writePeptideLevelResults: false);
            FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId });

            // write PSMs for percolator
            // percolator native read format is .tab
            writtenFile = Path.Combine(Parameters.OutputFolder, $"All{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s_FormattedForPercolator.tab");
            WritePsmsForPercolator(sortedPsms, writtenFile);
            FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId });

            // write summary text
            string psmResultsText = $"All target {GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s with " + psmsForPsmResults.GetFilterTypeString() + " <= " + psmsForPsmResults.FilterThreshold.ToString(CultureInfo.InvariantCulture) + ": " + psmsForPsmResults.TargetPsmsAboveThreshold;
            psmResultsText = WithPepFilteringNotDone(psmsForPsmResults, psmResultsText);
            if (SearchTask.FilterKeepsEveryMatch(CommonParameters) is string keepsEveryMatch)
            {
                psmResultsText = keepsEveryMatch + Environment.NewLine + psmResultsText;
            }
            ResultsDictionary[("All", $"{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s")] = psmResultsText;
            string precursorResultsText = $"All {GlobalVariables.AnalyteType.GetPrecursorLabel()}: " + Parameters.NumMs2SpectraPerFile.Select(f=>f.Value[1]).Sum();
            ResultsDictionary[("All", $"{GlobalVariables.AnalyteType.GetPrecursorLabel()}")] = precursorResultsText;
            string ms2ScanCountResultsText = $"All {GlobalVariables.AnalyteType.GetMs2ScanCountLabel()}: " + Parameters.NumMs2SpectraPerFile.Select(f => f.Value[0]).Sum();
            ResultsDictionary[("All", $"{GlobalVariables.AnalyteType.GetMs2ScanCountLabel()}")] = ms2ScanCountResultsText;

            // Each file's precursor and MS2 scan counts are plain counts, not FDR results, so a search of two or more
            // files writes them whether or not it writes the individual-file tables (WriteIndividualFiles). The per-file
            // PSM, peptide and protein-group counts, which re-run FDR file by file, still come only with those tables.
            if (Parameters.CurrentRawFileList.Count > 1)
            {
                foreach (var (fileName, counts) in Parameters.NumMs2SpectraPerFile)
                {
                    ResultsDictionary[(fileName, GlobalVariables.AnalyteType.GetPrecursorLabel())] =
                        fileName + $" - {GlobalVariables.AnalyteType.GetPrecursorLabel()}: " + counts[1];
                    ResultsDictionary[(fileName, GlobalVariables.AnalyteType.GetMs2ScanCountLabel())] =
                        fileName + $" - {GlobalVariables.AnalyteType.GetMs2ScanCountLabel()}: " + counts[0];
                }
            }
        }
        private void WritePeptideResults()
        {
            Status($"Writing {GlobalVariables.AnalyteType.GetUniqueFormLabel().ToLower()} results...", Parameters.SearchTaskId);

            var peptidesForPeptideResults = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                CommonParameters,
                includeDecoys: Parameters.SearchParameters.WriteDecoys,
                includeContaminants: Parameters.SearchParameters.WriteContaminants,
                includeAmbiguous: true,
                includeHighQValuePsms: Parameters.SearchParameters.WriteHighQValuePsms,
                filterAtPeptideLevel: true);

            // write PSMs
            string writtenFile = Path.Combine(Parameters.OutputFolder, $"All{GlobalVariables.AnalyteType}s.{GlobalVariables.AnalyteType.GetSpectralMatchExtension()}");
            WritePsmsToTsv(peptidesForPeptideResults.OrderByDescending(p => p).ToList(), writtenFile, writePeptideLevelResults: true);
            FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId });

            // write summary text
            string peptideResultsText = $"All target {GlobalVariables.AnalyteType.GetUniqueFormLabel().ToLower()}s with " + peptidesForPeptideResults.GetFilterTypeString() + " <= " + peptidesForPeptideResults.FilterThreshold.ToString(CultureInfo.InvariantCulture) + ": " +
                peptidesForPeptideResults.TargetPsmsAboveThreshold;
            ResultsDictionary[("All", GlobalVariables.AnalyteType.GetUniqueFormLabel())] = WithPepFilteringNotDone(peptidesForPeptideResults, peptideResultsText);
        }

        private bool _pepFilteringNotDoneWarned;

        /// <summary>
        /// The PEP q-value filter judged some matches by the q-value notch, because PEP was not trained for them: the
        /// count line for results.txt, all-files or per-file, with the sentence saying so just above it. The first such
        /// sentence is also a warning, once per search.
        /// </summary>
        private string WithPepFilteringNotDone(FilteredPsms filtered, string countLine)
        {
            if (filtered.PepFilteringNotDone == null) return countLine;
            if (!_pepFilteringNotDoneWarned)
            {
                Warn(filtered.PepFilteringNotDone);
                _pepFilteringNotDoneWarned = true;
            }
            return filtered.PepFilteringNotDone + Environment.NewLine + countLine;
        }

        private void WriteIndividualPsmResults()
        {
            Status($"Writing Individual {GlobalVariables.AnalyteType.GetSpectralMatchLabel()} results...", Parameters.SearchTaskId);

            var psmsGroupedByFile = Parameters.AllSpectralMatches.GroupBy(p => p.FullFilePath).ToList();
            PrepareOneAhead(psmsGroupedByFile, psmFileGroup =>
            {
                // FDR Analysis is performed again for each file. File specific results show the results that would be
                // generated by analyzing one file by itself. Therefore, the FDR info should change between AllResults and FileSpecific
                var psmsForThisFile = psmFileGroup.ToList();
                CalculatePsmAndPeptideFdr(psmsForThisFile,"PSM", false);
                var filtered = FilteredPsms.Filter(psmsForThisFile,
                    CommonParameters,
                    includeDecoys: Parameters.SearchParameters.WriteDecoys,
                    includeContaminants: Parameters.SearchParameters.WriteContaminants,
                    includeAmbiguous: true,
                    includeHighQValuePsms: Parameters.SearchParameters.WriteHighQValuePsms);

                int count = filtered.Where(psm => psm.PsmFdrInfo.PEP <= 0.01).Count();
                return filtered;
            },
            (psmFileGroup, psmsToWrite) =>
            {
                string strippedFileName = Path.GetFileNameWithoutExtension(psmFileGroup.Key);

                // write PSMs
                string writtenFile = Path.Combine(Parameters.IndividualResultsOutputFolder, strippedFileName + $"_{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s.{GlobalVariables.AnalyteType.GetSpectralMatchExtension()}");
                WritePsmsToTsv(psmsToWrite, writtenFile);
                FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", psmFileGroup.Key });

                // write PSMs for percolator
                writtenFile = Path.Combine(Parameters.IndividualResultsOutputFolder, strippedFileName + $"_{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}sFormattedForPercolator.tab");
                WritePsmsForPercolator(psmsToWrite.FilteredPsmsList, writtenFile);
                FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", psmFileGroup.Key });

                // write summary text
                string psmResultsText = strippedFileName + $" - Target {GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s with " + psmsToWrite.GetFilterTypeString() + " <= " + psmsToWrite.FilterThreshold.ToString(CultureInfo.InvariantCulture) + ": " + psmsToWrite.TargetPsmsAboveThreshold;
                ResultsDictionary[(strippedFileName, $"{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s")] = WithPepFilteringNotDone(psmsToWrite, psmResultsText);
                // this file's precursor and MS2 scan counts are written by WritePsmResults, for every file
            });
        }
        private void WriteIndividualPeptideResults()
        {
            Status($"Writing Individual {GlobalVariables.AnalyteType} results...", Parameters.SearchTaskId);

            var peptidesGroupedByFile = Parameters.AllSpectralMatches.GroupBy(p => p.FullFilePath).ToList();
            PrepareOneAhead(peptidesGroupedByFile, psmFileGroup =>
            {
                var peptideFileGroup = psmFileGroup
                    .OrderByDescending(p => p)
                    .GroupBy(p => p.FullSequence)
                    .Select(group => group.FirstOrDefault())
                    .ToList();

                // FDR Analysis is performed again for each file. File specific results show the results that would be
                // generated by analyzing one file by itself. Therefore, the FDR info should change between AllResults and FileSpecific
                CalculatePsmAndPeptideFdr(peptideFileGroup, "peptide", false);
                return FilteredPsms.Filter(peptideFileGroup,
                    CommonParameters,
                    includeDecoys: Parameters.SearchParameters.WriteDecoys,
                    includeContaminants: Parameters.SearchParameters.WriteContaminants,
                    includeAmbiguous: true,
                    includeHighQValuePsms: Parameters.SearchParameters.WriteHighQValuePsms,
                    filterAtPeptideLevel: true);
            },
            (psmFileGroup, peptidesToWrite) =>
            {
                string strippedFileName = Path.GetFileNameWithoutExtension(psmFileGroup.Key);

                // write PSMs
                string writtenFile = Path.Combine(Parameters.IndividualResultsOutputFolder, strippedFileName + $"_{GlobalVariables.AnalyteType}s.{GlobalVariables.AnalyteType.GetSpectralMatchExtension()}");
                WritePsmsToTsv(peptidesToWrite, writtenFile, writePeptideLevelResults: true);
                FinishedWritingFile(writtenFile, new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", psmFileGroup.Key });

                // write summary text
                string peptideResultsText = strippedFileName + $" - Target {GlobalVariables.AnalyteType.GetUniqueFormLabel().ToLower()}s with " + peptidesToWrite.GetFilterTypeString() + " <= " + peptidesToWrite.FilterThreshold.ToString(CultureInfo.InvariantCulture) + ": " +
                                        peptidesToWrite.TargetPsmsAboveThreshold;
                ResultsDictionary[(strippedFileName, GlobalVariables.AnalyteType.GetUniqueFormLabel())] = WithPepFilteringNotDone(peptidesToWrite, peptideResultsText);
            });
        }

        /// <summary>
        /// Runs <paramref name="prepare"/> for each item on another thread, one item ahead of <paramref name="write"/>, which
        /// runs on this thread. Each sees the items in order and one at a time: preparations never overlap each other, and
        /// neither do writes, so for the individual-file tables a file's FDR (the preparation) overlaps only the writing of
        /// the file before it. Files share no spectral matches, and the FDR engines still finish, and report to the task's
        /// results, in file order. The preparing thread takes this thread's culture. A failure is thrown as itself, and a
        /// preparation still running behind a failed write is waited for, so nothing changes the matches after this returns.
        /// </summary>
        internal static void PrepareOneAhead<TItem, TPrepared>(IReadOnlyList<TItem> items, Func<TItem, TPrepared> prepare,
            Action<TItem, TPrepared> write)
        {
            CultureInfo culture = CultureInfo.CurrentCulture;
            CultureInfo uiCulture = CultureInfo.CurrentUICulture;
            Task<TPrepared> Start(TItem item) => Task.Run(() =>
            {
                var own = (CultureInfo.CurrentCulture, CultureInfo.CurrentUICulture);
                CultureInfo.CurrentCulture = culture;
                CultureInfo.CurrentUICulture = uiCulture;
                try
                {
                    return prepare(item);
                }
                finally
                {
                    CultureInfo.CurrentCulture = own.Item1;
                    CultureInfo.CurrentUICulture = own.Item2;
                }
            });

            Task<TPrepared> next = items.Count > 0 ? Start(items[0]) : null;
            try
            {
                for (int i = 0; i < items.Count; i++)
                {
                    TPrepared prepared = next.GetAwaiter().GetResult();
                    next = i + 1 < items.Count ? Start(items[i + 1]) : null;
                    write(items[i], prepared);
                }
            }
            catch
            {
                if (next != null)
                {
                    try { next.Wait(); } catch { }
                }
                throw;
            }
        }
        internal void UpdateSpectralLibrary()
        {
            try
            {
                var peptidesForSpectralLibrary = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                    CommonParameters,
                    includeDecoys: false,
                    includeContaminants: false,
                    includeAmbiguous: false,
                    // a library spectrum is named by its full sequence: a match with none (two or more sites or forms) has no spectrum
                    includeAmbiguousMods: false,
                    includeHighQValuePsms: false);

                // An .msl library is updated as .msl, with its retention times on the iRT scale (PostSearchAnalysisTaskMsl.cs)
                if (SingleMslLibraryPath() is string mslLibrary)
                {
                    if (UpdateMslLibrary(mslLibrary, peptidesForSpectralLibrary.ToList()) is string updatedMslLibrary)
                        SearchNextWith(updatedMslLibrary);
                    return;
                }

            //group psms by peptide and charge, then write highest scoring PSM to dictionary
            //a psm whose candidates differ in mass has no one precursor m/z to store (see SpectralMatch.ToLibrarySpectrum)
            Dictionary<(string, int), SpectralMatch> psmSeqChargeDictionary = peptidesForSpectralLibrary
                .Where(p => p.BioPolymerWithSetModsMonoisotopicMass.HasValue)
                .GroupBy(p => (p.FullSequence, p.ScanPrecursorCharge))
                .ToDictionary(
                    // Key is a (FullSequence, Charge) tuple
                    keySelector: g => g.Key,
                    // Value is the highest scoring psm in the group
                    elementSelector: g => g.MaxBy(p => p.Score));

                //load the original library
                var originalLibrarySpectra = Parameters.SpectralLibrary.GetAllLibrarySpectra();
                List<LibrarySpectrum> updatedLibrarySpectra = new();

                // Add the better spectrum (library spectrum vs. current Psm) to updatedLibrarySpectra
                foreach (var ogLibrarySpectrum in originalLibrarySpectra)
                {
                    //this statement is false of the old spectrum is not among the spectra observed in this search
                    if (psmSeqChargeDictionary.TryGetValue((ogLibrarySpectrum.Sequence, ogLibrarySpectrum.ChargeState),
                            out var bestPsm))
                    {
                        if (ogLibrarySpectrum.MatchedFragmentIons.Count > Math.Truncate(bestPsm.Score))
                        {
                            updatedLibrarySpectra.Add(ogLibrarySpectrum);
                        }
                        else
                        {
                            updatedLibrarySpectra.Add(bestPsm.ToLibrarySpectrum());
                        }
                        // once the spectrum is added, it is removed from the dictionary
                        // later we will add the remaining spectra to the updated library
                        psmSeqChargeDictionary.Remove((ogLibrarySpectrum.Sequence, ogLibrarySpectrum.ChargeState));
                    }
                    else // if the spectrum is not in the dictionary, we keep the original spectrum
                    {
                        updatedLibrarySpectra.Add(ogLibrarySpectrum);
                    }
                }

                // if we don't a spectrum in the original library, we add it to the updated library
                foreach (var bestPsm in psmSeqChargeDictionary.Values)
                {
                    updatedLibrarySpectra.Add(bestPsm.ToLibrarySpectrum());
                }

                string updatedSpectralLibrary = UpdateSpectralLibrary(updatedLibrarySpectra, Parameters.OutputFolder);
                SearchNextWith(updatedSpectralLibrary);
            }
            catch (Exception e)
            {
                EngineCrashed("UpdateSpectralLibrary", e);
            }
        }

        /// <summary>A later task searches the updated library, with the search's protein database.</summary>
        private void SearchNextWith(string updatedSpectralLibrary)
        {
            Parameters.SearchTaskResults.NewDatabases = new List<DbForTask> { new DbForTask(updatedSpectralLibrary, false) };

            DbForTask originalFastaDb = Parameters.DatabaseFilenameList.Where(p => p.IsSpectralLibrary == false && p.IsContaminant == false).First();
            Parameters.SearchTaskResults.NewDatabases.Add(originalFastaDb);
        }

        //for those spectra matching the same peptide/protein with same charge, save the one with highest score
        internal void SpectralLibraryGeneration()
        {
            try
            {
                var peptidesForSpectralLibrary = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                    CommonParameters,
                    includeDecoys: false,
                    includeContaminants: false,
                    includeAmbiguous: false,
                    // a library spectrum is named by its full sequence: a match with none (two or more sites or forms) has no spectrum
                    includeAmbiguousMods: false,
                    includeHighQValuePsms: false);

                //group psms by peptide and charge, the psms having same sequence and same charge will be in the same group
                //a psm whose candidates differ in mass has no one precursor m/z to store (see SpectralMatch.ToLibrarySpectrum)
                var fullSeqChargeGrouping = peptidesForSpectralLibrary
                    .Where(p => p.BioPolymerWithSetModsMonoisotopicMass.HasValue)
                    .GroupBy(p => (p.FullSequence, p.ScanPrecursorCharge));
                List<SpectralMatch> bestPsms = fullSeqChargeGrouping.Select(g => g.MaxBy(p => p.Score)).ToList();

                WriteNewSpectralLibrary(bestPsms, peptidesForSpectralLibrary);
            }
            catch (Exception e)
            {
                EngineCrashed("SpectralLibraryGeneration", e);
            }
        }

        private void WriteProteinResults()
        {
            if (!Parameters.SearchParameters.DoParsimony)
            {
                return;
            }

            string fileName = $"All{GlobalVariables.AnalyteType.GetBioPolymerLabel()}Groups.tsv";
            // Named by the quantification that runs. A multiplex search returns from QuantificationAnalysis before
            // label-free quantification, so its table keeps the plain name even when DoLabelFreeQuantification is on (the
            // search task window turns it on whenever any quantification is chosen, multiplex included); its intensities
            // are the per-channel columns, and ProteinGroupQuantification.tsv beside it says it was quantified.
            if (Parameters.SearchParameters.DoLabelFreeQuantification && !Parameters.SearchParameters.DoMultiplexQuantification)
            {
                fileName = $"AllQuantified{GlobalVariables.AnalyteType.GetBioPolymerLabel()}Groups.tsv";
            }

            //set peptide output values
            ProteinGroups.ForEach(x => x.GetIdentifiedPeptidesOutput(Parameters.SearchParameters.SilacLabels));

            // Get filtered PSMs to determine the filter type being used
            var filteredPsms = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                CommonParameters,
                includeDecoys: true,
                includeContaminants: true,
                includeAmbiguous: true,
                includeHighQValuePsms: false);

            // write protein groups to tsv, passing the filter type
            string writtenFile = Path.Combine(Parameters.OutputFolder, fileName);
            WriteProteinGroupsToTsv(ProteinGroups, writtenFile, new List<string> { Parameters.SearchTaskId }, filteredPsms);



            var psmsGroupedByFile = Parameters.AllSpectralMatches.GroupBy(p => p.FullFilePath).ToList();


            // Build the protein results summary text
            // Add "(1% FDR)" suffix only at the standard 0.01 threshold, for clarity
            string fdrSuffix = filteredPsms.FilterThreshold == 0.01 ? " (1% FDR)" : "";
            
            // Count protein groups that pass the configured filter threshold
            // This uses the same threshold that was used for PSM and peptide filtering to ensure consistency
            int proteinGroupCount = ProteinGroups.Count(b => b.QValue <= filteredPsms.FilterThreshold && !b.IsDecoy);
            string proteinResultsText = $"All target {GlobalVariables.AnalyteType.GetBioPolymerLabel().ToLower()} groups with " + filteredPsms.GetFilterTypeString() + " <= " + filteredPsms.FilterThreshold.ToString(CultureInfo.InvariantCulture) + fdrSuffix + ": " + proteinGroupCount;
            ResultsDictionary[("All", $"{GlobalVariables.AnalyteType.GetBioPolymerLabel()}s")] = proteinResultsText;


            //if we're writing individual files, we need to reprocess the psms
            //If doing a SILAC search and no "unlabeled" labels were specified (i.e. multiple labels are used for multiplexing and no conditions are "unlabeled"),
            //then we need to update the psms (which were found in the data file that has the "unlabeled" named) and say they were found in the "heavy" file)
            if (Parameters.SearchParameters.SilacLabels != null) //if we have silac labels
            {
                //get the original filenames
                List<string> fileNamesThatHadPsms = psmsGroupedByFile.Select(v => v.Key).ToList();
                EngineLayer.ProteinGroup firstProteinGroup = ProteinGroups.FirstOrDefault(); //grab the first protein to extract the files used for quantification
                if (firstProteinGroup != null) //check that we even have a protein group to write
                {
                    var tempPsmsGroupedByFile = new List<IGrouping<string, SpectralMatch>>();
                    //foreach original file
                    foreach (string originalFile in fileNamesThatHadPsms)
                    {
                        //get all the "filenames" output by quantification. If no unlabeled condition was specified, the original datafile will not be present in the current grouping
                        //Example: the datafile "test.mzml" that was searched with +4 or +10 neutron mass difference on arginine would appear as "test(R+4).mzml" and "test(R+10).mzml".
                        //there would be no "test.mzml"
                        List<string> labeledFiles = new List<string> { originalFile };
                        foreach (SilacLabel label in Parameters.SearchParameters.SilacLabels)
                        {
                            //rediscover the previous naming conversion(s)
                            labeledFiles.Add(SilacConversions.GetHeavyFileInfo(new SpectraFileInfo(originalFile, "", 0, 0, 0), label).FullFilePathWithExtension);
                        }

                        //rename the file group for all of the relevant psms to their original file
                        List<SpectralMatch> psms = psmsGroupedByFile.Where(g => labeledFiles.Contains(g.Key)).SelectMany(x => x).ToList(); //grab all the psms
                        tempPsmsGroupedByFile.AddRange(psms.GroupBy(x => originalFile));
                    }
                    //overwrite the grouping for downstream processing
                    psmsGroupedByFile = tempPsmsGroupedByFile.ToList();
                }
            }

            // Each peptide's values are on its best match in the whole search, so every file reads the same ones
            var peptideFdrValues = new PeptideFdrValues(Parameters.AllSpectralMatches);

            //write the individual result files for each datafile
            foreach (var fullFilePath in psmsGroupedByFile.Select(v => v.Key))
            {
                
                string strippedFileName = Path.GetFileNameWithoutExtension(fullFilePath);

                List<SpectralMatch> psmsForThisFile = psmsGroupedByFile.Where(p => p.Key == fullFilePath).SelectMany(g => g).ToList();
                FilteredPsms filteredPsmsByFile = FilteredPsms.Filter(psmsForThisFile,
                    CommonParameters,
                    includeDecoys: true,
                    includeContaminants: true,
                    includeAmbiguous: true,
                    includeHighQValuePsms: false);
                var subsetProteinGroupsForThisFile = ProteinGroups.Select(p => p.ConstructSubsetProteinGroup(fullFilePath, Parameters.SearchParameters.SilacLabels)).ToList();

                ProteinScoringAndFdrResults subsetProteinScoringAndFdrResults = (ProteinScoringAndFdrResults)new ProteinScoringAndFdrEngine(
                    subsetProteinGroupsForThisFile,
                    psmsForThisFile,
                    Parameters.SearchParameters.NoOneHitWonders,
                    Parameters.SearchParameters.ModPeptidesAreDifferent,
                    false,
                    CommonParameters,
                    this.FileSpecificParameters,
                    new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", fullFilePath },
                    labelPeptidesUniqueToOneGroup: false, // each subset keeps the search's labels
                    peptideFdrValues: peptideFdrValues
                    ).Run();

                subsetProteinGroupsForThisFile = subsetProteinScoringAndFdrResults.SortedAndScoredProteinGroups;

                // Per-file quant/occupancy columns on the subset groups, so the individual-file report
                // carries the same schema as the combined one, computed from this file's own PSMs.
                // Unconditional. The guard this replaced read FilesForQuantification, which is a
                // SpectraFileInfo-only view: on a multiplex run every group carries isobaric samples
                // and no spectra file, so ConstructSubsetProteinGroup finds nothing to match and leaves
                // the subset's sample list unset -- and the guard then skipped the one call that would
                // have given it columns. A subset with no samples is not a subset with nothing to say:
                // mzLib groups its PSMs by source file and reports the counts, which is exactly what an
                // individual-file table wants. Groups that DO carry files are unaffected, so the
                // label-free path behaves as before.
                // The Unique and Shared Peptides cells too: the combined groups get their text just before they are
                // written, and a subset is a new object that never did, so the per-file table left both cells empty
                // while its Number of Unique Peptides was filled.
                foreach (var subsetProteinGroup in subsetProteinGroupsForThisFile)
                {
                    subsetProteinGroup.GetIdentifiedPeptidesOutput(Parameters.SearchParameters.SilacLabels);
                    subsetProteinGroup.PopulateSampleGroupResults();
                }

                if (Parameters.SearchParameters.WriteIndividualFiles && Parameters.CurrentRawFileList.Count > 1)
                {
                    // write summary text
                    string fileProteinResultsText = strippedFileName + $" - Target {GlobalVariables.AnalyteType.GetBioPolymerLabel().ToLower()} groups with " + filteredPsmsByFile.GetFilterTypeString() + " <= " 
                        + filteredPsmsByFile.FilterThreshold.ToString(CultureInfo.InvariantCulture) + ": " + subsetProteinGroupsForThisFile.Count(b => b.QValue <= filteredPsmsByFile.FilterThreshold && !b.IsDecoy);
                    ResultsDictionary[(strippedFileName, $"{GlobalVariables.AnalyteType.GetBioPolymerLabel()}s")] = fileProteinResultsText;

                    // write result files
                    writtenFile = Path.Combine(Parameters.IndividualResultsOutputFolder, strippedFileName + $"_{GlobalVariables.AnalyteType.GetBioPolymerLabel()}Groups.tsv");
                    WriteProteinGroupsToTsv(subsetProteinGroupsForThisFile, writtenFile, new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", fullFilePath }, filteredPsmsByFile);
                }

                // Filter psms in place before writing mzID
                if (Parameters.SearchParameters.WriteMzId)
                {
                    Status("Writing mzID...", new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", fullFilePath });

                    string mzidFilePath = Path.Combine(Parameters.OutputFolder, strippedFileName + ".mzID");
                    if (Parameters.CurrentRawFileList.Count > 1)
                    {
                        mzidFilePath = Path.Combine(Parameters.IndividualResultsOutputFolder, strippedFileName + ".mzID");
                    }

                    MzIdentMLWriter.WriteMzIdentMl(
                        filteredPsmsByFile.FilteredPsmsList,
                        subsetProteinGroupsForThisFile, 
                        Parameters.VariableModifications, 
                        Parameters.FixedModifications, 
                        Parameters.SearchParameters.SilacLabels,
                        [CommonParameters.DigestionParams.DigestionAgent],
                        CommonParameters.ProductMassTolerance,
                        CommonParameters.PrecursorMassTolerance,
                        CommonParameters.DigestionParams.MaxMissedCleavages,
                        mzidFilePath,
                        Parameters.SearchParameters.IncludeModMotifInMzid,
                        IsSemiSpecificForMzIdentMl(CommonParameters.DigestionParams),
                        identificationFilter: filteredPsmsByFile);

                    FinishedWritingFile(mzidFilePath, new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", fullFilePath });
                }

                // write pepXML
                if (Parameters.SearchParameters.WritePepXml)
                {
                    Status("Writing pepXML...", new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", fullFilePath });

                    string pepXMLFilePath = Path.Combine(Parameters.OutputFolder, strippedFileName + ".pep.XML");
                    if (Parameters.CurrentRawFileList.Count > 1)
                    {
                        pepXMLFilePath = Path.Combine(Parameters.IndividualResultsOutputFolder, strippedFileName + ".pep.XML");
                    }

                    PepXMLWriter.WritePepXml(filteredPsmsByFile.FilteredPsmsList,
                        Parameters.DatabaseFilenameList,
                        Parameters.VariableModifications,
                        Parameters.FixedModifications,
                        CommonParameters, pepXMLFilePath);

                    FinishedWritingFile(pepXMLFilePath, new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", fullFilePath });
                }

                ReportProgress(new ProgressEventArgs(100, "Done!", new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", fullFilePath }));
            }
        }

        /// <summary>
        /// Removes contaminant rows from the FlashLFQ-authored tables when the user asked not to write
        /// contaminants, so AllQuantifiedPeptides.tsv and AllQuantifiedPeaks.tsv agree with the tables
        /// beside them instead of contradicting them. WriteContaminants already reaches the protein
        /// table (ProteinGroupIsWritten) and MetaMorpheus's own PSM and peptide tables; these two are
        /// written by mzLib from FlashLfqResults, which has no contaminant concept, so the filter has
        /// to be applied here.
        ///
        /// A sequence is dropped only when EVERY spectral match carrying it is a contaminant. A
        /// sequence shared with a target protein is itself a contaminant, because
        /// SpectralMatch.IsContaminant is Any(parent.IsContaminant), so it is withheld here exactly
        /// as from AllPeptides.tsv. The target-match set only guards matches of one sequence that
        /// disagree on the flag.
        ///
        /// DELIBERATELY AT WRITE TIME, not by narrowing peptideSequencesForQuantification above.
        /// That list becomes FlashLfqEngine.PeptideModifiedSequencesToQuantify, which mzLib consults
        /// INSIDE quantification rather than only on the way out - in its peak filtering, and in the MBR
        /// choice between two peaks sharing an apex, where set membership decides which survives.
        /// Narrowing it can therefore move target intensities. Filtering here cannot: the engine sees exactly what it saw before.
        ///
        /// Safe to mutate the results object because every consumer that reads a NUMBER out of it has
        /// already run - protein group intensities at QuantificationAnalysis (the IntensitiesByFile
        /// assignment), DistributeQuantifiedIntensities, and WriteProteinResults all precede this in
        /// Run(). Nothing after this reads FlashLfqResults.
        ///
        /// Under SILAC the three sets of names do not agree: PSMs and peak identifications carry the
        /// label's mass difference (PEPTIDEK(+8.014)), the peptide table is keyed by the unlabeled
        /// sequence, and a label channel no spectrum identified has peaks but no PSM. So every name is
        /// compared in the unlabeled form the peptide table uses.
        /// </summary>
        private void RemoveContaminantsFromQuantificationTables()
        {
            if (Parameters.SearchParameters.WriteContaminants)
            {
                return;
            }

            // A localization-ambiguous match is quantified under the name of its sites, so that name is its sequence here.
            var sequencesWithATargetMatch = new HashSet<string>(Parameters.AllSpectralMatches
                .Where(psm => !psm.IsContaminant && QuantifiedSequence(psm) != null)
                .Select(psm => UnlabeledSequence(QuantifiedSequence(psm))));

            var contaminantOnlySequences = new HashSet<string>(Parameters.AllSpectralMatches
                .Where(psm => psm.IsContaminant && QuantifiedSequence(psm) != null)
                .Select(psm => UnlabeledSequence(QuantifiedSequence(psm)))
                .Where(sequence => !sequencesWithATargetMatch.Contains(sequence)));

            if (contaminantOnlySequences.Count == 0)
            {
                return;
            }

            foreach (string sequence in Parameters.FlashLfqResults.PeptideModifiedSequences.Keys.ToList())
            {
                if (contaminantOnlySequences.Contains(UnlabeledSequence(sequence)))
                {
                    Parameters.FlashLfqResults.PeptideModifiedSequences.Remove(sequence);
                }
            }

            // A peak carries every identification that resolved to it, so it is a contaminant row only
            // when none of them is a sequence still being written.
            foreach (var file in Parameters.FlashLfqResults.Peaks.Keys.ToList())
            {
                Parameters.FlashLfqResults.Peaks[file].RemoveAll(peak =>
                    peak.Identifications.Count > 0
                    && peak.Identifications.All(id => contaminantOnlySequences.Contains(UnlabeledSequence(id.ModifiedSequence))));
            }
        }

        /// <summary>
        /// A sequence with every SILAC label written back as its original residue, the form the
        /// SILAC peptide table is keyed by. Unchanged when the search has no SILAC labels.
        /// </summary>
        private string UnlabeledSequence(string sequence)
        {
            var labels = new List<SilacLabel>();
            foreach (var label in (Parameters.SearchParameters.SilacLabels ?? new List<SilacLabel>())
                .Append(Parameters.SearchParameters.StartTurnoverLabel)
                .Append(Parameters.SearchParameters.EndTurnoverLabel)
                .Where(label => label != null))
            {
                labels.Add(label);
                if (label.AdditionalLabels != null)
                {
                    labels.AddRange(label.AdditionalLabels);
                }
            }

            foreach (var label in labels)
            {
                sequence = sequence.Replace(SilacConversions.HeavyStringForPeptides(label), label.OriginalAminoAcid.ToString());
            }
            return sequence;
        }

        private void WriteFlashLFQResults()
        {
            if (Parameters.SearchParameters.DoLabelFreeQuantification && Parameters.FlashLfqResults != null)
            {
                RemoveContaminantsFromQuantificationTables();

                // write peaks
                WritePeakQuantificationResultsToTsv(Parameters.FlashLfqResults, Parameters.OutputFolder, "AllQuantifiedPeaks", new List<string> { Parameters.SearchTaskId });

                // write peptide quant results
                string filename = "AllQuantified" + GlobalVariables.AnalyteType + "s";
                WritePeptideQuantificationResultsToTsv(Parameters.FlashLfqResults, Parameters.OutputFolder, filename, new List<string> { Parameters.SearchTaskId });

                // write individual results
                if (Parameters.CurrentRawFileList.Count > 1 && Parameters.SearchParameters.WriteIndividualFiles)
                {
                    foreach (var file in Parameters.FlashLfqResults.Peaks)
                    {
                        WriteIndividualFilePeaksToTsv(file.Value, Parameters.IndividualResultsOutputFolder,
                            file.Key.FilenameWithoutExtension + "_QuantifiedPeaks", new List<string> { Parameters.SearchTaskId, "Individual Spectra Files", file.Key.FullFilePathWithExtension });
                    }
                }
            }
        }

        private void WritePsmPlusMultiplexIons(IEnumerable<SpectralMatch> psms, string filePath, bool writePeptideLevelResults = false)
        {
            using (StreamWriter output = new StreamWriter(filePath))
            {
                var reporterIonLabels = IsobaricMassTag.TryGetTagType(Parameters.SearchParameters.MultiplexModId, out var tagType)
                    ? IsobaricMassTag.GetReporterIonLabels(tagType)
                    : Array.Empty<string>();
                string headerWithReporterIons = SpectralMatch.GetTabSeparatedHeader().Trim() + '\t' +
                                                string.Join('\t', reporterIonLabels);
                output.WriteLine(headerWithReporterIons);

                // pre-allocate zero array for efficiency
                var zeroIntensityString = String.Join('\t', Enumerable.Repeat("0", reporterIonLabels.Count));

                // each row is built on its own, so rows can be built on several threads (OrderedLines)
                string Row(SpectralMatch psm)
                {
                    var sb = new StringBuilder(256);
                    sb.Append(psm.ToString(Parameters.SearchParameters.ModsToWriteSelection, writePeptideLevelResults).Trim());
                    sb.Append('\t');

                    if (psm.IsobaricMassTagReporterIonIntensities != null && psm.IsobaricMassTagReporterIonIntensities.Length > 0)
                    {
                        for (int i = 0; i < psm.IsobaricMassTagReporterIonIntensities.Length; i++)
                        {
                            if (i > 0) sb.Append('\t');
                            sb.Append(psm.IsobaricMassTagReporterIonIntensities[i].ToString("F1", CultureInfo.InvariantCulture));
                        }
                    }
                    else
                    {
                        sb.Append(zeroIntensityString);
                    }

                    return sb.ToString();
                }

                OrderedLines.Write(output, psms as IReadOnlyList<SpectralMatch> ?? psms.ToList(), Row, CommonParameters.MaxThreadsToUsePerFile);
            }
        }
        private void CompressIndividualFileResults()
        {
            if (Parameters.SearchParameters.CompressIndividualFiles && Directory.Exists(Parameters.IndividualResultsOutputFolder))
            {
                ZipFile.CreateFromDirectory(Parameters.IndividualResultsOutputFolder, Parameters.IndividualResultsOutputFolder + ".zip");
                Directory.Delete(Parameters.IndividualResultsOutputFolder, true);
            }
        }

        private void WriteVariantResults()
        {
            Status("Writing variant peptide results...", Parameters.SearchTaskId);
            string variantPsmFile = Path.Combine(Parameters.OutputFolder, "VariantPSMs.psmtsv");
            string filename = "Variant" + GlobalVariables.AnalyteType + "s.psmtsv";
            string variantPeptideFile = Path.Combine(Parameters.OutputFolder, filename);

            var fdrPsms = FilteredPsms.Filter(Parameters.AllSpectralMatches,
                        CommonParameters,
                        includeDecoys: true,
                        includeContaminants: true,
                        includeAmbiguous: true,
                        includeHighQValuePsms: false,
                        filterAtPeptideLevel: true);

            var possibleVariantPsms = fdrPsms.Where(p =>
                    p.BestMatchingBioPolymersWithSetMods.Any(pep => pep.SpecificBioPolymer is PeptideWithSetModifications pwsm && pwsm.IsVariantPeptide()))
                .OrderByDescending(pep => pep.Score)
                .ToList();

            new FdrAnalysisEngine(possibleVariantPsms, Parameters.NumNotches, CommonParameters, FileSpecificParameters,
                new List<string> { Parameters.SearchTaskId }, "variant_PSMs", doPEP: false).Run();

            possibleVariantPsms = possibleVariantPsms
                .OrderBy(p => p.FdrInfo.QValue)
                .ThenByDescending(p => p.Score)
                .ThenBy(p => p.FdrInfo.CumulativeTarget)
                .ToList();

            WritePsmsToTsv(possibleVariantPsms, variantPsmFile);

            List<SpectralMatch> variantPeptides = possibleVariantPsms
                .GroupBy(b => b.FullSequence)
                .Select(b => b.FirstOrDefault())
                .OrderByDescending(b => b.Score)
                .ToList();
            List<SpectralMatch> confidentVariantPeps = new List<SpectralMatch>();

            new FdrAnalysisEngine(variantPeptides, Parameters.NumNotches, CommonParameters, FileSpecificParameters,
                new List<string> { Parameters.SearchTaskId }, "variant_Peptides", doPEP: false).Run();

            WritePsmsToTsv(variantPeptides, variantPeptideFile);

            // if a potential variant peptide can be explained by a canonical protein seqeunce then should not be counted as a confident variant peptide
            //because it is most probable that the peptide originated from the canonical protien.
            foreach (var entry in variantPeptides)
            {
                var pwsm = entry.BestMatchingBioPolymersWithSetMods;
                var nonVariantOption = pwsm.Any(p => p.SpecificBioPolymer is PeptideWithSetModifications pwsm && pwsm.IsVariantPeptide() == false);
                if (nonVariantOption == false)
                {
                    confidentVariantPeps.Add(entry);
                }
            }
            // count of peptides that contain at least 1 of the given variant type
            int SNVmissenseCount = 0;
            int MNVmissenseCount = 0;
            int insertionCount = 0;
            int deletionCount = 0;
            int frameshiftCount = 0;
            int stopGainCount = 0;
            int stopLossCount = 0;

            // dictionaries facilitate the determination of unique variant sites
            Dictionary<Protein, HashSet<SequenceVariation>> MNVmissenseVariants = new();
            Dictionary<Protein, HashSet<SequenceVariation>> SNVmissenseVariants = new();
            Dictionary<Protein, HashSet<SequenceVariation>> insertionVariants = new();
            Dictionary<Protein, HashSet<SequenceVariation>> deletionVariants = new();
            Dictionary<Protein, HashSet<SequenceVariation>> frameshiftVariants = new();
            Dictionary<Protein, HashSet<SequenceVariation>> stopGainVariants = new();
            Dictionary<Protein, HashSet<SequenceVariation>> stopLossVariants = new();

            var filteredVariants = FilteredPsms.Filter(confidentVariantPeps,
                        CommonParameters,
                        includeDecoys: false,
                        includeContaminants: false,
                        includeAmbiguous: false,
                        includeHighQValuePsms: false);

            List<PeptideSpectralMatch> modifiedVariantPeptides = filteredVariants
                .Where(p => p.ModsIdentified != null && p.ModsIdentified.Count > 0 && p is PeptideSpectralMatch)
                .Select(p => (PeptideSpectralMatch)p)
                .ToList(); //modification can be on any AA in variant peptide

            List<PeptideSpectralMatch> modifiedVariantSitePeptides = new();// modification is speciifcally on the variant residue within the peptide
            foreach (PeptideSpectralMatch entry in modifiedVariantPeptides)
            {
                PeptideWithSetModifications firstOrDefault = entry.BestMatchingBioPolymersWithSetMods.FirstOrDefault().SpecificBioPolymer as PeptideWithSetModifications;

                var variantPWSM = firstOrDefault;
                var peptideMods = variantPWSM.AllModsOneIsNterminus.Values.ToList();
                var variantProteinModifications = variantPWSM.Parent.OneBasedPossibleLocalizedModifications.Where(k => k.Key >= variantPWSM.OneBasedStartResidue && k.Key <= variantPWSM.OneBasedEndResidue).ToList();
                var variants = firstOrDefault.Protein.AppliedSequenceVariations.Where(v => firstOrDefault.IntersectsAndIdentifiesVariation(v).identifies).ToList();
                bool modifiedVariant = false;
                foreach (var mod in variantProteinModifications)
                {
                    var residue = mod.Key;
                    var peptideModsIdentified = mod.Value.Intersect(peptideMods).ToList().Count;
                    var modOnVariant = variants.Where(p => p.OneBasedBeginPosition >= residue && p.OneBasedEndPosition <= residue);
                    if (modOnVariant.Any() && peptideModsIdentified != 0)
                    {
                        modifiedVariant = true;
                    }
                }
                if (modifiedVariant == true)
                {
                    modifiedVariantSitePeptides.Add(entry);
                }
            }
            foreach (var peptide in confidentVariantPeps)
            {
                var variantPWSM =
                    peptide.BestMatchingBioPolymersWithSetMods.FirstOrDefault()?.SpecificBioPolymer is PeptideWithSetModifications peptideWithSetModifications
                        ? peptideWithSetModifications
                        : null;//TODO: expand to all peptide options not just the first
                var variants = variantPWSM.Protein.AppliedSequenceVariations;
                var culture = CultureInfo.CurrentCulture;
                // these bools allow for us to accurrately count the number of peptides that have at least one variants of a given type.
                // they will prevent double counting if a variant type is found more than once in a given peptide (most typically missense, but all will be covered)
                bool SNVmissenseIdentified = false;
                bool MNVmissenseIdentified = false;
                bool insertionIdentified = false;
                bool deletionIdentified = false;
                bool frameshiftIdentified = false;
                bool stopGainIdentified = false;
                bool stopLossIdentifed = false;

                foreach (var variant in variants)
                {
                    if (variantPWSM.IntersectsAndIdentifiesVariation(variant).identifies == true)
                    {
                        if (culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "missense_variant", CompareOptions.IgnoreCase) >= 0)
                        {
                            if (variant.VariantCallFormatDataString.ReferenceAlleleString.Length == 1 && variant.VariantCallFormatDataString.AlternateAlleleString.Length == 1)
                            {
                                if (SNVmissenseIdentified == false)
                                {
                                    SNVmissenseCount++;
                                    SNVmissenseIdentified = true;
                                }
                                SNVmissenseVariants.AddOrCreate(variantPWSM.Protein, variant);
                            }
                            else
                            {
                                if (MNVmissenseIdentified == false)
                                {
                                    MNVmissenseCount++;
                                    MNVmissenseIdentified = true;
                                }
                                MNVmissenseVariants.AddOrCreate(variantPWSM.Protein, variant);
                            }
                        }
                        else if (culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "frameshift_variant", CompareOptions.IgnoreCase) >= 0)
                        {
                            if (frameshiftIdentified == false)
                            {
                                frameshiftCount++;
                                frameshiftIdentified = true;
                            }
                            frameshiftVariants.AddOrCreate(variantPWSM.Protein, variant);
                        }
                        else if (culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "stop_gained", CompareOptions.IgnoreCase) >= 0)
                        {
                            if (stopGainIdentified == false)
                            {
                                stopGainCount++;
                                stopGainIdentified = true;
                            }
                            stopGainVariants.AddOrCreate(variantPWSM.Protein, variant);
                        }
                        else if ((culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "conservative_inframe_insertion", CompareOptions.IgnoreCase) >= 0) || (culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "disruptive_inframe_insertion", CompareOptions.IgnoreCase) >= 0))
                        {
                            if (insertionIdentified == false)
                            {
                                insertionCount++;
                                insertionIdentified = true;
                            }
                            insertionVariants.AddOrCreate(variantPWSM.Protein, variant);
                        }
                        else if ((culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "conservative_inframe_deletion", CompareOptions.IgnoreCase) >= 0) || (culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "disruptive_inframe_deletion", CompareOptions.IgnoreCase) >= 0))
                        {
                            if (deletionIdentified == false)
                            {
                                deletionCount++;
                                deletionIdentified = true;
                            }
                            deletionVariants.AddOrCreate(variantPWSM.Protein, variant);
                        }
                        else if (culture.CompareInfo.IndexOf(variant.VariantCallFormatDataString.Description, "stop_loss", CompareOptions.IgnoreCase) >= 0)
                        {
                            if (stopLossIdentifed == false)
                            {
                                stopLossCount++;
                                stopLossIdentifed = true;
                            }
                            stopLossVariants.AddOrCreate(variantPWSM.Protein, variant);
                        }
                    }
                }
            }
            int SNVmissenseSites = 0;
            foreach (var entry in SNVmissenseVariants)
            {
                SNVmissenseSites += entry.Value.Count;
            }

            int MNVmissenseSites = 0;
            foreach (var entry in MNVmissenseVariants)
            {
                MNVmissenseSites += entry.Value.Count;
            }

            int insertionSites = 0;
            foreach (var entry in insertionVariants)
            {
                insertionSites += entry.Value.Count;
            }

            int deletionSites = 0;
            foreach (var entry in deletionVariants)
            {
                deletionSites += entry.Value.Count;
            }

            int frameshiftSites = 0;
            foreach (var entry in frameshiftVariants)
            {
                frameshiftSites += entry.Value.Count;
            }

            int stopGainSites = 0;
            foreach (var entry in stopGainVariants)
            {
                stopGainSites += entry.Value.Count;
            }

            int stopLossSites = 0;
            foreach (var entry in stopLossVariants)
            {
                stopLossSites += entry.Value.Count;
            }

            int totalVariantSites = SNVmissenseSites + MNVmissenseSites + insertionSites + deletionSites + frameshiftSites + stopGainSites + stopLossSites;

            string[] variantResults = new string[25];
            variantResults[0] = "Variant Result Summary";
            variantResults[2] = "--------------------------------------------------";
            variantResults[4] = "Number of potential variant containing peptides identified at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + fdrPsms.TargetPsmsAboveThreshold;
            variantResults[5] = "Number of unqiuely identified variant peptides at " + filteredVariants.FilterThreshold * 100 + "% group FDR: " + filteredVariants.TargetPsmsAboveThreshold;
            variantResults[6] = "Number of unique variants: " + totalVariantSites;
            variantResults[7] = "Number of SNV missense variant containing peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + SNVmissenseCount;
            variantResults[8] = "Number of unique SNV missense variants: " + SNVmissenseSites;
            variantResults[9] = "Number of MNV missense variant containing peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + MNVmissenseCount;
            variantResults[10] = "Number of unique MNV missense variants: " + MNVmissenseSites;
            variantResults[11] = "Number of frameshift variant containing peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + frameshiftCount;
            variantResults[12] = "Number of unique frameshift variants: " + frameshiftSites;
            variantResults[13] = "Number of inframe insertion variant containing peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + insertionCount;
            variantResults[14] = "Number of unique inframe insertion variants: " + insertionSites;
            variantResults[15] = "Number of inframe deletion variant containing peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + deletionCount;
            variantResults[16] = "Number of unique inframe deletion variants: " + deletionSites;
            variantResults[17] = "Number of stop gain variant containing peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + stopGainCount;
            variantResults[18] = "Number of unique stop gain variants: " + stopGainSites;
            variantResults[19] = "Number of stop loss variant containing peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR: " + stopLossCount;
            variantResults[20] = "Number of unique stop loss variants: " + stopLossSites;
            variantResults[21] = "Number of variant peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR with unambiguous localized modifications: " + modifiedVariantPeptides.Count;
            variantResults[22] = "Number of variant peptides at " + fdrPsms.FilterThreshold * 100 + "% group FDR with unambiguous localized modifications at the variant sites : " + modifiedVariantSitePeptides.Count;

            string filePath = Path.Combine(Parameters.OutputFolder, "VariantAnalysisResultSummary.txt");
            File.WriteAllLines(filePath, variantResults);
        }

        private static void WriteTree(BinTreeStructure myTreeStructure, string writtenFile)
        {
            using (StreamWriter output = new(writtenFile))
            {
                output.WriteLine("MassShift\tCount\tCountDecoy\tCountTarget\tCountLocalizeableTarget\tCountNonLocalizeableTarget\tFDR\tArea 0.01t\tArea 0.255\tFracLocalizeableTarget\tMine\tUnimodID\tUnimodFormulas\tUnimodDiffs\tAA\tCombos\tModsInCommon\tAAsInCommon\tResidues\tprotNtermLocFrac\tpepNtermLocFrac\tpepCtermLocFrac\tprotCtermLocFrac\tFracWithSingle\tOverlappingFrac\tMedianLength\tUniprot");
                foreach (Bin bin in myTreeStructure.FinalBins.OrderByDescending(b => b.Count))
                {
                    output.WriteLine(bin.MassShift.ToString("F4", CultureInfo.InvariantCulture)
                        + "\t" + bin.Count.ToString(CultureInfo.InvariantCulture)
                        + "\t" + bin.CountDecoy.ToString(CultureInfo.InvariantCulture)
                        + "\t" + bin.CountTarget.ToString(CultureInfo.InvariantCulture)
                        + "\t" + bin.LocalizeableTarget.ToString(CultureInfo.InvariantCulture)
                        + "\t" + (bin.CountTarget - bin.LocalizeableTarget).ToString(CultureInfo.InvariantCulture)
                        + "\t" + (bin.Count == 0 ? double.NaN : (double)bin.CountDecoy / bin.Count).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (Normal.CDF(0, 1, bin.ComputeZ(0.01))).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (Normal.CDF(0, 1, bin.ComputeZ(0.255))).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (bin.CountTarget == 0 ? double.NaN : (double)bin.LocalizeableTarget / bin.CountTarget).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + bin.Mine
                        + "\t" + bin.UnimodId
                        + "\t" + bin.UnimodFormulas
                        + "\t" + bin.UnimodDiffs
                        + "\t" + bin.AA
                        + "\t" + bin.Combos
                        + "\t" + string.Join(",", bin.ModsInCommon.OrderByDescending(b => b.Value).Where(b => b.Value > bin.CountTarget / 10.0).Select(b => b.Key + ":" + ((double)b.Value / bin.CountTarget).ToString("F3", CultureInfo.InvariantCulture)))
                        + "\t" + string.Join(",", bin.AAsInCommon.OrderByDescending(b => b.Value).Where(b => b.Value > bin.CountTarget / 10.0).Select(b => b.Key + ":" + ((double)b.Value / bin.CountTarget).ToString("F3", CultureInfo.InvariantCulture)))
                        + "\t" + string.Join(",", bin.ResidueCount.OrderByDescending(b => b.Value).Select(b => b.Key + ":" + b.Value))
                        + "\t" + (bin.LocalizeableTarget == 0 ? double.NaN : (double)bin.ProtNlocCount / bin.LocalizeableTarget).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (bin.LocalizeableTarget == 0 ? double.NaN : (double)bin.PepNlocCount / bin.LocalizeableTarget).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (bin.LocalizeableTarget == 0 ? double.NaN : (double)bin.PepClocCount / bin.LocalizeableTarget).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (bin.LocalizeableTarget == 0 ? double.NaN : (double)bin.ProtClocCount / bin.LocalizeableTarget).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (bin.FracWithSingle).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + ((double)bin.Overlapping / bin.CountTarget).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + (bin.MedianLength).ToString("F3", CultureInfo.InvariantCulture)
                        + "\t" + bin.UniprotID);
                }
            }
        }

        private static void WritePsmsForPercolator(List<SpectralMatch> psmList, string writtenFileForPercolator)
        {
            using (StreamWriter output = new StreamWriter(writtenFileForPercolator))
            {
                // The feature set PEP trained on (RNA searches wrote the protein set before). Search tasks never
                // hold crosslink matches, so this is the standard, top-down or RNA set.
                string searchType = psmList.FirstOrDefault(p => p != null) is SpectralMatch first
                    ? FdrAnalysisEngine.GetPepSearchType(first)
                    : "standard";

                string header = "SpecId\tLabel\tScanNr\t";
                header += String.Join("\t", PsmData.trainingInfos[searchType]);
                header += $"\t{GlobalVariables.AnalyteType.GetUniqueFormLabel()}s\t{GlobalVariables.AnalyteType.GetBioPolymerLabel()}s";

                output.WriteLine(header);

                StringBuilder directions = new StringBuilder();
                directions.Append("DefaultDirection\t-\t-");

                foreach (var headerVariable in PsmData.trainingInfos[searchType])
                {
                    directions.Append("\t");
                    directions.Append(PsmData.assumedAttributeDirection[headerVariable]);
                }

                output.WriteLine(directions.ToString());

                int idNumber = 0;
                foreach (SpectralMatch psm in psmList.Where(p => p.PsmData_forPEPandPercolator != null).OrderByDescending(p => p.Score))
                {
                    foreach (var peptide in psm.BestMatchingBioPolymersWithSetMods)
                    {
                        output.Write(idNumber.ToString());
                        output.Write('\t' + (peptide.SpecificBioPolymer.Parent.IsDecoy ? -1 : 1).ToString());
                        output.Write('\t' + psm.ScanNumber.ToString());
                        output.Write(psm.PsmData_forPEPandPercolator.ToString(searchType));
                        output.Write('\t' + (peptide.SpecificBioPolymer.PreviousResidue + "." + peptide.SpecificBioPolymer.FullSequence + "." + peptide.SpecificBioPolymer.NextResidue).ToString());
                        output.Write('\t' + (peptide.SpecificBioPolymer.Parent.Accession).ToString());
                        output.WriteLine();
                    }
                    idNumber++;
                }
            }
        }

        private void WriteProteinGroupsToTsv(List<EngineLayer.ProteinGroup> proteinGroups, string filePath, List<string> nestedIds, FilteredPsms filteredPsms)
        {
            if (proteinGroups != null && proteinGroups.Any())
            {
                // Set threshold based on the filter type being used
                double qValueThreshold = ProteinGroupQValueThreshold(filteredPsms);

                using (StreamWriter output = new StreamWriter(filePath))
                {
                    output.WriteLine(proteinGroups.First().GetTabSeparatedHeader());
                    for (int i = 0; i < proteinGroups.Count; i++)
                    {
                        if (!ProteinGroupIsWritten(proteinGroups[i], qValueThreshold))
                        {
                            continue;
                        }
                        else
                        {
                            output.WriteLine(proteinGroups[i]);
                        }
                    }
                }
                FinishedWritingFile(filePath, nestedIds);
            }
        }

        #region Results.txt helpers

        /// <summary>
        /// This is a handy dictionary to keep track of the PSM, peptide and protein count results at the
        ///  "All" level and at the individual raw file level.
        ///  The keys are a tuple such as ("All", "PSMs") or ("RawFileName", "Peptides")
        ///   The values are the results as a string
        /// </summary>
        private void ConstructResultsDictionary()
        {
            ResultsDictionary = new()
            {
                { ("All", $"{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s"), "" },
                { ("All", GlobalVariables.AnalyteType.GetUniqueFormLabel()), "" }
            };

            if (Parameters.CurrentRawFileList.Count > 1 && Parameters.SearchParameters.WriteIndividualFiles)
            {
                foreach (var rawFile in Parameters.CurrentRawFileList)
                {
                    string fileNameWithoutExtension = Path.GetFileNameWithoutExtension(rawFile);
                    ResultsDictionary.Add((fileNameWithoutExtension, $"{GlobalVariables.AnalyteType.GetSpectralMatchLabel()}s"), "");
                    ResultsDictionary.Add((fileNameWithoutExtension, GlobalVariables.AnalyteType.GetUniqueFormLabel()), "");
                }
            }

            if (Parameters.SearchParameters.DoParsimony)
            {
                ResultsDictionary.Add(("All", $"{GlobalVariables.AnalyteType.GetBioPolymerLabel()}s"), "");
                if (Parameters.CurrentRawFileList.Count > 1 && Parameters.SearchParameters.WriteIndividualFiles)
                {
                    foreach (var rawFile in Parameters.CurrentRawFileList)
                    {
                        string fileNameWithoutExtension = Path.GetFileNameWithoutExtension(rawFile);
                        ResultsDictionary.Add((fileNameWithoutExtension, $"{GlobalVariables.AnalyteType.GetBioPolymerLabel()}s"), "");
                    }
                }
            }
        }

        private string AllResultsTotals()
        {
            StringBuilder sb = new();
            foreach (var key in ResultsDictionary.Keys)
            {
                if (key.Item1 == "All")
                {
                    sb.AppendLine(ResultsDictionary[key]);
                }
            }
            
            var keys = ResultsDictionary.Keys.Where(k => k.Item1 != "All").OrderBy(k=>k.Item1).ToList();
            if (keys.Any())
            {
                sb.AppendLine();
                var item1 = keys.First().Item1;
                foreach (var key in keys)
                {
                    if (key.Item1 != item1)
                    {
                        sb.AppendLine();
                        item1 = key.Item1;
                    }
                    sb.AppendLine(ResultsDictionary[key]);
                }
            }
            return sb.ToString();
        }

        private void AddResultsTotalsToAllResultsTsv()
        {
            Parameters.SearchTaskResults.AddPsmPeptideProteinSummaryText(AllResultsTotals());
        }

        #endregion

        private void WritePeptideQuantificationResultsToTsv(FlashLfqResults flashLFQResults, string outputFolder, string fileName, List<string> nestedIds)
        {
            var fullSeqPath = Path.Combine(outputFolder, fileName + ".tsv");

            flashLFQResults.WriteResults(null, fullSeqPath, null, null, true);

            FinishedWritingFile(fullSeqPath, nestedIds);
        }

        private void WritePeakQuantificationResultsToTsv(FlashLfqResults flashLFQResults, string outputFolder, string fileName, List<string> nestedIds)
        {
            var peaksPath = Path.Combine(outputFolder, fileName + ".tsv");

            flashLFQResults.WriteResults(peaksPath, null, null, null, true);

            FinishedWritingFile(peaksPath, nestedIds);
        }

        /// <summary>
        /// Writes one spectra file's quantified peaks: the rows AllQuantifiedPeaks.tsv holds for that file, with its
        /// header and in its order (FlashLfqResults.WriteResults sorts each file's peaks by intensity, highest first).
        /// </summary>
        private void WriteIndividualFilePeaksToTsv(List<ChromatographicPeak> peaks, string outputFolder, string fileName, List<string> nestedIds)
        {
            var peaksPath = Path.Combine(outputFolder, fileName + ".tsv");

            using (StreamWriter output = new StreamWriter(peaksPath))
            {
                output.WriteLine(ChromatographicPeak.TabSeparatedHeader);
                foreach (var peak in peaks.OrderByDescending(p => p.Intensity))
                {
                    output.WriteLine(peak.ToString());
                }
            }

            FinishedWritingFile(peaksPath, nestedIds);
        }

        /// <summary>
        /// Writes the digestion product counts for each protein to a .tsv file.
        /// </summary>
        private void WriteDigestionCountByProtein()
        {
            if (DigestionCountDictionary.IsNullOrEmpty())
                return;

            var nestedIds = new List<string> { Parameters.SearchTaskId };
            var countByProteinPath = Path.Combine(Parameters.OutputFolder, $"DigestionCountsBy{GlobalVariables.AnalyteType.GetBioPolymerLabel()}s.tsv");

            // write all values to file
            using (var writer = new StreamWriter(countByProteinPath))
            {
                writer.WriteLine("Protein Accession\tPrimary Sequence\tDigestion Products");
                foreach (var proteinEntry in DigestionCountDictionary!)
                {
                    if (!Parameters.SearchParameters.WriteDecoys && proteinEntry.Key.Accession.StartsWith(GlobalVariables.DecoyIdentifier))
                        continue;
                    writer.WriteLine($"{proteinEntry.Key.Accession}\t{proteinEntry.Key.BaseSeqeunce}\t{proteinEntry.Value}");
                }
            }
            FinishedWritingFile(countByProteinPath, nestedIds);
        }

        /// <summary>
        /// Writes a histogram of digestion product counts to a .tsv file.
        /// </summary>
        private void WriteDigestionCountHistogram()
        {
            if (DigestionCountDictionary.IsNullOrEmpty())
                return;

            var nestedIds = new List<string> { Parameters.SearchTaskId };
            var countHistogramPath = Path.Combine(Parameters.OutputFolder, $"DigestionCountHistogram.tsv");

            // Create Histogram
            var countDictionary = new Dictionary<int, int>(CommonParameters.DigestionParams.MaxModificationIsoforms);
            foreach (var proteinEntry in DigestionCountDictionary!)
            {
                if (!Parameters.SearchParameters.WriteDecoys && proteinEntry.Key.Accession.StartsWith(GlobalVariables.DecoyIdentifier))
                    continue;
                countDictionary.Increment(proteinEntry.Value);
            }

            // Write Histogram
            using (StreamWriter writer = new(countHistogramPath))
            {
                writer.WriteLine($"Digestion Products\tCount of {GlobalVariables.AnalyteType.GetBioPolymerLabel()}s");
                foreach (var count in countDictionary.OrderBy(p => p.Key))
                {
                    writer.WriteLine($"{count.Key}\t{count.Value}");
                }
            }
            FinishedWritingFile(countHistogramPath, nestedIds);
        }
    }
}
