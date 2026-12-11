using EngineLayer;
using FlashLFQ;
using Quantification;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;
using EngineLayer.DatabaseLoading;
using Omics.Digestion;
using Omics.Modifications;
using Omics;
using MzLibUtil;
using Readers.SpectralLibrary;

namespace TaskLayer
{
    public class PostSearchAnalysisParameters
    {
        public MyTaskResults SearchTaskResults { get; set; }
        public string SearchTaskId { get; set; }
        public SearchParameters SearchParameters { get; set; }
        public List<IBioPolymer> BioPolymerList { get; set; }
        public List<Modification> VariableModifications { get; set; }
        public List<Modification> FixedModifications { get; set; }
        public Modification MultiplexModification { get; set; }
        public HashSet<IDigestionParams> ListOfDigestionParams { get; set; }
        public List<SpectralMatch> AllSpectralMatches { get; set; }
        public FlashLfqResults FlashLfqResults { get; set; }

        /// <summary>
        /// Results of the isobaric (TMT/iTRAQ) quantification run, or null when multiplex
        /// quantification was not requested, no TMT design file was found, or the run failed.
        /// The per-channel protein values are additionally written onto each
        /// <see cref="EngineLayer.ProteinGroup"/> itself.
        /// </summary>
        public QuantificationResults MultiplexQuantificationResults { get; set; }
        public int NumNotches { get; set; }
        public string OutputFolder { get; set; }
        public string IndividualResultsOutputFolder { get; set; }
        public FileSpecificParameters[] FileSettingsList { get; set; }
        /// <summary>
        /// NumMs2SpectraPerFile key is filename, value is an int[] of length 2, value[0] is the number of MS2 spectra, value[1] is the number of different precursors assigned to those scans
        /// </summary>
        public Dictionary<string, int[]> NumMs2SpectraPerFile { get; set; } 
        public MyFileManager MyFileManager { get; set; }
        public List<DbForTask> DatabaseFilenameList { get; set; }
        public List<string> CurrentRawFileList { get; set; }

        /// <summary>The acquired files the run started from (see MetaMorpheusTask.AcquiredSpectraFiles), or null.</summary>
        public List<string> AcquiredSpectraFiles { get; set; }

        /// <summary>Each averaged file searched and the file it was averaged from (see MetaMorpheusTask.UnaveragedSpectraFiles), or null.</summary>
        public IReadOnlyDictionary<string, string> UnaveragedSpectraFiles { get; set; }

        /// <summary>The SDRF beside the run's spectra files, for this run only (see MetaMorpheusTask.RunSdrf), or null.</summary>
        public SdrfForRun RunSdrf { get; set; }

        /// <summary>
        /// Each searched file's instrument model, as the search's own load of the file read it (SourceFile), keyed
        /// by path. The SDRF takes it from here rather than opening every file a second time.
        /// </summary>
        public Dictionary<string, CvParam> InstrumentModelsByFile { get; set; }
        public SpectralLibrary SpectralLibrary { get; set; }
    }
}