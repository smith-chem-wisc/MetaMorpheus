using System.Collections.Generic;
using EngineLayer;
using MzLibUtil;
using Nett;
using Proteomics.ProteolyticDigestion;
using MassSpectrometry;
using Omics.Digestion;
using Omics.Fragmentation;
using Transcriptomics.Digestion;

namespace TaskLayer
{
    public class FileSpecificParameters
    {
        public FileSpecificParameters(TomlTable tomlTable)
        {
            if (tomlTable == null)
                throw new MetaMorpheusException("File-specific parameters TOML table cannot be null");

            foreach (var keyValuePair in tomlTable)
            {
                switch (keyValuePair.Key)
                {
                    // we're using the name of the variable here and not a fixed string
                    // in case the variable name changes at some point
                    case nameof(PrecursorMassTolerance):
                        PrecursorMassTolerance = keyValuePair.Value.Get<Tolerance>(); break;
                    case nameof(ProductMassTolerance):
                        ProductMassTolerance = keyValuePair.Value.Get<Tolerance>(); break;
                    case nameof(ProductMassTolerance_LowRes):
                        ProductMassTolerance_LowRes = keyValuePair.Value.Get<Tolerance>(); break;
                    case nameof(DigestionAgent): // Support new tomls that labeled by Digestion Agent Type instead of specific type
                        string valueString = keyValuePair.Value.Get<string>();
                        if (TryReadRemovedProtease(valueString))
                            break;

                        // If type is top-down we only have the analyte type to go off of. 
                        // This should be updated if there is ever an Rnase and Protease that share a same name. 
                        if (valueString.Contains("top-down"))
                        {
                            if (GlobalVariables.AnalyteType == AnalyteType.Oligo)
                                DigestionAgent = keyValuePair.Value.Get<Rnase>();
                            else
                                DigestionAgent = keyValuePair.Value.Get<Protease>();
                        }

                        // If type is not top-down we can check the digestion agent dictionaries. 
                        if (ProteaseDictionary.Dictionary.ContainsKey(valueString))
                            DigestionAgent = keyValuePair.Value.Get<Protease>();
                        else if (RnaseDictionary.Dictionary.ContainsKey(valueString))
                            DigestionAgent = keyValuePair.Value.Get<Rnase>();
                        else
                            throw new MetaMorpheusException("Unrecognized digestion agent type \"" + valueString + "\" in file-specific parameters toml");
                        break;
                    case "Rnase": // Support old tomls that labeled by Digestion Agent Type instead of DigestionAgent
                        DigestionAgent = keyValuePair.Value.Get<Rnase>();
                        break;
                    case "Protease": // Support old tomls that labeled by Digestion Agent Type instead of DigestionAgent
                        if (!TryReadRemovedProtease(keyValuePair.Value.Get<string>()))
                            DigestionAgent = keyValuePair.Value.Get<Protease>();
                        break;
                    case nameof(SearchModeType):
                        SearchModeType = keyValuePair.Value.Get<CleavageSpecificity>(); break;
                    case nameof(MinPeptideLength):
                        MinPeptideLength = keyValuePair.Value.Get<int>(); break;
                    case nameof(MaxPeptideLength):
                        MaxPeptideLength = keyValuePair.Value.Get<int>(); break;
                    case nameof(MaxMissedCleavages):
                        MaxMissedCleavages = keyValuePair.Value.Get<int>(); break;
                    case nameof(MaxModsForPeptide):
                        MaxModsForPeptide = keyValuePair.Value.Get<int>(); break;
                    case nameof(SeparationType):
                        SeparationType = keyValuePair.Value.Get<string>(); break;


                    case nameof(DissociationType):
                        DissociationType = keyValuePair.Value.Get<DissociationType>(); break;
                    case nameof(CustomIons):
                        CustomIons = keyValuePair.Value.Get<List<ProductType>>(); break;

                    case nameof(PrecursorDeconvolutionParameters):
                        PrecursorDeconvolutionParameters = keyValuePair.Value.Get<DeconvolutionParameters>(); break;
                    case nameof(ProductDeconvolutionParameters):
                        ProductDeconvolutionParameters = keyValuePair.Value.Get<DeconvolutionParameters>(); break;

                    default:
                        throw new MetaMorpheusException("Unrecognized parameter \"" + keyValuePair.Key + "\" in file-specific parameters toml");
                }
            }

            // The removed protease was semi-specific itself, so a file naming it said Full, or nothing. After the loop,
            // because the keys come in any order.
            if (RemovedProteaseName != null && SearchModeType is null or CleavageSpecificity.Full)
                SearchModeType = CleavageSpecificity.Semi;
        }

        /// <summary>
        /// Reads the name of a semi-specific protease mzLib no longer ships ("semi-trypsin") as the fully specific protease
        /// that replaces it. False, with nothing read, for any other name.
        /// </summary>
        private bool TryReadRemovedProtease(string name)
        {
            Protease replacement = MetaMorpheusTask.FindReplacementForRemovedProtease(name);
            if (replacement == null)
                return false;

            DigestionAgent = replacement;
            RemovedProteaseName = name;
            return true;
        }

        public FileSpecificParameters()
        {
            // everything initialized to null
        }

        public Tolerance PrecursorMassTolerance { get; set; }
        public Tolerance ProductMassTolerance { get; set; }
        public Tolerance ProductMassTolerance_LowRes { get; set; }
        public DigestionAgent DigestionAgent { get; set; }

        /// <summary>
        /// Semi makes this file's digestion semi-specific under a fully specific task. Null, the usual case, leaves the task's
        /// search mode. A task that asks for seeds (the non-specific search) keeps its own whatever the file says; see
        /// <see cref="MetaMorpheusTask.GetFileSpecificDigestionParams"/>.
        /// </summary>
        public CleavageSpecificity? SearchModeType { get; set; }

        /// <summary>
        /// The removed protease the toml named, which was read as <see cref="DigestionAgent"/> with
        /// <see cref="SearchModeType"/> Semi, or null. Not a setting: it is internal so that it is never written to a toml.
        /// </summary>
        internal string RemovedProteaseName { get; private set; }

        public int? MinPeptideLength { get; set; }
        public int? MaxPeptideLength { get; set; }
        public int? MaxMissedCleavages { get; set; }
        public int? MaxModsForPeptide { get; set; }
        public DissociationType? DissociationType { get; set; }
        public string SeparationType { get; set; }

        public List<ProductType> CustomIons { get; set; }

        public DeconvolutionParameters PrecursorDeconvolutionParameters { get; set; }
        public DeconvolutionParameters ProductDeconvolutionParameters { get; set; }

        public FileSpecificParameters Clone()
        {
            return new FileSpecificParameters
            {
                PrecursorMassTolerance = this.PrecursorMassTolerance,
                ProductMassTolerance = this.ProductMassTolerance,
                ProductMassTolerance_LowRes = this.ProductMassTolerance_LowRes,
                DigestionAgent = this.DigestionAgent,
                SearchModeType = this.SearchModeType,
                MinPeptideLength = this.MinPeptideLength,
                MaxPeptideLength = this.MaxPeptideLength,
                MaxMissedCleavages = this.MaxMissedCleavages,
                MaxModsForPeptide = this.MaxModsForPeptide,
                DissociationType = this.DissociationType,
                SeparationType = this.SeparationType,
                CustomIons = this.CustomIons != null ? new List<ProductType>(this.CustomIons) : null,
                PrecursorDeconvolutionParameters = this.PrecursorDeconvolutionParameters,
                ProductDeconvolutionParameters = this.ProductDeconvolutionParameters
            };
        }
    }
}