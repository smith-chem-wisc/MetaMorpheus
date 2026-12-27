using EngineLayer;
using EngineLayer.GlycoSearch;
using EngineLayer.FdrAnalysis;
using EngineLayer.SpectrumMatch;
using Proteomics;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using EngineLayer.DatabaseLoading;
using FlashLFQ;
using MassSpectrometry;
using Omics.Digestion;
using Omics.Modifications;
using Omics.SpectrumMatch;
using Proteomics.ProteolyticDigestion;
using Readers;
using ProteinGroup = EngineLayer.ProteinGroup;
using Omics;

namespace TaskLayer
{
    public class PostGlycoSearchAnalysisTask : MetaMorpheusTask
    {
        public PostGlycoSearchAnalysisParameters Parameters { get; set; }
        private List<EngineLayer.ProteinGroup> ProteinGroups { get; set; }
        public PostGlycoSearchAnalysisTask() : base(MyTask.GlycoSearch)
        {
        }

        protected override MyTaskResults RunSpecific(string OutputFolder, List<DbForTask> dbFilenameList, List<string> currentRawFileList, string taskId, FileSpecificParameters[] fileSettingsList)
        {
            MyTaskResults = new MyTaskResults(this);
            return null;
        }

        public MyTaskResults Run(string OutputFolder, List<DbForTask> dbFilenameList, List<string> currentRawFileList, string taskId, FileSpecificParameters[] fileSettingsList, List<GlycoSpectralMatch> allPsms, CommonParameters commonParameters, GlycoSearchParameters glycoSearchParameters, List<Protein> proteinList, List<Modification> variableModifications, List<Modification> fixedModifications, List<string> localizeableModificationTypes, MyTaskResults MyTaskResults)
        {
            if (!Parameters.GlycoSearchParameters.WriteDecoys)
            {
                allPsms.RemoveAll(b => b.IsDecoy);
            }
            if (!Parameters.GlycoSearchParameters.WriteContaminants)
            {
                allPsms.RemoveAll(b => b.IsContaminant);
            }
            var allPSMs = allPsms.OrderByDescending(p => p.Score).ToList();

            //This is all psms for all files including glyco- and non-glyco psms.
            SingleFDRAnalysis(allPSMs, commonParameters, new List<string> { taskId });

            List<GlycoSpectralMatch> filteredPsms = allPSMs.Where(p => p.FdrInfo.QValue <= 0.01).ToList();

            //write individual file results
            if (Parameters.GlycoSearchParameters.WriteIndividualFiles)
            {
                string individualFileResults = Path.Combine(OutputFolder, "IndividualFileResults");
                if (!Directory.Exists(individualFileResults))
                {
                    Directory.CreateDirectory(individualFileResults);
                }

                

                foreach (var fileSpecificPSMs in filteredPsms.GroupBy(p => p.FullFilePath)) //group by file path, and the path will be the key for the dictionary
                {
                    string individualFileFolder = Path.GetFileNameWithoutExtension(fileSpecificPSMs.Key); //folder name.
                    string individualFileFolderPath = Path.Combine(individualFileResults, individualFileFolder);
                    if (!Directory.Exists(individualFileFolderPath))
                    {
                        Directory.CreateDirectory(individualFileFolderPath);
                    }
                    var fspList = fileSpecificPSMs.ToList();
                    if (Parameters.GlycoSearchParameters.DoParsimony)
                    {
                        GlycoProteinAnalysis(fspList, individualFileFolderPath, individualFileFolder); //Creat the proteinGroups file 

                        // These reports are written long before QuantificationAnalysis runs, so without
                        // this they carry no spectral count or occupancy at all. One file per report.
                        PopulateCountBasedOccupancy(new List<SpectraFileInfo>
                        {
                            new SpectraFileInfo(fullFilePathWithExtension: fileSpecificPSMs.Key, condition: "", biorep: 0, fraction: 0, techrep: 0)
                        });

                        WriteProteinResults(individualFileFolderPath, individualFileFolder);
                    }
                    
                    foreach (GlycoSpectralMatch gsm in fspList) //maybe this needs to be the filterd list???
                    {
                        gsm.ResolveAllAmbiguities();
                    }
                    var individualFilePsmsPath = Path.Combine(individualFileFolderPath, individualFileFolder + "_AllPSMs.psmtsv");
                    WriteGlycoFile.WritePsmGlycoToTsv(fspList, individualFilePsmsPath, false);//this is everything, glyco and non-glyco
                    //the individual file AllPSMs was just written. The next method writes only those PSMs that have a glyco mod
                    DivideGlycoPsmsIntoGroupsWriteToTsv(glycoSearchParameters.GlycoSearchType, fspList, commonParameters, taskId, individualFileFolderPath, individualFileFolder);
                }
            }

            //write combined results
            switch (glycoSearchParameters.GlycoSearchType)
            {
                case GlycoSearchType.OGlycanSearch:
                    var OglyInAllPsms = filteredPsms.Where(p => p.Routes != null).ToList(); //Try to filter out the non-glyco psms
                    if (OglyInAllPsms.Any()) // Is there any gsms in the allPsms?
                    {
                        SingleFDRAnalysis(OglyInAllPsms, commonParameters, new List<string> { taskId });
                        var writtenFileOGlyco = Path.Combine(OutputFolder, "oglyco.psmtsv");

                        var ProteinLevelLocalization = GlycoProteinParsimony.ProteinLevelGlycoParsimony(OglyInAllPsms.Where(p => p.Accession != null && p.OneBasedStartResidue.HasValue).ToList());
                        var seen_oglyco_localization_file = Path.Combine(OutputFolder, "seen_oglyco_localization.tsv"); //generate the localization file
                        WriteGlycoFile.WriteSeenProteinGlycoLocalization(ProteinLevelLocalization, seen_oglyco_localization_file);

                        var protein_oglyco_localization_file = Path.Combine(OutputFolder, "protein_oglyco_localization.tsv");
                        WriteGlycoFile.WriteProteinGlycoLocalization(ProteinLevelLocalization, protein_oglyco_localization_file);

                        if (glycoSearchParameters.ApplyGlycoproteaseCleavageRule)
                        {
                            var cleavageRuleSites = CleavageRuleSite.Find(OglyInAllPsms
                                .Where(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant && p.Accession != null && p.OneBasedStartResidue.HasValue)
                                .Select(p => ((DigestionProduct)p.BestMatchingBioPolymersWithSetMods.First().SpecificBioPolymer, p.DigestionParams.DigestionAgent, Level1SiteKeys(p))));
                            WriteGlycoFile.WriteCleavageRuleSites(cleavageRuleSites, Path.Combine(OutputFolder, "oglyco_cleavage_rule_sites.tsv"));
                        }
                        // Writing the oglyco results to a file and summary text
                        WriteGlycoFile.WritePsmGlycoToTsv(OglyInAllPsms, writtenFileOGlyco, true); //we write this last so localization can be attempted 
                        

                    }
                    break;
                case GlycoSearchType.NGlycanSearch:
                    var NglyInAllPsms = filteredPsms.Where(p => p.GlycanScore > 0 && p.Routes == null).ToList();
                    if (NglyInAllPsms.Any())
                    {
                        SingleFDRAnalysis(NglyInAllPsms, commonParameters, new List<string> { taskId });

                        var writtenFileNGlyco = Path.Combine(OutputFolder, "nglyco.psmtsv");

                        var ProteinLevelLocalization = GlycoProteinParsimony.ProteinLevelGlycoParsimony(NglyInAllPsms.Where(p => p.Accession != null && p.OneBasedStartResidue.HasValue).ToList());
                        var seen_nglyco_localization_file = Path.Combine(OutputFolder, "seen_nglyco_localization.tsv");
                        WriteGlycoFile.WriteSeenProteinGlycoLocalization(ProteinLevelLocalization, seen_nglyco_localization_file);

                        var protein_nglyco_localization_file = Path.Combine(OutputFolder, "protein_nglyco_localization.tsv");
                        WriteGlycoFile.WriteProteinGlycoLocalization(ProteinLevelLocalization, protein_nglyco_localization_file);
                        WriteGlycoFile.WritePsmGlycoToTsv(NglyInAllPsms, writtenFileNGlyco, true); //we write this last so localization can be attempted                        
                    }
                    break;
                case GlycoSearchType.N_O_GlycanSearch:
                default:
                    var allPsmsgly = filteredPsms.Where(p => p.Routes != null).ToList();
                    if (allPsmsgly.Any())
                    {
                        SingleFDRAnalysis(allPsmsgly, commonParameters, new List<string> { taskId });

                        var writtenFileNOGlyco = Path.Combine(OutputFolder, "no_glyco.psmtsv");

                        var ProteinLevelLocalization = GlycoProteinParsimony.ProteinLevelGlycoParsimony(allPsmsgly.Where(p => p.Accession != null && p.OneBasedStartResidue.HasValue).ToList());
                        var seen_no_glyco_localization_file = Path.Combine(OutputFolder, "seen_no_glyco_localization.tsv");
                        WriteGlycoFile.WriteSeenProteinGlycoLocalization(ProteinLevelLocalization, seen_no_glyco_localization_file);

                        var protein_no_glyco_localization_file = Path.Combine(OutputFolder, "protein_no_glyco_localization.tsv");
                        WriteGlycoFile.WriteProteinGlycoLocalization(ProteinLevelLocalization, protein_no_glyco_localization_file);
                        WriteGlycoFile.WritePsmGlycoToTsv(allPsmsgly, writtenFileNOGlyco, true); //we write this last so localization can be attempted
                    
                    }
                    break;
            }

            if (glycoSearchParameters.DoParsimony)
            {
                GlycoProteinAnalysis(filteredPsms, OutputFolder, null, MyTaskResults);//Do the whole group last so inference is done on the whole group
            }
            else
            {
                GlycoAccessionAnalysis(filteredPsms, OutputFolder);//Do the whole group last so inference is done on the whole group
            }
            
            QuantificationAnalysis();
            WriteQuantificationResults();

            if (glycoSearchParameters.DoParsimony)
            {
                WriteProteinResults(OutputFolder, null, MyTaskResults);
            }

            if (Parameters.GlycoSearchParameters.WritePrunedDataBase)
            {
                WritePrunedDatabase(Parameters.AllPsms.Cast<SpectralMatch>().ToList(), Parameters.BioPolymerList.Cast<IBioPolymer>().ToList(), Parameters.GlycoSearchParameters.ModsToWriteSelection, Parameters.DatabaseFilenameList, Parameters.OutputFolder, Parameters.SearchTaskId);
            }

            var writtenFileSingle = Path.Combine(OutputFolder, "AllPSMs.psmtsv");
            WriteGlycoFile.WritePsmGlycoToTsv(filteredPsms, writtenFileSingle, true);
            
     

            if (Parameters.GlycoSearchParameters.WriteSpectrumLibrary)
            {
                // A glycopeptide's glycans are modifications on it, so its theoretical precursor m/z includes them
                // (SpectralMatch.ToLibrarySpectrum). A gsm whose candidates differ in mass has no one precursor m/z to store.
                List<LibrarySpectrum> spectrumLibrary = new List<LibrarySpectrum>();
                foreach (var gsm in filteredPsms.Where(g => g.BioPolymerWithSetModsMonoisotopicMass.HasValue))
                {
                    spectrumLibrary.Add(gsm.ToLibrarySpectrum());
                }
                WriteSpectrumLibrary(spectrumLibrary, OutputFolder);
            }

            FinishedWritingFile(writtenFileSingle, new List<string> { taskId });
            
            WriteSummary(filteredPsms, glycoSearchParameters, MyTaskResults);

            return MyTaskResults;
        }

        /// <summary>
        /// Wirte the summary of the glyco search results to the results txt file
        /// </summary>
        /// <param name="targetPsms"></param>
        /// <param name="proteinGroups"></param>
        /// <param name="glycoSearchParameters"></param>
        /// <param name="MyTaskResults"></param>
        private void WriteSummary(List<GlycoSpectralMatch> targetPsms, GlycoSearchParameters glycoSearchParameters, MyTaskResults MyTaskResults)
        {
            // An N-glycan search's PSMs carry NGlycan, not Routes, and are never localized, so none is Level 1.
            var gsms = targetPsms.Where(p => p.Routes != null || p.NGlycan != null).ToList();
            var Level1gsms = gsms.Where(p => p.Routes != null && p.LocalizationLevel == LocalizationLevel.Level1).ToList();
            MyTaskResults.AddTaskSummaryText("All target PSMs within 1% FDR: " + (targetPsms?.
                           Count(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant) ?? 0));
            MyTaskResults.AddTaskSummaryText("All target protein groups within 1% FDR: " + (ProteinGroups?.
                            Count(p => p.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant) ?? 0));

            switch (glycoSearchParameters.GlycoSearchType)
            {
                case GlycoSearchType.OGlycanSearch:
                    MyTaskResults.AddTaskSummaryText("All target O-Glyco PSMs within 1% FDR: " + (gsms?.
                            Count(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant) ?? 0));
                    MyTaskResults.AddTaskSummaryText("All target Level 1 O-Glyco PSMs within 1% FDR: " + (Level1gsms
                        ?.Count(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant && p.LocalizationLevel == LocalizationLevel.Level1) ?? 0));
                    break;
                case GlycoSearchType.NGlycanSearch:
                    MyTaskResults.AddTaskSummaryText("All target N-Glyco PSMs within 1% FDR: " + (gsms?.
                            Count(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant) ?? 0));
                    MyTaskResults.AddTaskSummaryText("All target Level 1 N-Glyco PSMs within 1% FDR: " + (Level1gsms
                        ?.Count(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant && p.LocalizationLevel == LocalizationLevel.Level1) ?? 0));
                    break;
                case GlycoSearchType.N_O_GlycanSearch:
                    MyTaskResults.AddTaskSummaryText("All target Glyco PSMs within 1% FDR: " + (gsms?.
                            Count(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant) ?? 0));
                    MyTaskResults.AddTaskSummaryText("All target Level 1 Glyco PSMs within 1% FDR: " + (Level1gsms
                        ?.Count(p => p.FdrInfo.QValue <= 0.01 && !p.IsDecoy && !p.IsContaminant && p.LocalizationLevel == LocalizationLevel.Level1) ?? 0));
                    break;
            }

        }



        private void DivideGlycoPsmsIntoGroupsWriteToTsv(GlycoSearchType glycoSearchType, List<GlycoSpectralMatch> gsms, CommonParameters commonParameters, string taskId, string individualFileFolderPath, string individualFileFolder)
        {
            switch (glycoSearchType)
            {
                case GlycoSearchType.OGlycanSearch:
                    var allPsmsOgly = gsms.Where(p => p.Routes != null).ToList(); 
                    if (allPsmsOgly.Any()) //In the all gsms. is there any gsms contain localization informaiton(route)
                    {
                        SingleFDRAnalysis(allPsmsOgly, commonParameters, new List<string> { taskId });
                        var writtenFileOGlyco = Path.Combine(individualFileFolderPath, individualFileFolder + "oglyco" + ".psmtsv");
                        
                        var ProteinLevelLocalization = GlycoProteinParsimony.ProteinLevelGlycoParsimony(allPsmsOgly.Where(p => p.Accession != null && p.OneBasedStartResidue.HasValue).ToList());
                        var seen_oglyco_localization_file = Path.Combine(individualFileFolderPath, individualFileFolder + "seen_oglyco_localization" + ".tsv");
                        WriteGlycoFile.WriteSeenProteinGlycoLocalization(ProteinLevelLocalization, seen_oglyco_localization_file);

                        var protein_oglyco_localization_file = Path.Combine(individualFileFolderPath, individualFileFolder + "protein_oglyco_localization" + ".tsv");
                        WriteGlycoFile.WriteProteinGlycoLocalization(ProteinLevelLocalization, protein_oglyco_localization_file);
                        WriteGlycoFile.WritePsmGlycoToTsv(allPsmsOgly, writtenFileOGlyco, true); //we write this last so localization can be attempted
                    }
                    break;
                case GlycoSearchType.NGlycanSearch:
                    var allPsmsNgly = gsms.Where(p => p.GlycanScore > 0 && p.Routes == null).OrderByDescending(p => p.Score).ToList();
                    if (allPsmsNgly.Any())
                    {
                        SingleFDRAnalysis(allPsmsNgly, commonParameters, new List<string> { taskId });
                        var writtenFileNGlyco = Path.Combine(individualFileFolderPath, individualFileFolder + "nglyco" + ".psmtsv");

                        var ProteinLevelLocalization = GlycoProteinParsimony.ProteinLevelGlycoParsimony(allPsmsNgly.Where(p => p.Accession != null && p.OneBasedStartResidue.HasValue).ToList());
                        var seen_nglyco_localization_file = Path.Combine(individualFileFolderPath, individualFileFolder + "seen_nglyco_localization" + ".tsv");
                        WriteGlycoFile.WriteSeenProteinGlycoLocalization(ProteinLevelLocalization, seen_nglyco_localization_file);

                        var protein_nglyco_localization_file = Path.Combine(individualFileFolderPath, individualFileFolder + "protein_nglyco_localization" + ".tsv");
                        WriteGlycoFile.WriteProteinGlycoLocalization(ProteinLevelLocalization, protein_nglyco_localization_file);
                        WriteGlycoFile.WritePsmGlycoToTsv(allPsmsNgly, writtenFileNGlyco, true); //we write this last so localization can be attempted
                    }
                    break;
                default: //both N and O glycan search combined
                    var allPsmsGly = gsms.Where(p => p.GlycanScore > 0).OrderByDescending(p => p.Score).ToList();
                    if (allPsmsGly.Any())
                    {
                        SingleFDRAnalysis(allPsmsGly, commonParameters, new List<string> { taskId });
                        var writtenFileNOGlyco = Path.Combine(individualFileFolderPath, individualFileFolder + "no_glyco" + ".psmtsv");
                        WriteGlycoFile.WritePsmGlycoToTsv(allPsmsGly, writtenFileNOGlyco, true);

                        var ProteinLevelLocalization = GlycoProteinParsimony.ProteinLevelGlycoParsimony(allPsmsGly.Where(p => p.Accession != null && p.OneBasedStartResidue.HasValue).ToList());
                        var seen_no_glyco_localization_file = Path.Combine(individualFileFolderPath, individualFileFolder + "seen_no_glyco_localization" + ".tsv");
                        WriteGlycoFile.WriteSeenProteinGlycoLocalization(ProteinLevelLocalization, seen_no_glyco_localization_file);

                        var protein_noglyco_localization_file = Path.Combine(individualFileFolderPath, individualFileFolder + "protein_no_glyco_localization" + ".tsv");
                        WriteGlycoFile.WriteProteinGlycoLocalization(ProteinLevelLocalization, protein_noglyco_localization_file);
                    }
                    break;
            }
        }

        // The site keys a PSM written as Level 1 places glycans on; null at any other level.
        private static IEnumerable<int> Level1SiteKeys(GlycoSpectralMatch psm) =>
            psm.Routes is { Count: > 0 } && psm.LocalizationGraphs is { Count: > 0 }
            && GlycoSpectralMatch.CorrectLocalizationLevel(psm.ModSitePairProbDict, psm.LocalizationGraphs.First(), psm.Routes.First(),
                psm.LocalizedGlycan, psm.LocalizationLevel) == LocalizationLevel.Level1
                ? psm.Routes.First().ModSitePairs.Select(pair => pair.SiteIndex)
                : null;

        //Calculate the FDR of single peptide FP/TP
        private void SingleFDRAnalysis(List<GlycoSpectralMatch> items, CommonParameters commonParameters, List<string> taskIds)
        {
            // calculate single PSM FDR
            List<SpectralMatch> psms = items.Select(p => p as SpectralMatch).ToList();
            new FdrAnalysisEngine(psms, 0, commonParameters, this.FileSpecificParameters, taskIds).Run();
            new DisambiguationEngine(psms, commonParameters, this.FileSpecificParameters, taskIds, AbsolutePepGapRule.PepEngineRule).Run();

        }
        private void GlycoProteinAnalysis(List<GlycoSpectralMatch> gsms, string outputFolder, string individualFileFolder = null, MyTaskResults myTaskResults = null )
        {
            // convert gsms to psms and filter
            var psms = gsms.Select(p => p as SpectralMatch).ToList();
            Status("Constructing protein groups...", Parameters.SearchTaskId);

            // run parsimony
            ProteinParsimonyResults proteinAnalysisResults = (ProteinParsimonyResults)(new ProteinParsimonyEngine(psms, Parameters.GlycoSearchParameters.ModPeptidesAreDifferent, CommonParameters, this.FileSpecificParameters, new List<string> { Parameters.SearchTaskId }).Run());

            // score protein groups and calculate FDR
            ProteinScoringAndFdrResults proteinScoringAndFdrResults = (ProteinScoringAndFdrResults)new ProteinScoringAndFdrEngine(
                proteinAnalysisResults.ProteinGroups,
                psms,
                Parameters.GlycoSearchParameters.NoOneHitWonders,
                Parameters.GlycoSearchParameters.ModPeptidesAreDifferent,
                true,
                CommonParameters,
                this.FileSpecificParameters,
                new List<string> { Parameters.SearchTaskId }).Run();

            ProteinGroups = proteinScoringAndFdrResults.SortedAndScoredProteinGroups;

            Status("Done constructing protein groups!", Parameters.SearchTaskId);
         
        }
        private void GlycoAccessionAnalysis(List<GlycoSpectralMatch> gsms, string individualFileFolderPath, string individualFileFolder = null)
        {
            List<ProteinGroup> _proteinGroups = new List<ProteinGroup>();

            // convert gsms to psms
            List<SpectralMatch> psmsForProteinParsimony = gsms.Select(p => p as SpectralMatch).ToList();

            foreach (var psm in psmsForProteinParsimony)
            {
                psm.ResolveAllAmbiguities();
            }

            //get non-ambigous psms above cutoffs that are normally used for parsimony
            List<SpectralMatch> _filteredPsms = FilteredPsms.Filter(psmsForProteinParsimony, null,
                includeDecoys: true,
                includeContaminants: true,
                includeAmbiguous: true,
                includeAmbiguousMods: false,
                filterType: FilterType.QValueAndQValueNotch,
                filterThreshold: 0.01).FilteredPsmsList;

            // if there are no peptides observed, there are no proteins; return an empty list of protein groups
            if (_filteredPsms.Count != 0)
            {
                foreach (var psm in _filteredPsms)
                {
                    List<Protein> proteinList = psm.BestMatchingBioPolymersWithSetMods.Select(p => ((PeptideWithSetModifications)p.SpecificBioPolymer).Protein).ToList();
                    ProteinGroup newProteinGroup = new ProteinGroup(new HashSet<IBioPolymer>(proteinList),
                        new HashSet<IBioPolymerWithSetMods>(new List<IBioPolymerWithSetMods>(psm.BestMatchingBioPolymersWithSetMods.Select(p=> (PeptideWithSetModifications)p.SpecificBioPolymer).ToList())), new HashSet<IBioPolymerWithSetMods>());

                    if (_proteinGroups.Any(p => p.Equals(newProteinGroup)))
                    {
                        _proteinGroups.Where(g => g.Equals(newProteinGroup)).First().MergeProteinGroupWith(newProteinGroup);
                    }
                    else
                    {
                        _proteinGroups.Add(newProteinGroup);
                    }   
                }
            }
        }
        private void WriteProteinResults(string outputFolder, string individualFileFolder = null, MyTaskResults myTaskResults = null)
        {
            double qValueCutoff_FORDEBUGONLY = 0.01;
            
            string fileName = "AllProteinGroups.tsv";
            string writtenFile = Path.Combine(outputFolder, individualFileFolder + "_"+ fileName);
            // set peptide output values, as the search task does before it writes its protein table; without them the
            // Unique and Shared Peptides cells are empty while Number of Unique Peptides is filled. Glyco has no SILAC labels.
            ProteinGroups.ForEach(p => p.GetIdentifiedPeptidesOutput(null)); // set just before, by GlycoProteinAnalysis
            WriteProteinGroupsToTsv(ProteinGroups, writtenFile, new List<string> { Parameters.SearchTaskId }, qValueCutoff_FORDEBUGONLY);
           

        }
        private void WriteProteinGroupsToTsv(List<EngineLayer.ProteinGroup> proteinGroups, string filePath, List<string> nestedIds, double qValueCutoff)
        {
            if (proteinGroups != null && proteinGroups.Any())
            {
                using (StreamWriter output = new(filePath))
                {
                    output.WriteLine(proteinGroups.First().GetTabSeparatedHeader());
                    for (int i = 0; i < proteinGroups.Count; i++)
                    {
                        if ((Parameters.GlycoSearchParameters.WriteDecoys && proteinGroups[i].IsDecoy) // write decoys if they exist and are desired
                            || (Parameters.GlycoSearchParameters.WriteContaminants && proteinGroups[i].IsContaminant) // write contaminants if they exist and are desired
                            || (!proteinGroups[i].IsDecoy && !proteinGroups[i].IsContaminant)) // write targets regardless
                        {
                            output.WriteLine(proteinGroups[i]);
                        }
                    }
                }
            }
        }

        /// <summary>
        /// Populates spectral counts and count-based occupancy from the PSMs alone, so those columns
        /// survive glyco searches with quantification switched off and reach the individual-file
        /// reports, which are written before quantification runs.
        /// </summary>
        /// <param name="spectraFiles">The files the current protein groups were built from. Every group
        /// has to be given the same list: left unset, each derives its columns from the files its own
        /// PSMs came from, and the rows stop matching the single header the writer emits.</param>
        private void PopulateCountBasedOccupancy(List<SpectraFileInfo> spectraFiles)
        {
            if (ProteinGroups == null)
            {
                return;
            }

            foreach (var proteinGroup in ProteinGroups)
            {
                proteinGroup.FilesForQuantification = spectraFiles;
                // A site modified in any sample group is reported as 0/N wherever another group covers it unmodified
                proteinGroup.ReportSitesSeenModifiedInAnySampleGroup();
                proteinGroup.PopulateSampleGroupResults();
            }
        }

        /// <summary>
        /// One <see cref="SpectraFileInfo"/> per raw file with no experimental design applied: no
        /// condition, its own biological replicate, unfractionated.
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

        private void QuantificationAnalysis()
        {
            // Spectral counts and count-based occupancy need no quantification, so fill them in before
            // the return below. The quantified path repopulates them with intensities further down.
            PopulateCountBasedOccupancy(BuildUndefinedExperimentalDesign());

            if (!Parameters.GlycoSearchParameters.DoQuantification)
            {
                return;
            }

            // pass quantification parameters to FlashLFQ
            Status("Quantifying...", Parameters.SearchTaskId);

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
                    return;
                }

                // quantified as numbered; said now and in results.txt
                foreach (string warning in ExperimentalDesign.GetWarningsInExperimentalDesign(spectraFileInfo))
                {
                    Warn(warning);
                    Parameters.GlycoSearchTaskResults?.AddTaskSummaryText(warning);
                }
            }
            else
            {
                spectraFileInfo = BuildUndefinedExperimentalDesign();
            }

            // get PSMs to pass to FlashLFQ
            var unambiguousPsmsBelowOnePercentFdr = FilteredPsms.Filter(Parameters.AllPsms.Cast<SpectralMatch>(), null,
                includeDecoys: false,
                includeContaminants: true,
                includeAmbiguous: true,
                includeAmbiguousMods: false,
                filterType: FilterType.QValueAndQValueNotch,
                filterThreshold: 0.01).FilteredPsmsList
                .Cast<GlycoSpectralMatch>()
                .ToList();

            // pass protein group info for each PSM
            var psmToProteinGroups = new Dictionary<SpectralMatch, List<FlashLFQ.ProteinGroup>>();
            if (ProteinGroups != null && ProteinGroups.Count != 0) //ProteinGroups can be null if parsimony wasn't done, and it can be empty if you're doing the two peptide rule
            {
                foreach (var proteinGroup in ProteinGroups)
                {
                    var proteinsOrderedByAccession = proteinGroup.Proteins.OrderBy(p => p.Accession);

                    var flashLfqProteinGroup = new FlashLFQ.ProteinGroup(proteinGroup.ProteinGroupName,
                        string.Join("|", proteinsOrderedByAccession.Select(p => p.GeneNames.Select(x => x.Item2).FirstOrDefault())),
                        string.Join("|", proteinsOrderedByAccession.Select(p => p.Organism).Distinct()));

                    foreach (var psm in proteinGroup.AllPsmsBelowOnePercentFDR.Cast<SpectralMatch>()
                        .Where(v => v.FullSequence != null))
                    {
                        if (psmToProteinGroups.TryGetValue(psm, out var flashLfqProteinGroups))
                        {
                            flashLfqProteinGroups.Add(flashLfqProteinGroup);
                        }
                        else
                        {
                            psmToProteinGroups.Add(psm, new List<FlashLFQ.ProteinGroup> { flashLfqProteinGroup });
                        }
                    }
                }
            }
            else //we will use protein accession numbers instead of protein group names
            {
                var accessionToPg = new Dictionary<string, FlashLFQ.ProteinGroup>();
                foreach (var psm in unambiguousPsmsBelowOnePercentFdr)
                {
                    var proteins = psm.BestMatchingBioPolymersWithSetMods.Select(b => ((PeptideWithSetModifications)b.SpecificBioPolymer).Protein).Distinct();

                    foreach (var protein in proteins)
                    {
                        if (!accessionToPg.ContainsKey(protein.Accession))
                        {
                            accessionToPg.Add(protein.Accession, new FlashLFQ.ProteinGroup(protein.Accession, string.Join("|", protein.GeneNames.Select(p => p.Item2).Distinct()), protein.Organism));
                        }
                        
                    }
                    psmToProteinGroups.Add(psm, new List<FlashLFQ.ProteinGroup> { accessionToPg[psm.Accession] });
                }
            }

            //group psms by file
            var psmsGroupedByFile = unambiguousPsmsBelowOnePercentFdr.GroupBy(p => p.FullFilePath);

            // some PSMs may not have protein groups (if 2 peptides are required to construct a protein group, some PSMs will be left over)
            // the peptides should still be quantified but not considered for protein quantification
            var undefinedPg = new FlashLFQ.ProteinGroup("UNDEFINED", "", "");
            foreach (var psm in unambiguousPsmsBelowOnePercentFdr)
            {
                if (!psmToProteinGroups.ContainsKey(psm))
                {
                    psmToProteinGroups.Add(psm, new List<FlashLFQ.ProteinGroup> { undefinedPg });
                }
            }

            // pass PSM info to FlashLFQ
            var flashLFQIdentifications = new List<Identification>();
            foreach (var spectraFile in psmsGroupedByFile)
            {
                var rawfileinfo = spectraFileInfo.FirstOrDefault(p => p.FullFilePathWithExtension.Equals(spectraFile.Key));
                if (rawfileinfo == null)
                {
                    Warn($"No spectra file entry matched {spectraFile.Key}. Identifications from that file were left out of quantification.");
                    continue;
                }

                foreach (var psm in spectraFile)
                {
                    flashLFQIdentifications.Add(new Identification(rawfileinfo, psm.BaseSequence, psm.FullSequence,
                        psm.BioPolymerWithSetModsMonoisotopicMass.Value, psm.ScanRetentionTime, psm.ScanPrecursorCharge, psmToProteinGroups[psm],
                        digestionAgentName: psm.DigestionParams.DigestionAgentName()));
                }
            }

            // run FlashLFQ
            var FlashLfqEngine = new FlashLfqEngine(
                allIdentifications: flashLFQIdentifications,
                normalize: Parameters.GlycoSearchParameters.Normalize,
                ppmTolerance: Parameters.GlycoSearchParameters.QuantifyPpmTol,
                matchBetweenRunsPpmTolerance: Parameters.GlycoSearchParameters.QuantifyPpmTol,  // If these tolerances are not equivalent, then MBR will falsely classify peptides found in the initial search as MBR peaks
                matchBetweenRuns: Parameters.GlycoSearchParameters.DoMbrAnalysis,
                silent: true,
                maxThreads: CommonParameters.MaxThreadsToUsePerFile);

            if (flashLFQIdentifications.Any())
            {
                Parameters.FlashLfqResults = FlashLfqEngine.Run();
            }

            // Intensity-based occupancy is weighted by FlashLFQ peak areas, one per quantified
            // peptidoform, matching the search path.
            bool quantifiedPeptidesAvailable = DistributeQuantifiedIntensities(unambiguousPsmsBelowOnePercentFdr);

            if (ProteinGroups != null)
            {
                foreach (var proteinGroup in ProteinGroups)
                {
                    proteinGroup.FilesForQuantification = spectraFileInfo;

                    // Always assign IntensitiesByFile (zeros when FlashLFQ produced no results) so the
                    // intensity/occupancy columns are written consistently with PostSearchAnalysisTask,
                    // even when quantification ran but produced no quantifiable identifications.
                    var intensities = new Dictionary<SpectraFileInfo, double>();
                    foreach (var spectraFile in spectraFileInfo)
                    {
                        intensities.Add(spectraFile,
                            Parameters.FlashLfqResults?.ProteinGroups.TryGetValue(proteinGroup.ProteinGroupName, out var flashLfqProteinGroup) == true
                                ? flashLfqProteinGroup.GetIntensity(spectraFile)
                                : 0);
                    }
                    proteinGroup.IntensitiesByFile = intensities;
                    proteinGroup.HasPeptideLevelQuantification = quantifiedPeptidesAvailable;

                    // Populate SampleGroupResults from the shared spectraFileInfo so
                    // every PG carries the same dynamic-column schema. Without this, the writer
                    // would have no way to produce uniform headers/rows.
                    proteinGroup.ReportSitesSeenModifiedInAnySampleGroup();
                    proteinGroup.PopulateSampleGroupResults();
                }
            }
        }

        /// <summary>
        /// Credits each quantified peptidoform's FlashLFQ peak area to the spectra that identified it
        /// in that file, split evenly between them, so occupancy weights each feature once rather than
        /// once per spectrum. Mirrors the search task; returns false when quantification produced no
        /// results, which leaves occupancy count-based.
        /// </summary>
        private bool DistributeQuantifiedIntensities(List<GlycoSpectralMatch> psmsForQuantification)
        {
            if (Parameters.FlashLfqResults == null)
            {
                return false;
            }

            var filesByPath = new Dictionary<string, SpectraFileInfo>();
            foreach (var file in Parameters.FlashLfqResults.SpectraFiles)
            {
                filesByPath[file.FullFilePathWithExtension] = file;
            }

            foreach (var form in psmsForQuantification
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
                PostSearchAnalysisTask.SplitAreaAcrossPsms(form.ToList(), area);
            }

            return true;
        }

        private void WriteQuantificationResults()
        {
            if (Parameters.GlycoSearchParameters.DoQuantification && Parameters.FlashLfqResults != null)
            {
                // write peaks
                WritePeakQuantificationResultsToTsv(Parameters.FlashLfqResults, Parameters.OutputFolder, "AllQuantifiedPeaks", new List<string> { Parameters.SearchTaskId });

                // write peptide quant results
                string filename = "AllQuantified" + GlobalVariables.AnalyteType + "s";
                WritePeptideQuantificationResultsToTsv(Parameters.FlashLfqResults, Parameters.OutputFolder, filename, new List<string> { Parameters.SearchTaskId });

                WriteProteinQuantificationResultsToTsv(Parameters.FlashLfqResults, Parameters.OutputFolder,
                    "AllQuantifiedProteins", new List<string> { Parameters.SearchTaskId });

                // write individual results
                if (Parameters.CurrentRawFileList.Count > 0 && Parameters.GlycoSearchParameters.WriteIndividualFiles)
                {
                    foreach (var file in Parameters.FlashLfqResults.Peaks)
                    {
                        WriteIndividualFilePeaksToTsv(file.Value, Path.Combine(Parameters.IndividualResultsOutputFolder, file.Key.FilenameWithoutExtension),
                            file.Key.FilenameWithoutExtension + "_QuantifiedPeaks", new List<string> { Parameters.SearchTaskId, "IndividualFileResults", file.Key.FullFilePathWithExtension });
                        WritePeptideQuantificationResultsToTsv(Parameters.FlashLfqResults, Path.Combine(Parameters.IndividualResultsOutputFolder, file.Key.FilenameWithoutExtension),
                            file.Key.FilenameWithoutExtension + "_QuantifiedPeptides", new List<string> { Parameters.SearchTaskId, "IndividualFileResults", file.Key.FullFilePathWithExtension });
                        WriteProteinQuantificationResultsToTsv(Parameters.FlashLfqResults, Path.Combine(Parameters.IndividualResultsOutputFolder, file.Key.FilenameWithoutExtension),
                            file.Key.FilenameWithoutExtension + "_QuantifiedProteins", new List<string> { Parameters.SearchTaskId, "IndividualFileResults", file.Key.FullFilePathWithExtension });
                    }
                }
            }
        }

        private void WriteProteinQuantificationResultsToTsv(FlashLfqResults flashLFQResults, string outputFolder, string fileName, List<string> nestedIds)
        {
            var fullSeqPath = Path.Combine(outputFolder, fileName + ".tsv");

            flashLFQResults.WriteResults(null, null, fullSeqPath, null, true);

            FinishedWritingFile(fullSeqPath, nestedIds);
        }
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
    }
}

