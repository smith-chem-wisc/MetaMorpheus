using EngineLayer;
using GuiFunctions;
using GuiFunctions.Util;
using MassSpectrometry;
using MzLibUtil;
using Nett;
using Omics.Digestion;
using Omics.Modifications;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Collections.ObjectModel;
using System.ComponentModel;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Input;
using TaskLayer;
using Transcriptomics.Digestion;

namespace MetaMorpheusGUI
{
    /// <summary>
    /// Interaction logic for CalibrateTaskWindow.xaml
    /// </summary>
    public partial class CalibrateTaskWindow : Window
    {
        private readonly ObservableCollection<ModTypeForTreeViewModel> FixedModTypeForTreeViewObservableCollection = new ObservableCollection<ModTypeForTreeViewModel>();
        private readonly ObservableCollection<ModTypeForTreeViewModel> VariableModTypeForTreeViewObservableCollection = new ObservableCollection<ModTypeForTreeViewModel>();
        private readonly ObservableCollection<ModTypeForLoc> LocalizeModTypeForTreeViewObservableCollection = new ObservableCollection<ModTypeForLoc>();
        private bool AutomaticallyAskAndOrUpdateParametersBasedOnProtease = true;
        private CustomFragmentationWindow CustomFragmentationWindow;
        private DeconHostViewModel DeconHostViewModel;

        public CalibrateTaskWindow(CalibrationTask myCalibrateTask)
        {
            InitializeComponent();
            if (myCalibrateTask is null) // Happens when there is no default saved. 
            {
                TheTask = new CalibrationTask();
                if (GuiGlobalParamsViewModel.Instance.IsRnaMode)
                {
                    Title = "RNA Calibration Task";
                    TheTask.CommonParameters = new CommonParameters("RnaCalibrationTask", digestionParams: new RnaDigestionParams("RNase T1", 3), dissociationType: DissociationType.CID, deconvolutionMaxAssumedChargeState: -20, precursorMassTolerance: new PpmTolerance(15));
                }
                else
                {
                    Title = "Calibration Task";
                }
            }
            else
                TheTask = myCalibrateTask;

            AutomaticallyAskAndOrUpdateParametersBasedOnProtease = false;
            PopulateChoices();
            UpdateFieldsFromTask(TheTask);
            AutomaticallyAskAndOrUpdateParametersBasedOnProtease = true;
            DeisotopingControl.DataContext = DeconHostViewModel;

            if (myCalibrateTask == null)
            {
                SaveButton.Content = "Add the Calibration Task";
            }
            SearchModifications.Timer.Tick += new EventHandler(TextChangeTimerHandler);
            base.Closing += this.OnClosing;
        }

        internal CalibrationTask TheTask { get; private set; }

        private RnaTerminalCapsViewModel _rnaTerminalCapsViewModel;

        private void UpdateFieldsFromTask(CalibrationTask task)
        {
            GlobalVariables.AnalyteType = task.CommonParameters.DetermineAnalyteType();
            DeconHostViewModel = new DeconHostViewModel(TheTask.CommonParameters.PrecursorDeconvolutionParameters,
                TheTask.CommonParameters.ProductDeconvolutionParameters,
                TheTask.CommonParameters.UseProvidedPrecursorInfo, TheTask.CommonParameters.DoPrecursorDeconvolution);
            UseMostAbundantMassCheckBox.IsChecked = task.CommonParameters.PrecursorMassMatchMode == PrecursorMassMatchMode.MostAbundant;

            if (task.CommonParameters.DigestionParams is DigestionParams digestionParams)
            {
                ProteaseComboBox.SelectedItem = TaskWindowSearchMode.ProteaseToShow(digestionParams); //protease needs to come first or recommended settings can overwrite the actual settings
                // a loaded task that asks for seed peptides cannot be shown here as it is, so say what happens to it
                string searchModeWarning = TaskWindowSearchMode.PreserveWarning(digestionParams);
                SearchModeWarningTextBlock.Text = searchModeWarning;
                SearchModeWarningTextBlock.Visibility = searchModeWarning == null ? Visibility.Collapsed : Visibility.Visible;
                InitiatorMethionineBehaviorComboBox.SelectedIndex = (int)digestionParams.InitiatorMethionineBehavior;
                CheckBoxRespectCleavageBlockingModifications.IsChecked = digestionParams.RespectCleavageBlockingModifications;
                CheckBoxRespectCleavagePromotingModifications.IsChecked = digestionParams.RespectCleavagePromotingModifications;
            }
            else
            {
                ProteaseComboBox.SelectedItem = task.CommonParameters.DigestionParams.DigestionAgent;
            }
            MissedCleavagesTextBox.Text = task.CommonParameters.DigestionParams.MaxMissedCleavages == int.MaxValue ? "" : task.CommonParameters.DigestionParams.MaxMissedCleavages.ToString(CultureInfo.InvariantCulture);
            MinPeptideLengthTextBox.Text = task.CommonParameters.DigestionParams.MinLength.ToString(CultureInfo.InvariantCulture);
            MaxPeptideLengthTextBox.Text = task.CommonParameters.DigestionParams.MaxLength == int.MaxValue ? "" : task.CommonParameters.DigestionParams.MaxLength.ToString(CultureInfo.InvariantCulture);

            MaxModsPerPeptideTextBox.Text = task.CommonParameters.DigestionParams.MaxMods.ToString(CultureInfo.InvariantCulture);
            MaxModificationIsoformsTextBox.Text = task.CommonParameters.DigestionParams.MaxModificationIsoforms.ToString(CultureInfo.InvariantCulture);
            DissociationTypeComboBox.SelectedItem = task.CommonParameters.DissociationType.ToString();
            MaxThreadsTextBox.Text = task.CommonParameters.MaxThreadsToUsePerFile.ToString(CultureInfo.InvariantCulture);
            IdentificationFilterControl.Load(task.CommonParameters, GuiGlobalParamsViewModel.Instance.IsRnaMode);
            MinVariantDepthTextBox.Text = task.CommonParameters.MinVariantDepth.ToString(CultureInfo.InvariantCulture);
            MaxHeterozygousVariantsTextBox.Text = task.CommonParameters.MaxHeterozygousVariants.ToString(CultureInfo.InvariantCulture);

            ProductMassToleranceTextBox.Text = task.CommonParameters.ProductMassTolerance.Value.ToString(CultureInfo.InvariantCulture);
            ProductMassToleranceComboBox.SelectedIndex = task.CommonParameters.ProductMassTolerance is AbsoluteTolerance ? 0 : 1;
            PrecursorMassToleranceTextBox.Text = task.CommonParameters.PrecursorMassTolerance.Value.ToString(CultureInfo.InvariantCulture);
            PrecursorMassToleranceComboBox.SelectedIndex = task.CommonParameters.PrecursorMassTolerance is AbsoluteTolerance ? 0 : 1;
            CustomFragmentationWindow = new CustomFragmentationWindow(task.CommonParameters.CustomIons);
            writeIndexMzmlCheckbox.IsChecked = task.CalibrationParameters.WriteIndexedMzml;
            NumberOfDatabaseSearchesTextBox.Text = task.CommonParameters.TotalPartitions.ToString(CultureInfo.InvariantCulture);

            //// Set Search Type radio buttons
            switch (task.CalibrationParameters.SearchType)
            {
                case SearchType.Classic:
                    ClassicSearchRadioButton.IsChecked = true;
                    ModernSearchRadioButton.IsChecked = false;
                    break;
                case SearchType.Modern:
                    ClassicSearchRadioButton.IsChecked = false;
                    ModernSearchRadioButton.IsChecked = true;
                    break;
                default:
                    MessageBox.Show(
                        $"SearchType '{task.CalibrationParameters.SearchType}' is not supported by the Calibration Task window.",
                        "Unsupported Search Type",
                        MessageBoxButton.OK,
                        MessageBoxImage.Warning);
                    break;
            }

            writeIntermediateFilesCheckBox.IsChecked = task.CalibrationParameters.WriteIntermediateFiles;

            MinScoreAllowed.Text = task.CommonParameters.ScoreCutoff.ToString(CultureInfo.InvariantCulture);

            OutputFileNameTextBox.Text = task.CommonParameters.TaskDescriptor;

            foreach (var mod in task.CommonParameters.ListOfModsFixed)
            {
                var theModType = FixedModTypeForTreeViewObservableCollection.FirstOrDefault(b => b.DisplayName.Equals(mod.Item1));
                if (theModType != null)
                {
                    var theMod = theModType.Children.FirstOrDefault(b => b.ModName.Equals(mod.Item2));
                    if (theMod != null)
                        theMod.Use = true;
                    else
                        theModType.Children.Add(new ModForTreeViewModel("UNKNOWN MODIFICATION!", true, mod.Item2, true, theModType));
                }
                else
                {
                    theModType = new ModTypeForTreeViewModel(mod.Item1, true);
                    FixedModTypeForTreeViewObservableCollection.Add(theModType);
                    theModType.Children.Add(new ModForTreeViewModel("UNKNOWN MODIFICATION!", true, mod.Item2, true, theModType));
                }
            }
            foreach (var mod in task.CommonParameters.ListOfModsVariable)
            {
                var theModType = VariableModTypeForTreeViewObservableCollection.FirstOrDefault(b => b.DisplayName.Equals(mod.Item1));
                if (theModType != null)
                {
                    var theMod = theModType.Children.FirstOrDefault(b => b.ModName.Equals(mod.Item2));
                    if (theMod != null)
                        theMod.Use = true;
                    else
                        theModType.Children.Add(new ModForTreeViewModel("UNKNOWN MODIFICATION!", true, mod.Item2, true, theModType));
                }
                else
                {
                    theModType = new ModTypeForTreeViewModel(mod.Item1, true);
                    VariableModTypeForTreeViewObservableCollection.Add(theModType);
                    theModType.Children.Add(new ModForTreeViewModel("UNKNOWN MODIFICATION!", true, mod.Item2, true, theModType));
                }
            }

            foreach (var heh in LocalizeModTypeForTreeViewObservableCollection)
            {
                heh.Use = false;
            }
            foreach (var ye in VariableModTypeForTreeViewObservableCollection)
            {
                ye.VerifyCheckState();
            }
            foreach (var ye in FixedModTypeForTreeViewObservableCollection)
            {
                ye.VerifyCheckState();
            }
            _rnaTerminalCapsViewModel = new RnaTerminalCapsViewModel(task.CommonParameters);
            RnaTerminalCapsControl.DataContext = _rnaTerminalCapsViewModel;
        }

        private void PopulateChoices()
        {
            bool isRnaMode = GuiGlobalParamsViewModel.Instance.IsRnaMode;
            List<Modification> modsToUse = isRnaMode ? GlobalVariables.AllRnaModsKnown.ToList() : GlobalVariables.AllModsKnown.ToList();

            foreach (string dissassociationType in GlobalVariables.AllSupportedDissociationTypes.Keys)
            {
                DissociationTypeComboBox.Items.Add(dissassociationType);
            }

            ProductMassToleranceComboBox.Items.Add("Da");
            ProductMassToleranceComboBox.Items.Add("ppm");
            PrecursorMassToleranceComboBox.Items.Add("Da");
            PrecursorMassToleranceComboBox.Items.Add("ppm");

            foreach (var hm in modsToUse.GroupBy(b => b.ModificationType))
            {
                var theModType = new ModTypeForTreeViewModel(hm.Key, false);
                FixedModTypeForTreeViewObservableCollection.Add(theModType);

                foreach (var uah in hm)
                {
                    theModType.Children.Add(new ModForTreeViewModel(uah.ToString(), false, uah.IdWithMotif, false, theModType));
                }
            }

            FixedModsTreeView.DataContext = FixedModTypeForTreeViewObservableCollection;

            foreach (var hm in modsToUse.GroupBy(b => b.ModificationType))
            {
                var theModType = new ModTypeForTreeViewModel(hm.Key, false);
                VariableModTypeForTreeViewObservableCollection.Add(theModType);

                foreach (var uah in hm)
                {
                    theModType.Children.Add(new ModForTreeViewModel(uah.ToString(), false, uah.IdWithMotif, false, theModType));
                }
            }

            VariableModsTreeView.DataContext = VariableModTypeForTreeViewObservableCollection;

            if (isRnaMode)
            {
                foreach (Rnase rnase in RnaseDictionary.Dictionary.Values)
                {
                    ProteaseComboBox.Items.Add(rnase);
                }
                Rnase t1 = RnaseDictionary.Dictionary["RNase T1"];
                ProteaseComboBox.SelectedItem = t1;
            }
            else
            {
                foreach (Protease protease in ProteaseDictionary.Dictionary.Values)
                {
                    ProteaseComboBox.Items.Add(protease);
                }
                Protease trypsin = ProteaseDictionary.Dictionary["trypsin"];
                ProteaseComboBox.SelectedItem = trypsin;

                foreach (string initiatior_methionine_behavior in Enum.GetNames(typeof(InitiatorMethionineBehavior)))
                {
                    InitiatorMethionineBehaviorComboBox.Items.Add(initiatior_methionine_behavior);
                }
            }
        }

        private void CancelButton_Click(object sender, RoutedEventArgs e)
        {
            DialogResult = false;
            CustomFragmentationWindow.Close();
        }

        private void SaveButton_Click(object sender, RoutedEventArgs e)
        {
            string fieldNotUsed = "1";
            bool isRnaMode = GuiGlobalParamsViewModel.Instance.IsRnaMode;

            if (!TaskValidator.CheckTaskSettingsValidity(PrecursorMassToleranceTextBox.Text, ProductMassToleranceTextBox.Text, null, MissedCleavagesTextBox.Text,
                 MaxModificationIsoformsTextBox.Text, MinPeptideLengthTextBox.Text, MaxPeptideLengthTextBox.Text, MaxThreadsTextBox.Text, MinScoreAllowed.Text,
                 fieldNotUsed, fieldNotUsed, fieldNotUsed, fieldNotUsed, fieldNotUsed, fieldNotUsed, null, null, fieldNotUsed, MaxModsPerPeptideTextBox.Text, fieldNotUsed,
                 IdentificationFilterControl.ThresholdText, null))
            {
                return;
            }

            DigestionAgent protease = (DigestionAgent)ProteaseComboBox.SelectedItem;
            int maxMissedCleavages = string.IsNullOrEmpty(MissedCleavagesTextBox.Text) ? int.MaxValue : (int.Parse(MissedCleavagesTextBox.Text, CultureInfo.InvariantCulture));
            int minPeptideLength = int.Parse(MinPeptideLengthTextBox.Text, NumberStyles.Any, CultureInfo.InvariantCulture);
            int maxPeptideLength = string.IsNullOrEmpty(MaxPeptideLengthTextBox.Text) ? int.MaxValue : (int.Parse(MaxPeptideLengthTextBox.Text, NumberStyles.Any, CultureInfo.InvariantCulture));
            int minVariantDepth = int.Parse(MinVariantDepthTextBox.Text, NumberStyles.Any, CultureInfo.InvariantCulture);
            int maxHeterozygousVariants = int.Parse(MaxHeterozygousVariantsTextBox.Text, NumberStyles.Any, CultureInfo.InvariantCulture);
            int maxModificationIsoforms = int.Parse(MaxModificationIsoformsTextBox.Text, CultureInfo.InvariantCulture);
            int maxModsPerPeptide = int.Parse(MaxModsPerPeptideTextBox.Text, CultureInfo.InvariantCulture);
            //bool addTruncations = addTruncations.
            DissociationType dissociationType = GlobalVariables.AllSupportedDissociationTypes[DissociationTypeComboBox.SelectedItem.ToString()];
            if (GuiGlobalParamsViewModel.Instance.IsRnaMode && !_rnaTerminalCapsViewModel.Validate(out string terminalCapError))
            {
                System.Windows.MessageBox.Show(terminalCapError, "Invalid terminal cap", System.Windows.MessageBoxButton.OK, System.Windows.MessageBoxImage.Warning);
                return;
            }
            CustomFragmentationWindow.Close();
            IDigestionParams digestionParamsToSave;
            if (isRnaMode)
            {
                digestionParamsToSave = new RnaDigestionParams(protease.Name,
                    maxMissedCleavages,
                    minPeptideLength,
                    maxPeptideLength,
                    maxModificationIsoforms,
                    maxModsPerPeptide);
            }
            else
            {
                // pass only what this window shows; the search mode and every other digestion setting are kept from the loaded task
                digestionParamsToSave = TaskWindowDigestionParams.ForSave(TheTask.CommonParameters.DigestionParams,
                    protease.Name, maxMissedCleavages, minPeptideLength, maxPeptideLength, maxModificationIsoforms,
                    maxModsForPeptides: maxModsPerPeptide,
                    // the box is filled only for a task with protein digestion parameters; with nothing selected, keep the loaded value
                    initiatorMethionineBehavior: InitiatorMethionineBehaviorComboBox.SelectedIndex >= 0
                        ? (InitiatorMethionineBehavior)InitiatorMethionineBehaviorComboBox.SelectedIndex
                        : null,
                    respectCleavageBlockingModifications: CheckBoxRespectCleavageBlockingModifications.IsChecked.Value,
                    respectCleavagePromotingModifications: CheckBoxRespectCleavagePromotingModifications.IsChecked.Value);
            }

            var listOfModsVariable = new List<(string, string)>();
            foreach (var heh in VariableModTypeForTreeViewObservableCollection)
            {
                listOfModsVariable.AddRange(heh.Children.Where(b => b.Use).Select(b => (b.Parent.DisplayName, b.ModName)));
            }

            if (!TaskValidator.VariableModCheck(listOfModsVariable))
            {
                return;
            }

            var listOfModsFixed = new List<(string, string)>();
            foreach (var heh in FixedModTypeForTreeViewObservableCollection)
            {
                listOfModsFixed.AddRange(heh.Children.Where(b => b.Use).Select(b => (b.Parent.DisplayName, b.ModName)));
            }

            if (!TaskValidator.FixedModCheck(listOfModsFixed))
            {
                return;
            }

            Tolerance productMassTolerance;
            if (ProductMassToleranceComboBox.SelectedIndex == 0)
            {
                productMassTolerance = new AbsoluteTolerance(double.Parse(ProductMassToleranceTextBox.Text, CultureInfo.InvariantCulture));
            }
            else
            {
                productMassTolerance = new PpmTolerance(double.Parse(ProductMassToleranceTextBox.Text, CultureInfo.InvariantCulture));
            }

            Tolerance precursorMassTolerance;
            if (PrecursorMassToleranceComboBox.SelectedIndex == 0)
            {
                precursorMassTolerance = new AbsoluteTolerance(double.Parse(PrecursorMassToleranceTextBox.Text, CultureInfo.InvariantCulture));
            }
            else
            {
                precursorMassTolerance = new PpmTolerance(double.Parse(PrecursorMassToleranceTextBox.Text, CultureInfo.InvariantCulture));
            }

            bool parseMaxThreadsPerFile = int.Parse(MaxThreadsTextBox.Text, CultureInfo.InvariantCulture) <= Environment.ProcessorCount && int.Parse(MaxThreadsTextBox.Text, CultureInfo.InvariantCulture) > 0;
            DeconvolutionParameters precursorDeconvolutionParameters = DeconHostViewModel.PrecursorDeconvolutionParameters.Parameters;
            DeconvolutionParameters productDeconvolutionParameters = DeconHostViewModel.ProductDeconvolutionParameters.Parameters;
            bool useProvidedPrecursorInfo = DeconHostViewModel.UseProvidedPrecursors;
            bool doPrecursorDeconvolution = DeconHostViewModel.DoPrecursorDeconvolution;
            var savedFilter = IdentificationFilterControl.ForSave();

            //the below parameters are optimized for top-down but do not exist in the GUI as of Nov. 13, 2019
            if (((DigestionAgent)ProteaseComboBox.SelectedItem).Name.Contains("top-down"))
            {
                CommonParameters commonParamsToSave = new CommonParameters(
                    taskDescriptor: OutputFileNameTextBox.Text != "" ? OutputFileNameTextBox.Text : "CalibrateTask",
                    maxThreadsToUsePerFile: parseMaxThreadsPerFile ? int.Parse(MaxThreadsTextBox.Text, CultureInfo.InvariantCulture) : new CommonParameters().MaxThreadsToUsePerFile,
                    digestionParams: digestionParamsToSave,
                    identificationFilter: savedFilter.IdentificationFilter,
                    filterThreshold: savedFilter.FilterThreshold,
                    fivePrimeTerminus: _rnaTerminalCapsViewModel.FivePrimeTerminus,
                    threePrimeTerminus: _rnaTerminalCapsViewModel.ThreePrimeTerminus,
                    dissociationType: dissociationType,
                    scoreCutoff: double.Parse(MinScoreAllowed.Text, CultureInfo.InvariantCulture),
                    listOfModsFixed: listOfModsFixed,
                    listOfModsVariable: listOfModsVariable,
                    productMassTolerance: productMassTolerance,
                    precursorMassTolerance: precursorMassTolerance,
                    assumeOrphanPeaksAreZ1Fragments: protease.Name != "top-down" && !isRnaMode,
                    minVariantDepth: minVariantDepth,
                    maxHeterozygousVariants: maxHeterozygousVariants,
                    totalPartitions: int.Parse(NumberOfDatabaseSearchesTextBox.Text, CultureInfo.InvariantCulture),
                    trimMsMsPeaks: false,
                    doPrecursorDeconvolution: doPrecursorDeconvolution,
                    precursorDeconParams: precursorDeconvolutionParameters,
                    productDeconParams: productDeconvolutionParameters,
                    precursorMassMatchMode: UseMostAbundantMassCheckBox.IsChecked.Value ? PrecursorMassMatchMode.MostAbundant : PrecursorMassMatchMode.Monoisotopic,
                    useProvidedPrecursorInfo: useProvidedPrecursorInfo);
                TheTask.CommonParameters = commonParamsToSave;
            }
            else //bottom-up
            {
                CommonParameters commonParamsToSave = new CommonParameters(
                    taskDescriptor: OutputFileNameTextBox.Text != "" ? OutputFileNameTextBox.Text : "CalibrateTask",
                    maxThreadsToUsePerFile: parseMaxThreadsPerFile ? int.Parse(MaxThreadsTextBox.Text, CultureInfo.InvariantCulture) : new CommonParameters().MaxThreadsToUsePerFile,
                    digestionParams: digestionParamsToSave,
                    identificationFilter: savedFilter.IdentificationFilter,
                    filterThreshold: savedFilter.FilterThreshold,
                    fivePrimeTerminus: _rnaTerminalCapsViewModel.FivePrimeTerminus,
                    threePrimeTerminus: _rnaTerminalCapsViewModel.ThreePrimeTerminus,
                    dissociationType: dissociationType,
                    scoreCutoff: double.Parse(MinScoreAllowed.Text, CultureInfo.InvariantCulture),
                    listOfModsFixed: listOfModsFixed,
                    listOfModsVariable: listOfModsVariable,
                    productMassTolerance: productMassTolerance,
                    precursorMassTolerance: precursorMassTolerance,
                    assumeOrphanPeaksAreZ1Fragments: protease.Name != "top-down",
                    minVariantDepth: minVariantDepth,
                    maxHeterozygousVariants: maxHeterozygousVariants,
                    totalPartitions: int.Parse(NumberOfDatabaseSearchesTextBox.Text, CultureInfo.InvariantCulture),
                    useProvidedPrecursorInfo: useProvidedPrecursorInfo,
                    doPrecursorDeconvolution: doPrecursorDeconvolution,
                    precursorDeconParams: precursorDeconvolutionParameters,
                    productDeconParams: productDeconvolutionParameters,
                    precursorMassMatchMode: UseMostAbundantMassCheckBox.IsChecked.Value ? PrecursorMassMatchMode.MostAbundant : PrecursorMassMatchMode.Monoisotopic);
                TheTask.CommonParameters = commonParamsToSave;
            }

            TheTask.CalibrationParameters.WriteIndexedMzml = writeIndexMzmlCheckbox.IsChecked.Value;
            TheTask.CalibrationParameters.WriteIntermediateFiles = writeIntermediateFilesCheckBox.IsChecked.Value;
            if (ModernSearchRadioButton.IsChecked == true)
            {
                TheTask.CalibrationParameters.SearchType = SearchType.Modern;
            }
            else if (ClassicSearchRadioButton.IsChecked == true)
            {
                TheTask.CalibrationParameters.SearchType = SearchType.Classic;
            }
            else
            {
                MessageBox.Show(
                    "No search type is selected. Please select Classic or Modern search.",
                    "No Search Type Selected",
                    MessageBoxButton.OK,
                    MessageBoxImage.Warning);
                return;
            }
            DialogResult = true;
        }

        private void KeyPressed(object sender, KeyEventArgs e)
        {
            if (e.Key == Key.Return)
            {
                SaveButton_Click(sender, e);
            }
            else if (e.Key == Key.Escape)
            {
                CancelButton_Click(sender, e);
            }
        }

        private void TextChanged_Fixed(object sender, TextChangedEventArgs args)
        {
            SearchModifications.SetTimer();
            SearchModifications.FixedSearch = true;
        }

        private void TextChanged_Var(object sender, TextChangedEventArgs args)
        {
            SearchModifications.SetTimer();
            SearchModifications.VariableSearch = true;
        }

        private void TextChangeTimerHandler(object sender, EventArgs e)
        {
            if (SearchModifications.FixedSearch)
            {
                SearchModifications.FilterTree(SearchFixMod, FixedModsTreeView, FixedModTypeForTreeViewObservableCollection);
                SearchModifications.FixedSearch = false;
            }

            if (SearchModifications.VariableSearch)
            {
                SearchModifications.FilterTree(SearchVarMod, VariableModsTreeView, VariableModTypeForTreeViewObservableCollection);
                SearchModifications.VariableSearch = false;
            }
        }

        private void CustomFragmentationHandler(object sender, EventArgs e)
        {
            if (DissociationTypeComboBox.SelectedItem.ToString().Equals(DissociationType.Custom.ToString()))
            {
                CustomFragmentationWindow.Show();
            }
        }

        private void OnClosing(object sender, CancelEventArgs e)
        {
            SearchModifications.Timer.Tick -= new EventHandler(TextChangeTimerHandler);
            // remove event handler from timer
            // keeping it will trigger an exception because the closed window stops existing

            CustomFragmentationWindow.Close();
        }

        private void SaveAsDefault_Click(object sender, RoutedEventArgs e)
        {
            SaveButton_Click(sender, e);
            // set only by a save that went through, not by a cancelled or invalid one
            if (DialogResult != true)
            {
                return;
            }

            var prefix = GuiGlobalParamsViewModel.Instance.IsRnaMode ? "Rna" : "";
            Toml.WriteFile(TheTask, Path.Combine(GlobalVariables.DataDir, "DefaultParameters", $"{prefix}CalibrationTaskDefault.toml"), MetaMorpheusTask.tomlConfig);
        }

        private void ProteaseSpecificUpdate(object sender, SelectionChangedEventArgs e)
        {
            bool isRnaMode = GuiGlobalParamsViewModel.Instance.IsRnaMode;
            string proteaseName = ((DigestionAgent)ProteaseComboBox.SelectedItem).Name;
            MissedCleavagesTextBox.IsEnabled = !proteaseName.Equals("top-down");

            if (AutomaticallyAskAndOrUpdateParametersBasedOnProtease)
            {
                switch (proteaseName)
                {
                    case "non-specific":
                        if (UpdateGUISettings.UseNonSpecificRecommendedSettings())
                        {
                            MaxPeptideLengthTextBox.Text = "25";
                        }
                        break;
                    case "top-down":
                        if (UpdateGUISettings.UseTopDownRecommendedSettings())
                        {
                            //many variables are not present in the calibrate task gui, but we modify them when saving
                            IdentificationFilterControl.UseTopDownRecommended(isRnaMode);
                            //uncheck all variable mods
                            DeconHostViewModel.UseProvidedPrecursors = false;
                            DeconHostViewModel.DoPrecursorDeconvolution = true;
                            if (isRnaMode)
                            {
                                DeconHostViewModel.SetAllPrecursorMaxChargeState(-40);
                                DeconHostViewModel.SetAllProductMaxChargeState(-20);
                            }
                            else
                            {
                                DeconHostViewModel.SetAllPrecursorMaxChargeState(60);
                                DeconHostViewModel.SetAllProductMaxChargeState(20);

                                //uncheck all variable mods
                                foreach (var mod in VariableModTypeForTreeViewObservableCollection)
                                {
                                    mod.Use = false;
                                }
                            }
                        }
                        break;
                    case "Arg-C":
                        if (UpdateGUISettings.UseArgCRecommendedSettings())
                        {
                            ProteaseComboBox.SelectedItem = ProteaseDictionary.Dictionary["trypsin"];
                        }
                        break;
                    case "chymotrypsin (don't cleave before proline)":
                    case "chymotrypsin (cleave before proline)":
                        {
                            if (UpdateGUISettings.UseChymotrypsinRecommendedSettings())
                            {
                                MissedCleavagesTextBox.Text = "3";
                            }
                        }
                        break;
                    case "elastase":
                        {
                            if (UpdateGUISettings.UseElastaseRecommendedSettings())
                            {
                                MissedCleavagesTextBox.Text = "16";
                            }
                        }
                        break;
                    //nothing to change for semi-trypsin
                    default:
                        break;
                }

                if (TaskWindowCleavagePromoting.RecommendTickingTheBox((DigestionAgent)ProteaseComboBox.SelectedItem,
                        CheckBoxRespectCleavagePromotingModifications.IsChecked == true,
                        TaskWindowSearchMode.Preserve(TheTask.CommonParameters.DigestionParams).SearchModeType)
                    && UpdateGUISettings.UseOGlycoproteaseRecommendedSettings())
                {
                    CheckBoxRespectCleavagePromotingModifications.IsChecked = true;
                }
            }
        }

        private void ProteaseSpecificUpdate(object sender, TextChangedEventArgs e)
        {
            if (((DigestionAgent)ProteaseComboBox.SelectedItem).Name.Contains("non-specific"))
            {
                try
                {
                    TextBox textBox = (TextBox)sender;
                    if (textBox.Name.Equals("MaxPeptideLengthTextBox")) //if maxPeptideLength was modified
                    {
                        if (!MissedCleavagesTextBox.Text.Equals((Convert.ToInt32(MaxPeptideLengthTextBox.Text) - 1).ToString())) //prevents infinite loops
                        {
                            MissedCleavagesTextBox.Text = (Convert.ToInt32(MaxPeptideLengthTextBox.Text) - 1).ToString();
                        }
                    }
                    else //if missedCleavagesTextBox was modified
                    {
                        if (!MaxPeptideLengthTextBox.Text.Equals((Convert.ToInt32(MissedCleavagesTextBox.Text) + 1).ToString())) //prevents infinite loops
                        {
                            MaxPeptideLengthTextBox.Text = (Convert.ToInt32(MissedCleavagesTextBox.Text) + 1).ToString();
                        }
                    }
                }
                catch
                {
                    //if not an entry, don't update the other box.
                }
            }
        }
    }
}
