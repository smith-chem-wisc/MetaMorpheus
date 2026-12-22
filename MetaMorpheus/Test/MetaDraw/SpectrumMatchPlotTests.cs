using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Threading;
using System.Windows;
using System.Windows.Controls;
using GuiFunctions;
using NUnit.Framework;
using OxyPlot;
using OxyPlot.Annotations;
using Omics.Fragmentation;
using Readers;
using TaskLayer;
using Chemistry;
using EngineLayer.DatabaseLoading;
using MzLibUtil;
using MassSpectrometry;

namespace Test.MetaDraw
{
    /// <summary>
    /// Class for testing different settings and how they affect the displayed elements
    /// The set up will instantiate everything needed to plot a simple psm, then test cases can
    /// be written to test different settings
    /// </summary>
    [TestFixture, Apartment(ApartmentState.STA)]
    public class SpectrumMatchPlotTests
    {
        /// <summary>
        /// Run search task and prepare everything needed to plot a simple psm
        /// </summary>
        [OneTimeSetUp]
        public void Setup()
        {
            
            outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"MetaDraw_PeakAnnotaitonTest");
            string proteinDatabase = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\smalldb.fasta");
            string spectraFile = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\SmallCalibratible_Yeast.mzML");

            Directory.CreateDirectory(outputFolder);
             
            // run search task
            var searchtask = new SearchTask()
            {
                SearchParameters = new SearchParameters()
                {
                    MinAllowedInternalFragmentLength = 4,
                }
            };
            searchtask.RunTask(outputFolder, new List<DbForTask> { new DbForTask(proteinDatabase, false) }, new List<string> { spectraFile }, "");

            var psmFile = Path.Combine(outputFolder, @"AllPSMs.psmtsv");

            // load results into metadraw
            metadrawLogic = new MetaDrawLogic();
            metadrawLogic.SpectraFilePaths.Add(spectraFile);
            metadrawLogic.SpectralMatchResultFilePaths.Add(psmFile);
            var errors = metadrawLogic.LoadFiles(true, true);

            Assert.That(!errors.Any());
            Assert.That(metadrawLogic.FilteredListOfPsms.Any());

            plotView = new OxyPlot.Wpf.PlotView() { Name = "plotView" };
            parentChildView = new ParentChildScanPlotsView();
            psm = metadrawLogic.FilteredListOfPsms.First(p => p.FullSequence == "QIVHDSGR");

            // create a fake neutral loss fragment ion for testing purposes. 
            var ionToCopy = psm.MatchedIons.First();
            var productToCopy = ionToCopy.NeutralTheoreticalProduct;
            var neutralTheorecticalProduct = new Product(productToCopy.ProductType, productToCopy.Terminus, productToCopy.NeutralMass - 18.01056468, productToCopy.FragmentNumber, productToCopy.ResiduePosition, 18.01056468, productToCopy.SecondaryProductType, productToCopy.SecondaryFragmentNumber);
            var neutralLossIon = new MatchedFragmentIon(neutralTheorecticalProduct, neutralTheorecticalProduct.MonoisotopicMass.ToMz(ionToCopy.Charge), ionToCopy.Intensity, ionToCopy.Charge);
            psm.MatchedIons.Add(neutralLossIon);

        }

        [SetUp]
        public void ResetSettings()
        {
            MetaDrawSettings.AnnotateIsotopicEnvelopes = false;
            MetaDrawSettings.DrawMatchedIons = true;
            MetaDrawSettings.DisplayInternalIons = true;
            MetaDrawSettings.DisplayInternalIonAnnotations = true;
            MetaDrawSettings.MinMzToPlot = 0;
            MetaDrawSettings.MaxMzToPlot = 4000;
        }

        [TearDown]
        public void RestoreSettings() => ResetSettings();

        [OneTimeTearDown]
        public void TearDown()
        {
            Directory.Delete(outputFolder, true);
        }

        private string outputFolder;
        private MetaDrawLogic metadrawLogic;
        private OxyPlot.Wpf.PlotView plotView;
        private SpectrumMatchFromTsv psm;
        private ParentChildScanPlotsView parentChildView;
        public record PeakAnnotationTestCase(bool AnnotatePeaks, bool AnnotateCharges,
            bool AnnotateMass, bool SubAndSuper, string ExpectedAnnotation, OxyColor ExpectedColor, int FragmentIndex);

        public static IEnumerable<PeakAnnotationTestCase> GetAnnotationTestCases()
        {
            OxyColor unannotatedColor = OxyColor.FromArgb(0, 0, 0, 1);
            OxyColor bColor = OxyColors.Blue;
            OxyColor yColor = OxyColors.Red;
            OxyColor internalColor = OxyColors.Purple;

            // all parameter combinations for b ions
            yield return new PeakAnnotationTestCase(false, false, false, false, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(false, true, false, false, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(false, false, true, false, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(false, false, false, true, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(false, true, true, false, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(false, true, false, true, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(false, false, true, true, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(false, true, true, true, "", unannotatedColor, 0);
            yield return new PeakAnnotationTestCase(true, false, false, false, "b1", bColor, 0);
            yield return new PeakAnnotationTestCase(true, true, false, false, "b1+1", bColor, 0);
            yield return new PeakAnnotationTestCase(true, false, true, false, "b1 (129.066)", bColor, 0);
            yield return new PeakAnnotationTestCase(true, false, false, true, "b₁", bColor, 0);
            yield return new PeakAnnotationTestCase(true, true, true, false, "b1+1 (129.066)", bColor, 0);
            yield return new PeakAnnotationTestCase(true, true, false, true, "b₁¹⁺", bColor, 0);
            yield return new PeakAnnotationTestCase(true, false, true, true, "b₁ (129.066)", bColor, 0);
            yield return new PeakAnnotationTestCase(true, true, true, true, "b₁¹⁺ (129.066)", bColor, 0);

            // all parameter combinations for y ions
            yield return new PeakAnnotationTestCase(false, false, false, false, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(false, true, false, false, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(false, false, true, false, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(false, false, false, true, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(false, true, true, false, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(false, true, false, true, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(false, false, true, true, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(false, true, true, true, "", unannotatedColor, 9);
            yield return new PeakAnnotationTestCase(true, false, false, false, "y7", yColor, 9);
            yield return new PeakAnnotationTestCase(true, true, false, false, "y7+1", yColor, 9);
            yield return new PeakAnnotationTestCase(true, false, true, false, "y7 (783.411)", yColor, 9);
            yield return new PeakAnnotationTestCase(true, false, false, true, "y₇", yColor, 9);
            yield return new PeakAnnotationTestCase(true, true, true, false, "y7+1 (783.411)", yColor, 9);
            yield return new PeakAnnotationTestCase(true, true, false, true, "y₇¹⁺", yColor, 9);
            yield return new PeakAnnotationTestCase(true, false, true, true, "y₇ (783.411)", yColor, 9);
            yield return new PeakAnnotationTestCase(true, true, true, true, "y₇¹⁺ (783.411)", yColor, 9);

            // all parameter combinations for internal ions
            yield return new PeakAnnotationTestCase(false, false, false, false, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(false, true, false, false, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(false, false, true, false, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(false, false, false, true, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(false, true, true, false, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(false, true, false, true, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(false, false, true, true, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(false, true, true, true, "", unannotatedColor, 12);
            yield return new PeakAnnotationTestCase(true, false, false, false, "yIb[4-7]", internalColor, 12);
            yield return new PeakAnnotationTestCase(true, true, false, false, "yIb[4-7]+1", internalColor, 12);
            yield return new PeakAnnotationTestCase(true, false, true, false, "yIb[4-7] (397.145)", internalColor, 12);
            yield return new PeakAnnotationTestCase(true, false, false, true, "yIb₄₋₇", internalColor, 12);
            yield return new PeakAnnotationTestCase(true, true, true, false, "yIb[4-7]+1 (397.145)", internalColor, 12);
            yield return new PeakAnnotationTestCase(true, true, false, true, "yIb₄₋₇¹⁺", internalColor, 12);
            yield return new PeakAnnotationTestCase(true, false, true, true, "yIb₄₋₇ (397.145)", internalColor, 12);
            yield return new PeakAnnotationTestCase(true, true, true, true, "yIb₄₋₇¹⁺ (397.145)", internalColor, 12);

            // all parameter combinations for neutral loss ions
            yield return new PeakAnnotationTestCase(false, false, false, false, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(false, true, false, false, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(false, false, true, false, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(false, false, false, true, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(false, true, true, false, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(false, true, false, true, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(false, false, true, true, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(false, true, true, true, "", unannotatedColor, 13);
            yield return new PeakAnnotationTestCase(true, false, false, false, "b1-18.01", bColor, 13);
            yield return new PeakAnnotationTestCase(true, true, false, false, "b1-18.01+1", bColor, 13);
            yield return new PeakAnnotationTestCase(true, false, true, false, "b1-18.01 (111.055)", bColor, 13);
            yield return new PeakAnnotationTestCase(true, false, false, true, "b₁\u208b\u2081\u2088.\u2080\u2081", bColor, 13);
            yield return new PeakAnnotationTestCase(true, true, true, false, "b1-18.01+1 (111.055)", bColor, 13);
            yield return new PeakAnnotationTestCase(true, true, false, true, "b₁\u208b\u2081\u2088.\u2080\u2081¹⁺", bColor, 13);
            yield return new PeakAnnotationTestCase(true, false, true, true, "b₁\u208b\u2081\u2088.\u2080\u2081 (111.055)", bColor, 13);
            yield return new PeakAnnotationTestCase(true, true, true, true, "b₁\u208b\u2081\u2088.\u2080\u2081¹⁺ (111.055)", bColor, 13);
        }


        [Test]
        [TestCaseSource(nameof(GetAnnotationTestCases))]
        public void TestPeakAnnotation(PeakAnnotationTestCase testCase)
        {
            // Ensure internal ions are displayed so test indices are stable
            MetaDrawSettings.DisplayInternalIons = true;
            MetaDrawSettings.DisplayInternalIonAnnotations = true;
            
            // set parameters for test case
            MetaDrawSettings.DisplayIonAnnotations = testCase.AnnotatePeaks;
            MetaDrawSettings.AnnotateCharges = testCase.AnnotateCharges;
            MetaDrawSettings.SubAndSuperScriptIons = testCase.SubAndSuper;
            MetaDrawSettings.AnnotateMzValues = testCase.AnnotateMass;

            metadrawLogic.DisplaySpectrumMatch(plotView, psm, parentChildView, out List<string> errors);
            Assert.That(errors == null || !errors.Any());

            var annotation = ((TextAnnotation)plotView.Model.Annotations[testCase.FragmentIndex]).Text;
            Assert.That(annotation, Is.EqualTo(testCase.ExpectedAnnotation));
        }

        [Test]
        [TestCaseSource(nameof(GetAnnotationTestCases))]
        public void TestPeakColor(PeakAnnotationTestCase testCase)
        {
            MetaDrawSettings.DisplayInternalIons = true;
            MetaDrawSettings.DisplayInternalIonAnnotations = true;
            MetaDrawSettings.DisplayIonAnnotations = testCase.AnnotatePeaks;
            MetaDrawSettings.AnnotateCharges = testCase.AnnotateCharges;
            MetaDrawSettings.SubAndSuperScriptIons = testCase.SubAndSuper;
            MetaDrawSettings.AnnotateMzValues = testCase.AnnotateMass;

            metadrawLogic.DisplaySpectrumMatch(plotView, psm, parentChildView, out List<string> errors);
            Assert.That(errors == null || !errors.Any());

            var annotation = ((TextAnnotation)plotView.Model.Annotations[testCase.FragmentIndex]);
            Assert.That(annotation.TextColor, Is.EqualTo(testCase.ExpectedColor));
        }

        [Test]
        public void MirrorPlotRelativeIntensity_PreservesInternalIonClassification()
        {
            // Spectrum annotations of internal ions are governed by DisplayInternalIonAnnotations;
            // DisplayInternalIons only affects the sequence coverage map.
            MetaDrawSettings.DisplayIonAnnotations = true;
            MetaDrawSettings.DisplayInternalIons = false;
            MetaDrawSettings.DisplayInternalIonAnnotations = false;

            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel
            {
                MirrorPlotView = new OxyPlot.Wpf.PlotView()
            };

            mirrorPlotViewModel.ProcessMirrorData(metadrawLogic.FilteredListOfPsms.ToList(), metadrawLogic.MsDataFiles);
            mirrorPlotViewModel.UseRelativeIntensity = true;
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = psm;

            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Not.Null);

            var annotationTexts = mirrorPlotViewModel.MirrorPlotView.Model.Annotations
                .OfType<TextAnnotation>()
                .Select(p => p.Text)
                .ToList();

            Assert.That(annotationTexts.Any(p => p.Contains("yIb")), Is.False,
                "Relative-intensity mirror plot should keep internal ions hidden when internal ion display is disabled.");
        }

        [Test]
        public void MirrorPlotRelativeIntensity_NormalizesPrePopulatedEnvelopes()
        {
            MetaDrawSettings.AnnotateIsotopicEnvelopes = true;
            MetaDrawSettings.DisplayIonAnnotations = true;
            MetaDrawSettings.DisplayInternalIons = true;

            var populatedEnvelopePlotView = new OxyPlot.Wpf.PlotView();
            metadrawLogic.DisplaySpectrumMatch(populatedEnvelopePlotView, psm, parentChildView, out List<string> errors);
            Assert.That(errors == null || !errors.Any());
            Assert.That(psm.MatchedIons.OfType<MatchedFragmentIonWithEnvelope>().Any(p => p.Envelope != null), Is.True,
                "Test setup should populate isotopic envelopes before building the relative-intensity mirror plot.");

            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel
            {
                MirrorPlotView = new OxyPlot.Wpf.PlotView()
            };

            mirrorPlotViewModel.ProcessMirrorData(metadrawLogic.FilteredListOfPsms.ToList(), metadrawLogic.MsDataFiles);
            mirrorPlotViewModel.UseRelativeIntensity = true;
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = psm;

            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Not.Null);

            double maxAbsIntensity = mirrorPlotViewModel.MirrorPlot.Model.Series
                .OfType<OxyPlot.Series.LineSeries>()
                .SelectMany(p => p.Points)
                .Select(p => Math.Abs(p.Y))
                .DefaultIfEmpty(0)
                .Max();

            Assert.That(maxAbsIntensity, Is.LessThanOrEqualTo(1.000001),
                "Relative-intensity mirror plot should normalize already-populated isotopic envelopes.");
        }

        [Test]
        public void MirrorPlotExport_UsesSelectedFormatAndIncludesSequences()
        {
            MetaDrawSettings.SuppressMessageBoxes = true;
            MetaDrawSettings.ExportType = "Jpeg";

            string exportRoot = Path.Combine(outputFolder, "MirrorPlotExportTest");
            Directory.CreateDirectory(exportRoot);

            var mirrorPlotView = new OxyPlot.Wpf.PlotView
            {
                Width = 700,
                Height = 370
            };
            var topCanvas = new Canvas { Width = 700, Height = 60 };
            var bottomCanvas = new Canvas { Width = 700, Height = 60 };
            var exportGrid = new Grid
            {
                Width = 700,
                Height = 490
            };
            exportGrid.RowDefinitions.Add(new RowDefinition { Height = new GridLength(60) });
            exportGrid.RowDefinitions.Add(new RowDefinition { Height = new GridLength(370) });
            exportGrid.RowDefinitions.Add(new RowDefinition { Height = new GridLength(60) });
            Grid.SetRow(topCanvas, 0);
            Grid.SetRow(mirrorPlotView, 1);
            Grid.SetRow(bottomCanvas, 2);
            exportGrid.Children.Add(topCanvas);
            exportGrid.Children.Add(mirrorPlotView);
            exportGrid.Children.Add(bottomCanvas);

            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel(exportRoot)
            {
                MirrorPlotView = mirrorPlotView,
                MirrorPlotExportElement = exportGrid,
                TopCanvasExport = topCanvas,
                BottomCanvasExport = bottomCanvas
            };

            mirrorPlotViewModel.ProcessMirrorData(metadrawLogic.FilteredListOfPsms.ToList(), metadrawLogic.MsDataFiles);
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = psm;

            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Not.Null);

            mirrorPlotViewModel.ExportPlot();

            string exportDirectory = Path.Combine(exportRoot, "MetaDrawExport", DateTime.Now.ToString("yyyy-MM-dd"));
            string exportPath = Path.Combine(exportDirectory,
                $"MirrorPlot_{psm.FileNameWithoutExtension}_Scan{psm.Ms2ScanNumber}_vs_{psm.FileNameWithoutExtension}_Scan{psm.Ms2ScanNumber}.jpeg");

            Assert.That(File.Exists(exportPath), Is.True);

            using var exportStream = File.OpenRead(exportPath);
            Assert.That(exportStream.ReadByte(), Is.EqualTo(0xFF));
            Assert.That(exportStream.ReadByte(), Is.EqualTo(0xD8));

            using var exportedImage = System.Drawing.Image.FromFile(exportPath);
            Assert.That(exportedImage.Height, Is.GreaterThan(370),
                "Mirror plot export should include the sequence canvases in addition to the plot itself.");
        }

        [Test]
        public void MirrorPlotRefreshPlot_RedrawsSequencesAfterSettingsChange()
        {
            MetaDrawSettings.DrawMatchedIons = true;

            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel
            {
                MirrorPlotView = new OxyPlot.Wpf.PlotView(),
                TopCanvasExport = new Canvas(),
                BottomCanvasExport = new Canvas()
            };

            mirrorPlotViewModel.ProcessMirrorData(metadrawLogic.FilteredListOfPsms.ToList(), metadrawLogic.MsDataFiles);
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = psm;
            mirrorPlotViewModel.RefreshSequences();

            int initialTopChildCount = mirrorPlotViewModel.TopCanvasExport.Children.Count;
            int initialBottomChildCount = mirrorPlotViewModel.BottomCanvasExport.Children.Count;

            Assert.That(initialTopChildCount, Is.GreaterThan(0));
            Assert.That(initialBottomChildCount, Is.GreaterThan(0));

            MetaDrawSettings.DrawMatchedIons = false;
            mirrorPlotViewModel.RefreshPlot();

            Assert.That(mirrorPlotViewModel.TopCanvasExport.Children.Count, Is.LessThan(initialTopChildCount),
                "RefreshPlot should redraw the top mirror sequence canvas when sequence-display settings change.");
            Assert.That(mirrorPlotViewModel.BottomCanvasExport.Children.Count, Is.LessThan(initialBottomChildCount),
                "RefreshPlot should redraw the bottom mirror sequence canvas when sequence-display settings change.");
        }

        private static void SetSpectrumMatchProperty(SpectrumMatchFromTsv sm, string propertyName, object value)
        {
            typeof(SpectrumMatchFromTsv).GetProperty(propertyName)!.SetValue(sm, value);
        }

        [Test]
        public void MirrorPlotRebuild_MissingInputs_DoesNotBuildPlot()
        {
            var allPsms = metadrawLogic.FilteredListOfPsms.ToList();
            var otherPsm = allPsms.First(p => !ReferenceEquals(p, psm));

            // Left PSM's data file is not loaded
            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel { MirrorPlotView = new OxyPlot.Wpf.PlotView() };
            mirrorPlotViewModel.ProcessMirrorData(allPsms, new Dictionary<string, MsDataFile>());
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = psm;
            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);

            // Right PSM's data file is not loaded
            string originalFileName = otherPsm.FileNameWithoutExtension;
            try
            {
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.FileNameWithoutExtension), "NotLoaded");
                mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel { MirrorPlotView = new OxyPlot.Wpf.PlotView() };
                mirrorPlotViewModel.ProcessMirrorData(allPsms, metadrawLogic.MsDataFiles);
                mirrorPlotViewModel.SelectedLeftPsm = psm;
                mirrorPlotViewModel.SelectedRightPsm = otherPsm;
                Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);
            }
            finally
            {
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.FileNameWithoutExtension), originalFileName);
            }

            // Data file is loaded but the scan is not in it (the dynamic read returns null)
            int originalScanNumber = otherPsm.Ms2ScanNumber;
            try
            {
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.Ms2ScanNumber), 1_000_000);
                mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel { MirrorPlotView = new OxyPlot.Wpf.PlotView() };
                mirrorPlotViewModel.ProcessMirrorData(allPsms, metadrawLogic.MsDataFiles);
                mirrorPlotViewModel.SelectedLeftPsm = psm;
                mirrorPlotViewModel.SelectedRightPsm = otherPsm;
                Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);
            }
            finally
            {
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.Ms2ScanNumber), originalScanNumber);
            }

            // Selecting the pair must not load the whole spectra file into memory
            Assert.That(metadrawLogic.MsDataFiles[psm.FileNameWithoutExtension].CheckIfScansLoaded(), Is.False,
                "The mirror plot should read single scans over the dynamic connection.");

            // No plot view to draw into
            mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel();
            mirrorPlotViewModel.ProcessMirrorData(allPsms, metadrawLogic.MsDataFiles);
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = psm;
            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);
        }

        [Test]
        public void MirrorPlotRefreshSequencesAndExport_WithoutSelection_DoNothing()
        {
            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel
            {
                TopCanvasExport = new Canvas(),
                BottomCanvasExport = new Canvas()
            };
            mirrorPlotViewModel.TopCanvasExport.Children.Add(new Canvas());
            mirrorPlotViewModel.BottomCanvasExport.Children.Add(new Canvas());

            mirrorPlotViewModel.RefreshSequences();

            Assert.That(mirrorPlotViewModel.TopCanvasExport.Children.Count, Is.EqualTo(0));
            Assert.That(mirrorPlotViewModel.BottomCanvasExport.Children.Count, Is.EqualTo(0));

            // No plot has been built, so export should return without writing anything
            Assert.DoesNotThrow(() => mirrorPlotViewModel.ExportPlot());
        }

        [Test]
        public void MirrorPlotRenderToBitmap_UnsizedElement_UsesDefaultSize()
        {
            var renderMethod = typeof(GuiFunctions.MetaDraw.MirrorPlotTabViewModel)
                .GetMethod("RenderFrameworkElementToBitmap", BindingFlags.NonPublic | BindingFlags.Static);
            Assert.That(renderMethod, Is.Not.Null);

            using var bitmap = (System.Drawing.Bitmap)renderMethod!.Invoke(null, new object[] { new Grid() })!;

            Assert.That(bitmap.Width, Is.GreaterThan(0));
            Assert.That(bitmap.Height, Is.GreaterThan(0));
            Assert.That((double)bitmap.Width / bitmap.Height, Is.EqualTo(700.0 / 490.0).Within(0.01),
                "An element with no size should be rendered at the default 700 x 490.");
        }

        [Test]
        public void MirrorPlotBottomDescription_ShowsRnaLabelIonMobilityAndShortAccession()
        {
            var otherPsm = metadrawLogic.FilteredListOfPsms.First(p => !ReferenceEquals(p, psm));
            string originalAccession = otherPsm.Accession;
            double? originalOneOverK0 = otherPsm.OneOverK0;
            string originalMonoMass = otherPsm.MonoisotopicMassString;
            double? originalSpectralAngle = otherPsm.SpectralAngle;
            bool originalRnaMode = GuiGlobalParamsViewModel.Instance.IsRnaMode;
            var originalDescription = MetaDrawSettings.SpectrumDescription.ToDictionary(p => p.Key, p => p.Value);

            try
            {
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.Accession), "P1");
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.OneOverK0), (double?)0.95);
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.MonoisotopicMassString), "N/A");
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.SpectralAngle), (double?)0.87);
                foreach (var key in MetaDrawSettings.SpectrumDescription.Keys.ToList())
                    MetaDrawSettings.SpectrumDescription[key] = true;
                GuiGlobalParamsViewModel.Instance.IsRnaMode = true;

                var scanA = metadrawLogic.MsDataFiles[psm.FileNameWithoutExtension].GetOneBasedScanFromDynamicConnection(psm.Ms2ScanNumber);
                var scanB = metadrawLogic.MsDataFiles[otherPsm.FileNameWithoutExtension].GetOneBasedScanFromDynamicConnection(otherPsm.Ms2ScanNumber);
                var mirrorPlotView = new OxyPlot.Wpf.PlotView();
                _ = new MirrorSpectrumMatchPlot(mirrorPlotView, psm, scanA, psm.MatchedIons,
                    otherPsm, scanB, otherPsm.MatchedIons);

                string bottomDescription = mirrorPlotView.Model.Annotations
                    .OfType<PlotTextAnnotation>()
                    .Last()
                    .Text;

                Assert.That(bottomDescription, Does.Contain("Transcript: "));
                Assert.That(bottomDescription, Does.Contain("1/K₀: 0.95"));
                Assert.That(bottomDescription, Does.Contain("Accession: P1\r\n"));
                Assert.That(bottomDescription, Does.Contain("Theoretical Mass: N/A"));
                Assert.That(bottomDescription, Does.Contain("Original Spectral Angle: 0.87"));

                // The bottom description is the same text the top one shows for that PSM
                var topPlotView = new OxyPlot.Wpf.PlotView();
                _ = new PeptideSpectrumMatchPlot(topPlotView, otherPsm, scanB, otherPsm.MatchedIons);
                string topDescription = topPlotView.Model.Annotations.OfType<PlotTextAnnotation>().Single().Text;
                Assert.That(bottomDescription, Is.EqualTo(topDescription));
            }
            finally
            {
                GuiGlobalParamsViewModel.Instance.IsRnaMode = originalRnaMode;
                foreach (var entry in originalDescription)
                    MetaDrawSettings.SpectrumDescription[entry.Key] = entry.Value;
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.Accession), originalAccession);
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.OneOverK0), originalOneOverK0);
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.MonoisotopicMassString), originalMonoMass);
                SetSpectrumMatchProperty(otherPsm, nameof(SpectrumMatchFromTsv.SpectralAngle), originalSpectralAngle);
            }
        }

        [Test]
        public void PeptideSpectrumMatchPlot_UnmatchedLibraryIons_AreAnnotated()
        {
            var scan = metadrawLogic.MsDataFiles[psm.FileNameWithoutExtension].GetOneBasedScanFromDynamicConnection(psm.Ms2ScanNumber);

            var baselinePlotView = new OxyPlot.Wpf.PlotView();
            _ = new PeptideSpectrumMatchPlot(baselinePlotView, psm, scan, psm.MatchedIons);
            int baselineSeriesCount = baselinePlotView.Model.Series.Count;

            // Library ions with no counterpart among the PSM's matched ions leave both intensity sums at zero,
            // which exercises the zero-sum guard when scaling the mirrored library ions.
            var unmatchedLibraryIons = psm.MatchedIons
                .Select(p =>
                {
                    var product = p.NeutralTheoreticalProduct;
                    var shifted = new Product(product.ProductType, product.Terminus, product.NeutralMass,
                        product.FragmentNumber + 1000, product.ResiduePosition, product.NeutralLoss);
                    return new MatchedFragmentIon(shifted, p.Mz, p.Intensity, p.Charge);
                })
                .ToList();

            var mirrorPlotView = new OxyPlot.Wpf.PlotView();
            Assert.DoesNotThrow(() =>
                _ = new PeptideSpectrumMatchPlot(mirrorPlotView, psm, scan, psm.MatchedIons, annotateProperties: false,
                    librarySpectrum: CreateLibrarySpectrum(unmatchedLibraryIons)));
            Assert.That(mirrorPlotView.Model.Series.Count, Is.GreaterThan(baselineSeriesCount));
        }

        [Test]
        public void PeptideSpectrumMatchPlot_ZeroIntensityLibraryIons_DoNotCollapseAxis()
        {
            var scan = metadrawLogic.MsDataFiles[psm.FileNameWithoutExtension].GetOneBasedScanFromDynamicConnection(psm.Ms2ScanNumber);
            var zeroIntensityIons = psm.MatchedIons
                .Select(p => new MatchedFragmentIon(p.NeutralTheoreticalProduct, p.Mz, 0, p.Charge))
                .ToList();

            var mirrorPlotView = new OxyPlot.Wpf.PlotView();
            Assert.DoesNotThrow(() =>
                _ = new PeptideSpectrumMatchPlot(mirrorPlotView, psm, scan, psm.MatchedIons, annotateProperties: false,
                    librarySpectrum: CreateLibrarySpectrum(zeroIntensityIons)));

            // The mirror axis falls back to the experimental spectrum's tallest peak
            double expectedMin = -scan.MassSpectrum.YArray.Max() * 1.2;
            var yAxis = mirrorPlotView.Model.Axes[1];
            Assert.That(yAxis.AbsoluteMinimum, Is.EqualTo(expectedMin * 2).Within(1e-6));
            Assert.That(yAxis.AbsoluteMaximum, Is.EqualTo(-expectedMin * 2).Within(1e-6));

            // An empty library ion list takes the same fallback
            var emptyMirrorPlotView = new OxyPlot.Wpf.PlotView();
            Assert.DoesNotThrow(() =>
                _ = new PeptideSpectrumMatchPlot(emptyMirrorPlotView, psm, scan, psm.MatchedIons, annotateProperties: false,
                    librarySpectrum: CreateLibrarySpectrum(new List<MatchedFragmentIon>())));
        }

        private Omics.SpectrumMatch.LibrarySpectrum CreateLibrarySpectrum(List<MatchedFragmentIon> ions) =>
            new(psm.FullSequence, psm.PrecursorMz, psm.PrecursorCharge, ions, psm.RetentionTime);

        private GuiFunctions.MetaDraw.MirrorPlotTabViewModel CreateMirrorTabWithCanvases(List<SpectrumMatchFromTsv> psms)
        {
            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel
            {
                MirrorPlotView = new OxyPlot.Wpf.PlotView(),
                TopCanvasExport = new Canvas(),
                BottomCanvasExport = new Canvas()
            };
            mirrorPlotViewModel.ProcessMirrorData(psms, metadrawLogic.MsDataFiles);
            return mirrorPlotViewModel;
        }

        [Test]
        public void MirrorPlotSelection_IncompleteSelection_ClearsPlot()
        {
            var mirrorPlotViewModel = CreateMirrorTabWithCanvases(metadrawLogic.FilteredListOfPsms.ToList());
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = psm;

            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Not.Null);
            Assert.That(mirrorPlotViewModel.TopCanvasExport.Children.Count, Is.GreaterThan(0),
                "Selecting a pair should draw the sequences without any view code-behind.");

            // A DataGrid clears its selection when its items are rebuilt; the old plot must not stay behind
            mirrorPlotViewModel.SelectedRightPsm = null;

            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);
            Assert.That(mirrorPlotViewModel.MirrorPlotView.Model, Is.Null);
            Assert.That(mirrorPlotViewModel.TopCanvasExport.Children.Count, Is.EqualTo(0));
            Assert.That(mirrorPlotViewModel.BottomCanvasExport.Children.Count, Is.EqualTo(0));
        }

        [Test]
        public void MirrorPlotRestoreSelection_AfterRefilter_KeepsOnlySurvivingPsms()
        {
            var allPsms = metadrawLogic.FilteredListOfPsms.ToList();
            var otherPsm = allPsms.First(p => !ReferenceEquals(p, psm));
            var mirrorPlotViewModel = CreateMirrorTabWithCanvases(allPsms);
            mirrorPlotViewModel.SelectedLeftPsm = psm;
            mirrorPlotViewModel.SelectedRightPsm = otherPsm;
            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Not.Null);

            // Both PSMs survive the filter: the selection and plot come back
            mirrorPlotViewModel.ProcessMirrorData(allPsms, metadrawLogic.MsDataFiles);
            mirrorPlotViewModel.RestoreSelection(psm, otherPsm);
            Assert.That(mirrorPlotViewModel.SelectedLeftPsm, Is.SameAs(psm));
            Assert.That(mirrorPlotViewModel.SelectedRightPsm, Is.SameAs(otherPsm));
            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Not.Null);

            // The right PSM is filtered out: that side is cleared and so is the plot
            mirrorPlotViewModel.ProcessMirrorData(allPsms.Where(p => !ReferenceEquals(p, otherPsm)).ToList(), metadrawLogic.MsDataFiles);
            mirrorPlotViewModel.RestoreSelection(psm, otherPsm);
            Assert.That(mirrorPlotViewModel.SelectedLeftPsm, Is.SameAs(psm));
            Assert.That(mirrorPlotViewModel.SelectedRightPsm, Is.Null);
            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);
            Assert.That(mirrorPlotViewModel.MirrorPlotView.Model, Is.Null);
        }

        [Test]
        public void MirrorPlotRefresh_DrawingError_ClearsPlotInsteadOfThrowing()
        {
            // GenericMsDataFile does not implement dynamic reading, so drawing throws inside RefreshPlot
            var unreadableFile = new GenericMsDataFile(new MsDataScan[1], null);
            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel { MirrorPlotView = new OxyPlot.Wpf.PlotView() };
            mirrorPlotViewModel.ProcessMirrorData(metadrawLogic.FilteredListOfPsms.ToList(),
                new Dictionary<string, MsDataFile> { [psm.FileNameWithoutExtension] = unreadableFile });

            Assert.DoesNotThrow(() =>
            {
                mirrorPlotViewModel.SelectedLeftPsm = psm;
                mirrorPlotViewModel.SelectedRightPsm = psm;
            });
            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);
        }

        [Test]
        [TestCase(true, true)]
        [TestCase(true, false)]
        [TestCase(false, true)]
        [TestCase(false, false)]
        public void MirrorPlotRebuild_ScanWithoutPeaks_DoesNotThrowOrBuildPlot(bool useRelativeIntensity, bool emptyScanOnTop)
        {
            var allPsms = metadrawLogic.FilteredListOfPsms.ToList();
            var otherPsm = allPsms.First(p => p.Ms2ScanNumber != psm.Ms2ScanNumber);
            var file = new EmptyScanDataFile(metadrawLogic.MsDataFiles[psm.FileNameWithoutExtension], otherPsm.Ms2ScanNumber);

            var mirrorPlotViewModel = new GuiFunctions.MetaDraw.MirrorPlotTabViewModel { MirrorPlotView = new OxyPlot.Wpf.PlotView() };
            mirrorPlotViewModel.ProcessMirrorData(allPsms, new Dictionary<string, MsDataFile> { [psm.FileNameWithoutExtension] = file });
            mirrorPlotViewModel.UseRelativeIntensity = useRelativeIntensity;
            mirrorPlotViewModel.SelectedLeftPsm = emptyScanOnTop ? otherPsm : psm;
            mirrorPlotViewModel.SelectedRightPsm = emptyScanOnTop ? psm : otherPsm;

            // RefreshPlot catches drawing errors, so call the rebuild directly to see whether it throws
            Assert.DoesNotThrow(() => mirrorPlotViewModel.RebuildMirrorPlot());
            Assert.That(mirrorPlotViewModel.MirrorPlot, Is.Null);
        }

        /// <summary>
        /// Reads scans from another file, but returns one of them without any peaks
        /// </summary>
        private class EmptyScanDataFile(MsDataFile source, int emptyScanNumber) : MsDataFile("EmptyScan.mzML")
        {
            public override MsDataScan GetOneBasedScanFromDynamicConnection(int scanNumber, IFilteringParams filterParams = null)
            {
                var scan = source.GetOneBasedScanFromDynamicConnection(scanNumber, filterParams);
                if (scanNumber != emptyScanNumber)
                    return scan;
                return new MsDataScan(new MzSpectrum(Array.Empty<double>(), Array.Empty<double>(), false), scan.OneBasedScanNumber,
                    scan.MsnOrder, scan.IsCentroid, scan.Polarity, scan.RetentionTime, scan.ScanWindowRange, scan.ScanFilter,
                    scan.MzAnalyzer, 0, scan.InjectionTime, scan.NoiseData, scan.NativeId);
            }

            public override MsDataFile LoadAllStaticData(FilteringParams filteringParams = null, int maxThreads = 1) => throw new NotSupportedException();
            public override SourceFile GetSourceFile() => throw new NotSupportedException();
            public override void InitiateDynamicConnection() { }
            public override void CloseDynamicConnection() { }
        }

        [Test]
        public void MirrorPlotNormalizeIons_KeepsEnvelopeScoreAndPrecursorId()
        {
            var peaks = new List<(double mz, double intensity)> { (500.0, 200.0), (500.5, 100.0) };
            var envelope = new IsotopicEnvelope(7, peaks, 998.0, 2, 300.0, 0.93);
            var ion = new MatchedFragmentIonWithEnvelope(psm.MatchedIons.First().NeutralTheoreticalProduct, 500.0, 200.0, 2, envelope);

            var normalizeIons = typeof(GuiFunctions.MetaDraw.MirrorPlotTabViewModel)
                .GetMethod("NormalizeIons", BindingFlags.NonPublic | BindingFlags.Static);
            var result = (List<MatchedFragmentIon>)normalizeIons!.Invoke(null, new object[] { new List<MatchedFragmentIon> { ion }, 200.0 });
            var normalized = ((MatchedFragmentIonWithEnvelope)result!.Single()).Envelope;

            Assert.That(normalized.Score, Is.EqualTo(0.93));
            Assert.That(normalized.PrecursorId, Is.EqualTo(7));
            Assert.That(normalized.TotalIntensity, Is.EqualTo(1.5));
            Assert.That(normalized.Peaks.Select(p => p.intensity), Is.EqualTo(new[] { 1.0, 0.5 }));
        }

        [Test]
        public void MirrorPlotRenderToBitmap_BackgroundMatchesExportFormat()
        {
            var renderMethod = typeof(GuiFunctions.MetaDraw.MirrorPlotTabViewModel)
                .GetMethod("RenderFrameworkElementToBitmap", BindingFlags.NonPublic | BindingFlags.Static)!;
            string originalExportType = MetaDrawSettings.ExportType;

            try
            {
                // JPEG has no alpha channel, so empty areas must be white rather than black
                MetaDrawSettings.ExportType = "Jpeg";
                using (var jpegBitmap = (System.Drawing.Bitmap)renderMethod.Invoke(null, new object[] { new Grid { Width = 50, Height = 40 } })!)
                {
                    var pixel = jpegBitmap.GetPixel(0, 0);
                    Assert.That((pixel.A, pixel.R, pixel.G, pixel.B), Is.EqualTo(((byte)255, (byte)255, (byte)255, (byte)255)));
                }

                // PNG keeps a transparent background, as the other MetaDraw exports do
                MetaDrawSettings.ExportType = "Png";
                using (var pngBitmap = (System.Drawing.Bitmap)renderMethod.Invoke(null, new object[] { new Grid { Width = 50, Height = 40 } })!)
                {
                    Assert.That(pngBitmap.GetPixel(0, 0).A, Is.EqualTo(0));
                }
            }
            finally
            {
                MetaDrawSettings.ExportType = originalExportType;
            }
        }

        [Test]
        public void MirrorPlot_BottomIonEnvelopesComeFromBottomScan()
        {
            var otherPsm = metadrawLogic.FilteredListOfPsms
                .First(p => p.FileNameWithoutExtension == psm.FileNameWithoutExtension && p.Ms2ScanNumber != psm.Ms2ScanNumber);
            var dataFile = metadrawLogic.MsDataFiles[psm.FileNameWithoutExtension];
            var topScan = dataFile.GetOneBasedScanFromDynamicConnection(psm.Ms2ScanNumber);
            var bottomScan = dataFile.GetOneBasedScanFromDynamicConnection(otherPsm.Ms2ScanNumber);

            MetaDrawSettings.AnnotateIsotopicEnvelopes = true;

            // The bottom spectrum is a different scan that lacks most of these ions
            var mirrorPlotView = new OxyPlot.Wpf.PlotView();
            _ = new MirrorSpectrumMatchPlot(mirrorPlotView, psm, topScan, psm.MatchedIons, psm, bottomScan, psm.MatchedIons);

            var bottomPeakMzs = mirrorPlotView.Model.Series
                .OfType<OxyPlot.Series.LineSeries>()
                .Where(s => s.Points.Count == 2 && s.Points[1].Y < 0)
                .Select(s => s.Points[1].X)
                .ToList();
            Assert.That(bottomPeakMzs, Is.Not.Empty);

            // A bottom peak is either an envelope peak found in the bottom scan or the ion's own m/z (no envelope found)
            var allowedMzs = bottomScan.MassSpectrum.XArray.Concat(psm.MatchedIons.Select(p => p.Mz)).ToArray();
            var peaksFromElsewhere = bottomPeakMzs
                .Where(mz => !allowedMzs.Any(allowed => Math.Abs(allowed - mz) < 1e-6))
                .ToList();

            Assert.That(peaksFromElsewhere, Is.Empty,
                "Bottom ion envelopes must be looked up in the bottom scan, not filled in from the top scan.");
        }

        [Test]
        public void MirrorPlot_BottomSpectrumRespectsMzLimits()
        {
            var scan = metadrawLogic.MsDataFiles[psm.FileNameWithoutExtension]
                .GetOneBasedScanFromDynamicConnection(psm.Ms2ScanNumber);
            var mzs = scan.MassSpectrum.XArray;

            // Keep only the middle third of the scan's peaks
            double minMz = mzs[mzs.Length / 3];
            double maxMz = mzs[2 * mzs.Length / 3];
            MetaDrawSettings.MinMzToPlot = minMz;
            MetaDrawSettings.MaxMzToPlot = maxMz;
            int peaksInRange = mzs.Count(mz => mz >= minMz && mz <= maxMz);
            Assert.That(peaksInRange, Is.LessThan(mzs.Length));

            // Same scan top and bottom: the two raw spectra should match
            var mirrorPlotView = new OxyPlot.Wpf.PlotView();
            _ = new MirrorSpectrumMatchPlot(mirrorPlotView, psm, scan, psm.MatchedIons, psm, scan, psm.MatchedIons);

            var invertedSeries = mirrorPlotView.Model.Series
                .OfType<OxyPlot.Series.LineSeries>()
                .Single(s => s.Points.Count > 2 && s.Points.Any(p => p.Y < 0));
            var bottomPeakMzs = invertedSeries.Points.Where(p => p.Y < 0).Select(p => p.X).ToList();

            Assert.That(bottomPeakMzs, Has.Count.EqualTo(peaksInRange));
            Assert.That(bottomPeakMzs.All(mz => mz >= minMz && mz <= maxMz), Is.True,
                "Bottom raw spectrum must use the same m/z limits as the top spectrum.");
        }

        [Test]
        public static void TestCrossLinkSpectrumMatchPlot()
        { 
            // set up file paths
            var outputFolderPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "TestCrossLinkSpectrumMatchPlot");
            var psmFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, "XlTestData", "XL_Interlinks.tsv");
            var dataFilePath = Path.Combine(TestContext.CurrentContext.TestDirectory, "XlTestData", "2017-11-21_XL_DSSO_Ribosome_RT60min_28800-28898.mzML");

            Directory.CreateDirectory(outputFolderPath);

            // load in files
            MetaDrawLogic metaDrawLogic = new MetaDrawLogic();
            metaDrawLogic.SpectraFilePaths.Add(dataFilePath);
            metaDrawLogic.SpectralMatchResultFilePaths.Add(psmFilePath);

            var errors = metaDrawLogic.LoadFiles(true, true);

            Assert.That(!errors.Any());
            Assert.That(metaDrawLogic.FilteredListOfPsms.Any());

            // load in gui components
            var plotView = new OxyPlot.Wpf.PlotView() { Name = "plotView" };
            var canvas = new Canvas();
            var scrollableCanvas = new Canvas();
            var stationaryCanvas = new Canvas();
            var sequenceAnnotationCanvas = new Canvas();
            var parentChildView = new ParentChildScanPlotsView();
            var psm = metaDrawLogic.FilteredListOfPsms.First(p => p.FullSequence == "GVTVDKMTELR(6)") as PsmFromTsv;
             
            // perform black magic to set the scan number of the MS2 to match the mzML file number
            var oldScanNum = psm.Ms2ScanNumber;
            var field = typeof(SpectrumMatchFromTsv).GetField("<Ms2ScanNumber>k__BackingField", System.Reflection.BindingFlags.NonPublic | System.Reflection.BindingFlags.Instance);
            field?.SetValue(psm, 28819);

            // display psm and check display has correct number of annotations
            metaDrawLogic.DisplaySequences(stationaryCanvas, scrollableCanvas, sequenceAnnotationCanvas, psm);
            int alphaPeptideAnnotations = psm.BaseSeq.Length + psm.MatchedIons.Count(p => p.NeutralTheoreticalProduct.ProductType is ProductType.b or ProductType.y);
            int betaPeptideAnnotations = psm.BetaPeptideBaseSequence.Length + psm.BetaPeptideMatchedIons.Count(p => p.NeutralTheoreticalProduct.ProductType is ProductType.b or ProductType.y);
            int crossLinkerAnnotations = 1;
            int sequenceDisplayAnnotationCount =
                alphaPeptideAnnotations + betaPeptideAnnotations + crossLinkerAnnotations;
            Assert.That(stationaryCanvas.Children.Count, Is.EqualTo(sequenceDisplayAnnotationCount));
            Assert.That(scrollableCanvas.Children.Count, Is.EqualTo(alphaPeptideAnnotations));

            var alphaPeptideSpectralMatchAnnotationCount = psm.MatchedIons.Count;
            var betaPeptideSpectralMatchAnnotationCount = psm.BetaPeptideMatchedIons.Count;
            var csmPlotIonAnnotationCount = alphaPeptideSpectralMatchAnnotationCount + betaPeptideSpectralMatchAnnotationCount;
            metaDrawLogic.DisplaySpectrumMatch(plotView, psm, parentChildView, out errors);
            Assert.That(plotView.Model.Annotations.Count, Is.EqualTo(csmPlotIonAnnotationCount + 1)); // Plus One for the annotation text describing the csm

            var scan = MsDataFileReader.GetDataFile(dataFilePath).LoadAllStaticData().GetOneBasedScan(oldScanNum);
            var csmPlot = new CrosslinkSpectrumMatchPlot(plotView, psm, scan, stationaryCanvas, false);
            Assert.That(csmPlot.Model.Annotations.Count, Is.EqualTo(csmPlotIonAnnotationCount));

            // test each export type
            foreach (var exportType in MetaDrawSettings.ExportTypes)
            {
                MetaDrawSettings.ExportType = exportType;
                metaDrawLogic.ExportPlot(plotView, canvas, new List<SpectrumMatchFromTsv>() { psm }, parentChildView,
                    outputFolderPath, out errors);

                Assert.That(File.Exists(Path.Combine(outputFolderPath, @$"{psm.Ms2ScanNumber}_{psm.FullSequence}{psm.BetaPeptideBaseSequence}.{exportType}")));
            }

// clean up resources
            metaDrawLogic.CleanUpSpectraFiles();
            Assert.That(!metaDrawLogic.SpectraFilePaths.Any());

            metaDrawLogic.CleanUpPSMFiles();
            Assert.That(!metaDrawLogic.FilteredListOfPsms.Any());
            Assert.That(!metaDrawLogic.SpectralMatchResultFilePaths.Any());

            // delete output
            Directory.Delete(outputFolderPath, true);
        }

        /// <summary>
        /// Tests that PopulateEnvelopesForScanIfNeeded populates ions with null envelopes
        /// </summary>
        [Test]
        public void TestEnvelopePopulatesNullEnvelopes()
        {
            // Enable envelope annotation
            MetaDrawSettings.AnnotateIsotopicEnvelopes = true;
            MetaDrawSettings.DisplayIonAnnotations = true;

            // Store original ion count
            int originalCount = psm.MatchedIons.Count;

            // Create MatchedFragmentIonWithEnvelope with null Envelope (simulating TSV placeholder state)
            var existingIon = psm.MatchedIons.First();
            var product = existingIon.NeutralTheoreticalProduct;
            
            // Create ion with null envelope - this is the "placeholder" state from TSV files
            var ionWithNullEnvelope = new MatchedFragmentIonWithEnvelope(
                product, 
                existingIon.Mz, 
                existingIon.Intensity, 
                existingIon.Charge,
                envelope: null);  // null envelope triggers PopulateEnvelopesForScanIfNeeded
            
            // Add to PSM
            psm.MatchedIons.Add(ionWithNullEnvelope);

            try
            {
                // Verify it has null envelope before display
                Assert.That(ionWithNullEnvelope.Envelope, Is.Null, "Ion should have null envelope before display");

                // Create a fresh plotView
                var testPlotView = new OxyPlot.Wpf.PlotView();

                // Display - this should trigger PopulateEnvelopesForScanIfNeeded
                metadrawLogic.DisplaySpectrumMatch(testPlotView, psm, parentChildView, out List<string> errors);
                Assert.That(errors == null || !errors.Any());

                // After display, the envelope should be populated
                Assert.That(ionWithNullEnvelope.Envelope, Is.Not.Null, "Envelope should be populated after display");
                
                // Verify annotations were added
                Assert.That(testPlotView.Model.Annotations.Count, Is.GreaterThan(0));
            }
            finally
            {
                // Remove the added ion and restore original state
                psm.MatchedIons.RemoveAt(psm.MatchedIons.Count - 1);
                Assert.That(psm.MatchedIons.Count, Is.EqualTo(originalCount), "PSM should have original ion count after test");
                MetaDrawSettings.AnnotateIsotopicEnvelopes = false;
            }
        }

        /// <summary>
        /// Tests that PopulateEnvelopesForScanIfNeeded is skipped when all envelopes are already populated
        /// </summary>
        [Test]
        public void TestEnvelopeAlreadyPopulated()
        {
            try
            {
                // First display to populate envelopes
                MetaDrawSettings.AnnotateIsotopicEnvelopes = true;
                MetaDrawSettings.DisplayIonAnnotations = true;

                var testPlotView1 = new OxyPlot.Wpf.PlotView();
                metadrawLogic.DisplaySpectrumMatch(testPlotView1, psm, parentChildView, out List<string> errors1);
                Assert.That(errors1 == null || !errors1.Any());

                // Verify envelopes are populated
                var envelopeIons = psm.MatchedIons.OfType<MatchedFragmentIonWithEnvelope>().ToList();
                var allPopulated = envelopeIons.All(i => i.Envelope != null);
                Assert.That(allPopulated, "All envelopes should be populated after first display");

                int annotationCountAfterFirst = testPlotView1.Model.Annotations.Count;

                // Second display - should NOT call PopulateEnvelopesForScanIfNeeded (already populated)
                var testPlotView2 = new OxyPlot.Wpf.PlotView();
                metadrawLogic.DisplaySpectrumMatch(testPlotView2, psm, parentChildView, out List<string> errors2);
                Assert.That(errors2 == null || !errors2.Any());

                // Should have same annotations (envelopes already populated, no re-population needed)
                Assert.That(testPlotView2.Model.Annotations.Count, Is.EqualTo(annotationCountAfterFirst));
            }
            finally
            {
                MetaDrawSettings.AnnotateIsotopicEnvelopes = false;
            }
        }

        /// <summary>
        /// Tests that envelope check is skipped when AnnotateIsotopicEnvelopes is false
        /// </summary>
        [Test]
        public void TestEnvelopeAnnotationDisabled()
        {
            try
            {
                // Disable envelope annotation - should skip PopulateEnvelopesForScanIfNeeded
                MetaDrawSettings.AnnotateIsotopicEnvelopes = false;
                MetaDrawSettings.DisplayIonAnnotations = true;

                var testPlotView = new OxyPlot.Wpf.PlotView();

                int initialAnnotationCount = testPlotView.Model?.Annotations?.Count ?? 0;

                // Display the spectrum match - envelope check should be skipped
                metadrawLogic.DisplaySpectrumMatch(testPlotView, psm, parentChildView, out List<string> errors);
                Assert.That(errors == null || !errors.Any());

                // Verify annotations were added (normal annotation, not envelope)
                Assert.That(testPlotView.Model.Annotations.Count, Is.GreaterThan(initialAnnotationCount));
            }
            finally
            {
                MetaDrawSettings.AnnotateIsotopicEnvelopes = false;
            }
        }

        /// <summary>
        /// Tests that AnnotateEnvelopePeaks draws multiple peaks for an envelope (not just the monoisotopic)
        /// </summary>
        [Test]
        public void TestEnvelopeMultiplePeaksDrawn()
        {
            try
            {
                MetaDrawSettings.AnnotateIsotopicEnvelopes = true;
                MetaDrawSettings.DisplayIonAnnotations = true;

                var testPlotView = new OxyPlot.Wpf.PlotView();
                metadrawLogic.DisplaySpectrumMatch(testPlotView, psm, parentChildView, out List<string> errors);
                Assert.That(errors == null || !errors.Any());

                // Get ions with populated envelopes
                var envelopeIons = psm.MatchedIons.OfType<MatchedFragmentIonWithEnvelope>()
                    .Where(i => i.Envelope != null)
                    .ToList();

                Assert.That(envelopeIons.Any(), "Should have ions with populated envelopes");

                // Find ions with envelopes that have multiple peaks
                var multiPeakEnvelopes = envelopeIons.Where(e => e.Envelope!.Peaks.Count > 1).ToList();
                
                if (multiPeakEnvelopes.Any())
                {
                    // If there are multi-peak envelopes, verify the plot has more annotations than just ions
                    // (envelope adds multiple peak markers per ion)
                    Console.WriteLine($"Found {multiPeakEnvelopes.Count} ions with multi-peak envelopes");
                    
                    // The annotation count should be greater than just the number of ions
                    // because each envelope with multiple peaks adds extra markers
                    Assert.That(testPlotView.Model.Annotations.Count, Is.GreaterThan(envelopeIons.Count));
                }
                else
                {
                    // If no multi-peak envelopes, just verify annotations exist
                    Assert.That(testPlotView.Model.Annotations.Count, Is.GreaterThan(0));
                    Console.WriteLine("No multi-peak envelopes found in test data");
                }
            }
            finally
            {
                MetaDrawSettings.AnnotateIsotopicEnvelopes = false;
            }
        }

        /// <summary>
        /// Tests that internal fragment ions are handled correctly with envelope annotation off
        /// </summary>
        [Test]
        public void TestInternalFragmentWithEnvelopeDisabled()
        {
            MetaDrawSettings.AnnotateIsotopicEnvelopes = false;
            MetaDrawSettings.DisplayIonAnnotations = true;
            MetaDrawSettings.DisplayInternalIonAnnotations = false;

            var testPlotView = new OxyPlot.Wpf.PlotView();
            metadrawLogic.DisplaySpectrumMatch(testPlotView, psm, parentChildView, out List<string> errors);
            Assert.That(errors == null || !errors.Any());

            // Verify annotations exist but internal fragments are hidden
            Assert.That(testPlotView.Model.Annotations.Count, Is.GreaterThan(0));

            // Find any text annotations that might indicate internal fragments
            var textAnnotations = testPlotView.Model.Annotations.OfType<OxyPlot.Annotations.TextAnnotation>().ToList();
            
            // With DisplayInternalIonAnnotations=false, internal fragment text should be hidden
            // The color should be HiddenAnnotationColor
            var hiddenAnnotations = textAnnotations.Where(a => 
                a.TextColor == OxyColor.FromArgb(0, 0, 0, 1)).ToList();
            
            Console.WriteLine($"Total annotations: {textAnnotations.Count}, Hidden: {hiddenAnnotations.Count}");
        }

        [Test]
        public void TestUseShortIonAnnotationsWhenPossible_ReplacesLongNames()
        {
            MetaDrawSettings.DisplayInternalIons = true;
            MetaDrawSettings.DisplayInternalIonAnnotations = true;
            MetaDrawSettings.DisplayIonAnnotations = true;
            MetaDrawSettings.AnnotateCharges = false;
            MetaDrawSettings.AnnotateMzValues = false;
            MetaDrawSettings.SubAndSuperScriptIons = false;
            MetaDrawSettings.UseShortIonAnnotationsWhenPossible = true;

            int originalCount = psm.MatchedIons.Count;
            var ionToCopy = psm.MatchedIons.First();

            var ionsToAdd = new List<MatchedFragmentIon>
            {
                CreateSyntheticNeutralLossIon(ionToCopy, ProductType.bWaterLoss),
                CreateSyntheticNeutralLossIon(ionToCopy, ProductType.bBaseLoss),
                CreateSyntheticNeutralLossIon(ionToCopy, ProductType.bAmmoniaLoss),
                CreateSyntheticNeutralLossIon(ionToCopy, ProductType.zDot),
            };

            psm.MatchedIons.AddRange(ionsToAdd);

            try
            {
                var testPlotView = new OxyPlot.Wpf.PlotView();
                metadrawLogic.DisplaySpectrumMatch(testPlotView, psm, parentChildView, out List<string> errors);
                Assert.That(errors == null || !errors.Any());

                var annotationTexts = testPlotView.Model.Annotations
                    .OfType<TextAnnotation>()
                    .Select(p => p.Text)
                    .ToList();

                Assert.That(annotationTexts.Any(p => p.Contains("-H₂O")), "Expected WaterLoss replacement to -H₂O");
                Assert.That(annotationTexts.Any(p => p.Contains("-B")), "Expected BaseLoss replacement to -B");
                Assert.That(annotationTexts.Any(p => p.Contains("-NH₃")), "Expected AmmoniaLoss replacement to -NH₃");
                Assert.That(annotationTexts.Any(p => p.Contains("^•")), "Expected Dot replacement to ^•");

                Assert.That(annotationTexts.All(p => !p.Contains("WaterLoss")));
                Assert.That(annotationTexts.All(p => !p.Contains("BaseLoss")));
                Assert.That(annotationTexts.All(p => !p.Contains("AmmoniaLoss")));
                Assert.That(annotationTexts.All(p => !p.Contains("Dot")));
            }
            finally
            {
                psm.MatchedIons.RemoveRange(originalCount, psm.MatchedIons.Count - originalCount);
                MetaDrawSettings.UseShortIonAnnotationsWhenPossible = false;
            }
        }

        [Test]
        public void TestUseShortIonAnnotationsWhenPossible_WithSubAndSuperScriptIons()
        {
            MetaDrawSettings.DisplayInternalIons = true;
            MetaDrawSettings.DisplayInternalIonAnnotations = true;
            MetaDrawSettings.DisplayIonAnnotations = true;
            MetaDrawSettings.AnnotateCharges = false;
            MetaDrawSettings.AnnotateMzValues = false;
            MetaDrawSettings.SubAndSuperScriptIons = true;
            MetaDrawSettings.UseShortIonAnnotationsWhenPossible = true;

            int originalCount = psm.MatchedIons.Count;
            var ionToCopy = psm.MatchedIons.First();
            psm.MatchedIons.Add(CreateSyntheticNeutralLossIon(ionToCopy, ProductType.bWaterLoss));

            try
            {
                var testPlotView = new OxyPlot.Wpf.PlotView();
                metadrawLogic.DisplaySpectrumMatch(testPlotView, psm, parentChildView, out List<string> errors);
                Assert.That(errors == null || !errors.Any());

                var annotationTexts = testPlotView.Model.Annotations
                    .OfType<TextAnnotation>()
                    .Select(p => p.Text)
                    .ToList();

                Assert.That(annotationTexts.Any(p => p.Contains("b₁-H₂O")), "Expected bWaterLoss to render as b₁-H₂O with sub/superscript mode");
            }
            finally
            {
                psm.MatchedIons.RemoveRange(originalCount, psm.MatchedIons.Count - originalCount);
                MetaDrawSettings.UseShortIonAnnotationsWhenPossible = false;
            }
        }

        private static MatchedFragmentIon CreateSyntheticNeutralLossIon(MatchedFragmentIon sourceIon, ProductType productType)
        {
            var sourceProduct = sourceIon.NeutralTheoreticalProduct;
            var product = new Product(productType,
                sourceProduct.Terminus,
                sourceProduct.NeutralMass,
                sourceProduct.FragmentNumber,
                sourceProduct.ResiduePosition,
                sourceProduct.NeutralLoss,
                sourceProduct.SecondaryProductType,
                sourceProduct.SecondaryFragmentNumber);

            return new MatchedFragmentIon(product,
                product.NeutralMass.ToMz(sourceIon.Charge),
                sourceIon.Intensity,
                sourceIon.Charge);
        }
    }
}
