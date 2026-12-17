using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Linq;
using EngineLayer.DiaLibrarySearch;
using FlashLFQ;
using MassSpectrometry;
using NUnit.Framework;
using Readers;
using TaskLayer;

namespace Test
{
    /// <summary>
    /// QuantificationMethods.md: every choice the text reports, said the way the search made it, and why a search asked to
    /// quantify did not. The search wiring is tested beside the label-free and isobaric searches that write the file.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public static class QuantificationMethodsTests
    {
        private static readonly SpectraFileInfo A1 = new("C:/data/a1.mzML", "a", 0, 0, 0);
        private static readonly SpectraFileInfo A2 = new("C:/data/a2.mzML", "a", 1, 0, 0);
        private static readonly SpectraFileInfo B1 = new("C:/data/b1.mzML", "b", 0, 0, 0);
        private static readonly SpectraFileInfo B1Fraction2 = new("C:/data/b1f2.mzML", "b", 0, 0, 1);

        private static Identification Id(SpectraFileInfo file, string sequence) =>
            new(file, sequence, sequence, 1000, 10, 2, new List<FlashLFQ.ProteinGroup>());

        /// <summary>
        /// Two peptides in a1, a2 and b1. In a2, PEPTIDEK's value came from match-between-runs. b1 has a candidate transfer
        /// (a row of the peaks table) and no value from one, so it lost every transfer.
        /// </summary>
        private static FlashLfqResults Results()
        {
            var files = new List<SpectraFileInfo> { A1, A2, B1 };
            var results = new FlashLfqResults(files, new List<Identification> { Id(A1, "PEPTIDEK"), Id(A1, "ELVISK") });
            results.PeptideModifiedSequences["PEPTIDEK"].SetDetectionType(A1, DetectionType.MSMS);
            results.PeptideModifiedSequences["ELVISK"].SetDetectionType(A1, DetectionType.MSMS);
            results.PeptideModifiedSequences["PEPTIDEK"].SetDetectionType(A2, DetectionType.MBR);
            results.PeptideModifiedSequences["PEPTIDEK"].SetDetectionType(B1, DetectionType.NotDetected);
            results.Peaks[A2].Add(new MbrChromatographicPeak(Id(A1, "PEPTIDEK"), A2, 10, false));
            results.Peaks[B1].Add(new MbrChromatographicPeak(Id(A1, "ELVISK"), B1, 10, false));
            return results;
        }

        private static LabelFreeQuantificationFacts Facts(FlashLfqParameters settings = null) => new()
        {
            Settings = settings ?? new FlashLfqParameters(),
            Files = new List<SpectraFileInfo> { A1, A2, B1 },
            Filter = "q-value <= 0.01",
            SpectralMatches = 7,
            Parsimony = true,
            ContaminantsWritten = true,
        };

        private static string LabelFree(LabelFreeQuantificationFacts facts, FlashLfqResults results = null) =>
            QuantificationMethods.Text("1.2.3", facts, results ?? Results(), null, null);

        private static string Dia(DiaLibrarySearchParameters settings = null, string library = null, bool contaminantsWritten = true)
        {
            DiaPrecursorFromTsv Row(PrecursorQuantityKind ms2, PrecursorQuantityKind ms1) => new() { QuantityState = ms2, Ms1QuantityState = ms1 };
            return QuantificationMethods.Text("1.2.3", null, null, null, null, new DiaQuantificationFacts
            {
                Settings = settings ?? new DiaLibrarySearchParameters(),
                Files = 2,
                Library = library,
                Threshold = "0.01",
                Precursors =
                [
                    Row(PrecursorQuantityKind.Value, PrecursorQuantityKind.Value), Row(PrecursorQuantityKind.Value, PrecursorQuantityKind.NotLooked), Row(PrecursorQuantityKind.Value, PrecursorQuantityKind.NotLooked),
                    Row(PrecursorQuantityKind.BelowFloor, PrecursorQuantityKind.NotLooked), Row(PrecursorQuantityKind.BelowFloor, PrecursorQuantityKind.NotLooked), Row(PrecursorQuantityKind.NotLooked, PrecursorQuantityKind.BelowFloor),
                ],
                ContaminantsWritten = contaminantsWritten,
            });
        }

        /// <summary>
        /// A DIA search's section says what its defaults do: which fragments are summed, that the sum is neither corrected for
        /// interference nor of one set of fragments in every file, what the MS1 quantity is, and what each blank means, counted.
        /// </summary>
        [Test]
        public static void ADiaSearchSaysHowItsPrecursorsWereQuantified()
        {
            string text = Dia();

            Assert.That(text, Does.Contain("## DIA quantification").And.Not.Contain("## Label-free").And.Not.Contain("Not quantified"));
            Assert.That(text, Does.Contain("`AllDiaPeptides.tsv` and `AllDiaProteinGroups.tsv` hold no quantity."));
            Assert.That(text, Does.Contain("**Samples.** No experimental design is read: each of the 2 spectra files is its own sample."));
            Assert.That(text, Does.Contain("**The library.** Predicted by this search from the protein databases."));
            Assert.That(text, Does.Contain("6 target precursor rows at a q-value of at most 0.01, both in the file and across the files that share its protease. Contaminants are quantified and written."));
            Assert.That(text, Does.Contain("The fragments are the library's most intense, 12 at most, by the library's intensities as adjusted to that file, from those between m/z 200 and 1800 with at least 3 residues"));
            Assert.That(text, Does.Contain("the most intense peak within the file's fragment tolerance"));
            Assert.That(text, Does.Contain("It is intensity times scans, not time"));
            Assert.That(text, Does.Contain("Nothing is corrected for interference").And.Contain("a precursor's sums in two files need not hold the same ones."));
            Assert.That(text, Does.Contain("nothing rose above the floor (0)").And.Contain("fewer than 3 fragments"));
            Assert.That(text, Does.Contain("`Quantity State` holds 3 `Value`, 2 `BelowFloor` and 1 `NotLooked`; `MS1 Quantity State` holds 1 `Value`, 1 `BelowFloor` and 4 `NotLooked`."));
            Assert.That(text, Does.Contain("1. Solntsev, S. K.;").And.Not.Contain("Demichev"));
            Assert.That(Dia(library: "mine.msl", contaminantsWritten: false), Does.Contain("`mine.msl`, given to the search.").And.Contain("Contaminants are left out."));
        }

        /// <summary>A search whose settings choose, gate or correct the fragments says so, and cites the method it took.</summary>
        [Test]
        public static void ADiaSearchSaysTheFragmentRuleItUsed()
        {
            string text = Dia(new DiaLibrarySearchParameters(TopFragmentCount: 10, QuantityFragmentCount: 6, QuantityCorrelationGate: 0.5, QuantityInterferenceCorrection: true, MostIntenseFragmentPeak: false,
                DiaNnFragmentFilter: false));

            Assert.That(text, Does.Contain("most intense, 10 at most, by the library's intensities as adjusted to that file. In each"));
            Assert.That(text, Does.Contain("the peak nearest its m/z within"));
            Assert.That(text, Does.Contain("Each trace was first corrected for interference, by DIA-NN's method [2]."));
            Assert.That(text, Does.Contain("The sum is of the 6 fragments that follow the elution profile best on average over the files, chosen once for every file, as DIA-NN does [2], " +
                "leaving out, in each file, any that correlates with the profile below 0.5."));
            Assert.That(text, Does.Contain("\n2. Demichev, V.;"));
        }

        [Test]
        public static void TheDefaultsAreSaidAsTheSearchMadeThem()
        {
            string text = LabelFree(Facts());

            Assert.That(text, Does.StartWith("# Quantification methods\n\nHow the quantities in this folder were made. Written by MetaMorpheus 1.2.3 with mzLib "));
            Assert.That(QuantificationMethods.Text("Not a release version.", null, null, null, "x"), Does.Contain("Written by a MetaMorpheus build that is not a release with mzLib "));
            Assert.That(text, Does.Contain("## Label-free quantification"));
            Assert.That(text, Does.Contain("1. **Samples.** No `ExperimentalDesign.tsv`: each of the 3 spectra files is its own sample."));
            Assert.That(text, Does.Contain("2. **What was quantified.** 7 target spectral matches at q-value <= 0.01. Each names one peptide, or several that differ only in where a modification sits and belong to one protein group; such a match counts as one peptide named by every site"));
            Assert.That(text, Does.Contain("A peptide is reported when it passes the same threshold at the peptide level: 2 peptides are."));
            Assert.That(text, Does.Contain("Contaminants are quantified and written."));
            Assert.That(text, Does.Not.Contain("Decoy matches"));
            Assert.That(text, Does.Contain("at every charge state from the lowest to the highest identified in the search, within 10 ppm, with at least 2 isotopes within 5 ppm."));
            Assert.That(text, Does.Contain("A peak's intensity is that of its most intense isotopic envelope: the summed isotopes in one MS1 scan and one charge state, not an area."));
            Assert.That(text, Does.Contain("**Match-between-runs.** Off: every value comes from an identification in its own file."));
            Assert.That(text, Does.Contain("**Normalization.** None: the values are as measured."));
            Assert.That(text, Does.Contain("**Protein values.** Protein groups come from MetaMorpheus's parsimony [2]. A group's value comes from its peptides unique to it, modified forms included."));
            Assert.That(text, Does.Contain("median polish [3]"));
            Assert.That(text, Does.Not.Contain("SILAC"));
            Assert.That(text, Does.Contain("**Missing values.** Nothing was imputed."));
            Assert.That(text, Does.Contain("They assume modified and unmodified forms ionize alike."));
            Assert.That(text, Does.Contain("References:\n\n1. Millikin, R. J.;"));
            Assert.That(text, Does.Contain("\n2. Solntsev, S. K.;"));
            Assert.That(text, Does.Contain("\n3. Tukey, J. W."));
            Assert.That(text, Does.Not.Contain("Solivais"));
            Assert.That(text, Does.Not.Contain("\r"));
        }

        [Test]
        public static void EachSettingChangesItsSentence()
        {
            var settings = new FlashLfqParameters
            {
                Integrate = true, IdSpecificChargeState = true, PpmTolerance = 7.5, IsotopePpmTolerance = 3, NumIsotopesRequired = 3,
                Normalize = true, UseSharedPeptidesForProteinQuant = true,
            };
            string text = LabelFree(Facts(settings) with
            {
                DesignFromFile = true,
                Files = new List<SpectraFileInfo> { A1, A2, B1, B1Fraction2 },
                Parsimony = true,
                ModifiedPeptidesAreDifferent = true,
                NoOneHitWonders = true,
                ContaminantsWritten = false,
                SpectralMatches = 1,
            });

            Assert.That(text, Does.Contain("`ExperimentalDesign.tsv` (copied here) places the 4 spectra files in 3 samples of 2 conditions, with 2 fractions and at most 1 technical replicate per fraction."));
            Assert.That(text, Does.Contain("1 target spectral match at"));
            Assert.That(text, Does.Contain("Contaminants are quantified, and peptides seen only in contaminants are left out of the tables."));
            Assert.That(text, Does.Contain("at each charge state it was identified at, within 7.5 ppm, with at least 3 isotopes within 3 ppm."));
            Assert.That(text, Does.Contain("A peak's intensity is the area under its elution profile."));
            Assert.That(text, Does.Contain("**Normalization.** FlashLFQ's [1], in three steps"));
            Assert.That(text, Does.Contain("parsimony [2], with peptides that differ only in their modifications treated as different, leaving out groups with one peptide."));
            Assert.That(text, Does.Contain("from its peptides unique to it and shared with other groups"));
        }

        [Test]
        public static void WithoutParsimonyEachAccessionIsAGroup()
        {
            string text = LabelFree(Facts() with { Parsimony = false });
            Assert.That(text, Does.Contain("**Protein values.** Without parsimony, each protein accession is its own group. A group's value"));
            Assert.That(text, Does.Contain("\n2. Solntsev, S. K.;"), "MetaMorpheus is still cited, for the search");
        }

        [Test]
        public static void MatchBetweenRunsSaysWhatItKeptAndWhichFilesLostEveryTransfer()
        {
            string text = LabelFree(Facts(new FlashLfqParameters { MatchBetweenRuns = true, MbrQValueThreshold = 0.05, MaxMbrRtWindow = 1.5 }));

            Assert.That(text, Does.Contain("Decoy matches are used only to judge match-between-runs."));
            Assert.That(text, Does.Contain("(within 1.5 min)"));
            Assert.That(text, Does.Contain("against decoy transfers at random retention times and of decoy peptides [3]."));
            Assert.That(text, Does.Contain("Transfers with q < 0.05 were kept, and give 1 value in the peptide table; 1 file lost every transfer and holds MS/MS values only: `b1`."));
            Assert.That(text, Does.Contain("\n3. Solivais, A. J.;"));
            Assert.That(text, Does.Contain("\n4. Tukey, J. W."));
        }

        [Test]
        public static void SilacSaysItsLabelsAndThatSharedPeptidesCount()
        {
            string text = LabelFree(Facts() with { SilacLabels = new List<string> { "K labelled with C{13}6 (+6.020 Da)" } });
            Assert.That(text, Does.Contain("**SILAC.** Labels: K labelled with C{13}6 (+6.020 Da)."));
            Assert.That(text, Does.Contain("Each names one peptide. A peptide is reported"), "SILAC quantifies unambiguous matches only");
            Assert.That(text, Does.Contain("from its peptides unique to it and shared with other groups"), "SILAC protein values always count shared peptides");
        }

        [Test]
        public static void IsobaricQuantificationSaysItsSumsAndWhatItLeftOut()
        {
            var facts = new MultiplexQuantificationFacts
            {
                Tag = "TMT11", Channels = 11, Files = 3, Plexes = 1, Filter = "q-value <= 0.01", SpectralMatches = 120, Unlabelled = 4,
                SharedPeptides = false, ContaminantsWritten = false,
            };
            string text = QuantificationMethods.Text("1.2.3", null, null, facts, null);

            Assert.That(text, Does.Contain("## Isobaric quantification (TMT11)"));
            Assert.That(text, Does.Contain("`TmtDesign.txt` (copied here) names the samples of 1 plex in 3 spectra files, 11 channels each."));
            Assert.That(text, Does.Contain("120 spectral matches at q-value <= 0.01. Each names one peptide, or several that differ only in where a modification sits and belong to one protein group, and carries the label and reporter ions."));
            Assert.That(text, Does.Contain("4 matches with reporter ions but no label were left out"));
            Assert.That(text, Does.Contain("Contaminants are left out."));
            Assert.That(text, Does.Contain("No correction was made for isotope impurities"));
            Assert.That(text, Does.Contain("the sum of the values of its peptides unique to it,"));
            Assert.That(text, Does.Contain("Nothing was normalized"));
            Assert.That(text, Does.Contain("References:\n\n1. Solntsev, S. K.;"));

            string shared = QuantificationMethods.Text("1.2.3", null, null, facts with { SharedPeptides = true, Unlabelled = 0, ContaminantsWritten = true, Plexes = 2 }, null);
            Assert.That(shared, Does.Contain("unique to it and shared with other groups"));
            Assert.That(shared, Does.Not.Contain("no label"));
            Assert.That(shared, Does.Contain("Contaminants are quantified and written."));
            Assert.That(shared, Does.Contain("of 2 plexes"));
        }

        [Test]
        public static void ASearchThatDidNotQuantifySaysWhy()
        {
            string text = QuantificationMethods.Text("1.2.3", Facts(), null, null, "ExperimentalDesign.tsv could not be read (a duplicate sample).");
            Assert.That(text, Does.Contain("**Not quantified.** Quantification was asked for and not done: ExperimentalDesign.tsv could not be read (a duplicate sample). No quantity in this folder comes from it.\n"));
            Assert.That(text, Does.Not.Contain("References"));

            string nothing = QuantificationMethods.Text("1.2.3", Facts(), null, null, null);
            Assert.That(nothing, Does.Contain("not done: no identification passed the filters."));
        }
    }
}
