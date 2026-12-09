using System;
using EngineLayer;
using FlashLFQ;
using NUnit.Framework;
using Proteomics;
using System.Collections.Generic;
using System.Linq;
using Proteomics.ProteolyticDigestion;
using MassSpectrometry;
using Chemistry;
using TaskLayer;
using ProteinGroup = EngineLayer.ProteinGroup;
using System.IO;
using Omics.Digestion;
using Omics.Modifications;
using UsefulProteomicsDatabases;
using System.Text.RegularExpressions;
using EngineLayer.DatabaseLoading;
using Omics;
using MzLibUtil;
using EngineLayer.SpectrumMatch;
using Omics.Fragmentation;

namespace Test
{
    [TestFixture]
    public static class ProteinGroupTest
    {
        [Test]
        public static void TestProteinGroupEquals()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            List<Protein> proteinList1 = new List<Protein> { prot1 };
            ProteinGroup proteinGroup1 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList1),
                new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());

            List<Protein> proteinList2 = new List<Protein> { prot1 };
            ProteinGroup proteinGroup2 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList2),
                new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());

            //two protein groups with the same protein should be equal
            Assert.That(proteinGroup1.Equals(proteinGroup2));

            Protein prot3 = new Protein("EDEEK", "prot3");
            List<Protein> proteinList3 = new List<Protein> { prot3 };
            ProteinGroup proteinGroup3 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList3),
                new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());

            //two protein groups with different proteins should not be equal
            Assert.That(!proteinGroup1.Equals(proteinGroup3));

            List<Protein> proteinList4 = new List<Protein> { prot1, prot3 };
            List<Protein> proteinList5 = new List<Protein> { prot3, prot1 };
            ProteinGroup proteinGroup4 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList4),
                               new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());
            ProteinGroup proteinGroup5 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList5),
                new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());

            //protein groups with the same proteins but in different order should be equal
            Assert.That(proteinGroup4.Equals(proteinGroup5));

            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1,new DigestionParams(),1,3,CleavageSpecificity.Full,"",0,new Dictionary<int, Modification>(),0);
            PeptideWithSetModifications pwsm2 = new PeptideWithSetModifications(prot1, new DigestionParams(), 4, 6, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup proteinGroup6 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList1), new HashSet<IBioPolymerWithSetMods>(){pwsm1},
                new HashSet<IBioPolymerWithSetMods>(){pwsm1});
            ProteinGroup proteinGroup7 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList1), new HashSet<IBioPolymerWithSetMods>() { pwsm2 },
                new HashSet<IBioPolymerWithSetMods>() { pwsm2 });

            //protein groups with the same proteins but different peptides should be equal
            Assert.That(proteinGroup6.Equals(proteinGroup7));

            //a protein group that is null should not be equal to a protein group that is not null
            ProteinGroup nullProteinGroup = null;
            Assert.That(!proteinGroup1.Equals(nullProteinGroup));
        }

        [Test]
        public static void ProteinGroupToStringTest()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            Protein prot2 = new Protein("MENEEK", "prot2");

            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            PeptideWithSetModifications pwsm2 = new PeptideWithSetModifications(prot2, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            List<Protein> proteinList1 = new List<Protein> { prot1, prot2 };

            ProteinGroup proteinGroup1 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList1),
                new HashSet<IBioPolymerWithSetMods>() { pwsm1, pwsm2 }, new HashSet<IBioPolymerWithSetMods>() { pwsm1, pwsm2 });

            //string exectedProteinGroupToString = proteinGroup1.ToString();
            string exectedProteinGroupToString =
    "prot1|prot2\t|\t\t\t779.30073507823|778.3167194953201\t2\t\t\t2\t2\t\t\t\t\t0\tT\t0\t0\t0\t0\t0\t0";
            Assert.That(proteinGroup1.ToString(), Is.EqualTo(exectedProteinGroupToString));


            Protein prot3 = new Protein("MAAADAAAAAAAAAAAAAAA", "prot3", isDecoy: true);
            List<Protein> proteinList3 = new List<Protein> { prot3 };
            ProteinGroup proteinGroup3 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList3),
                               new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());
            string exectedProteinGroupWithDecoyToString =
    "prot1|prot2\t|\t\t\t779.30073507823|778.3167194953201\t2\t\t\t2\t2\t\t\t\t\t0\tT\t0\t0\t0\t0\t0\t0";
            Assert.That(proteinGroup1.ToString(), Is.EqualTo(exectedProteinGroupWithDecoyToString));
        }

        /// <summary>
        /// Entrapment competes as a target, so it is labelled rather than reclassified: ET for an
        /// entrapment target, ED for a decoy of one. A group is entrapment if any member is, so a
        /// real protein grouped with an entrapment protein reads ET.
        /// </summary>
        [TestCase(false, false, false, "T")]
        [TestCase(true, false, false, "D")]
        [TestCase(false, true, false, "C")]
        [TestCase(false, false, true, "ET")]
        [TestCase(true, false, true, "ED")]
        public static void ProteinGroupWritesEntrapmentInItsLabel(bool isDecoy, bool isContaminant, bool isEntrapment, string expected)
        {
            var protein = new Protein("MEDEEK", "prot1", isDecoy: isDecoy, isContaminant: isContaminant, isEntrapment: isEntrapment);
            var group = new ProteinGroup(new HashSet<IBioPolymer> { protein },
                new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());

            Assert.That(LabelOf(group), Is.EqualTo(expected));
        }

        [Test]
        public static void AGroupHoldingAnyEntrapmentMemberReadsEt()
        {
            var real = new Protein("MEDEEK", "P12345");
            var partner = new Protein("MEEDEK", "Random_P12345_f0", isEntrapment: true);
            var group = new ProteinGroup(new HashSet<IBioPolymer> { real, partner },
                new HashSet<IBioPolymerWithSetMods>(), new HashSet<IBioPolymerWithSetMods>());

            Assert.That(LabelOf(group), Is.EqualTo("ET"));
        }

        /// <summary>
        /// A search never builds that two-member group directly: parsimony makes one group per protein and
        /// scoring merges indistinguishable groups with mzLib's MergeWith. Before mzLib 1.0.597 (#1526)
        /// MergeWith kept the surviving group's flags. The survivor is the first accession alphabetically, so
        /// a real accession that sorts before "Random_" survived and the combined table read T while the
        /// per-file table, built through the constructor, read ET. The table now reads the group's own
        /// IsEntrapment, so this test also guards the merge. Both orders, and the decoy pair, must agree with
        /// the any-member rule.
        /// </summary>
        [TestCase("P12345", false, "ET")]
        [TestCase("Z12345", false, "ET")]
        [TestCase("P12345", true, "ED")]
        [TestCase("Z12345", true, "ED")]
        public static void AMergedGroupOfARealProteinAndItsEntrapmentPartnerReadsEntrapmentInEveryTable(
            string realAccession, bool isDecoy, string expected)
        {
            string prefix = isDecoy ? "DECOY_" : "";
            var real = new Protein("PEPTIDEK", prefix + realAccession, isDecoy: isDecoy);
            var partner = new Protein("PEPTIDEK", prefix + "Random_" + realAccession + "_f0", isDecoy: isDecoy, isEntrapment: true);
            var commonParameters = new CommonParameters(digestionParams: new DigestionParams(minPeptideLength: 1));
            PeptideWithSetModifications PeptideOf(Protein protein) => new(protein, commonParameters.DigestionParams, 1, 8,
                CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            var dataScan = new MsDataScan(new MzSpectrum(new double[] { 1 }, new double[] { 1 }, false), 1, 2, true,
                Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap, double.NaN, null, null, "scan=1",
                double.NaN, null, null, double.NaN, null, DissociationType.AnyActivationType, 0, null);
            var scan = new Ms2ScanWithSpecificMass(dataScan, 2, 0, "File", new CommonParameters());
            SpectralMatch psm = new PeptideSpectralMatch(PeptideOf(real), 0, 10, 0, scan, commonParameters, new List<MatchedFragmentIon>());
            psm.AddOrReplace(PeptideOf(partner), 10, 0, true, new List<MatchedFragmentIon>());
            psm.ResolveAllAmbiguities();
            psm.SetFdrValues(1, 0, 0, 1, 0, 0, 0, 0);

            var psms = FilteredPsms.Filter(new List<SpectralMatch> { psm }, commonParameters).FilteredPsmsList;
            var parsimony = (ProteinParsimonyResults)new ProteinParsimonyEngine(psms, false, new CommonParameters(), null, null).Run();
            var scored = (ProteinScoringAndFdrResults)new ProteinScoringAndFdrEngine(parsimony.ProteinGroups, psms,
                false, false, true, new CommonParameters(), null, new List<string>()).Run();

            ProteinGroup merged = scored.SortedAndScoredProteinGroups.Single();
            Assert.That(merged.Proteins, Is.EquivalentTo(new[] { real, partner }), "the two proteins are indistinguishable");
            Assert.That(LabelOf(merged), Is.EqualTo(expected), "combined table");
            Assert.That(LabelOf(merged.ConstructSubsetProteinGroup("File")), Is.EqualTo(expected), "per-file table");
        }

        private static string LabelOf(ProteinGroup group)
        {
            int column = Array.IndexOf(group.GetTabSeparatedHeader().Split('\t'), "Protein Decoy/Contaminant/Target");
            Assert.That(column, Is.GreaterThanOrEqualTo(0));
            return group.ToString().Split('\t')[column];
        }

        [Test]
        public static void TestProteinGroupStringAndHeaderHaveSameNumberOfTabs()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            Protein prot2 = new Protein("MENEEK", "prot2");

            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            PeptideWithSetModifications pwsm2 = new PeptideWithSetModifications(prot2, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            List<Protein> proteinList1 = new List<Protein> { prot1, prot2 };

            ProteinGroup proteinGroup1 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList1),
                new HashSet<IBioPolymerWithSetMods>() { pwsm1, pwsm2 }, new HashSet<IBioPolymerWithSetMods>() { pwsm1, pwsm2 });

            string pgHeader = proteinGroup1.GetTabSeparatedHeader();
            string pgRow = proteinGroup1.ToString();
            string[] headerFields = pgHeader.Split('\t');
            string[] rowEntries = pgRow.Split("\t");
            Assert.That(headerFields.Length, Is.EqualTo(rowEntries.Length));
            Assert.That(Regex.Matches(pgHeader, @"\t").Count, Is.EqualTo(Regex.Matches(pgRow, @"\t").Count));
        }

        // The header must follow the object, not the reference it is held by. AllProteinGroups.tsv is
        // written by code that holds ProteinGroup, but nothing stops a caller from holding the base
        // type, and ToString() has always overridden. While GetTabSeparatedHeader() only hid the base
        // method with `new`, a BioPolymerGroup reference paired BASE column names with a MetaMorpheus
        // row: "BioPolymer Accession" over a protein table, no "Best Peptide PEP" column for the value
        // the row still wrote, and -- because the base method lazy-populates SampleGroupResults where
        // this one does not -- a different number of columns as well. The override is what fixes that,
        // so this asserts through the base reference, which is the binding that used to be wrong.
        [Test]
        public static void TestProteinGroupHeaderDispatchesThroughBaseReference()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3,
                CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup pg = new ProteinGroup(new HashSet<IBioPolymer> { prot1 },
                new HashSet<IBioPolymerWithSetMods> { pwsm1 }, new HashSet<IBioPolymerWithSetMods> { pwsm1 });

            Omics.BioPolymerGroup.BioPolymerGroup asBase = pg;

            string headerThroughBase = asBase.GetTabSeparatedHeader();

            Assert.That(headerThroughBase, Is.EqualTo(pg.GetTabSeparatedHeader()),
                "GetTabSeparatedHeader must dispatch to ProteinGroup through a base reference; if it does not, "
                + "the base method's columns are written above ProteinGroup's rows.");
            Assert.That(headerThroughBase, Does.Contain("Protein Accession"));
            Assert.That(headerThroughBase, Does.Contain("Best Peptide PEP"));
            Assert.That(headerThroughBase, Does.Not.Contain("BioPolymer Accession"));

            // The header taken through the base reference must still line up with the row, which has
            // always dispatched.
            Assert.That(headerThroughBase.Split('	').Length, Is.EqualTo(asBase.ToString().Split('	').Length));
        }

        // No upstream quant setup -> no dynamic columns in header or row.
        [Test]
        public static void TestProteinGroupNoDynamicColumnsWhenSampleGroupResultsNotPopulated()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup pg = new ProteinGroup(new HashSet<IBioPolymer> { prot1 },
                new HashSet<IBioPolymerWithSetMods> { pwsm1 }, new HashSet<IBioPolymerWithSetMods> { pwsm1 });

            Assert.That(pg.SampleGroupResults, Is.Null);

            string header = pg.GetTabSeparatedHeader();
            string row = pg.ToString();

            Assert.That(header.Contains("SpectralCount_"), Is.False);
            Assert.That(header.Contains("Intensity_"), Is.False);
            Assert.That(header.Contains("CountOccupancy_"), Is.False);
            Assert.That(header.Contains("IntensityOccupancy_"), Is.False);
            Assert.That(header.Split('\t').Length, Is.EqualTo(row.Split('\t').Length));

            // Header/row generation must not lazy-populate.
            Assert.That(pg.SampleGroupResults, Is.Null);
        }

        // FilesForQuantification + IntensitiesByFile + populate -> all 4 column families appear,
        // one per sample group, with matching header/row tab counts.
        [Test]
        public static void TestProteinGroupDynamicColumnsWithIntensitiesPopulated()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup pg = new ProteinGroup(new HashSet<IBioPolymer> { prot1 },
                new HashSet<IBioPolymerWithSetMods> { pwsm1 }, new HashSet<IBioPolymerWithSetMods> { pwsm1 });

            var fileA = new SpectraFileInfo(@"X:\fakeA.mzML", condition: "", biorep: 0, fraction: 0, techrep: 0);
            var fileB = new SpectraFileInfo(@"X:\fakeB.mzML", condition: "", biorep: 1, fraction: 0, techrep: 0);
            pg.FilesForQuantification = new List<SpectraFileInfo> { fileA, fileB };
            pg.IntensitiesByFile = new Dictionary<SpectraFileInfo, double>
            {
                { fileA, 100.0 },
                { fileB, 200.0 }
            };
            // Intensity occupancy is weighted per quantified peptidoform, so the occupancy column
            // needs peptide-level quantification and not just the group-level intensity above.
            pg.HasPeptideLevelQuantification = true;

            pg.PopulateSampleGroupResults();

            string header = pg.GetTabSeparatedHeader();
            string row = pg.ToString();
            string[] headerFields = header.Split('\t');

            Assert.That(headerFields.Length, Is.EqualTo(row.Split('\t').Length));
            Assert.That(headerFields.Count(h => h.StartsWith("SpectralCount_")), Is.EqualTo(2));
            Assert.That(headerFields.Count(h => h.StartsWith("Intensity_")), Is.EqualTo(2));
            Assert.That(headerFields.Count(h => h.StartsWith("CountOccupancy_")), Is.EqualTo(2));
            Assert.That(headerFields.Count(h => h.StartsWith("IntensityOccupancy_")), Is.EqualTo(2));
        }

        // FilesForQuantification set without IntensitiesByFile -> only count-based dynamic columns.
        [Test]
        public static void TestProteinGroupCountOnlyColumnsWhenNoIntensities()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup pg = new ProteinGroup(new HashSet<IBioPolymer> { prot1 },
                new HashSet<IBioPolymerWithSetMods> { pwsm1 }, new HashSet<IBioPolymerWithSetMods> { pwsm1 });

            var fileA = new SpectraFileInfo(@"X:\fakeA.mzML", condition: "", biorep: 0, fraction: 0, techrep: 0);
            pg.FilesForQuantification = new List<SpectraFileInfo> { fileA };

            pg.PopulateSampleGroupResults();

            string header = pg.GetTabSeparatedHeader();
            string row = pg.ToString();

            Assert.That(header.Contains("SpectralCount_"), Is.True);
            Assert.That(header.Contains("CountOccupancy_"), Is.True);
            Assert.That(header.Contains("Intensity_"), Is.False);
            Assert.That(header.Contains("IntensityOccupancy_"), Is.False);
            Assert.That(header.Split('\t').Length, Is.EqualTo(row.Split('\t').Length));
        }

        // Mutating FilesForQuantification/IntensitiesByFile (as SilacConversions does) invalidates
        // SampleGroupResults; the post-mutation populate must reflect the new file list.
        [Test]
        public static void TestProteinGroupPopulateSampleGroupsReflectsPostSilacState()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup pg = new ProteinGroup(new HashSet<IBioPolymer> { prot1 },
                new HashSet<IBioPolymerWithSetMods> { pwsm1 }, new HashSet<IBioPolymerWithSetMods> { pwsm1 });

            var light = new SpectraFileInfo(@"X:\sample_light.mzML", condition: "", biorep: 0, fraction: 0, techrep: 0);
            pg.FilesForQuantification = new List<SpectraFileInfo> { light };
            pg.IntensitiesByFile = new Dictionary<SpectraFileInfo, double> { { light, 100.0 } };

            var heavy = new SpectraFileInfo(@"X:\sample_heavy.mzML", condition: "", biorep: 1, fraction: 0, techrep: 0);
            pg.FilesForQuantification = new List<SpectraFileInfo> { light, heavy };
            pg.IntensitiesByFile = new Dictionary<SpectraFileInfo, double>
            {
                { light, 100.0 },
                { heavy, 250.0 }
            };
            pg.HasPeptideLevelQuantification = true;
            Assert.That(pg.SampleGroupResults, Is.Null);

            pg.PopulateSampleGroupResults();

            string header = pg.GetTabSeparatedHeader();
            string row = pg.ToString();
            string[] headerFields = header.Split('\t');

            Assert.That(headerFields.Count(h => h.StartsWith("SpectralCount_")), Is.EqualTo(2));
            Assert.That(headerFields.Count(h => h.StartsWith("Intensity_")), Is.EqualTo(2));
            Assert.That(headerFields.Count(h => h.StartsWith("CountOccupancy_")), Is.EqualTo(2));
            Assert.That(headerFields.Count(h => h.StartsWith("IntensityOccupancy_")), Is.EqualTo(2));
            Assert.That(headerFields.Length, Is.EqualTo(row.Split('\t').Length));
        }

        // The protein-group TSV header is emitted once from proteinGroups.First()
        // (see PostSearchAnalysisTask / PostGlycoSearchAnalysisTask), while each row re-derives its
        // own dynamic columns. When groups are populated through the normal pipeline path
        // (IntensitiesByFile always assigned, with zeros where a protein had no measured intensity),
        // every row's column count must equal the single header's column count.
        [Test]
        public static void TestMultipleProteinGroupsHeaderAndRowsHaveSameColumnCount()
        {
            Protein protA = new Protein("MEDEEK", "protA");
            Protein protB = new Protein("MENEEK", "protB");
            PeptideWithSetModifications pwsmA = new PeptideWithSetModifications(protA, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            PeptideWithSetModifications pwsmB = new PeptideWithSetModifications(protB, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            ProteinGroup pgA = new ProteinGroup(new HashSet<IBioPolymer> { protA },
                new HashSet<IBioPolymerWithSetMods> { pwsmA }, new HashSet<IBioPolymerWithSetMods> { pwsmA });
            ProteinGroup pgB = new ProteinGroup(new HashSet<IBioPolymer> { protB },
                new HashSet<IBioPolymerWithSetMods> { pwsmB }, new HashSet<IBioPolymerWithSetMods> { pwsmB });

            var fileA = new SpectraFileInfo(@"X:\fakeA.mzML", condition: "", biorep: 0, fraction: 0, techrep: 0);
            var fileB = new SpectraFileInfo(@"X:\fakeB.mzML", condition: "", biorep: 1, fraction: 0, techrep: 0);
            var files = new List<SpectraFileInfo> { fileA, fileB };

            // pgA has measured intensity in both samples; pgB has none (zeros) -- mirrors how
            // QuantificationAnalysis always assigns IntensitiesByFile, even for unmeasured proteins.
            pgA.FilesForQuantification = files;
            pgA.IntensitiesByFile = new Dictionary<SpectraFileInfo, double> { { fileA, 100.0 }, { fileB, 200.0 } };
            pgA.PopulateSampleGroupResults();

            pgB.FilesForQuantification = files;
            pgB.IntensitiesByFile = new Dictionary<SpectraFileInfo, double> { { fileA, 0.0 }, { fileB, 0.0 } };
            pgB.PopulateSampleGroupResults();

            var proteinGroups = new List<ProteinGroup> { pgA, pgB };

            // Header is generated once from the first group, exactly as the writers do.
            int headerColumnCount = proteinGroups.First().GetTabSeparatedHeader().Split('\t').Length;
            foreach (var pg in proteinGroups)
            {
                Assert.That(pg.ToString().Split('\t').Length, Is.EqualTo(headerColumnCount),
                    $"Row column count for '{pg.ProteinGroupName}' does not match the header column count.");
            }
        }

        /// <summary>
        /// The companion of TestMultipleProteinGroupsHeaderAndRowsHaveSameColumnCount, for the case that
        /// test cannot reach. It assigns zeros for unmeasured samples, mirroring QuantificationAnalysis,
        /// so HasIntensityData is true for every group and the columns line up by accident of the
        /// label-free writer.
        ///
        /// mzLib's QuantificationEngine OMITS zero-valued cells instead, so a protein it found nothing
        /// for gets an assigned-but-empty dictionary. Gating the Intensity_ column on the per-group
        /// HasIntensityData then emits fewer columns for that protein than for its neighbour, while the
        /// header is written once from the first group -- so every value after the gap lands under the
        /// wrong column name. That is the shape the isobaric path produces.
        /// </summary>
        [Test]
        public static void ProteinGroupsWithOmittedIntensitiesStillLineUpWithTheHeader()
        {
            Protein protA = new Protein("MEDEEK", "protA");
            Protein protB = new Protein("MENEEK", "protB");
            PeptideWithSetModifications pwsmA = new PeptideWithSetModifications(protA, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            PeptideWithSetModifications pwsmB = new PeptideWithSetModifications(protB, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            ProteinGroup pgA = new ProteinGroup(new HashSet<IBioPolymer> { protA },
                new HashSet<IBioPolymerWithSetMods> { pwsmA }, new HashSet<IBioPolymerWithSetMods> { pwsmA });
            ProteinGroup pgB = new ProteinGroup(new HashSet<IBioPolymer> { protB },
                new HashSet<IBioPolymerWithSetMods> { pwsmB }, new HashSet<IBioPolymerWithSetMods> { pwsmB });

            var fileA = new SpectraFileInfo(@"X:akeA.mzML", condition: "", biorep: 0, fraction: 0, techrep: 0);
            var fileB = new SpectraFileInfo(@"X:akeB.mzML", condition: "", biorep: 1, fraction: 0, techrep: 0);
            var files = new List<SpectraFileInfo> { fileA, fileB };

            // Both groups were quantified -- both carry the full sample list. pgB simply had nothing
            // observed, so its dictionary is assigned and empty rather than full of zeros.
            pgA.FilesForQuantification = files;
            pgA.IntensitiesByFile = new Dictionary<SpectraFileInfo, double> { { fileA, 100.0 }, { fileB, 200.0 } };
            pgA.PopulateSampleGroupResults();

            pgB.FilesForQuantification = files;
            pgB.IntensitiesByFile = new Dictionary<SpectraFileInfo, double>();
            pgB.PopulateSampleGroupResults();

            var proteinGroups = new List<ProteinGroup> { pgA, pgB };

            int headerColumnCount = proteinGroups.First().GetTabSeparatedHeader().Split('	').Length;
            foreach (var pg in proteinGroups)
            {
                Assert.That(pg.ToString().Split('	').Length, Is.EqualTo(headerColumnCount),
                    $"Row column count for '{pg.ProteinGroupName}' does not match the header column count.");
            }

            // And the header must not depend on which group happens to be first: the writer takes it
            // from proteinGroups.First(), which is not necessarily one that had observations.
            Assert.That(pgB.GetTabSeparatedHeader(), Is.EqualTo(pgA.GetTabSeparatedHeader()),
                "A quantified group with no observations must describe the same columns as one with them.");
        }

        /// <summary>
        /// The other half of the gate, which the rectangularity test cannot see because it assigns both
        /// fields on both groups. A group that knows its samples but was never given intensities -- the
        /// state a quantifier leaves when it does not run -- must describe no intensity columns, because
        /// nothing could ever fill them. This is what stops the gate from being satisfied by the sample
        /// list alone.
        /// </summary>
        [Test]
        public static void ProteinGroupWithSamplesButNoAssignedIntensities_HasNoIntensityColumns()
        {
            Protein prot = new Protein("MEDEEK", "protA");
            PeptideWithSetModifications pwsm = new PeptideWithSetModifications(prot, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup pg = new ProteinGroup(new HashSet<IBioPolymer> { prot },
                new HashSet<IBioPolymerWithSetMods> { pwsm }, new HashSet<IBioPolymerWithSetMods> { pwsm });

            pg.FilesForQuantification = new List<SpectraFileInfo>
            {
                new SpectraFileInfo(@"X:akeA.mzML", condition: "", biorep: 0, fraction: 0, techrep: 0)
            };
            // IntensitiesByFile deliberately not assigned.
            pg.PopulateSampleGroupResults();

            string header = pg.GetTabSeparatedHeader();
            Assert.Multiple(() =>
            {
                Assert.That(header, Does.Not.Contain("Intensity_"),
                    "no intensities were assigned, so nothing could fill an intensity column");
                Assert.That(header, Does.Contain("SpectralCount_"),
                    "spectral counts do not depend on quantification");
                Assert.That(pg.ToString().Split('	').Length, Is.EqualTo(header.Split('	').Length));
            });
        }

        /// <summary>
        /// <summary>
        /// The third state, and the reason the gate tests a NON-EMPTY sample list rather than merely an
        /// assigned one. ConstructSubsetProteinGroup, which builds the per-file protein groups, assigns
        /// an empty sample list beside an empty-but-non-null dictionary whenever no sample matches the
        /// requested file -- the ordinary case for a protein not seen in that file. With no samples,
        /// PopulateSampleGroupResults falls back to grouping by spectral-match file path, so the group
        /// still renders columns; gating on the dictionary alone, or on the list being merely assigned,
        /// would advertise intensity columns that nothing can ever fill.
        ///
        /// The PSM is what makes this observable: without one there are no sample groups at all and the
        /// row is empty either way.
        /// </summary>
        [Test]
        public static void ProteinGroupWithNoSamplesButPsms_HasNoIntensityColumns()
        {
            Protein prot = new Protein("MEDEEK", "protA");
            PeptideWithSetModifications pwsm = new PeptideWithSetModifications(prot, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            ProteinGroup pg = new ProteinGroup(new HashSet<IBioPolymer> { prot },
                new HashSet<IBioPolymerWithSetMods> { pwsm }, new HashSet<IBioPolymerWithSetMods> { pwsm });

            // A PSM gives PopulateSampleGroupResults something to group by when there is no design.
            pg.AllPsmsBelowOnePercentFDR.Add(GptmdFilterTests.DummySpectralMatch());

            // Assigned, but empty -- both. This is what a subset for an unmatched file looks like.
            pg.FilesForQuantification = new List<SpectraFileInfo>();
            pg.IntensitiesByFile = new Dictionary<SpectraFileInfo, double>();
            pg.PopulateSampleGroupResults();

            Assert.That(pg.SampleGroupResults, Is.Not.Empty,
                "the PSM should have produced a sample group, or this test cannot see the difference");

            string header = pg.GetTabSeparatedHeader();
            Assert.Multiple(() =>
            {
                Assert.That(header, Does.Not.Contain("Intensity_"),
                    "there are no samples, so an intensity column could never be filled");
                Assert.That(pg.ToString().Split('	').Length, Is.EqualTo(header.Split('	').Length));
            });
        }

        [Test]
        public static void ProteinGroupMergeTest()
        {
            Protein prot1 = new Protein("MEDEEK", "prot1");
            Protein prot2 = new Protein("MENEEK", "prot2");
            Protein prot3 = new Protein("MAAADAAAAAAAAAAAAAAA", "prot3");
            Protein prot4 = new Protein("MNNDNNNN", "prot4");

            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(prot1, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            PeptideWithSetModifications pwsm2 = new PeptideWithSetModifications(prot2, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            PeptideWithSetModifications pwsm3 = new PeptideWithSetModifications(prot3, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            PeptideWithSetModifications pwsm4 = new PeptideWithSetModifications(prot4, new DigestionParams(), 1, 3, CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            List<Protein> proteinList1 = new List<Protein> { prot1, prot2 };
            List<Protein> proteinList2 = new List<Protein> { prot3, prot4 };

            ProteinGroup proteinGroup1 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList1),
                               new HashSet<IBioPolymerWithSetMods>(){pwsm1,pwsm2}, new HashSet<IBioPolymerWithSetMods>() { pwsm1,pwsm2 });
            ProteinGroup proteinGroup2 = new ProteinGroup(new HashSet<IBioPolymer>(proteinList2),
                               new HashSet<IBioPolymerWithSetMods>() { pwsm3,pwsm4 }, new HashSet<IBioPolymerWithSetMods>() { pwsm3,pwsm4 });

            proteinGroup1.MergeProteinGroupWith(proteinGroup2);

            //protein group 3 should have all proteins from protein group 1 and 2
            Assert.That(proteinGroup1.Proteins.Contains(prot1));
            Assert.That(proteinGroup1.Proteins.Contains(prot2));
            Assert.That(proteinGroup1.Proteins.Contains(prot3));
            Assert.That(proteinGroup1.Proteins.Contains(prot4));

            //protein group 3 should have no peptides
            Assert.That(proteinGroup1.AllPeptides.Count, Is.EqualTo(4));
            Assert.That(proteinGroup1.UniquePeptides.Count, Is.EqualTo(4));
        }

        [Test]
        public static void ProteinGroupDisplayModsTestWithGetIdentifiedPeptidesMethod()
        {
            ModificationMotif.TryGetMotif("N", out ModificationMotif motif1);

            Dictionary<DissociationType, List<double>> NeutralLosses = new Dictionary<DissociationType, List<double>>();
            NeutralLosses.Add(DissociationType.HCD, new List<double> { 0 });

            Modification modFormula_C1 = new Modification(_originalId: "modC", _accession: "", _modificationType: "mt", _featureType: "", _target: motif1, _locationRestriction: "Anywhere.", _chemicalFormula: new ChemicalFormula(ChemicalFormula.ParseFormula("C1")), null, null, null, null, _neutralLosses: NeutralLosses, null, null);
            Modification modFormula_H1 = new Modification(_originalId: "modH", _accession: "", _modificationType: "mt", _featureType: "", _target: motif1, _locationRestriction: "Anywhere.", _chemicalFormula: new ChemicalFormula(ChemicalFormula.ParseFormula("H1")), null, null, null, null, _neutralLosses: NeutralLosses, null, null);

            IDictionary<int, List<Modification>> oneBasedModifications = new Dictionary<int, List<Modification>>
            {
                {2, new List<Modification>{ modFormula_C1, modFormula_H1 }},
            };
            Protein protein1 = new Protein("MNLDLDNDL", "prot1", oneBasedModifications: oneBasedModifications);

            Dictionary<int, Modification> allModsOneIsNterminus1 = new Dictionary<int, Modification>
            {
                {2, modFormula_C1},
            };

            PeptideWithSetModifications pwsm1 = new PeptideWithSetModifications(protein1, new DigestionParams(), 2, 9, CleavageSpecificity.Unknown, null, 0, allModsOneIsNterminus1, 0);

            Dictionary<int, Modification> allModsOneIsNterminus2 = new Dictionary<int, Modification>
            {
                {2,modFormula_H1 },
            };

            PeptideWithSetModifications pwsm2 = new PeptideWithSetModifications(protein1, new DigestionParams(), 2, 9, CleavageSpecificity.Unknown, null, 0, allModsOneIsNterminus2, 0);

            List<Protein> proteinList1 = new List<Protein> { protein1 };

            EngineLayer.ProteinGroup proteinGroup1 = new EngineLayer.ProteinGroup(new HashSet<IBioPolymer>(proteinList1),
                new HashSet<IBioPolymerWithSetMods>() { pwsm1, pwsm2 }, new HashSet<IBioPolymerWithSetMods>() { pwsm1, pwsm2 });

            proteinGroup1.DisplayModsOnPeptides = true;

            //This test just gets some lines in ProteinGroup covered. There is no accessible way to get the output of this method.
            Assert.DoesNotThrow(()=>proteinGroup1.GetIdentifiedPeptidesOutput(new List<SilacLabel>()));
        }

        [Test]
        public static void TestModificationInfoListInProteinGroupsOutput()
        {
            //Create GPTMD Task
            //Create Search Task
            GptmdTask task1 = new GptmdTask
            {
                CommonParameters = new CommonParameters(),
                GptmdParameters = new GptmdParameters
                {
                    ListOfModsGptmd = GlobalVariables.AllModsKnown.Where(b =>
                        b.ModificationType.Equals("Common Artifact")
                        || b.ModificationType.Equals("Common Biological")
                        || b.ModificationType.Equals("Metal")
                        || b.ModificationType.Equals("Less Common")
                        ).Select(b => (b.ModificationType, b.IdWithMotif)).ToList()
                }
            };
            SearchTask task2 = new SearchTask
            {
                CommonParameters = new CommonParameters(),

                SearchParameters = new SearchParameters
                {
                    DoParsimony = true,
                    SearchTarget = true,
                    WritePrunedDatabase = true,
                    SearchType = SearchType.Classic
                }
            };
            List<(string, MetaMorpheusTask)> taskList = new List<(string, MetaMorpheusTask)> { ("task1", task1), ("task2", task2) };
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestPrunedGeneration");

            // Copy inputs into a clean per-test folder so QuantificationAnalysis does not pick up
            // a stale ExperimentalDesign.tsv left in the shared TestData\ directory by other tests.
            string inputFolder = Path.Combine(outputFolder, "inputs");
            Directory.CreateDirectory(inputFolder);
            string mzmlName = Path.Combine(inputFolder, "PrunedDbSpectra.mzml");
            string fastaName = Path.Combine(inputFolder, "DbForPrunedDb.fasta");
            File.Copy(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\PrunedDbSpectra.mzml"), mzmlName, true);
            File.Copy(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\DbForPrunedDb.fasta"), fastaName, true);

            var engine = new EverythingRunnerEngine(taskList, new List<string> { mzmlName }, new List<DbForTask> { new DbForTask(fastaName, false) }, outputFolder);
            engine.Run();
            string final = Path.Combine(outputFolder, "task2", "DbForPrunedDbGPTMDproteinPruned.xml");
            List<Protein> proteins = ProteinDbLoader.LoadProteinXML(final, true, DecoyType.Reverse, new List<Modification>(), false, new List<string>(), out var ok);
            // ensures that protein out put contains the correct number of proteins to match the following conditions.
            // all proteins in DB have baseSequence!=null (not ambiguous)
            // all proteins that belong to a protein group are written to DB
            Assert.That(proteins.Count, Is.EqualTo(18));
            int totalNumberOfMods = proteins.Sum(p => p.OneBasedPossibleLocalizedModifications.Count + p.SequenceVariations.Sum(sv => sv.OneBasedModifications.Count));

            //tests that modifications are being done correctly
            Assert.That(totalNumberOfMods, Is.EqualTo(4));

            List<string> proteinGroupsOutput = File.ReadAllLines(Path.Combine(outputFolder, "task2", "AllQuantifiedProteinGroups.tsv")).ToList();
            Assert.That(proteinGroupsOutput.Count, Is.EqualTo(8));

            // Use the header row to locate occupancy columns dynamically,
            // guarding against future column-order changes.
            bool allEqualColumns = proteinGroupsOutput.Select(x => x.Split('\t').Length).AllSame();
            Assert.That(allEqualColumns, Is.True, "All rows in the protein groups output should have the same number of columns.");

            List<string> header = proteinGroupsOutput[0].Split('\t').ToList();
            int countOccupancyIndex = header.IndexOf(header.First(h => h.StartsWith("CountOccupancy_")));
            int intensityOccupancyIndex = header.IndexOf(header.First(h => h.StartsWith("IntensityOccupancy_")));

            string[] testDataFields = proteinGroupsOutput.First(x => x.StartsWith("P10591")).Split('\t');
            string countOccupancy = testDataFields[countOccupancyIndex];
            string intensityOccupancy = testDataFields[intensityOccupancyIndex];

            // Tests count-based PTM occupancy: pos{residue}[{modName},info:fraction={count-fraction}({modified PSMs}/{total PSMs})]
            Assert.That(countOccupancy, Is.EqualTo(
                "pos71[Oxidation on S,info:fraction=0.50(1/2)]|pos71[Oxidation on S,info:fraction=0.50(1/2)]"));

            // Tests intensity-based PTM occupancy: pos{residue}[{modName},info:fraction={intensity-fraction}({mod intensity}/{total intensity})]
            // Intensities are FlashLFQ peak areas counted once per peptidoform, so a form observed by
            // several spectra contributes its area once rather than once per spectrum.
            // The intensity pair is compared as numbers, not text: mzLib 1.0.601 prints it to four significant
            // digits (1.281E+05/6.543E+05) and mzLib from #1639 on prints it exactly (128053.79.../654315.97...).
            // Each number must still round to the four digits below, which is what the old literal pinned.
            var intensityCell = Omics.BioPolymerGroup.ModificationOccupancyCell.Parse(intensityOccupancy);
            Assert.That(intensityCell.IsTruncated, Is.False);
            Assert.That(intensityCell.Entities, Has.Count.EqualTo(2));
            foreach (var sites in intensityCell.Entities)
            {
                Assert.That(sites, Has.Count.EqualTo(1));
                Assert.That(sites[0].Position, Is.EqualTo(71));
                Assert.That(sites[0].ModificationIdWithMotif, Is.EqualTo("Oxidation on S"));
                Assert.That(sites[0].Fraction, Is.EqualTo(0.1957));
                Assert.That(sites[0].Numerator, Is.EqualTo(1.281E+05).Within(50));
                Assert.That(sites[0].Denominator, Is.EqualTo(6.543E+05).Within(500));
            }

            Directory.Delete(outputFolder, true);
        }

        [Test]
        public static void TestGetIdentifiedPeptidesOutputOnAllBranches()
        {
            // Arrange: one protein with two peptides that differ only by a mod
            ModificationMotif.TryGetMotif("C", out ModificationMotif motif);
            var mod = new Modification(_originalId: "Carbamidomethyl on C", _modificationType: "Common Fixed",
                _target: motif, _locationRestriction: "Anywhere.", _monoisotopicMass: 57.02146);

            var oneBasedMods = new Dictionary<int, List<Modification>> { { 2, new List<Modification> { mod } } };
            var protein = new Protein("MCPEPTIDE", "prot1", oneBasedModifications: oneBasedMods);

            var modsOnPwsm1 = new Dictionary<int, Modification> { { 2, mod } };
            var pwsm1 = new PeptideWithSetModifications(protein, new DigestionParams(), 1, 9,
                CleavageSpecificity.Full, "", 0, modsOnPwsm1, 0);   // FullSequence != BaseSequence
            var pwsm2 = new PeptideWithSetModifications(protein, new DigestionParams(), 1, 9,
                CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);

            var pg = new EngineLayer.ProteinGroup(
                new HashSet<IBioPolymer> { protein },
                new HashSet<IBioPolymerWithSetMods> { pwsm1, pwsm2 },
                new HashSet<IBioPolymerWithSetMods> { pwsm1, pwsm2 });

            // Branch 1: labels == null, DisplayModsOnPeptides == false → BaseSequence
            // The quant columns are dynamic, so a literal index no longer lands on a fixed column.
            // Resolve Unique Peptides from the header and read that.
            string[] headerColumns = pg.GetTabSeparatedHeader().Split('\t');
            int uniquePeptides = System.Array.IndexOf(headerColumns, "Unique Peptides");
            Assert.That(uniquePeptides, Is.GreaterThanOrEqualTo(0), "Unique Peptides column not found in the header.");

            pg.DisplayModsOnPeptides = false;
            pg.GetIdentifiedPeptidesOutput(null);
            var tsv1 = pg.ToString();
            string branch1 = tsv1.Split('\t')[uniquePeptides];
            Assert.That(branch1, Does.Contain(pwsm1.BaseSequence));
            Assert.That(branch1, Does.Not.Contain("["), "Base sequences carry no mod notation.");

            // Branch 2: labels == null, DisplayModsOnPeptides == true → FullSequence (includes mod)
            pg.DisplayModsOnPeptides = true;
            pg.GetIdentifiedPeptidesOutput(null);
            string branch2 = pg.ToString().Split('\t')[uniquePeptides];
            Assert.That(branch2, Does.Contain(pwsm1.FullSequence));
            Assert.That(branch2, Does.Contain("["), "Full sequences carry mod notation.");

            // SILAC branches: use an empty label list (labels != null)
            var labels = new List<SilacLabel>();

            // Branch 3: labels != null, DisplayModsOnPeptides == false → light BaseSequence
            pg.DisplayModsOnPeptides = false;
            Assert.DoesNotThrow(() => pg.GetIdentifiedPeptidesOutput(labels));
            string branch3 = pg.ToString().Split('\t')[uniquePeptides];
            Assert.That(branch3, Does.Contain(pwsm1.BaseSequence));
            Assert.That(branch3, Does.Not.Contain("["));

            // Branch 4: labels != null, DisplayModsOnPeptides == true → light FullSequence
            pg.DisplayModsOnPeptides = true;
            Assert.DoesNotThrow(() => pg.GetIdentifiedPeptidesOutput(labels));
            string branch4 = pg.ToString().Split('\t')[uniquePeptides];
            Assert.That(branch4, Does.Contain("["));
        }
        // The area split is what makes intensity occupancy a peak-area measure rather than a per-spectrum
        // one: summing the shares back over the PSMs that identified a form has to reconstitute the area
        // exactly once. Nothing else in the suite exercises this arithmetic directly.
        [Test]
        public static void SplitAreaAcrossPsmsReconstitutesTheAreaOnce()
        {
            var protein = new Protein("PEPTIDEK", "accession");
            var pwsm = new PeptideWithSetModifications(protein, new DigestionParams(), 1, 8,
                CleavageSpecificity.Full, "", 0, new Dictionary<int, Modification>(), 0);
            var scan = new Ms2ScanWithSpecificMass(new TestDataFile(pwsm).GetOneBasedScan(2), 100, 1, "f.mzML", new CommonParameters());

            List<SpectralMatch> FourPsms() => Enumerable.Range(0, 4)
                .Select(_ => (SpectralMatch)new PeptideSpectralMatch(pwsm, 0, 10, 0, scan, new CommonParameters(), new List<Omics.Fragmentation.MatchedFragmentIon>()))
                .ToList();

            var psms = FourPsms();
            PostSearchAnalysisTask.SplitAreaAcrossPsms(psms, 1000.0);
            Assert.That(psms.Select(p => p.QuantifiedIntensityShare), Is.All.EqualTo(250.0));
            Assert.That(psms.Sum(p => p.QuantifiedIntensityShare.Value), Is.EqualTo(1000.0).Within(1e-9));

            // A form that was identified but never quantified must contribute nothing, rather than
            // entering occupancy as a measured zero.
            foreach (double unquantified in new[] { 0.0, -1.0 })
            {
                var untouched = FourPsms();
                PostSearchAnalysisTask.SplitAreaAcrossPsms(untouched, unquantified);
                Assert.That(untouched.All(p => p.QuantifiedIntensityShare == null), Is.True, unquantified.ToString());
            }

            Assert.DoesNotThrow(() => PostSearchAnalysisTask.SplitAreaAcrossPsms(new List<SpectralMatch>(), 1000.0));
        }

    }
}

