using System;
using NUnit.Framework;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;
using Chemistry;
using EngineLayer;
using MassSpectrometry;
using Omics.Modifications;
using System.Linq;
using EngineLayer.DatabaseLoading;
using EngineLayer.FdrAnalysis;
using Nett;
using System.IO;
using TaskLayer;

namespace Test;

[TestFixture]
public class GptmdFilterTests
{
    // Helper to create a dummy PeptideWithSetModifications
    public static PeptideWithSetModifications DummyPeptide(bool isDecoy = false) => new("PEPTIDE", [], p: new Proteomics.Protein("PEPTIDE", "a", isDecoy: isDecoy));
    private static Modification DummyMod() => new("a", "a", "a", "a", DummyMotif(), "Anywhere.", null, 20);
    private static ModificationMotif DummyMotif() => ModificationMotif.TryGetMotif("X", out var motif) ? motif : null;
    // Helper to create a dummy SpectralMatch
    public static SpectralMatch DummySpectralMatch(double score = 5, int notch = 0, bool isDecoy=false) => new PeptideSpectralMatch(DummyPeptide(isDecoy), notch, score, 0,
        new Ms2ScanWithSpecificMass(
            new MsDataScan(new MzSpectrum(new double[] { 1 }, new double[] { 1 }, false), 0, 1, true,
                MassSpectrometry.Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap, double.NaN,
                null, null, "scan=1", double.NaN, null, null, double.NaN, null, DissociationType.AnyActivationType,
                0, null),
            (new Proteomics.AminoAcidPolymer.Peptide(DummyPeptide().BaseSequence).MonoisotopicMass + 21.981943)
            .ToMz(1), 1, "filepath", new CommonParameters())
        ,
        new(), new List<MatchedFragmentIon>())
    {
        PsmFdrInfo = new FdrInfo(), PeptideFdrInfo = new FdrInfo()
    };

    // Helper to create a dummy MatchedFragmentIon
    private MatchedFragmentIon CreateIon(FragmentationTerminus terminus, int fragmentNumber, int residuePosition)
    {
        var product = new Product(ProductType.b, terminus, 0, fragmentNumber, residuePosition, 0, 0);
        return new MatchedFragmentIon(product, 100, 100, 1);
    }

    [Test]
    public void ImprovedScoreFilter_Passes_ReturnsTrueIfNewScoreGreater()
    {
        var filter = new ImprovedScoreFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            newScore: 2.0,
            originalScore: 1.0,
            matchedIons: null,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("ImprovedScoreFilter"));
    }

    [Test]
    public void ImprovedScoreFilter_Passes_ReturnsFalseIfNewScoreNotGreater()
    {
        var filter = new ImprovedScoreFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            newScore: 1.0,
            originalScore: 2.0,
            matchedIons: null,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsFalseIfNoMatchedIons()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            matchedIons: null,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("DualDirectionalIonCoverageFilter"));
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsTrueIfBothDirectionsCovered()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 5, residuePosition: 5), // covers N-term
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 3)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsFalseIfOnlyOneDirectionCovered()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 3, residuePosition: 2)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfNoMatchedIons()
    {
        var filter = new FlankingIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            matchedIons: null,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("FlankingIonCoverageFilter"));
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsTrueIfBothFlanksCovered()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2), // left flank
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 4)  // right flank
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfOnlyLeftFlankCovered()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfOnlyRightFlankCovered()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 4)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [TestCase(FragmentationTerminus.C, 3)]
    [TestCase(FragmentationTerminus.ThreePrime, 3)]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseForTwoIonsAtSameCleavage(
        FragmentationTerminus cTerminus, int cResiduePosition)
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2),
            CreateIon(cTerminus, fragmentNumber: 5, residuePosition: cResiduePosition)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void ImprovedScoreFilter_Passes_ReturnsFalseIfScoresAreEqual()
    {
        var filter = new ImprovedScoreFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            newScore: 1.0,
            originalScore: 1.0,
            matchedIons: null,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsFalseIfEmptyMatchedIons()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            new List<MatchedFragmentIon>(),
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("DualDirectionalIonCoverageFilter"));
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_ReturnsTrueIfFivePrimeAndThreePrimeCovered()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.FivePrime, fragmentNumber: 4, residuePosition: 4), // N-term
            CreateIon(FragmentationTerminus.ThreePrime, fragmentNumber: 5, residuePosition: 1) // C-term
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfEmptyMatchedIons()
    {
        var filter = new FlankingIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            new List<MatchedFragmentIon>(),
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_ReturnsFalseIfBothFlanksAreSameIon()
    {
        var filter = new FlankingIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2), // left flank only
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 2)  // duplicate left flank
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
        Assert.That(IGptmdFilter.GetFilterTypeName(filter), Is.EqualTo("FlankingIonCoverageFilter"));
    }

    // In a 7-residue peptide, b_k breaks bond k and y_k breaks bond 7 - k (its residue position is 8 - k)
    [TestCase(7, FragmentationTerminus.C, 1, 7, true, TestName = "FlankingIonCoverageFilter_LastResidue_Y1Seen")]
    [TestCase(7, FragmentationTerminus.N, 6, 6, true, TestName = "FlankingIonCoverageFilter_LastResidue_BBeforeLastSeen")]
    [TestCase(7, FragmentationTerminus.C, 2, 6, false, TestName = "FlankingIonCoverageFilter_LastResidue_OnlyY2Seen")]
    [TestCase(1, FragmentationTerminus.N, 1, 1, true, TestName = "FlankingIonCoverageFilter_FirstResidue_B1Seen")]
    [TestCase(1, FragmentationTerminus.C, 6, 2, true, TestName = "FlankingIonCoverageFilter_FirstResidue_YAfterFirstSeen")]
    [TestCase(1, FragmentationTerminus.N, 2, 2, false, TestName = "FlankingIonCoverageFilter_FirstResidue_OnlyB2Seen")]
    public void FlankingIonCoverageFilter_FirstAndLastResidues_NeedOnlyTheFlankTheyHave(int site, FragmentationTerminus terminus,
        int fragmentNumber, int residuePosition, bool passes)
    {
        var ions = new List<MatchedFragmentIon> { CreateIon(terminus, fragmentNumber, residuePosition) };

        Assert.That(new FlankingIonCoverageFilter().Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, ions, site, 7, DummyMod()), Is.EqualTo(passes));
    }

    // In a 7-residue peptide, no b ion holds residue 7 and no y ion holds residue 1
    [TestCase(7, FragmentationTerminus.C, 3, 5, true, TestName = "DualDirectionalIonCoverageFilter_LastResidue_YSeen")]
    [TestCase(7, FragmentationTerminus.N, 6, 6, false, TestName = "DualDirectionalIonCoverageFilter_LastResidue_OnlyBSeen")]
    [TestCase(1, FragmentationTerminus.N, 3, 3, true, TestName = "DualDirectionalIonCoverageFilter_FirstResidue_BSeen")]
    [TestCase(1, FragmentationTerminus.C, 6, 2, false, TestName = "DualDirectionalIonCoverageFilter_FirstResidue_OnlyYSeen")]
    public void DualDirectionalIonCoverageFilter_FirstAndLastResidues_NeedOnlyTheDirectionThatCanCoverThem(int site, FragmentationTerminus terminus,
        int fragmentNumber, int residuePosition, bool passes)
    {
        var ions = new List<MatchedFragmentIon> { CreateIon(terminus, fragmentNumber, residuePosition) };

        Assert.That(new DualDirectionalIonCoverageFilter().Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, ions, site, 7, DummyMod()), Is.EqualTo(passes));
    }

    private static Modification NamedMod(string type, string idWithMotif) =>
        new(_originalId: idWithMotif, _modificationType: type, _locationRestriction: "Anywhere.", _monoisotopicMass: 1);

    [Test]
    public void GptmdFilterModifications_LimitedFilter_PassesEveryOtherModification()
    {
        var improvedScore = new ImprovedScoreFilter();
        var parameters = new GptmdParameters { GptmdFilters = [improvedScore, new FlankingIonCoverageFilter()] };
        parameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = [("Common Biological", "Citrullination on R")];

        var applied = parameters.GetFiltersAsApplied();

        // With no matched ion, Flanking fails every modification it judges
        Assert.That(applied[0], Is.SameAs(improvedScore));
        Assert.That(applied[1].Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, [], 3, 7, NamedMod("Common Biological", "Citrullination on R")), Is.False);
        Assert.That(applied[1].Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, [], 3, 7, NamedMod("Common Biological", "Hydroxylation on P")), Is.True);
    }

    [TestCase(false, TestName = "GptmdFilterModifications_FilterNotNamed_JudgesEveryModification")]
    [TestCase(true, TestName = "GptmdFilterModifications_FilterNamedWithNoModifications_JudgesEveryModification")]
    public void GptmdFilterModifications_ByDefault_FilterJudgesEveryModification(bool namedWithNoModifications)
    {
        var flanking = new FlankingIonCoverageFilter();
        var parameters = new GptmdParameters { GptmdFilters = [flanking] };
        if (namedWithNoModifications)
            parameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = [];

        Assert.That(parameters.GetFiltersAsApplied().Single(), Is.SameAs(flanking));
    }

    [Test]
    public void GptmdFilterModifications_SurviveWritingAndReadingTheTaskFile()
    {
        var task = new GptmdTask();
        task.GptmdParameters.GptmdFilters = [new ImprovedScoreFilter(), new FlankingIonCoverageFilter()];
        List<(string, string)> limitedTo = [("Common Biological", "Citrullination on R"), ("Common Biological", "Hydroxylation on P")];
        task.GptmdParameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = limitedTo;
        string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "GptmdFilterModifications.toml");

        Toml.WriteFile(task, path, MetaMorpheusTask.tomlConfig);
        var loaded = Toml.ReadFile<GptmdTask>(path, MetaMorpheusTask.tomlConfig);
        File.Delete(path);

        Assert.That(loaded.GptmdParameters.GptmdFilterModifications.Keys, Is.EquivalentTo(new[] { "FlankingIonCoverageFilter" }));
        Assert.That(loaded.GptmdParameters.GptmdFilterModifications["FlankingIonCoverageFilter"], Is.EqualTo(limitedTo));

        // a task file written before the setting existed limits no filter
        var older = Toml.ReadFile<GptmdTask>(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\ModificationAnalysis\GPTMDTaskconfig.toml"), MetaMorpheusTask.tomlConfig);
        Assert.That(older.GptmdParameters.GptmdFilterModifications, Is.Empty);
    }

    [Test]
    public void GptmdFilterModifications_NamesAreComparedIgnoringCase()
    {
        var parameters = new GptmdParameters { GptmdFilters = [new FlankingIonCoverageFilter()] };
        parameters.GptmdFilterModifications["flankingIonCoverageFilter"] = [("common biological", "CITRULLINATION ON R")];

        var applied = parameters.GetFiltersAsApplied().Single();

        Assert.That(applied.Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, [], 3, 7, NamedMod("Common Biological", "Citrullination on R")), Is.False);
        Assert.That(applied.Passes(DummyPeptide(), DummySpectralMatch(), 0, 0, [], 3, 7, NamedMod("Common Biological", "Hydroxylation on P")), Is.True);
        Assert.That(parameters.GetFilterLimitWarnings([NamedMod("Common Biological", "Citrullination on R")]), Is.Empty);
    }

    [Test]
    public void GptmdFilterLimitWarnings_NameEachLimitThatChangesNothing()
    {
        var parameters = new GptmdParameters { GptmdFilters = [new ImprovedScoreFilter(), new FlankingIonCoverageFilter()] };
        parameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = [("Common Biological", "Citrullination on R"), ("Common Biological", "Citrulination on R")];
        parameters.GptmdFilterModifications["DualDirectionalIonCoverageFilter"] = [("Common Biological", "Citrullination on R")];
        parameters.GptmdFilterModifications["UniDirectionalIonCoverageFilter"] = []; // no limit, so nothing to warn about

        var warnings = parameters.GetFilterLimitWarnings([NamedMod("Common Biological", "Citrullination on R"), NamedMod("Common Biological", "Hydroxylation on P")]);

        Assert.That(warnings, Is.EquivalentTo(new[]
        {
            "The GPTMD filter limit for FlankingIonCoverageFilter names Citrulination on R (Common Biological), which is not among the modifications this task tries, " +
                "so the filter judges nothing by that name. Names must match the task's GPTMD modifications (case is ignored).",
            "The GPTMD filter limit for DualDirectionalIonCoverageFilter changes nothing: this task does not turn that filter on. " +
                "Filters turned on: ImprovedScoreFilter, FlankingIonCoverageFilter."
        }));
        Assert.That(new GptmdParameters().GetFilterLimitWarnings([NamedMod("Common Biological", "Citrullination on R")]), Is.Empty);
    }

    // With the option on, the pass over the database's modifications judges UniProt's name for one the task tries
    [TestCase("4-hydroxyproline on P", true, false)]
    [TestCase("4-hydroxyproline on P", false, true)]
    [TestCase("4-hydroxyprolin on P", true, true)]
    [TestCase("Phosphoserine on S", true, true, Description = "a UniProt name, but of nothing this task tries")]
    public void GptmdFilterLimitWarnings_ADatabaseNameIsReportedOnlyWhereItJudgesNothing(string uniProtName, bool alternativeSites, bool warned)
    {
        var parameters = new GptmdParameters { GptmdFilters = [new FlankingIonCoverageFilter()], AddAlternativeSitesForDatabaseMods = alternativeSites };
        parameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = [("UniProt", uniProtName)];

        var tried = GlobalVariables.AllModsKnown.Where(m => m.ModificationType == "Common Biological" && m.IdWithMotif == "Hydroxylation on P").ToList();
        Assert.That(tried, Has.Count.EqualTo(1));
        Assert.That(parameters.GetFilterLimitWarnings(tried), Has.Count.EqualTo(warned ? 1 : 0));
    }

    // One tab between two modifications, or a comma, runs them together. Neither is dropped in silence: the piece is reported
    // when the file is read, and again by the limit, which then names nothing the task tries.
    [TestCase(@"Common Biological\tCitrullination on R\t\tCommon Biological\tHydroxylation on P", 0)]
    [TestCase(@"Common Biological\tCitrullination on R\tCommon Biological\tHydroxylation on P", 1)]
    [TestCase(@"Common Biological\tCitrullination on R, Common Biological\tHydroxylation on P", 1)]
    [TestCase(@"Citrullination on R\t\tCommon Biological\tHydroxylation on P", 1)]
    public void GptmdFilterModifications_ModificationsRunTogetherInTheTaskFileAreReported(string limit, int unreadable)
    {
        string path = Path.Combine(TestContext.CurrentContext.TestDirectory, "GptmdFilterModificationsRunTogether.toml");
        File.WriteAllText(path, "TaskType = \"Gptmd\"\n[GptmdParameters]\nGptmdFilters = \"FlankingIonCoverageFilter\"\n" +
            $"[GptmdParameters.GptmdFilterModifications]\nFlankingIonCoverageFilter = \"{limit}\"\n");
        var warned = new List<string>();
        EventHandler<StringEventArgs> listen = (_, e) => warned.Add(e.S);
        MetaMorpheusTask.WarnHandler += listen;
        GptmdTask task;
        try
        {
            task = Toml.ReadFile<GptmdTask>(path, MetaMorpheusTask.tomlConfig);
        }
        finally
        {
            MetaMorpheusTask.WarnHandler -= listen;
            File.Delete(path);
        }

        Assert.That(warned, Has.Count.EqualTo(unreadable));
        Assert.That(warned, Has.All.StartsWith("A modification list in the task file cannot be read at \"").And.All.Contains("Citrullination on R"));
        var warnings = task.GptmdParameters.GetFilterLimitWarnings([NamedMod("Common Biological", "Citrullination on R"), NamedMod("Common Biological", "Hydroxylation on P")]);
        Assert.That(warnings, Has.Count.EqualTo(unreadable));
    }

    // The limit has to reach the engine through the task: Flanking limited to one modification lets through sites it rejects when it judges all
    [Test]
    public void GptmdTask_AppliesTheFilterLimits()
    {
        string[] SitesAdded(params (string, string)[] limitedTo)
        {
            var task = new GptmdTask();
            task.GptmdParameters.GptmdFilters = [new ImprovedScoreFilter(), new FlankingIonCoverageFilter()];
            task.GptmdParameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = limitedTo.ToList();
            string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "GptmdTaskFilterLimits");
            Directory.CreateDirectory(outputFolder);
            try
            {
                task.RunTask(outputFolder, [new DbForTask(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\hela_snip_for_unitTest.fasta"), false)],
                    [Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\TaGe_SA_HeLa_04_subset_longestSeq.mzML")], "test");
                return UsefulProteomicsDatabases.ProteinDbLoader.LoadProteinXML(Path.Combine(outputFolder, "hela_snip_for_unitTestGPTMD.xml"), true,
                        UsefulProteomicsDatabases.DecoyType.None, GlobalVariables.AllModsKnown, false, [], out _)
                    .SelectMany(p => p.OneBasedPossibleLocalizedModifications.SelectMany(site => site.Value.Select(mod => $"{p.Accession} {site.Key} {mod.IdWithMotif}")))
                    .ToArray();
            }
            finally
            {
                Directory.Delete(outputFolder, true);
            }
        }

        var judgingAll = SitesAdded();
        var limited = SitesAdded(("Common Artifact", "Deamidation on N"));

        Assert.That(judgingAll, Is.Not.Empty);
        Assert.That(limited, Is.SupersetOf(judgingAll));
        Assert.That(limited, Has.Length.GreaterThan(judgingAll.Length));
    }

    [Test]
    public void GptmdFilterLimitWarnings_WithNoFilterTurnedOn_SayNone()
    {
        var parameters = new GptmdParameters { GptmdFilters = [] };
        parameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = [("Common Biological", "Citrullination on R")];

        Assert.That(parameters.GetFilterLimitWarnings([]).Single(), Does.EndWith("Filters turned on: none."));
    }

    [Test]
    public void GptmdFilterLimitWarnings_AreWarnedAndWrittenToResults()
    {
        var task = new GptmdTask();
        task.GptmdParameters.GptmdFilters = [new FlankingIonCoverageFilter()];
        task.GptmdParameters.GptmdFilterModifications["FlankingIonCoverageFilter"] = [("Common Biological", "Citrulination on R")];
        string outputFolder = Path.Combine(TestContext.CurrentContext.TestDirectory, "GptmdFilterLimitWarnings");
        Directory.CreateDirectory(outputFolder);
        var warned = new List<string>();
        EventHandler<StringEventArgs> listen = (_, e) => warned.Add(e.S);
        MetaMorpheusTask.WarnHandler += listen;
        try
        {
            task.RunTask(outputFolder, [new DbForTask(Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\smalldb.fasta"), false)],
                [Path.Combine(TestContext.CurrentContext.TestDirectory, @"TestData\SmallCalibratible_Yeast.mzML")], "test");
        }
        finally
        {
            MetaMorpheusTask.WarnHandler -= listen;
        }

        const string expected = "The GPTMD filter limit for FlankingIonCoverageFilter names Citrulination on R (Common Biological), which is not among";
        Assert.That(warned, Has.Exactly(1).StartsWith(expected));
        Assert.That(File.ReadAllText(Path.Combine(outputFolder, "results.txt")), Does.Contain(expected));
        Directory.Delete(outputFolder, true);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsFalseIfNoMatchedIons()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            matchedIons: null,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsFalseIfEmptyMatchedIons()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            new List<MatchedFragmentIon>(),
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromNTerm()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 4, residuePosition: 3) // covers N-term, residuePosition >= site
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromCTerm()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.C, fragmentNumber: 5, residuePosition: 3)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromFivePrime()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.FivePrime, fragmentNumber: 5, residuePosition: 4) // covers N-term, residuePosition >= site
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsTrueIfCoveredFromThreePrime()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.ThreePrime, fragmentNumber: 5, residuePosition: 3)
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.True);
    }

    [Test]
    public void UniDirectionalIonCoverageFilter_Passes_ReturnsFalseIfNeitherDirectionCovered()
    {
        var filter = new UniDirectionalIonCoverageFilter();
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 2, residuePosition: 1), // residuePosition < site, not covered
            CreateIon(FragmentationTerminus.C, fragmentNumber: 4, residuePosition: 5)  // residuePosition >= site, not covered
        };

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 3,
            peptideLength: 7,
            DummyMod());

        Assert.That(result, Is.False);
    }

    [Test]
    public void DualDirectionalIonCoverageFilter_Passes_NTerminalAcetylation_PassesWithOneDirection()
    {
        var filter = new DualDirectionalIonCoverageFilter();
        // Only N-term ion present
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 1, residuePosition: 1)
        };
        var nTermAcetyl = GlobalVariables.AllModsKnown.First(p => p.IdWithMotif.Contains("Acetylation") && p.LocationRestriction.Contains("terminal"));

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            nTermAcetyl);

        Assert.That(result, Is.True);
    }

    [Test]
    public void FlankingIonCoverageFilter_Passes_NTerminalAcetylation_PassesWithOneFlank()
    {
        var filter = new FlankingIonCoverageFilter();

        // Only right flank present (site-1)
        var ions = new List<MatchedFragmentIon>
        {
            CreateIon(FragmentationTerminus.N, fragmentNumber: 1, residuePosition: 1)
        };

        // N-terminal acetylation mod with "terminal" in LocationRestriction
        var nTermAcetyl = GlobalVariables.AllModsKnown.First(p => p.IdWithMotif.Contains("Acetylation") && p.LocationRestriction.Contains("terminal"));

        bool result = filter.Passes(
            DummyPeptide(),
            DummySpectralMatch(),
            0, 0,
            ions,
            peptideOneBasedModSite: 1,
            peptideLength: 7,
            nTermAcetyl);

        Assert.That(result, Is.True);
    }
}

