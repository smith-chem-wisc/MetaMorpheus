using System;
using System.IO;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using GuiFunctions;
using GuiFunctions.MetaDraw;
using GuiFunctions.MetaDraw.AgentBridge;
using NUnit.Framework;
using Readers;

namespace Test.MetaDraw;

[TestFixture]
[NonParallelizable]
public class AgentSelectionTests
{
    private string ResultPath => Path.GetFullPath(Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData", "XCorrSearchTest_AllPSMs.psmtsv"));

    [SetUp]
    public void SetUp() => MetaDrawSettings.ResetSettings();

    [Test]
    public async Task Loader_AssignsCanonicalSourceByReferenceBeforeSorting()
    {
        var logic = new MetaDrawLogic();
        logic.SpectralMatchResultFilePaths.Add(ResultPath);
        var errors = await new MetaDrawDataLoader(logic).LoadPsmsAsync(false, CancellationToken.None);

        Assert.That(errors, Is.Not.Empty);
        Assert.That(errors, Is.All.StartsWith("Warning parsing"));
        Assert.That(logic.AllSpectralMatches, Is.Not.Empty);
        var actions = new MetaDrawAgentActions(logic, "loader-instance");
        Assert.That(actions.IdentityFor(logic.AllSpectralMatches[0]).ResultFilePath, Is.EqualTo(ResultPath));
    }

    [Test]
    public async Task TryDisplayPsm_RequiresExactSourceAndDoesNotChooseDuplicate()
    {
        var logic = new MetaDrawLogic();
        var psm = ReadVisiblePsm(ResultPath);
        logic.AllSpectralMatches.Add(psm);
        MetaDrawAgentActions.AssociateSource(logic, psm, ResultPath);
        logic.FilterPsms();
        var actions = new MetaDrawAgentActions(logic, "test-instance");

        var identity = actions.IdentityFor(psm);
        var displayed = actions.TryDisplayPsm(identity);
        Assert.That(displayed.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(displayed.Value, Is.EqualTo(displayed.State.Selected));

        identity.ResultFilePath = Path.Combine(Path.GetDirectoryName(ResultPath), "other.psmtsv");
        Assert.That(actions.TryDisplayPsm(identity).Status, Is.EqualTo(AgentStatusCode.NotFound));
    }

    [Test]
    public void FileActions_QueueLoadUnloadIncrementRevisionWithoutDeletingSource()
    {
        var logic = new MetaDrawLogic();
        var actions = new MetaDrawAgentActions(logic, "test-instance");
        var initial = actions.GetState().StateRevision;

        Assert.That(actions.QueueFile(ResultPath).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.LoadFile(ResultPath).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.UnloadFile(ResultPath).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(File.Exists(ResultPath), Is.True);
        Assert.That(actions.GetState().StateRevision, Is.GreaterThan(initial));
    }

    [Test]
    public void Filters_AreProcessScopedAndRefreshAllRegisteredWindows()
    {
        var first = new MetaDrawLogic();
        var second = new MetaDrawLogic();
        var firstActions = new MetaDrawAgentActions(first, "first");
        var secondActions = new MetaDrawAgentActions(second, "second");

        var result = firstActions.SetFilters(new AgentFilterSnapshot { MaxQValue = 0.5, Scope = "process" });
        Assert.That(result.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(result.Filter.Scope, Is.EqualTo("process"));
        Assert.That(secondActions.GetState().Filters.MaxQValue, Is.EqualTo(0.5));
        Assert.That(firstActions.GetState().StateRevision, Is.GreaterThan(0));
        Assert.That(secondActions.GetState().StateRevision, Is.GreaterThan(0));
    }

    [Test]
    public void TryDisplayPsm_UsesAbstractRenderCallback()
    {
        var logic = new MetaDrawLogic();
        var psm = ReadVisiblePsm(ResultPath);
        logic.AllSpectralMatches.Add(psm);
        MetaDrawAgentActions.AssociateSource(logic, psm, ResultPath);
        logic.FilterPsms();
        SpectrumMatchFromTsv rendered = null;
        var actions = new MetaDrawAgentActions(logic, "test-instance", (selected, _) => rendered = selected);

        var result = actions.TryDisplayPsm(actions.IdentityFor(psm));
        Assert.That(result.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(rendered, Is.SameAs(psm));
    }

    [Test]
    public void TryDisplayPsm_RenderFailureDoesNotPublishSelectionAndCanBeRetried()
    {
        var logic = new MetaDrawLogic();
        var psm = ReadVisiblePsm(ResultPath);
        logic.AllSpectralMatches.Add(psm);
        MetaDrawAgentActions.AssociateSource(logic, psm, ResultPath);
        logic.FilterPsms();
        bool failRender = true;
        using var actions = new MetaDrawAgentActions(logic, "render-failure", (_, _) =>
        {
            if (failRender)
                throw new InvalidOperationException("The spectra file could not be found for this PSM.");
        });
        var initial = actions.GetState();
        var identity = actions.IdentityFor(psm);

        var failed = actions.TryDisplayPsm(identity);

        Assert.That(failed.Status, Is.EqualTo(AgentStatusCode.Internal));
        Assert.That(failed.Message, Does.Contain("spectra file could not be found"));
        Assert.That(actions.GetState().Selected, Is.Null);
        Assert.That(actions.GetState().StateRevision, Is.EqualTo(initial.StateRevision));

        failRender = false;
        Assert.That(actions.TryDisplayPsm(identity).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.GetState().Selected.ResultFilePath, Is.EqualTo(ResultPath));
        Assert.That(actions.GetState().StateRevision, Is.EqualTo(initial.StateRevision + 1));
    }

    [Test]
    public void TryDisplayPsm_DistinguishesCrossSourceDuplicateFromSameSourceAmbiguity()
    {
        var secondPath = Path.Combine(TestContext.CurrentContext.WorkDirectory, "XCorrSearchTest_AllPSMs-copy.psmtsv");
        File.Copy(ResultPath, secondPath, true);
        try
        {
            var logic = new MetaDrawLogic();
            var first = ReadVisiblePsm(ResultPath);
            var duplicate = ReadVisiblePsm(ResultPath);
            var otherSource = ReadVisiblePsm(secondPath);
            logic.AllSpectralMatches.Add(first);
            logic.AllSpectralMatches.Add(duplicate);
            logic.AllSpectralMatches.Add(otherSource);
            MetaDrawAgentActions.AssociateSource(logic, first, ResultPath);
            MetaDrawAgentActions.AssociateSource(logic, duplicate, ResultPath);
            MetaDrawAgentActions.AssociateSource(logic, otherSource, secondPath);
            logic.FilterPsms();
            using var actions = new MetaDrawAgentActions(logic, "duplicate-instance");

            Assert.That(actions.TryDisplayPsm(actions.IdentityFor(otherSource)).Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(actions.TryDisplayPsm(actions.IdentityFor(first)).Status, Is.EqualTo(AgentStatusCode.Ambiguous));
        }
        finally
        {
            File.Delete(secondPath);
        }
    }

    [Test]
    public void TryDisplayPsm_ReturnsFilteredOutWhenMatchingRowIsHidden()
    {
        var logic = new MetaDrawLogic();
        var psm = SpectrumMatchTsvReader.ReadTsv(ResultPath, out _).First(match => match.DecoyContamTarget == "T" && match.QValue > 0.01);
        logic.AllSpectralMatches.Add(psm);
        MetaDrawAgentActions.AssociateSource(logic, psm, ResultPath);
        using var actions = new MetaDrawAgentActions(logic, "filtered-instance");
        var identity = actions.IdentityFor(psm);

        // With every filter open the row is shown, so only the q-value cut below can hide it.
        var open = actions.SetFilters(new AgentFilterSnapshot { MaxQValue = 1, IncludeDecoys = true, IncludeContaminants = true, IncludeAmbiguous = true });
        Assert.That(open.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.TryDisplayPsm(identity).Status, Is.EqualTo(AgentStatusCode.Ok));

        var strict = actions.SetFilters(new AgentFilterSnapshot { MaxQValue = 0.01, IncludeDecoys = true, IncludeContaminants = true, IncludeAmbiguous = true });
        Assert.That(strict.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(logic.AllSpectralMatches, Does.Contain(psm));
        Assert.That(logic.FilteredListOfPsms, Does.Not.Contain(psm));

        var hidden = actions.TryDisplayPsm(identity);
        Assert.That(hidden.Status, Is.EqualTo(AgentStatusCode.FilteredOut));
        Assert.That(hidden.Message, Is.EqualTo("The matching PSM is filtered out."));
        Assert.That(actions.GetState().Selected.ScanNumber, Is.EqualTo(identity.ScanNumber), "The earlier selection is kept.");
    }

    [Test]
    public void Dispose_UnregistersInstanceWithoutDeletingSource()
    {
        var logic = new MetaDrawLogic();
        var disposed = new MetaDrawAgentActions(logic, "disposed-instance");
        using var live = new MetaDrawAgentActions(new MetaDrawLogic(), "live-instance");
        var revision = disposed.GetState().StateRevision;
        disposed.Dispose();

        live.SetFilters(new AgentFilterSnapshot { MaxQValue = 0.5 });

        Assert.That(disposed.GetState().StateRevision, Is.EqualTo(revision));
        Assert.That(File.Exists(ResultPath), Is.True);
    }

    [Test]
    public void Filters_ExposeProcessScopeAndRejectInvalidQValues()
    {
        using var actions = new MetaDrawAgentActions(new MetaDrawLogic(), "filter-validation");
        Assert.That(actions.GetFilters().Filter.Scope, Is.EqualTo("process"));
        Assert.That(actions.SetFilters(new AgentFilterSnapshot { MaxQValue = double.NaN }).Status, Is.EqualTo(AgentStatusCode.InvalidInput));
        Assert.That(actions.SetFilters(new AgentFilterSnapshot { MaxQValue = 1.01 }).Status, Is.EqualTo(AgentStatusCode.InvalidInput));
        Assert.That(actions.SetFilters(new AgentFilterSnapshot { MaxQValue = 0.25, IncludeAmbiguous = false }).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.GetFilters().Filter.Scope, Is.EqualTo("process"));
    }

    [Test]
    public void SelectTab_AndSpecializedSelections_UseInjectedCallbacksAndAdvanceRevision()
    {
        AgentTabId selectedTab = default;
        string deconFile = null;
        int deconScan = 0;
        string chimeraFile = null;
        int chimeraMs1 = 0;
        int chimeraMs2 = 0;
        using var actions = new MetaDrawAgentActions(new MetaDrawLogic(), "tab-selection",
            selectTab: tab => { selectedTab = tab; return true; },
            selectDeconScan: (file, scan) => { deconFile = file; deconScan = scan; return true; },
            selectChimeraGroup: (file, ms1, ms2) => { chimeraFile = file; chimeraMs1 = ms1; chimeraMs2 = ms2; return true; });
        var initial = actions.GetState().StateRevision;

        Assert.That(actions.SelectTab(AgentTabId.DeconvolutionExploration).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.SelectDeconScan("sample", 12).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.SelectChimeraGroup("sample", 3, 12).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(selectedTab, Is.EqualTo(AgentTabId.DeconvolutionExploration));
        Assert.That(deconFile, Is.EqualTo("sample"));
        Assert.That(deconScan, Is.EqualTo(12));
        Assert.That(chimeraFile, Is.EqualTo("sample"));
        Assert.That(chimeraMs1, Is.EqualTo(3));
        Assert.That(chimeraMs2, Is.EqualTo(12));
        Assert.That(actions.GetState().StateRevision, Is.GreaterThan(initial));
    }

    [Test]
    public void FileActions_ValidatePathsAndUseDelegates()
    {
        var loadCalls = 0;
        var unloadCalls = 0;
        using var actions = new MetaDrawAgentActions(new MetaDrawLogic(), "file-delegates",
            loadFile: _ => { loadCalls++; return AgentStatusCode.Ok; },
            unloadFile: _ => { unloadCalls++; return AgentStatusCode.Ok; });

        Assert.That(actions.QueueFile(Path.Combine(Path.GetDirectoryName(ResultPath), "missing.psmtsv")).Status, Is.EqualTo(AgentStatusCode.NotFound));
        Assert.That(actions.QueueFile(ResultPath).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.LoadFile(ResultPath).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(actions.UnloadFile(Path.Combine(Path.GetDirectoryName(ResultPath), "other.psmtsv")).Status, Is.EqualTo(AgentStatusCode.NotFound));
        Assert.That(actions.UnloadFile(ResultPath).Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(loadCalls, Is.EqualTo(1));
        Assert.That(unloadCalls, Is.EqualTo(1));
        Assert.That(File.Exists(ResultPath), Is.True);
    }

    [Test]
    public async Task BatchFileActions_TrackKindsDelegateOnceAndRemainIdempotent()
    {
        var spectra = Path.Combine(TestContext.CurrentContext.WorkDirectory, "agent-input.mzML");
        var library = Path.Combine(TestContext.CurrentContext.WorkDirectory, "agent-input.msp");
        File.WriteAllText(spectra, string.Empty);
        File.WriteAllText(library, string.Empty);
        try
        {
            var queued = 0;
            var loaded = 0;
            var unloaded = 0;
            using var actions = new MetaDrawAgentActions(new MetaDrawLogic(), "batch-files",
                queueFiles: (_, _) => queued++,
                loadFiles: (_, _) => { loaded++; return Task.FromResult<AgentLoadResult>(AgentStatusCode.Ok); },
                unloadFiles: (_, _) => { unloaded++; return Task.FromResult<AgentLoadResult>(AgentStatusCode.Ok); });

            Assert.That(actions.QueueFile(spectra, "spectra").Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(actions.QueueFile(spectra, "spectra").Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(actions.QueueFile(library, "library").Status, Is.EqualTo(AgentStatusCode.Ok));
            var load = await actions.LoadFilesAsync(new[] { spectra, library });
            var repeatedLoad = await actions.LoadFilesAsync(new[] { spectra, library });
            var unload = await actions.UnloadFilesAsync(new[] { spectra, library });

            Assert.That(load.Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(repeatedLoad.Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(repeatedLoad.State.StateRevision, Is.EqualTo(load.State.StateRevision));
            Assert.That(unload.Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(queued, Is.EqualTo(2));
            Assert.That(loaded, Is.EqualTo(1));
            Assert.That(unloaded, Is.EqualTo(1));
            Assert.That(actions.GetState().Files, Is.Empty);
            Assert.That(File.Exists(spectra), Is.True);
            Assert.That(File.Exists(library), Is.True);
        }
        finally
        {
            File.Delete(spectra);
            File.Delete(library);
        }
    }

    [Test]
    public void QueueFiles_PreflightsWholeBatchBeforeInvokingQueueDelegate()
    {
        var queueCalls = 0;
        using var actions = new MetaDrawAgentActions(new MetaDrawLogic(), "atomic-queue", queueFiles: (_, _) => queueCalls++);
        var missing = Path.Combine(TestContext.CurrentContext.WorkDirectory, "missing-agent-file.mzML");

        var result = actions.QueueFiles(new[] { (ResultPath, "result"), (missing, "spectra") });

        Assert.That(result.Status, Is.EqualTo(AgentStatusCode.NotFound));
        Assert.That(queueCalls, Is.Zero);
        Assert.That(actions.GetState().Files, Is.Empty);
    }

    [Test]
    public void QueueFile_RecognizesOsmAndBrukerDirectoryInputs()
    {
        var osmPath = Path.Combine(TestContext.CurrentContext.TestDirectory, "Transcriptomics", "TestData", "AllOligos.osmtsv");
        var brukerPath = Path.Combine(TestContext.CurrentContext.WorkDirectory, "agent-input.d");
        Directory.CreateDirectory(brukerPath);
        try
        {
            Assume.That(File.Exists(osmPath), Is.True);
            using var actions = new MetaDrawAgentActions(new MetaDrawLogic(), "path-kinds");

            Assert.That(actions.QueueFile(osmPath).Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(actions.GetState().Files.Single(file => file.Path == Path.GetFullPath(osmPath)).Kind, Is.EqualTo("result"));
            Assert.That(actions.QueueFile(brukerPath, "spectra").Status, Is.EqualTo(AgentStatusCode.Ok));
            Assert.That(actions.GetState().Files.Single(file => file.Path == Path.GetFullPath(brukerPath)).Kind, Is.EqualTo("spectra"));
        }
        finally
        {
            Directory.Delete(brukerPath, true);
        }
    }

    private static SpectrumMatchFromTsv ReadVisiblePsm(string path)
    {
        return SpectrumMatchTsvReader.ReadTsv(path, out _).First(MetaDrawSettings.FilterAcceptsPsm);
    }
}
