using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;
using GuiFunctions;
using GuiFunctions.MetaDraw;
using GuiFunctions.MetaDraw.AgentBridge;
using NUnit.Framework;
using Readers;

namespace Test.MetaDraw;

/// <summary>
/// Regression tests for problems found by running the bridge against real MetaDraw windows:
/// loads that were reported as failures, PSMs listed twice, a source table that only grew,
/// a filter report that did not match what MetaDraw applied, and a start-up that could throw.
/// </summary>
[TestFixture]
[NonParallelizable]
public class AgentLoadAndFilterTests
{
    private const string LoadedRun = "sliced_b6";
    private const string MissingRun = "run_without_spectra";
    private const string MissingSpectraNotice = "were not loaded because this spectra file was not found";

    private string ResultPath => Path.GetFullPath(Path.Combine(TestContext.CurrentContext.TestDirectory, "TestData", "XCorrSearchTest_AllPSMs.psmtsv"));
    private string _directory;

    [SetUp]
    public void SetUp()
    {
        MetaDrawSettings.ResetSettings();
        _directory = Path.Combine(Path.GetTempPath(), "MetaDrawAgentLoadAndFilterTests", Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_directory);
    }

    [TearDown]
    public void TearDown()
    {
        MetaDrawSettings.ResetSettings();
        try
        {
            if (Directory.Exists(_directory))
                Directory.Delete(_directory, recursive: true);
        }
        catch (IOException)
        {
        }
    }

    #region Loading result files

    [Test]
    public async Task Loader_ReadingTheSameResultFileAgain_ReplacesItsPsmsInsteadOfAddingThemTwice()
    {
        MetaDrawLogic logic = new MetaDrawLogic();
        logic.SpectralMatchResultFilePaths.Add(ResultPath);
        MetaDrawDataLoader loader = new MetaDrawDataLoader(logic);

        await loader.LoadPsmsAsync(false, CancellationToken.None);
        int psms = logic.AllSpectralMatches.Count;
        int grouped = logic.SpectralMatchesGroupedByFile[LoadedRun].Count;
        await loader.LoadPsmsAsync(false, CancellationToken.None);

        Assert.That(psms, Is.GreaterThan(0));
        Assert.That(logic.AllSpectralMatches, Has.Count.EqualTo(psms));
        Assert.That(logic.SpectralMatchesGroupedByFile[LoadedRun], Has.Count.EqualTo(grouped));
        Assert.That(logic.SpectralMatchSourcePaths, Has.Count.EqualTo(psms));
    }

    [Test]
    public async Task Loader_AddingASecondResultFile_KeepsEveryPsmOfTheFirstDisplayable()
    {
        ShowEverything();
        string second = Path.Combine(_directory, "second.psmtsv");
        File.Copy(ResultPath, second);
        MetaDrawLogic logic = new MetaDrawLogic();
        MetaDrawDataLoader loader = new MetaDrawDataLoader(logic);
        using MetaDrawAgentActions actions = new MetaDrawAgentActions(logic, "second-result-file");

        logic.SpectralMatchResultFilePaths.Add(ResultPath);
        await loader.LoadPsmsAsync(false, CancellationToken.None);
        int firstFilePsms = logic.AllSpectralMatches.Count;
        SelectedPsmIdentity fromFirstFile = actions.IdentityFor(logic.AllSpectralMatches[0]);

        // The window loads a newly queued file by reading every queued file again.
        logic.SpectralMatchResultFilePaths.Add(second);
        await loader.LoadPsmsAsync(false, CancellationToken.None);

        Assert.That(logic.AllSpectralMatches, Has.Count.EqualTo(2 * firstFilePsms));
        Assert.That(logic.SpectralMatchSourcePaths.Values.Count(path => path == ResultPath), Is.EqualTo(firstFilePsms));
        Assert.That(logic.SpectralMatchSourcePaths.Values.Count(path => path == second), Is.EqualTo(firstFilePsms));
        Assert.That(actions.TryDisplayPsm(fromFirstFile).Status, Is.EqualTo(AgentStatusCode.Ok),
            "A PSM of the first file must not become ambiguous when a second file is loaded.");
    }

    [Test]
    public async Task Loader_RecordsASourceOnlyForPsmsItKeeps()
    {
        MetaDrawLogic logic = new MetaDrawLogic();
        logic.SpectralMatchResultFilePaths.Add(ResultPath);

        // Spectra are required and none are queued, so every PSM is skipped.
        List<string> messages = await new MetaDrawDataLoader(logic).LoadPsmsAsync(true, CancellationToken.None);

        Assert.That(logic.AllSpectralMatches, Is.Empty);
        Assert.That(logic.SpectralMatchSourcePaths, Is.Empty);
        Assert.That(messages, Has.Some.Contains(MissingSpectraNotice));
    }

    [Test]
    public async Task ClearingPsms_ClearsTheirSources_HoweverOftenFilesAreLoaded()
    {
        MetaDrawLogic logic = new MetaDrawLogic();
        MetaDrawDataLoader loader = new MetaDrawDataLoader(logic);

        for (int round = 0; round < 3; round++)
        {
            logic.SpectralMatchResultFilePaths.Add(ResultPath);
            await loader.LoadPsmsAsync(false, CancellationToken.None);
            Assert.That(logic.SpectralMatchSourcePaths, Has.Count.EqualTo(logic.AllSpectralMatches.Count), $"round {round}");
            Assert.That(logic.SpectralMatchSourcePaths, Is.Not.Empty);

            // What the Reset buttons and closing the window do for PSMs.
            logic.CleanUpPSMFiles();
            Assert.That(logic.AllSpectralMatches, Is.Empty);
            Assert.That(logic.SpectralMatchSourcePaths, Is.Empty, $"round {round}");
        }
    }

    [Test]
    public void LoadFiles_StartsFromAnEmptySourceTable()
    {
        MetaDrawLogic logic = new MetaDrawLogic();
        SpectrumMatchFromTsv stale = SpectrumMatchTsvReader.ReadTsv(ResultPath, out _).First();
        logic.AllSpectralMatches.Add(stale);
        MetaDrawAgentActions.AssociateSource(logic, stale, ResultPath);

        logic.LoadFiles(loadSpectra: false, loadPsms: false);

        Assert.That(logic.AllSpectralMatches, Is.Empty);
        Assert.That(logic.SpectralMatchSourcePaths, Is.Empty);
    }

    #endregion

    #region Deciding whether a load succeeded

    [Test]
    public async Task EvaluateLoad_WhenSomePsmsLackTheirSpectraFile_SucceedsAndPassesTheNoticeOn()
    {
        // One search over two runs, of which the caller gave the spectra file of only one.
        string result = WriteResultWithHalfTheRowsFromAnotherRun();
        MetaDrawLogic logic = new MetaDrawLogic();
        logic.SpectralMatchResultFilePaths.Add(result);
        logic.SpectraFilePaths.Add(Path.Combine(_directory, LoadedRun + ".mzML"));

        List<string> messages = await new MetaDrawDataLoader(logic).LoadPsmsAsync(true, CancellationToken.None);
        AgentLoadResult outcome = MetaDrawAgentActions.EvaluateLoad(logic, new[] { result }, messages);

        Assert.That(messages, Has.Some.Contains(MissingSpectraNotice));
        Assert.That(logic.AllSpectralMatches, Is.Not.Empty);
        Assert.That(logic.AllSpectralMatches.Select(psm => psm.FileNameWithoutExtension).Distinct(), Is.EqualTo(new[] { LoadedRun }));
        Assert.That(outcome.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(outcome.Message, Does.Contain(MissingRun).And.Contain(MissingSpectraNotice));
    }

    [Test]
    public async Task EvaluateLoad_WhenNothingFromARequestedResultFileLoaded_FailsAndSaysWhy()
    {
        MetaDrawLogic logic = new MetaDrawLogic();
        logic.SpectralMatchResultFilePaths.Add(ResultPath);

        List<string> messages = await new MetaDrawDataLoader(logic).LoadPsmsAsync(true, CancellationToken.None);
        AgentLoadResult outcome = MetaDrawAgentActions.EvaluateLoad(logic, new[] { ResultPath }, messages);

        Assert.That(outcome.Status, Is.EqualTo(AgentStatusCode.LoadFailed));
        Assert.That(outcome.Message, Does.StartWith($"Not loaded: {ResultPath}."));
        Assert.That(outcome.Message, Does.Contain(MissingSpectraNotice));
    }

    [Test]
    public void EvaluateLoad_JudgesEachKindOfFileByWhatIsLoaded()
    {
        MetaDrawLogic logic = new MetaDrawLogic();
        string spectra = Path.Combine(_directory, "run.mzML");
        string library = Path.Combine(_directory, "library.msp");
        string prose = Path.Combine(_directory, "AutoGeneratedManuscriptProse.txt");

        // Nothing is loaded yet.
        AgentLoadResult nothing = MetaDrawAgentActions.EvaluateLoad(logic, new[] { spectra, library, prose, ResultPath }, null);
        Assert.That(nothing.Status, Is.EqualTo(AgentStatusCode.LoadFailed));
        Assert.That(nothing.Message, Is.EqualTo($"Not loaded: {spectra}, {library}, {ResultPath}."),
            "Prose is never the reason a load fails; with no notices the message is the list alone.");

        // The loader files a spectra file under its name without the extension.
        logic.MsDataFiles.Add("run", null);
        Assert.That(MetaDrawAgentActions.EvaluateLoad(logic, new[] { spectra, spectra.ToUpperInvariant() }, Array.Empty<string>()),
            Is.EqualTo(new AgentLoadResult(AgentStatusCode.Ok)));
        Assert.That(MetaDrawAgentActions.EvaluateLoad(logic, new[] { spectra, library }, Array.Empty<string>()).Status,
            Is.EqualTo(AgentStatusCode.LoadFailed), "A library that was not read is not loaded.");
    }

    [Test]
    public void EvaluateLoad_ForALibrary_BelievesTheLoadersOwnMessage()
    {
        string library = Path.Combine(_directory, "library.msp");
        File.WriteAllText(library, string.Empty);
        MetaDrawLogic logic = new MetaDrawLogic { SpectralLibrary = new Readers.SpectralLibrary.SpectralLibrary(new List<string> { library }) };
        try
        {
            Assert.That(MetaDrawAgentActions.EvaluateLoad(logic, new[] { library }, new[] { "  ", null }),
                Is.EqualTo(new AgentLoadResult(AgentStatusCode.Ok)), "Blank messages are not notices.");

            AgentLoadResult failed = MetaDrawAgentActions.EvaluateLoad(logic, new[] { library }, new[] { "Problem loading spectral library: bad header" });
            Assert.That(failed.Status, Is.EqualTo(AgentStatusCode.LoadFailed));
            Assert.That(failed.Message, Does.Contain(library).And.Contain("bad header"));
        }
        finally
        {
            logic.SpectralLibrary.CloseConnections();
        }
    }

    [Test]
    public void EvaluateLoad_WithNothingRequested_OnlyPassesNoticesOn()
    {
        MetaDrawLogic logic = new MetaDrawLogic();

        Assert.That(MetaDrawAgentActions.EvaluateLoad(logic, null, null), Is.EqualTo(new AgentLoadResult(AgentStatusCode.Ok)));
        AgentLoadResult noticed = MetaDrawAgentActions.EvaluateLoad(logic, Array.Empty<string>(), new[] { "first", "second" });
        Assert.That(noticed.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(noticed.Message, Is.EqualTo("first" + Environment.NewLine + "second"));
        Assert.That(() => MetaDrawAgentActions.EvaluateLoad(null, null, null), Throws.ArgumentNullException);
    }

    [Test]
    public async Task LoadAndUnload_ReturnTheWindowsNoticesWhetherTheySucceedOrFail()
    {
        string spectra = Path.Combine(_directory, "run.mzML");
        File.WriteAllText(spectra, string.Empty);
        AgentLoadResult loadAnswer = new AgentLoadResult(AgentStatusCode.LoadFailed, "Not loaded: run.mzML.");
        AgentLoadResult unloadAnswer = new AgentLoadResult(AgentStatusCode.Internal, "The window is busy.");
        using MetaDrawAgentActions actions = new MetaDrawAgentActions(new MetaDrawLogic(), "notices",
            loadFiles: (_, _) => Task.FromResult(loadAnswer),
            unloadFiles: (_, _) => Task.FromResult(unloadAnswer));
        Assert.That(actions.QueueFile(spectra, "spectra").Status, Is.EqualTo(AgentStatusCode.Ok));

        AgentActionResult<AgentFileSnapshot[]> failedLoad = await actions.LoadFilesAsync(new[] { spectra });
        Assert.That(failedLoad.Status, Is.EqualTo(AgentStatusCode.LoadFailed));
        Assert.That(failedLoad.Message, Is.EqualTo("Not loaded: run.mzML."));
        Assert.That(actions.GetState().LoadedFiles, Is.Empty);

        loadAnswer = new AgentLoadResult(AgentStatusCode.Ok, "12 PSMs from other_run " + MissingSpectraNotice);
        AgentActionResult<AgentFileSnapshot[]> load = await actions.LoadFilesAsync(new[] { spectra });
        Assert.That(load.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(load.Message, Is.EqualTo(loadAnswer.Message));
        Assert.That(actions.GetState().LoadedFiles, Is.EqualTo(new[] { spectra }));

        AgentActionResult<AgentFileSnapshot[]> failedUnload = await actions.UnloadFilesAsync(new[] { spectra });
        Assert.That(failedUnload.Status, Is.EqualTo(AgentStatusCode.Internal));
        Assert.That(failedUnload.Message, Is.EqualTo("The window is busy."));
        Assert.That(actions.GetState().LoadedFiles, Is.EqualTo(new[] { spectra }));

        unloadAnswer = new AgentLoadResult(AgentStatusCode.Ok, "3 PSMs lost their spectra file.");
        AgentActionResult<AgentFileSnapshot[]> unload = await actions.UnloadFilesAsync(new[] { spectra });
        Assert.That(unload.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(unload.Message, Is.EqualTo(unloadAnswer.Message));
        Assert.That(actions.GetState().Files, Is.Empty);
    }

    [TestCase("AllPSMs.psmtsv", "result")]
    [TestCase("AllOSMs.osmtsv", "result")]
    [TestCase("AllOSMs.OSMTSV", "result")]
    [TestCase("table.tsv", "result")]
    [TestCase("library.msp", "library")]
    [TestCase("library.msl", "library")]
    [TestCase("AutoGeneratedManuscriptProse.txt", "prose")]
    [TestCase("run.mzML", "spectra")]
    [TestCase("run.raw", "spectra")]
    public void InferKind_ClassesAFileByItsExtension(string fileName, string expected)
    {
        Assert.That(MetaDrawAgentActions.InferKind(Path.Combine(_directory, fileName)), Is.EqualTo(expected));
    }

    #endregion

    #region Filters

    [Test]
    public void GetFilters_ReportsWhatMetaDrawAppliesNow_IncludingChangesMadeOutsideTheBridge()
    {
        using MetaDrawAgentActions actions = new MetaDrawAgentActions(new MetaDrawLogic(), "filters-live");

        // MetaDraw's own default is no ambiguity filter.
        AgentFilterSnapshot fresh = actions.GetFilters().Filter;
        Assert.That(fresh.IncludeAmbiguous, Is.True);
        Assert.That(fresh.AmbiguityFilter, Is.EqualTo("No Filter"));
        Assert.That(fresh.MaxQValue, Is.EqualTo(MetaDrawSettings.QValueFilter));

        // What the settings window does.
        MetaDrawSettings.QValueFilter = 0.2;
        MetaDrawSettings.ShowDecoys = true;
        MetaDrawSettings.ShowContaminants = false;
        MetaDrawSettings.AmbiguityFilter = "2A";

        foreach (AgentFilterSnapshot seen in new[] { actions.GetFilters().Filter, actions.GetState().Filters })
        {
            Assert.That(seen.MaxQValue, Is.EqualTo(0.2));
            Assert.That(seen.IncludeDecoys, Is.True);
            Assert.That(seen.IncludeContaminants, Is.False);
            Assert.That(seen.IncludeAmbiguous, Is.False);
            Assert.That(seen.AmbiguityFilter, Is.EqualTo("2A"));
            Assert.That(seen.Scope, Is.EqualTo("process"));
        }
    }

    [TestCase("No Filter")]
    [TestCase("1")]
    [TestCase("2A")]
    [TestCase("5")]
    public void SetFilters_WithTheValuesGetFiltersReported_ChangesNothing(string ambiguityFilter)
    {
        MetaDrawSettings.AmbiguityFilter = ambiguityFilter;
        using MetaDrawAgentActions actions = new MetaDrawAgentActions(new MetaDrawLogic(), "filters-round-trip");
        AgentFilterSnapshot before = actions.GetFilters().Filter;

        AgentActionResult<AgentFilterSnapshot> set = actions.SetFilters(before);

        Assert.That(set.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(MetaDrawSettings.AmbiguityFilter, Is.EqualTo(ambiguityFilter));
        Assert.That(set.Filter.AmbiguityFilter, Is.EqualTo(ambiguityFilter));
        Assert.That(set.Filter.IncludeAmbiguous, Is.EqualTo(before.IncludeAmbiguous));
        Assert.That(set.Filter.MaxQValue, Is.EqualTo(before.MaxQValue));
        Assert.That(set.Filter.IncludeDecoys, Is.EqualTo(before.IncludeDecoys));
        Assert.That(set.Filter.IncludeContaminants, Is.EqualTo(before.IncludeContaminants));
    }

    [TestCase("No Filter", false, "1")]
    [TestCase("No Filter", true, "No Filter")]
    [TestCase("2A", true, "No Filter")]
    [TestCase("2A", false, "2A")]
    [TestCase("1", false, "1")]
    public void SetFilters_ChangesTheAmbiguityLevelOnlyWhenAskedForTheOtherState(string current, bool includeAmbiguous, string expected)
    {
        MetaDrawSettings.AmbiguityFilter = current;
        using MetaDrawAgentActions actions = new MetaDrawAgentActions(new MetaDrawLogic(), "filters-ambiguity");

        AgentActionResult<AgentFilterSnapshot> set = actions.SetFilters(new AgentFilterSnapshot
        {
            MaxQValue = 0.01, IncludeDecoys = false, IncludeContaminants = true, IncludeAmbiguous = includeAmbiguous,
            AmbiguityFilter = "5" // reported by get_filters only; never applied
        });

        Assert.That(set.Status, Is.EqualTo(AgentStatusCode.Ok));
        Assert.That(MetaDrawSettings.AmbiguityFilter, Is.EqualTo(expected));
        Assert.That(set.Filter.AmbiguityFilter, Is.EqualTo(expected));
        Assert.That(set.Filter.IncludeAmbiguous, Is.EqualTo(expected == "No Filter"));
    }

    [Test]
    public void FilterSnapshotJson_CarriesTheAmbiguityLevelWhenThereIsOne()
    {
        AgentFilterSnapshot reported = new AgentFilterSnapshot { MaxQValue = 0.01, IncludeContaminants = true, AmbiguityFilter = "2A" };

        JsonElement json = JsonSerializer.SerializeToElement(reported);
        AgentFilterSnapshot read = json.Deserialize<AgentFilterSnapshot>();
        JsonElement withoutLevel = JsonSerializer.SerializeToElement(new AgentFilterSnapshot { MaxQValue = 0.01 });

        Assert.That(json.GetProperty("ambiguityFilter").GetString(), Is.EqualTo("2A"));
        Assert.That(read.AmbiguityFilter, Is.EqualTo("2A"));
        Assert.That(read.IncludeContaminants, Is.True);
        Assert.That(withoutLevel.TryGetProperty("ambiguityFilter", out _), Is.False);
    }

    #endregion

    #region Starting the bridge

    [Test]
    public async Task TryStart_WhenTheRegistryFolderCannotBeCreated_ReportsTheFailureInsteadOfThrowing()
    {
        // A file where the registry folder should be: what a broken profile folder looks like.
        string blocked = Path.Combine(_directory, "instances");
        File.WriteAllText(blocked, "not a folder");
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) => Task.FromResult(new AgentReply { Id = request.Id, Ok = true }),
            new MetaDrawInstanceRegistry(blocked));

        bool started = server.TryStart(out Exception failure);

        Assert.That(started, Is.False);
        Assert.That(failure, Is.InstanceOf<IOException>());
        Assert.That(server.IsRunning, Is.False);
        Assert.That(File.ReadAllText(blocked), Is.EqualTo("not a folder"));
        Assert.That(async () => await server.DisposeAsync(), Throws.Nothing);
    }

    [Test]
    public async Task TryStart_WhenNothingIsInTheWay_StartsTheServer()
    {
        string registry = Path.Combine(_directory, "registry");
        MetaDrawPipeServer server = new MetaDrawPipeServer(
            (request, _) => Task.FromResult(new AgentReply { Id = request.Id, Ok = true }),
            new MetaDrawInstanceRegistry(registry));
        try
        {
            bool started = server.TryStart(out Exception failure);

            Assert.That(started, Is.True);
            Assert.That(failure, Is.Null);
            Assert.That(server.IsRunning, Is.True);
            Assert.That(Directory.GetFiles(registry), Has.Length.EqualTo(1));
        }
        finally
        {
            await server.DisposeAsync();
        }
        Assert.That(Directory.GetFiles(registry), Is.Empty);
    }

    #endregion

    private static void ShowEverything()
    {
        MetaDrawSettings.QValueFilter = 1;
        MetaDrawSettings.ShowDecoys = true;
        MetaDrawSettings.ShowContaminants = true;
        MetaDrawSettings.AmbiguityFilter = "No Filter";
    }

    /// <summary>A copy of the result table in which every second PSM belongs to a run whose spectra file is not given.</summary>
    private string WriteResultWithHalfTheRowsFromAnotherRun()
    {
        string[] lines = File.ReadAllLines(ResultPath);
        for (int row = 2; row < lines.Length; row += 2)
        {
            Assert.That(lines[row], Does.StartWith(LoadedRun + "\t"));
            lines[row] = MissingRun + lines[row].Substring(LoadedRun.Length);
        }

        string path = Path.Combine(_directory, "TwoRuns_AllPSMs.psmtsv");
        File.WriteAllLines(path, lines);
        return path;
    }
}
