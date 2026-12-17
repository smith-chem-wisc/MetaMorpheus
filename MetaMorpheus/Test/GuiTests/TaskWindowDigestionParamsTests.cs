using EngineLayer;
using GuiFunctions.Util;
using Nett;
using NUnit.Framework;
using Omics.Digestion;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Reflection;
using TaskLayer;
using Transcriptomics.Digestion;

namespace Test.GuiTests
{
    /// <summary>
    /// What the task windows save for the digestion settings they do not show.
    /// </summary>
    /// <remarks>
    /// <para><b>The bug this guards.</b> Each task window builds a new <see cref="DigestionParams"/> on save from its own
    /// controls. Every constructor argument a window did not pass fell back to its constructor default, so opening a task and
    /// pressing Save changed the search without a word:</para>
    /// <list type="bullet">
    /// <item><description>every window reset <see cref="DigestionParams.RespectCleavageBlockingModifications"/> to false
    /// (no window had a control for it);</description></item>
    /// <item><description>the crosslink window reset <see cref="DigestionParams.MaxModsForPeptide"/> to 2 (it has no control
    /// for it);</description></item>
    /// <item><description>the calibration window showed the loaded <see cref="DigestionParams.InitiatorMethionineBehavior"/>
    /// in its combo box but saved Variable whatever the box said;</description></item>
    /// <item><description>the calibration, GPTMD, glyco and crosslink windows reset
    /// <see cref="DigestionParams.GeneratehUnlabeledProteinsForSilac"/> to true;</description></item>
    /// <item><description>every window reset KeepNGlycopeptide and KeepOGlycopeptide to false (no window shows them; mzLib
    /// digests a protein into only its peptides with a glycosylation motif when one is set).</description></item>
    /// </list>
    /// <para><b>What the windows do now.</b> Each passes <see cref="TaskWindowDigestionParams.ForSave"/> only the values its
    /// controls show, and every other setting comes from the loaded task. The WPF windows cannot be referenced from this test
    /// project, so <see cref="WindowSaves"/> repeats each window's call. <b>Keep the two in step</b>: a window that starts
    /// showing a setting passes it in both places.</para>
    /// <para><see cref="ASettingNoWindowShows_SurvivesASave"/> walks the <see cref="DigestionParams"/> constructor by
    /// reflection, so a setting mzLib adds later fails there until <see cref="TaskWindowDigestionParams.ForSave"/> carries
    /// it. A hand-written list would not catch it: a forgotten setting falls back to its default, and a test that leaves the
    /// setting at its default agrees by accident. That is how RespectCleavageBlockingModifications got past
    /// FileSpecificDigestionParamsTests, which guards the same kind of rebuild in MetaMorpheusTask.</para>
    /// </remarks>
    [TestFixture]
    public static class TaskWindowDigestionParamsTests
    {
        /// <summary>The five settings every task window shows, and so always passes to <see cref="TaskWindowDigestionParams.ForSave"/>.</summary>
        private static readonly string[] ShownByEveryWindow =
            { "protease", "maxMissedCleavages", "minPeptideLength", "maxPeptideLength", "maxModificationIsoforms" };

        private static ConstructorInfo FullConstructor =>
            typeof(DigestionParams).GetConstructors().OrderByDescending(c => c.GetParameters().Length).First();

        /// <summary>Every <see cref="DigestionParams"/> constructor parameter that some window does not show.</summary>
        private static IEnumerable<string> SettingsSomeWindowDoesNotShow() =>
            FullConstructor.GetParameters().Select(p => p.Name).Where(name => !ShownByEveryWindow.Contains(name));

        /// <summary>
        /// A task whose only non-default setting is the named one, opened in a window that shows none of the optional settings
        /// and saved unchanged, keeps that setting. This covers every constructor parameter, including any mzLib adds later.
        /// </summary>
        [Test]
        [TestCaseSource(nameof(SettingsSomeWindowDoesNotShow))]
        public static void ASettingNoWindowShows_SurvivesASave(string setting)
        {
            ParameterInfo[] parameters = FullConstructor.GetParameters();
            object[] arguments = parameters.Select(p => p.Name == setting ? NotTheDefault(p) : p.DefaultValue).ToArray();
            var loaded = (DigestionParams)FullConstructor.Invoke(arguments);

            DigestionParams saved = TaskWindowDigestionParams.ForSave(loaded, TaskWindowSearchMode.ProteaseToShow(loaded).Name,
                loaded.MaxMissedCleavages, loaded.MinLength, loaded.MaxLength, loaded.MaxModificationIsoforms);

            AssertSameSettings(saved, loaded, $"{setting} was reset by saving a task in a window that does not show it");
        }

        /// <summary>
        /// Each window's call to <see cref="TaskWindowDigestionParams.ForSave"/>, given the loaded task and what the window's
        /// cleavage-blocking and cleavage-promoting boxes show; every other control shows what the loaded task holds.
        /// Mirrors SaveButton_Click in each window.
        /// </summary>
        private static readonly Dictionary<string, Func<DigestionParams, bool, bool, DigestionParams>> WindowSaves = new()
        {
            ["Calibrate"] = (loaded, blockingBox, promotingBox) => TaskWindowDigestionParams.ForSave(loaded, loaded.SpecificProtease.Name,
                loaded.MaxMissedCleavages, loaded.MinLength, loaded.MaxLength, loaded.MaxModificationIsoforms,
                maxModsForPeptides: loaded.MaxMods,
                initiatorMethionineBehavior: loaded.InitiatorMethionineBehavior,
                respectCleavageBlockingModifications: blockingBox,
                respectCleavagePromotingModifications: promotingBox),

            ["GPTMD"] = (loaded, blockingBox, promotingBox) => TaskWindowDigestionParams.ForSave(loaded, loaded.SpecificProtease.Name,
                loaded.MaxMissedCleavages, loaded.MinLength, loaded.MaxLength, loaded.MaxModificationIsoforms,
                maxModsForPeptides: loaded.MaxMods,
                initiatorMethionineBehavior: loaded.InitiatorMethionineBehavior,
                respectCleavageBlockingModifications: blockingBox,
                respectCleavagePromotingModifications: promotingBox),

            // the glyco window has no cleavage-promoting box
            ["Glyco"] = (loaded, blockingBox, _) => TaskWindowDigestionParams.ForSave(loaded, loaded.SpecificProtease.Name,
                loaded.MaxMissedCleavages, loaded.MinLength, loaded.MaxLength, loaded.MaxModificationIsoforms,
                maxModsForPeptides: loaded.MaxMods,
                initiatorMethionineBehavior: loaded.InitiatorMethionineBehavior,
                searchMode: TaskWindowSearchMode.ForSemiSpecificChoice(TaskWindowSearchMode.IsSemiSpecific(loaded)),
                respectCleavageBlockingModifications: blockingBox),

            // the crosslink window has no control for MaxModsForPeptide
            ["Crosslink"] = (loaded, blockingBox, promotingBox) => TaskWindowDigestionParams.ForSave(loaded, loaded.SpecificProtease.Name,
                loaded.MaxMissedCleavages, loaded.MinLength, loaded.MaxLength, loaded.MaxModificationIsoforms,
                initiatorMethionineBehavior: loaded.InitiatorMethionineBehavior,
                respectCleavageBlockingModifications: blockingBox,
                respectCleavagePromotingModifications: promotingBox),

            // a Classic task: the window's search-type buttons show Full for it
            ["Search"] = (loaded, blockingBox, promotingBox) => TaskWindowDigestionParams.ForSave(loaded, loaded.SpecificProtease.Name,
                loaded.MaxMissedCleavages, loaded.MinLength, loaded.MaxLength, loaded.MaxModificationIsoforms,
                maxModsForPeptides: loaded.MaxMods,
                initiatorMethionineBehavior: loaded.InitiatorMethionineBehavior,
                searchMode: (TaskWindowSearchMode.ForSearchTypeChoice(CleavageSpecificity.Full,
                    TaskWindowSearchMode.IsSemiSpecificClassicOrModern(new SearchTask { CommonParameters = new CommonParameters(digestionParams: loaded) }),
                    loaded.SpecificProtease), loaded.FragmentationTerminus),
                generateUnlabeledProteinsForSilac: loaded.GeneratehUnlabeledProteinsForSilac,
                respectCleavageBlockingModifications: blockingBox,
                respectCleavagePromotingModifications: promotingBox),
        };

        private static IEnumerable<string> Windows() => WindowSaves.Keys;

        /// <summary>
        /// A new task of the kind each window edits, and how that task is read back from its settings file (as MainWindow opens it).
        /// </summary>
        private static readonly Dictionary<string, (Func<MetaMorpheusTask> NewTask, Func<string, MetaMorpheusTask> Reopen)> TaskEditedBy = new()
        {
            ["Calibrate"] = (() => new CalibrationTask(), toml => Toml.ReadFile<CalibrationTask>(toml, MetaMorpheusTask.tomlConfig)),
            ["GPTMD"] = (() => new GptmdTask(), toml => Toml.ReadFile<GptmdTask>(toml, MetaMorpheusTask.tomlConfig)),
            ["Glyco"] = (() => new GlycoSearchTask(), toml => Toml.ReadFile<GlycoSearchTask>(toml, MetaMorpheusTask.tomlConfig)),
            ["Crosslink"] = (() => new XLSearchTask(), toml => Toml.ReadFile<XLSearchTask>(toml, MetaMorpheusTask.tomlConfig)),
            ["Search"] = (() => new SearchTask(), toml => Toml.ReadFile<SearchTask>(toml, MetaMorpheusTask.tomlConfig)),
        };

        // Every box each window shows (the glyco window has no cleavage-promoting box), ticked and unticked.
        private static IEnumerable<TestCaseData> TickingAndUntickingEachBox() =>
            from window in TaskEditedBy.Keys
            from box in window == "Glyco" ? new[] { "Blocking" } : new[] { "Blocking", "Promoting" }
            from ticked in new[] { true, false }
            select new TestCaseData(window, box, ticked);

        /// <summary>
        /// The user opens a task, ticks (or unticks) "Respect cleavage-blocking modifications" or "Respect cleavage-promoting
        /// modifications" and saves. The settings file holds what the box showed, and reopening it shows the box the same way
        /// (UpdateFieldsFromTask reads it from the task's digestion parameters).
        /// </summary>
        [Test]
        [TestCaseSource(nameof(TickingAndUntickingEachBox))]
        public static void ACleavageBox_IsSavedToTheSettingsFile_AndShownAgainOnReopening(string window, string box, bool ticked)
        {
            var (newTask, reopen) = TaskEditedBy[window];
            bool blocking = box == "Blocking";
            var loaded = new DigestionParams("StcE-trypsin", respectCleavageBlockingModifications: blocking && !ticked,
                respectCleavagePromotingModifications: !blocking && !ticked);
            MetaMorpheusTask task = newTask();
            task.CommonParameters = new CommonParameters(digestionParams: WindowSaves[window](loaded, blocking && ticked, !blocking && ticked));

            string toml = Path.Combine(TestContext.CurrentContext.TestDirectory, $"ACleavageBox_{window}_{box}_{ticked}.toml");
            try
            {
                Toml.WriteFile(task, toml, MetaMorpheusTask.tomlConfig);
                Assert.That(File.ReadAllLines(toml),
                    Has.One.Match($@"^\s*RespectCleavage{box}Modifications = {ticked.ToString().ToLowerInvariant()}$"));

                var reopened = (DigestionParams)reopen(toml).CommonParameters.DigestionParams;
                bool shown = blocking ? reopened.RespectCleavageBlockingModifications : reopened.RespectCleavagePromotingModifications;
                Assert.That(shown, Is.EqualTo(ticked), $"the {window} window does not show the {box} box the way it was saved");
            }
            finally
            {
                File.Delete(toml);
            }
        }

        /// <summary>
        /// Opening a task in any window and saving it without touching anything gives back the same digestion settings. The
        /// loaded task has every setting away from its default, so a setting the save forgets cannot agree by accident.
        /// </summary>
        [Test]
        [TestCaseSource(nameof(Windows))]
        public static void OpeningAndSavingATask_KeepsEveryDigestionSetting(string window)
        {
            Func<DigestionParams, bool, bool, DigestionParams> save = WindowSaves[window];
            var loaded = new DigestionParams("trypsin", maxMissedCleavages: 3, minPeptideLength: 8, maxPeptideLength: 40,
                maxModificationIsoforms: 512, initiatorMethionineBehavior: InitiatorMethionineBehavior.Cleave,
                maxModsForPeptides: 5, searchModeType: CleavageSpecificity.Semi, fragmentationTerminus: FragmentationTerminus.Both,
                generateUnlabeledProteinsForSilac: false, keepNGlycopeptide: true, keepOGlycopeptide: true,
                respectCleavageBlockingModifications: true, respectCleavagePromotingModifications: true);

            AssertSameSettings(save(loaded, loaded.RespectCleavageBlockingModifications, loaded.RespectCleavagePromotingModifications), loaded,
                $"the {window} window changed a setting the user did not touch");
        }

        /// <summary>
        /// What a window shows is what it saves: a value passed to <see cref="TaskWindowDigestionParams.ForSave"/> replaces the
        /// loaded task's value, so keeping hidden settings never undoes a change the user made.
        /// </summary>
        [Test]
        public static void AValueTheWindowShows_ReplacesTheLoadedOne()
        {
            var loaded = new DigestionParams("trypsin", initiatorMethionineBehavior: InitiatorMethionineBehavior.Cleave,
                maxModsForPeptides: 5, searchModeType: CleavageSpecificity.Semi, generateUnlabeledProteinsForSilac: false);

            DigestionParams saved = TaskWindowDigestionParams.ForSave(loaded, "Arg-C", 1, 6, 30, 256,
                maxModsForPeptides: 1,
                initiatorMethionineBehavior: InitiatorMethionineBehavior.Retain,
                searchMode: (CleavageSpecificity.Full, FragmentationTerminus.Both),
                generateUnlabeledProteinsForSilac: true,
                respectCleavageBlockingModifications: true,
                respectCleavagePromotingModifications: true);

            Assert.That(saved.SpecificProtease.Name, Is.EqualTo("Arg-C"));
            Assert.That(saved.MaxMissedCleavages, Is.EqualTo(1));
            Assert.That(saved.MinLength, Is.EqualTo(6));
            Assert.That(saved.MaxLength, Is.EqualTo(30));
            Assert.That(saved.MaxModificationIsoforms, Is.EqualTo(256));
            Assert.That(saved.MaxMods, Is.EqualTo(1));
            Assert.That(saved.InitiatorMethionineBehavior, Is.EqualTo(InitiatorMethionineBehavior.Retain));
            Assert.That(saved.SearchModeType, Is.EqualTo(CleavageSpecificity.Full));
            Assert.That(saved.GeneratehUnlabeledProteinsForSilac, Is.True);
            Assert.That(saved.RespectCleavageBlockingModifications, Is.True);
            Assert.That(saved.RespectCleavagePromotingModifications, Is.True);
        }

        /// <summary>
        /// A new task, or one without protein digestion parameters (an RNA task), has nothing to keep: the window saves the
        /// constructor defaults for every setting it does not show, exactly as before this fix.
        /// </summary>
        [Test]
        public static void ATaskWithNothingToKeep_SavesTheDefaults()
        {
            foreach (IDigestionParams loaded in new IDigestionParams[] { null, new RnaDigestionParams() })
            {
                DigestionParams saved = TaskWindowDigestionParams.ForSave(loaded, "trypsin", 2, 7, int.MaxValue, 1024);
                AssertSameSettings(saved, new DigestionParams("trypsin"), $"loaded {loaded?.GetType().Name ?? "nothing"}");
            }
        }

        /// <summary>A value of the parameter's type that is not its default, to show whether a save carries it.</summary>
        private static object NotTheDefault(ParameterInfo parameter)
        {
            Type type = parameter.ParameterType;
            object defaultValue = parameter.DefaultValue;
            if (type == typeof(bool))
                return !(bool)defaultValue;
            if (type == typeof(int))
                return (int)defaultValue == int.MaxValue ? 40 : (int)defaultValue + 1;
            if (type.IsEnum)
                return Enum.GetValues(type).Cast<object>().First(value => Convert.ToInt64(value) != Convert.ToInt64(defaultValue));

            Assert.Fail($"DigestionParams has a new constructor parameter, {parameter.Name}, of type {type.Name}. Teach " +
                        $"{nameof(NotTheDefault)} a non-default value for it, and make TaskWindowDigestionParams.ForSave carry it.");
            return null;
        }

        /// <summary>
        /// Compares every public property, so a failure names the setting that changed, then the whole object (Equals is what
        /// the index cache and the rest of MetaMorpheus use).
        /// </summary>
        private static void AssertSameSettings(DigestionParams saved, DigestionParams expected, string because)
        {
            foreach (PropertyInfo property in typeof(DigestionParams).GetProperties(BindingFlags.Public | BindingFlags.Instance))
            {
                Assert.That(property.GetValue(saved), Is.EqualTo(property.GetValue(expected)), $"{property.Name}: {because}");
            }
            Assert.That(saved, Is.EqualTo(expected), because);
        }
    }
}
