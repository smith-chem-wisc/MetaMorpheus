using System.Collections.Generic;
using System.IO;
using System.Linq;
using EngineLayer;
using GuiFunctions;
using NUnit.Framework;

namespace Test.GuiTests
{
    /// <summary>
    /// SDRF GROUPING, the GUI's way to state how the condition of a design made from an SDRF is built, as the command line's
    /// --sdrfCondition, --sdrfSingleCondition and --sdrfUnknownFactorIsCondition do.
    /// </summary>
    [TestFixture]
    public class SdrfGroupingViewModelTests
    {
        private static readonly string[] Columns = { "genotype", "treatment" };

        private static SdrfDesignMarker Kept(IReadOnlyList<string> columns = null, string single = null, bool unknown = false) =>
            new("ExperimentalDesign.tsv", "sha", "deposit.sdrf.tsv", "sha", "condition", columns, single, unknown);

        [Test]
        public void ItStartsFromEveryFactorColumnWhenNoGroupingIsKept()
        {
            var vm = new SdrfGroupingViewModel(Columns, null);

            Assert.That((vm.UsesEveryFactorColumn, vm.UsesChosenColumns, vm.UsesOneCondition), Is.EqualTo((true, false, false)));
            Assert.That(vm.FactorColumns.Select(c => (c.Name, c.IsChosen)), Is.EqualTo(new[] { ("genotype", false), ("treatment", false) }));
            Assert.That(vm.Validate(out string error), Is.True, error);
            var statements = vm.Statements;
            Assert.That((statements.ConditionColumns.Count, statements.SingleCondition, statements.UnknownFactorIsOwnCondition,
                statements.EveryFactorValueColumn), Is.EqualTo((0, (string)null, false, true)));
        }

        [Test]
        public void ItStartsFromTheGroupingKeptWithTheDesign()
        {
            var columns = new SdrfGroupingViewModel(Columns, Kept(columns: new[] { "treatment" }, unknown: true));
            Assert.That(columns.UsesChosenColumns, Is.True);
            Assert.That(columns.FactorColumns.Where(c => c.IsChosen).Select(c => c.Name), Is.EqualTo(new[] { "treatment" }));
            Assert.That((columns.Statements.ConditionColumns, columns.Statements.UnknownFactorIsOwnCondition),
                Is.EqualTo((new[] { "treatment" }, true)));

            var single = new SdrfGroupingViewModel(Columns, Kept(single: "all"));
            Assert.That((single.UsesOneCondition, single.SingleCondition, single.Statements.SingleCondition), Is.EqualTo((true, "all", "all")));
        }

        /// <summary>
        /// With no factor value column, one condition is all that can be stated, and it must be named. The window's design-time
        /// instance (its d:DesignInstance) has no SDRF behind it, so it starts the same way.
        /// </summary>
        [Test]
        public void AnSdrfWithNoFactorColumnStartsFromOneCondition()
        {
            var designer = new SdrfGroupingViewModel();
            Assert.That((designer.HasFactorColumns, designer.UsesOneCondition), Is.EqualTo((false, true)), "the designer's instance");

            var vm = new SdrfGroupingViewModel(new string[0], null);

            Assert.That((vm.HasFactorColumns, vm.UsesOneCondition), Is.EqualTo((false, true)));
            Assert.That(vm.Validate(out string error), Is.False);
            Assert.That(error, Is.EqualTo("Name the one condition every sample belongs to."));

            vm.UsesEveryFactorColumn = true;
            Assert.That(vm.Validate(out error), Is.False);
            Assert.That(error, Is.EqualTo("The SDRF has no factor value column, so name the one condition every sample belongs to."));
        }

        [Test]
        public void TheStatementsFollowTheChoiceAndValidateSaysWhatIsMissing()
        {
            var vm = new SdrfGroupingViewModel(Columns, null) { UsesChosenColumns = true };
            Assert.That(vm.Validate(out string error), Is.False);
            Assert.That(error, Is.EqualTo("Choose at least one factor value column, or use every one."));

            vm.FactorColumns[0].IsChosen = true;
            Assert.That(vm.Validate(out error), Is.True, error);
            Assert.That((vm.Statements.ConditionColumns, vm.Statements.EveryFactorValueColumn), Is.EqualTo((new[] { "genotype" }, false)));

            vm.UnknownFactorIsOwnCondition = true;
            vm.UsesOneCondition = true;
            vm.SingleCondition = "  survey ";
            Assert.That(vm.UnknownFactorCanBeStated, Is.False);
            var statements = vm.Statements;
            Assert.That((statements.ConditionColumns.Count, statements.SingleCondition, statements.UnknownFactorIsOwnCondition,
                statements.EveryFactorValueColumn), Is.EqualTo((0, "survey", false, false)), "one condition states neither columns nor unknown factors");
        }

        /// <summary>The three choices are radio buttons: choosing one tells the window all three, and the box only one condition disables.</summary>
        [Test]
        public void ChoosingOneGroupingTellsTheWindowAllThree()
        {
            var vm = new SdrfGroupingViewModel(Columns, null);
            var changed = new List<string>();
            vm.PropertyChanged += (_, e) => changed.Add(e.PropertyName);

            vm.UsesOneCondition = true;
            vm.UsesEveryFactorColumn = false; // a radio button being unchecked changes nothing

            Assert.That(changed, Is.EquivalentTo(new[]
            {
                nameof(vm.UsesEveryFactorColumn), nameof(vm.UsesChosenColumns), nameof(vm.UsesOneCondition), nameof(vm.UnknownFactorCanBeStated),
            }));
            Assert.That(vm.UsesOneCondition, Is.True);
        }

        [Test]
        public void TheWindowOpensOnlyBesideAnSdrf()
        {
            string folder = Path.Combine(TestContext.CurrentContext.TestDirectory, "SdrfGroupingViewModel");
            if (Directory.Exists(folder)) Directory.Delete(folder, true);
            Directory.CreateDirectory(folder);

            Assert.That(SdrfGroupingViewModel.ForSpectraFolder(folder, out string whyNot), Is.Null);
            Assert.That(whyNot, Does.StartWith("No SDRF is beside"));

            File.WriteAllLines(Path.Combine(folder, "deposit.sdrf.tsv"),
                new[] { string.Join("\t", "source name", "comment[data file]", "factor value[genotype]", "Factor Value[treatment]") });
            var vm = SdrfGroupingViewModel.ForSpectraFolder(folder, out whyNot);
            Assert.That(whyNot, Is.Null);
            Assert.That(vm.FactorColumns.Select(c => c.Name), Is.EqualTo(new[] { "genotype", "treatment" }));

            Directory.Delete(folder, true);
        }
    }
}
