using EngineLayer;
using GuiFunctions;
using NUnit.Framework;
using Omics.Digestion;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.IO;
using System.Linq;

namespace Test.GuiTests
{
    [TestFixture]
    [NonParallelizable]
    public class CustomProteaseViewModelTests
    {
        private const string TestName = "CustomProteaseViewModelTests protease";
        private byte[] _originalFile;

        [SetUp]
        public void SetUp()
        {
            _originalFile = File.ReadAllBytes(GlobalVariables.CustomProteasePath);
        }

        [TearDown]
        public void TearDown()
        {
            File.WriteAllBytes(GlobalVariables.CustomProteasePath, _originalFile);
            ProteaseDictionary.Dictionary.Remove(TestName);
        }

        [TestCase("K|")]
        [TestCase("|D")]
        [TestCase("k[p]|, r[p]|")]
        [TestCase("K|[P]")]
        [TestCase("[D]|T")]
        [TestCase("|[D]T")]
        [TestCase("TX|S")]
        [TestCase("TX|S[P]")]
        [TestCase("GX{P}|")]
        public void AcceptsMotifsThatAreReadAsWritten(string motif)
        {
            var viewModel = new CustomProteaseViewModel { Name = TestName, Motif = motif };

            Assert.That(viewModel.ValidationMessage, Is.Empty);
        }

        // mzLib reads every one of these without an error, and digests with something other than what is written
        [TestCase("K", TestName = "No cut")]
        [TestCase("|", TestName = "No residue")]
        [TestCase("K|R|", TestName = "Two cuts in one motif")]
        [TestCase("K[P][E]|", TestName = "Two blockers")]
        [TestCase("K[PE]|", TestName = "A two-residue blocker")]
        [TestCase("[P]K|", TestName = "Blocker on the wrong side of a cut after")]
        [TestCase("|K[P]", TestName = "Blocker on the wrong side of a cut before")]
        [TestCase("TX[P]|S", TestName = "Blocker inside the sequence")]
        [TestCase("K|,", TestName = "Trailing comma")]
        [TestCase("K1|", TestName = "Digit")]
        public void RefusesMotifsThatWouldBeMisread(string motif)
        {
            Assert.That(() => DigestionMotif.ParseDigestionMotifsFromString(motif), Throws.Nothing);

            var viewModel = new CustomProteaseViewModel { Name = TestName, Motif = motif };

            Assert.That(viewModel.CanSave, Is.False);
            Assert.That(viewModel.ValidationMessage, Does.Contain("motif"));
        }

        [TestCase("", "required")]
        [TestCase("#mine", "comment")]
        [TestCase("my\tprotease", "Tabs")]
        [TestCase("Trypsin", "already a protease named 'trypsin'")]
        public void RefusesNamesTheFileCannotHold(string name, string expectedMessage)
        {
            var viewModel = new CustomProteaseViewModel { Name = name, Motif = "K|" };

            Assert.That(viewModel.CanSave, Is.False);
            Assert.That(viewModel.ValidationMessage, Does.Contain(expectedMessage));
        }

        [Test]
        public void SavedProteaseDigestsNowAndAfterARestart()
        {
            // a hand-edited file, with no line break at its end
            File.AppendAllText(GlobalVariables.CustomProteasePath, "# the user's own note");
            string before = File.ReadAllText(GlobalVariables.CustomProteasePath);
            bool? closedWith = null;
            var viewModel = new CustomProteaseViewModel
            {
                Name = $" {TestName} ",
                Motif = "n[c]|, n[f]|",
                PsiMsAccession = "MS:0000000",
                PsiMsName = "Test",
                CleavageModification = "Homoserine lactone on M"
            };
            viewModel.RequestClose += (sender, succeeded) => closedWith = succeeded;

            viewModel.SaveCommand.Execute(null);

            Assert.That(closedWith, Is.True, viewModel.ValidationMessage);
            Assert.That(File.ReadAllText(GlobalVariables.CustomProteasePath), Does.StartWith(before + Environment.NewLine));
            AssertSavedProteaseIsLoaded();

            ProteaseDictionary.Dictionary.Remove(TestName);
            GlobalVariables.SetUpGlobalVariables();
            AssertSavedProteaseIsLoaded();
        }

        private static void AssertSavedProteaseIsLoaded()
        {
            Protease saved = ProteaseDictionary.Dictionary[TestName];
            Assert.That(saved.PsiMsAccessionNumber, Is.EqualTo("MS:0000000"));
            Assert.That(saved.PsiMsName, Is.EqualTo("Test"));
            Assert.That(saved.CleavageMod.IdWithMotif, Is.EqualTo("Homoserine lactone on M"));

            var digestion = new DigestionParams(TestName, maxMissedCleavages: 0, minPeptideLength: 1);
            var peptides = new Protein("AANCAANFAANGAA", "accession").Digest(digestion, [], []).Select(p => p.BaseSequence);
            Assert.That(peptides, Is.EqualTo(new[] { "AANCAANFAAN", "GAA" }));
        }

        [Test]
        public void FailedSaveChangesNeitherTheFileNorTheSession()
        {
            // a row mzLib cannot read: saved as it is, it would stop the next startup
            File.AppendAllText(GlobalVariables.CustomProteasePath, "broken\tK|\tnot a specificity" + Environment.NewLine);
            byte[] before = File.ReadAllBytes(GlobalVariables.CustomProteasePath);
            bool closed = false;
            var viewModel = new CustomProteaseViewModel { Name = TestName, Motif = "K|" };
            viewModel.RequestClose += (sender, succeeded) => closed = true;

            viewModel.SaveCommand.Execute(null);

            Assert.That(closed, Is.False);
            Assert.That(viewModel.ValidationMessage, Does.Contain("not a specificity"));
            Assert.That(File.ReadAllBytes(GlobalVariables.CustomProteasePath), Is.EqualTo(before));
            Assert.That(File.Exists(GlobalVariables.CustomProteasePath + ".tmp"), Is.False);
            Assert.That(ProteaseDictionary.Dictionary.ContainsKey(TestName), Is.False);
        }

        [Test]
        public void AProteaseThatCannotBeWrittenIsTakenOutOfTheSessionAgain()
        {
            File.SetAttributes(GlobalVariables.CustomProteasePath, FileAttributes.ReadOnly);
            try
            {
                Assert.That(() => GlobalVariables.AddCustomProtease(TestName, "K|", "", "", ""), Throws.TypeOf<MetaMorpheusException>());
            }
            finally
            {
                File.SetAttributes(GlobalVariables.CustomProteasePath, FileAttributes.Normal);
            }

            Assert.That(ProteaseDictionary.Dictionary.ContainsKey(TestName), Is.False);
            Assert.That(File.ReadAllBytes(GlobalVariables.CustomProteasePath), Is.EqualTo(_originalFile));
        }

        [Test]
        public void ATakenNameIsRefusedWithoutTheWindow()
        {
            Assert.That(() => GlobalVariables.AddCustomProtease("trypsin", "|D", "", "", ""),
                Throws.TypeOf<MetaMorpheusException>().With.Message.Contains("already loaded"));

            Assert.That(File.ReadAllBytes(GlobalVariables.CustomProteasePath), Is.EqualTo(_originalFile));
        }

        [Test]
        public void CancelClosesWithoutSaving()
        {
            bool? closedWith = null;
            var viewModel = new CustomProteaseViewModel { Name = TestName, Motif = "K|" };
            viewModel.RequestClose += (sender, succeeded) => closedWith = succeeded;

            viewModel.CancelCommand.Execute(null);

            Assert.That(closedWith, Is.False);
            Assert.That(ProteaseDictionary.Dictionary.ContainsKey(TestName), Is.False);
        }
    }
}
