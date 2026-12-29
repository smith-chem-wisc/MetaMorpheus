using EngineLayer;
using EngineLayer.DatabaseLoading;
using NUnit.Framework;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.IO;
using System.Linq;
using UsefulProteomicsDatabases;

namespace Test.DatabaseTests
{
    /// <summary>
    /// Characters that are not amino acids are replaced with X when a database is read (#1697). The user is told,
    /// once per database, and pointed at custom amino acids.
    /// </summary>
    [TestFixture]
    [ExcludeFromCodeCoverage]
    public static class UnrecognizedResidueWarningTest
    {
        private static List<string> LoadAndCollectWarnings(string fastaContents)
        {
            string dir = Path.Combine(TestContext.CurrentContext.TestDirectory, "UnrecognizedResidue_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(dir);
            try
            {
                string path = Path.Combine(dir, "proteins.fasta");
                File.WriteAllText(path, fastaContents);
                DatabaseLoadingEngine.LoadBioPolymers("test", new List<DbForTask> { new(path, false) }, true, DecoyType.Reverse,
                    GlobalVariables.AllModTypesKnown.ToList(), new CommonParameters(), out var errors);
                return errors;
            }
            finally
            {
                Directory.Delete(dir, true);
            }
        }

        [Test]
        public static void UnrecognizedCharacters_WarnOnceWithTheCustomAminoAcidHint()
        {
            var errors = LoadAndCollectWarnings(
                ">sp|P00001|ONE_HUMAN One\nPEP*TIDE*K\n" +
                ">sp|P00002|TWO_HUMAN Two\nPEPTIDEKR\n" +
                ">sp|P00003|THR_HUMAN Three\nPEP#TIDEK\n");

            var warning = errors.Single(e => e.StartsWith(ProteinDbLoader.UnrecognizedResidueWarningPrefix));
            Assert.That(warning, Does.Contain("'*' (2), '#' (1)"));
            Assert.That(warning, Does.Contain("P00001, P00003"));
            Assert.That(errors.Count(e => e == DatabaseLoadingEngine.UnrecognizedResidueHint), Is.EqualTo(1));
            Assert.That(DatabaseLoadingEngine.UnrecognizedResidueHint, Does.Contain("CustomAminoAcids.txt"));
        }

        [Test]
        public static void RecognizedCharacters_NoWarning()
        {
            var errors = LoadAndCollectWarnings(">sp|P00001|ONE_HUMAN One\nPEPXTIDEK\n");

            Assert.That(errors, Is.Empty);
        }
    }
}
