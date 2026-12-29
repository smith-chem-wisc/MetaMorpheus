using EngineLayer;
using NUnit.Framework;
using Omics.Modifications.IO;
using System.Collections.Generic;
using System.IO;
using System.Linq;

namespace Test
{
    [TestFixture]
    public static class ModFileValidationWarningTests
    {
        [Test]
        public static void ModFailingValidationIsReported()
        {
            string dir = Path.Combine(TestContext.CurrentContext.TestDirectory, "ModFileValidationWarningTests");
            Directory.CreateDirectory(dir);
            string path = Path.Combine(dir, "invalidMod.txt");
            // no PP line, so the mod fails validation
            File.WriteAllLines(path, new[] { "ID   MissingPositionMod", "TG   K", "MT   Custom", "CF   O1", "//",
                                              "ID   ValidMod", "TG   K", "PP   Anywhere.", "MT   Custom", "CF   O1", "//" });

            GlobalVariables.ErrorsReadingMods ??= new List<string>();
            int before = GlobalVariables.ErrorsReadingMods.Count;
            try
            {
                var mods = GlobalVariables.ReadModsFromFileAndRecordErrors(path).ToList();

                Assert.That(mods.Select(m => m.IdWithMotif), Is.EqualTo(new[] { "ValidMod on K" }));
                var added = GlobalVariables.ErrorsReadingMods.Skip(before).ToList();
                Assert.That(added, Has.Count.EqualTo(1));
                Assert.That(added[0], Does.Contain("invalidMod.txt").And.Contain("MissingPositionMod"));
            }
            finally
            {
                GlobalVariables.ErrorsReadingMods.RemoveRange(before, GlobalVariables.ErrorsReadingMods.Count - before);
                Directory.Delete(dir, true);
            }
        }

        [Test]
        public static void BundledModFilesAllPassValidation()
        {
            foreach (string modFile in Directory.GetFiles(Path.Combine(GlobalVariables.DataDir, "Mods"), "*.txt"))
            {
                ModificationLoader.ReadModsFromFile(modFile, out var invalidMods);
                Assert.That(invalidMods.Select(p => p.Item2), Is.Empty, Path.GetFileName(modFile));
            }
        }
    }
}
