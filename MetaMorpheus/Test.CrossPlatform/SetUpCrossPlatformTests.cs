using System;
using System.IO;
using EngineLayer;
using NUnit.Framework;
using TaskLayer;

// Namespace Test: a [SetUpFixture] only covers its own namespace and those beneath it.
namespace Test
{
    /// <summary>
    /// Test/SetUpTests.cs without MessageBoxHelper, which lives in GuiFunctions. Keeps the class name so
    /// linked tests reading MySetUpClass.outputFolder compile unchanged.
    /// </summary>
    [SetUpFixture]
    public class MySetUpClass
    {
        public static string outputFolder = "";

        [OneTimeSetUp]
        public static void GlobalSetup()
        {
            Environment.CurrentDirectory = TestContext.CurrentContext.TestDirectory;
            GlobalVariables.SetUpGlobalVariables();

            MetaMorpheusEngine.WarnHandler += WarnStatusHandler;
            MetaMorpheusTask.WarnHandler += WarnStatusHandler;
            EverythingRunnerEngine.FinishedAllTasksEngineHandler += SuccessfullyFinishedAllTasks;
        }

        [OneTimeTearDown]
        public static void GlobalTearDown()
        {
            EverythingRunnerEngineTestCase.DisposeAll();

            string testDir = TestContext.CurrentContext.TestDirectory;
            if (Directory.Exists(testDir))
            {
                foreach (var dir in Directory.GetDirectories(testDir, "DatabaseIndex", SearchOption.AllDirectories))
                {
                    try
                    {
                        Directory.Delete(dir, true);
                    }
                    catch (Exception ex)
                    {
                        Console.WriteLine($"Failed to delete directory '{dir}': {ex.Message}");
                    }
                }
            }
        }

        private static void SuccessfullyFinishedAllTasks(object sender, StringEventArgs rootOutputFolderPath)
        {
            outputFolder = rootOutputFolderPath.S;
        }

        private static void WarnStatusHandler(object sender, StringEventArgs e)
        {
            Console.WriteLine(e.S);
        }
    }
}
