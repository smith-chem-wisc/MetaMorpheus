using EngineLayer;
using EngineLayer.DatabaseLoading;
using EngineLayer.Indexing;
using NUnit.Framework;
using Omics.Digestion;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using TaskLayer;
using UsefulProteomicsDatabases;

namespace Test
{
    /// <summary>
    /// Regression tests for issue #2412.
    ///
    /// XLSearchTask's second round gets its peptide index from GenerateIndexes_PeptideOnly. That method
    /// used to leave the caller's index null whenever it could not read one from disk -- the branch that
    /// should have rebuilt it was empty, on the assumption that the first round had always just written
    /// one. The null then travelled to the CrosslinkSearchEngine constructor, which does
    /// peptideIndex.Select(...), and surfaced as "Value cannot be null. (Parameter 'source')" with a
    /// stack trace pointing at the crosslink engine rather than at the missing index.
    /// </summary>
    [TestFixture]
    public static class GenerateIndexesPeptideOnlyTest
    {
        private static string _testDirectory;

        [SetUp]
        public static void SetUp()
        {
            _testDirectory = Path.Combine(TestContext.CurrentContext.TestDirectory, "GenerateIndexesPeptideOnly");
            if (Directory.Exists(_testDirectory))
            {
                Directory.Delete(_testDirectory, true);
            }
            Directory.CreateDirectory(_testDirectory);
        }

        [TearDown]
        public static void TearDown()
        {
            if (Directory.Exists(_testDirectory))
            {
                Directory.Delete(_testDirectory, true);
            }
        }

        private static (IndexingEngine engine, List<DbForTask> dbList, List<Protein> proteins) SetUpIndexing(
            string fastaContents, List<Protein> proteins, bool generatePrecursorIndex = false)
        {
            string dbPath = Path.Combine(_testDirectory, "test.fasta");
            File.WriteAllText(dbPath, fastaContents);

            var commonParameters = new CommonParameters(scoreCutoff: 1,
                digestionParams: new DigestionParams(minPeptideLength: 1));
            var fsp = new List<(string fileName, CommonParameters fileSpecificParameters)> { ("", commonParameters) };

            var engine = new IndexingEngine(proteins, new List<Modification>(), new List<Modification>(),
                null, null, null, 1, DecoyType.None, commonParameters, fsp, 30000, generatePrecursorIndex,
                new List<FileInfo> { new FileInfo(dbPath) }, TargetContaminantAmbiguity.RemoveContaminant,
                new List<string>());

            return (engine, new List<DbForTask> { new DbForTask(dbPath, false) }, proteins);
        }

        /// <summary>
        /// No index has been written next to the database, so the read path cannot run at all. Before the
        /// fix this returned with peptideIndex still null.
        /// </summary>
        [Test]
        public static void GenerateIndexesPeptideOnly_WithNoIndexOnDisk_StillReturnsAPeptideIndex()
        {
            var proteins = new List<Protein> { new Protein("MNNNKQQQ", "prot1") };
            var (engine, dbList, allKnownProteins) = SetUpIndexing(">prot1\nMNNNKQQQ\n", proteins);

            List<PeptideWithSetModifications> peptideIndex = null;
            List<int>[] precursorIndex = null;

            new XLSearchTask().GenerateIndexes_PeptideOnly(engine, dbList, ref peptideIndex, ref precursorIndex,
                allKnownProteins, "test");

            Assert.That(peptideIndex, Is.Not.Null,
                "a null peptide index reaches CrosslinkSearchEngine as ArgumentNullException(source)");
            Assert.That(peptideIndex, Is.Not.Empty);
            Assert.That(peptideIndex.Select(p => p.BaseSequence), Does.Contain("MNNNKQQQ"));
        }

        /// <summary>
        /// The rebuild has to return the precursor index too when the engine was asked for one, matching
        /// what the read path above it does. XLSearchTask is the only caller today and does not ask, but
        /// leaving the rebuild's half of that pair untested is how the two halves drift apart.
        /// </summary>
        [Test]
        public static void GenerateIndexesPeptideOnly_WhenAPrecursorIndexIsRequested_RebuildsThatToo()
        {
            var proteins = new List<Protein> { new Protein("MNNNKQQQ", "prot1") };
            var (engine, dbList, allKnownProteins) = SetUpIndexing(">prot1\nMNNNKQQQ\n", proteins,
                generatePrecursorIndex: true);

            List<PeptideWithSetModifications> peptideIndex = null;
            List<int>[] precursorIndex = null;

            new XLSearchTask().GenerateIndexes_PeptideOnly(engine, dbList, ref peptideIndex, ref precursorIndex,
                allKnownProteins, "test");

            Assert.Multiple(() =>
            {
                Assert.That(peptideIndex, Is.Not.Null);
                Assert.That(peptideIndex, Is.Not.Empty);
                Assert.That(precursorIndex, Is.Not.Null, "the precursor index was requested, so it must come back");

                // A precursor index files each peptide once, in the bin for its own mass. Asserting only
                // that some bin is populated would be satisfied by any index at all -- the fragment index
                // included, which repeats peptide ids across every one of their fragment bins.
                var indexedPeptides = precursorIndex.Where(bin => bin != null).SelectMany(bin => bin).ToList();
                Assert.That(indexedPeptides.OrderBy(i => i), Is.EqualTo(Enumerable.Range(0, peptideIndex.Count)),
                    "every peptide should appear exactly once in the precursor index");
            });
        }

        /// <summary>
        /// Exercises the other route into the same branch: an index exists and matches the parameters, so
        /// the read runs, but ReadPeptideIndex rejects a database carrying one accession twice with two
        /// different sequences. That exception used to be swallowed with nothing put in the index's place.
        ///
        /// This is the mechanism the issue reporter's overlapping human/contaminant databases would meet.
        /// Note it hands the duplicated list straight to the method rather than going through database
        /// loading, so it demonstrates the mechanism without establishing that loading passes duplicate
        /// accessions through.
        /// </summary>
        [Test]
        public static void GenerateIndexesPeptideOnly_WhenTheIndexCannotBeRead_RebuildsAndWarns()
        {
            var proteins = new List<Protein> { new Protein("MNNNKQQQ", "prot1") };
            var (engine, dbList, _) = SetUpIndexing(">prot1\nMNNNKQQQ\n", proteins);

            // write a real index next to the database so the read path is reached
            List<PeptideWithSetModifications> written = null;
            FragmentIndex fragmentIndex = null;
            List<int>[] precursorIndex = null;
            new XLSearchTask().GenerateIndexes(engine, dbList, ref written, ref fragmentIndex, ref precursorIndex,
                proteins, "test");
            Assert.That(written, Is.Not.Null, "precondition: the index was written");

            // same accession, different sequence -- ReadPeptideIndex throws MetaMorpheusException on this
            var duplicated = new List<Protein>
            {
                new Protein("MNNNKQQQ", "prot1"),
                new Protein("MNNNKQQQPPP", "prot1"),
            };

            string warning = null;
            EventHandler<StringEventArgs> handler = (o, e) => warning ??= e.S;
            MetaMorpheusTask.WarnHandler += handler;

            List<PeptideWithSetModifications> peptideIndex = null;
            List<int>[] precursorIndex2 = null;
            try
            {
                new XLSearchTask().GenerateIndexes_PeptideOnly(engine, dbList, ref peptideIndex, ref precursorIndex2,
                    duplicated, "test");
            }
            finally
            {
                MetaMorpheusTask.WarnHandler -= handler;
            }

            Assert.Multiple(() =>
            {
                Assert.That(peptideIndex, Is.Not.Null, "the unreadable index must be rebuilt, not left null");
                Assert.That(peptideIndex, Is.Not.Empty);
                Assert.That(warning, Is.Not.Null, "the swallowed reason should be reported");
                Assert.That(warning, Does.Contain("rebuilt"));
                Assert.That(warning, Does.Contain("accession"),
                    "the warning should carry the reason the read failed");
            });
        }

        /// <summary>
        /// Round two of a crosslink search reads each partition's peptide index again and looks round one's peptide
        /// ids up in it, so both copies must hold the peptides in the same order. The cache key has no thread count,
        /// but the order of equal-mass peptides depends on it. Here a run reads, in round one, the cache a 1-thread
        /// run wrote; the cache is deleted as round one finishes, so round two rebuilds with the run's own threads.
        /// With 7 threads the order changes and the search must stop rather than report wrong crosslinks. With 1
        /// thread the rebuild matches and the search must finish, as #2412 needs.
        /// </summary>
        [TestCase(1, false)]
        [TestCase(7, true)]
        [NonParallelizable] // subscribes to a process-wide task event
        public static void XLSearchTask_IndexRebuiltBetweenRounds_StopsOnlyWhenTheOrderChanged(int threads, bool orderChanges)
        {
            // 13 proteins and their decoys: one partition, and enough proteins for 7 threads to digest them in another order
            string xlData = Path.Combine(TestContext.CurrentContext.TestDirectory, "XlTestData");
            string database = Path.Combine(_testDirectory, "bsa_and_yeastpol2.fasta");
            File.WriteAllText(database, File.ReadAllText(Path.Combine(xlData, "BSA.fasta")).TrimEnd() + Environment.NewLine +
                File.ReadAllText(Path.Combine(xlData, "YeastPol2.fasta")));

            List<Protein> proteins = ProteinDbLoader.LoadProteinFasta(database, true, DecoyType.Reverse, false, out _);
            int Fingerprint(int maxThreads)
            {
                var parameters = new XLSearchTask().CommonParameters.CloneWithNewMaxThreadsToUsePerFile(maxThreads);
                var engine = new IndexingEngine(proteins, new List<Modification>(), new List<Modification>(), null, null, null, 0,
                    DecoyType.Reverse, parameters, new List<(string, CommonParameters)> { ("", parameters) }, 30000, false,
                    new List<FileInfo> { new FileInfo(database) }, TargetContaminantAmbiguity.RemoveContaminant, new List<string>());
                return IndexingEngine.PeptideOrderFingerprint(((IndexingResults)engine.Run()).PeptideIndex);
            }
            Assert.That(Fingerprint(1), Is.Not.EqualTo(Fingerprint(7)), "premise: the thread count must change the peptide order on this database");

            var databases = new List<DbForTask> { new DbForTask(database, false) };
            var spectra = new List<string> { Path.Combine(xlData, "BSA_DSS_23747.mzML") };
            XLSearchTask XlTask(int maxThreads)
            {
                var task = new XLSearchTask();
                task.XlSearchParameters.Crosslinker = GlobalVariables.Crosslinkers.First(c => c.CrosslinkerName == "DSS");
                task.XlSearchParameters.CrosslinkSearchTopNum = 1;
                task.CommonParameters.MaxThreadsToUsePerFile = maxThreads;
                return task;
            }

            XlTask(1).RunTask(Directory.CreateDirectory(Path.Combine(_testDirectory, "seed")).FullName, databases, spectra, "seed");
            string cache = Path.Combine(_testDirectory, MetaMorpheusTask.IndexFolderName);
            Assert.That(Directory.Exists(cache), "premise: the seeding run must leave a cache for round one to read");

            bool deleted = false;
            EventHandler<ProgressEventArgs> deleteCacheAfterRoundOne = (_, e) =>
            {
                if (!deleted && e.V == "Done with search 1/1!")
                {
                    Directory.Delete(cache, true);
                    deleted = true;
                }
            };

            MetaMorpheusTask.OutProgressHandler += deleteCacheAfterRoundOne;
            try
            {
                string output = Directory.CreateDirectory(Path.Combine(_testDirectory, "rerun")).FullName;
                TestDelegate rerun = () => XlTask(threads).RunTask(output, databases, spectra, "rerun");
                if (orderChanges)
                {
                    var e = Assert.Throws<MetaMorpheusException>(rerun);
                    Assert.That(e.Message, Does.Contain("changed between the two rounds"));
                    Assert.That(e.Message, Does.Contain(MetaMorpheusTask.IndexFolderName), "must say how to recover");
                }
                else
                {
                    Assert.DoesNotThrow(rerun, "the rebuild has the same order, so the search must finish");
                }
                Assert.That(deleted, "premise: the cache must have been deleted between the rounds");
            }
            finally
            {
                MetaMorpheusTask.OutProgressHandler -= deleteCacheAfterRoundOne;
            }
        }
    }
}
