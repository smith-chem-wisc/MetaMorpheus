using EngineLayer.ModernSearch;
using MzLibUtil;
using Omics;
using Omics.Fragmentation;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using EngineLayer.Util;
using MassSpectrometry;
using EngineLayer.SpectrumMatch;

namespace EngineLayer.GlycoSearch
{
    public class GlycoSearchEngine : ModernSearchEngine
    {
        public static readonly double ToleranceForMassDifferentiation = 1e-9;
        private readonly int OxoniumIon204Index = OxoniumIonReservedIndices.HexNAc204; // Check Glycan.AllOxoniumIons
        protected readonly List<GlycoSpectralMatch>[] GlobalGsms;  // Why don't we call it GlobalGsms?

        /// <summary>
        /// The threads this search draws on. A task searching several spectra files at once gives every file's engine the same
        /// budget, so threads move from files that finish to files still searching. When unset, the search uses a budget of its own
        /// with <see cref="CommonParameters.MaxThreadsToUsePerFile"/> threads.
        /// </summary>
        public Util.SearchThreadBudget ThreadBudget { get; init; }

        /// <summary>
        /// Fraction of the HexNAc 138.055 ion a custom-monosaccharide diagnostic ion must exceed to count as observed by the
        /// oxonium filter. Applies only to custom ions; the built-in NeuAc and HexNAc(1)Hex(1) rules keep their fixed 0.02.
        /// </summary>
        public double CustomOxoniumThreshold { get; init; } = GlycoPeptides.DefaultCustomOxoniumThreshold;

        /// <summary>
        /// GlycoSearchParameters.ApplyGlycoproteaseCleavageRule: an O-glyco PSM reports the first of its tied placements
        /// the cleavage rule allows, and counts only the missed cleavages its placed glycans allow.
        /// </summary>
        public bool ApplyGlycoproteaseCleavageRule { get; init; }

        /// <summary>
        /// The precursor mass offsets a candidate may explain, as the Classic and Modern searches allow them: the notches of a
        /// <see cref="DotMassDiffAcceptor"/> built by SearchTask.GetMassDiffAcceptor (OneMM, TwoMM, ThreeMM, PlusOrMinusThreeMM),
        /// or a single-notch exact acceptor. A large glycopeptide's monoisotopic peak is small, so the precursor is often picked one
        /// or more 13C peaks heavy. Each notch is its own hypothesis: a candidate's mass is accepted by the notch's own window, taken
        /// from the acceptor exactly as the Classic search takes it (<see cref="NotchWindow"/>); its glycan Y ions are built from the
        /// observed precursor mass minus the notch's offset; and the match records the notch.
        /// Only the exact and dot acceptors are supported; an interval or open acceptor has a range rather than offsets and is rejected.
        /// Unset, the exact acceptor for the precursor tolerance is used: only the observed precursor mass, notch 0.
        /// </summary>
        public MassDiffAcceptor PrecursorMassDiffAcceptor
        {
            get => _precursorMassDiffAcceptor;
            init
            {
                _precursorMassDiffAcceptor = value;
                NotchAcceptor = value == null ? NotchAcceptor : CheckedNotchAcceptor(value);
                PrecursorMassOffsets = OrderedNotches(NotchAcceptor);
                // The first pass only scores peptides no heavier than the precursor plus this margin; a negative offset means the
                // corrected precursor, and so the peptide, can be heavier than the observed precursor by that much.
                FirstPassMassMargin = 1 + Math.Max(0, -PrecursorMassOffsets.Min(o => o.Offset));
            }
        }
        private readonly MassDiffAcceptor _precursorMassDiffAcceptor;

        /// <summary> The acceptor whose notches and windows the search uses (the exact acceptor for the precursor tolerance when unset). </summary>
        private readonly MassDiffAcceptor NotchAcceptor;

        /// <summary> Every notch to search as (index among the acceptor's notches, notch ID, offset in Da), exact first. </summary>
        private readonly (int Index, int Notch, double Offset)[] PrecursorMassOffsets;

        /// <summary> How far above the observed precursor mass the first-pass scoring still accepts a peptide. </summary>
        private readonly double FirstPassMassMargin = 1;

        /// <summary>
        /// The acceptor, if glyco search can use it: the exact acceptors (one notch at 0) and the dot acceptor (one notch per offset). An
        /// interval or open acceptor has a range rather than offsets, so there is no corrected precursor mass to build Y ions from.
        /// </summary>
        internal static MassDiffAcceptor CheckedNotchAcceptor(MassDiffAcceptor acceptor)
        {
            if (acceptor is DotMassDiffAcceptor or SinglePpmAroundZeroSearchMode or SingleAbsoluteAroundZeroSearchMode)
            {
                return acceptor;
            }
            throw new MetaMorpheusException("Glyco search supports only an exact or isotope-offset (dot) precursor mass difference acceptor, not " + acceptor);
        }

        /// <summary> The exact acceptor for a precursor tolerance: one notch, at 0, with that tolerance. </summary>
        internal static MassDiffAcceptor ExactAcceptorFor(Tolerance precursorTolerance)
        {
            return precursorTolerance is PpmTolerance
                ? new SinglePpmAroundZeroSearchMode(precursorTolerance.Value)
                : new SingleAbsoluteAroundZeroSearchMode(precursorTolerance.Value);
        }

        /// <summary>
        /// The window of observed precursor masses the <paramref name="j"/>th notch accepts for a theoretical mass, and the notch ID,
        /// taken from the acceptor exactly as ClassicSearchEngine.FindAcceptableScans takes them: the dot acceptor's own interval, or
        /// the acceptor's intervals around the theoretical mass. Not <see cref="MassDiffAcceptor.Accepts"/>: the dot acceptor's
        /// binary search there runs over offsets sorted by size, not by value, and can miss a negative-offset match.
        /// </summary>
        internal static void NotchWindow(MassDiffAcceptor acceptor, int j, double theoreticalMass, out double minimum, out double maximum, out int notch)
        {
            if (acceptor is DotMassDiffAcceptor dot)
            {
                dot.GetAllowedPrecursorMassInterval(theoreticalMass, j, out minimum, out maximum, out notch);
                return;
            }
            AllowedIntervalWithNotch interval = acceptor.GetAllowedPrecursorMassIntervalsFromTheoreticalMass(theoreticalMass).ElementAt(j);
            minimum = interval.Minimum;
            maximum = interval.Maximum;
            notch = interval.Notch;
        }

        /// <summary> Whether the <paramref name="j"/>th notch accepts a theoretical mass for an observed precursor mass. </summary>
        internal static bool NotchAccepts(MassDiffAcceptor acceptor, int j, double observedMass, double theoreticalMass)
        {
            NotchWindow(acceptor, j, theoreticalMass, out double minimum, out double maximum, out _);
            return observedMass >= minimum && observedMass <= maximum;
        }

        /// <summary> The (notch, offset) pairs an acceptor searches, exact first, then by size of the offset. Unset means exact (notch 0 only). </summary>
        internal static (int Notch, double Offset)[] PrecursorMassOffsetsOf(MassDiffAcceptor acceptor)
        {
            return acceptor == null
                ? new[] { (0, 0.0) }
                : OrderedNotches(CheckedNotchAcceptor(acceptor)).Select(o => (o.Notch, o.Offset)).ToArray();
        }

        /// <summary>
        /// Each notch's index, ID and offset. The offset is read from the notch's window around a theoretical mass: the window is the
        /// tolerance around that mass plus the offset, symmetric, so its centre minus the mass is the offset.
        /// </summary>
        private static (int Index, int Notch, double Offset)[] OrderedNotches(MassDiffAcceptor acceptor)
        {
            const double referenceMass = 10000;
            return Enumerable.Range(0, acceptor.NumNotches)
                .Select(j =>
                {
                    NotchWindow(acceptor, j, referenceMass, out double minimum, out double maximum, out int notch);
                    return (Index: j, Notch: notch, Offset: (minimum + maximum) / 2 - referenceMass);
                })
                // Exact first, then by size of the offset, so a match at the observed mass is always tried before a corrected one.
                .OrderBy(o => Math.Abs(o.Offset)).ThenBy(o => o.Offset < 0).ToArray();
        }

        /// <summary>
        /// A range of theoretical masses that holds every mass the notch can accept for the observed precursor mass: centred on the
        /// observed mass minus the offset, as wide as the notch's whole window there on each side. Only for finding where to start
        /// looking among sorted glycan masses; whether a mass is accepted is always decided by the notch's window.
        /// </summary>
        private (double Low, double High) TheoreticalMassRange(int notchIndex, double observedMass, double offset)
        {
            double corrected = observedMass - offset;
            NotchWindow(NotchAcceptor, notchIndex, corrected, out double minimum, out double maximum, out _);
            double width = maximum - minimum;
            return (corrected - width, corrected + width);
        }

        private GlycoSearchType GlycoSearchType;
        private readonly int TopN;              // DDA top Peak number.
        private readonly int _maxOGlycanNum;
        private readonly bool OxoniumIonFilter; // To filt Oxonium Ion before searching a spectrum as glycopeptides. If we filter spectrum, it must contain oxonium ions such as 204 (HexNAc). 
        private readonly string _oglycanDatabase;
        private readonly string _nglycanDatabase;
        private readonly GlycanBox[] GlycanBoxes; // GlycanBoxes for glycan search.
        private readonly double[] GlycanBoxMasses; // GlycanBoxes[i].Mass, built once so each candidate peptide does not copy it.

        private readonly MassDiffAcceptor ProductSearchMode;

        private readonly Indexing.FragmentIndex SecondFragmentIndex;

        /// <summary>
        /// Per scan, the candidates that made the TopN cut across every partition searched so far, as
        /// (partition, peptide id within that partition, coarse score). Null for a single-partition search,
        /// which scores and matches in one pass. With more than one partition the cut has to be taken over the
        /// whole database rather than per partition -- otherwise N partitions send up to N x TopN candidates
        /// to glycan matching and the identifications depend on the partition count. Same two-round shape as
        /// CrosslinkSearchEngine: <see cref="FirstRoundSearch"/> over every partition, then Run() per partition.
        /// </summary>
        protected readonly List<(int Partition, int PeptideId, byte Score)>[] Candidates;

        /// <summary>
        /// Glyco search is proteomics-only, so it keeps a peptide-typed view of the index that
        /// ModernSearchEngine now holds as IBioPolymerWithSetMods. Same objects, narrower type.
        /// </summary>
        protected new readonly List<PeptideWithSetModifications> PeptideIndex;

        protected string[] Motifs
        {
            get
            {
                if (GlycoSearchType == GlycoSearchType.N_O_GlycanSearch)
                {
                    return new string[] { "S", "T", "Nxs", "Nxt" };
                }
                return new string[] { "S", "T" }; // motif for the OSearch
            }
        }

        // The constructor for GlycoSearchEngine, we can load the parameter for the searhcing like mode, topN, maxOGlycanNum, oxoniumIonFilter, datsbase, etc.
        public GlycoSearchEngine(List<GlycoSpectralMatch>[] globalCsms, Ms2ScanWithSpecificMass[] listOfSortedms2Scans, IEnumerable<IBioPolymerWithSetMods> peptideIndex,
            Indexing.FragmentIndex fragmentIndex, Indexing.FragmentIndex secondFragmentIndex, int currentPartition, CommonParameters commonParameters, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters,
             string oglycanDatabase, string nglycanDatabase, GlycoSearchType glycoSearchType, int glycoSearchTopNum, int maxOGlycanNum, bool oxoniumIonFilter, List<string> nestedIds,
             double maxGlycanBoxMass = GlycanBox.DefaultMaximumGlycanBoxMass, List<(int Partition, int PeptideId, byte Score)>[] candidates = null,
             List<(string, string)> selectedGlycans = null)
            : this(globalCsms, listOfSortedms2Scans, peptideIndex, fragmentIndex, secondFragmentIndex, currentPartition, commonParameters, fileSpecificParameters,
                  GlycanSearchSpace.Build(oglycanDatabase, nglycanDatabase, glycoSearchType, maxOGlycanNum, maxGlycanBoxMass, selectedGlycans),
                  oglycanDatabase, nglycanDatabase, glycoSearchTopNum, maxOGlycanNum, oxoniumIonFilter, nestedIds, candidates)
        {
        }

        /// <summary>
        /// Searches with glycans and glycan boxes already built by <see cref="GlycanSearchSpace.Build"/>, so a task searching several
        /// spectra files builds them once rather than once per file.
        /// </summary>
        public GlycoSearchEngine(List<GlycoSpectralMatch>[] globalCsms, Ms2ScanWithSpecificMass[] listOfSortedms2Scans, IEnumerable<IBioPolymerWithSetMods> peptideIndex,
            Indexing.FragmentIndex fragmentIndex, Indexing.FragmentIndex secondFragmentIndex, int currentPartition, CommonParameters commonParameters, List<(string fileName, CommonParameters fileSpecificParameters)> fileSpecificParameters,
            GlycanSearchSpace glycanSearchSpace, string oglycanDatabase, string nglycanDatabase, int glycoSearchTopNum, int maxOGlycanNum, bool oxoniumIonFilter, List<string> nestedIds,
            List<(int Partition, int PeptideId, byte Score)>[] candidates = null)
            : base(null, listOfSortedms2Scans, peptideIndex, fragmentIndex, currentPartition, commonParameters, fileSpecificParameters, new OpenSearchMode(), 0, nestedIds)
        {
            this.PeptideIndex = peptideIndex.Cast<PeptideWithSetModifications>().ToList();
            this.Candidates = candidates;
            this.GlobalGsms = globalCsms;
            this.GlycoSearchType = glycanSearchSpace.GlycoSearchType;
            this.TopN = glycoSearchTopNum;
            this._maxOGlycanNum = maxOGlycanNum;
            this.OxoniumIonFilter = oxoniumIonFilter;
            this._oglycanDatabase = oglycanDatabase;
            this._nglycanDatabase = nglycanDatabase;
            SecondFragmentIndex = secondFragmentIndex;
            NotchAcceptor = ExactAcceptorFor(commonParameters.PrecursorMassTolerance); // replaced when PrecursorMassDiffAcceptor is set
            PrecursorMassOffsets = OrderedNotches(NotchAcceptor);
            ProductSearchMode = new SinglePpmAroundZeroSearchMode(20); //For Oxonium ion only

            GlycanBoxes = glycanSearchSpace.GlycanBoxes;
            NGlycans = glycanSearchSpace.NGlycans;
            GlycanBoxMasses = glycanSearchSpace.GlycanBoxMasses;
            NGlycanMasses = glycanSearchSpace.NGlycanMasses;
        }

        /// <summary> The engine's warning channel, for <see cref="GlycanSearchSpace.Build"/>, which loads the glycan databases outside any engine. </summary>
        internal static void WarnGlycanDatabase(string message) => WarnStatic(message);

        /// <summary>
        /// Resolves a glycan database by file name and loads it, failing with something the user can act on.
        /// </summary>
        /// <remarks>
        /// Both failures this replaces used to surface as <c>InvalidOperationException: Sequence contains no
        /// elements</c>, which names neither the database nor the problem:
        /// <list type="bullet">
        ///   <item><description>
        ///     a selected file that is no longer in the folder threw from the <c>.First()</c> on the path
        ///     lookup, while the search was being set up;
        ///   </description></item>
        ///   <item><description>
        ///     a database holding no glycans built an EMPTY box array without complaint, and then threw much
        ///     later from <c>GlycanBoxes.First().Mass</c> inside the parallel search loop -- or, if no scan
        ///     reached that branch, returned zero results and looked like a search that simply found nothing.
        ///   </description></item>
        /// </list>
        /// An empty database is now rejected up front, which matters more since a user can be handed one: a
        /// freshly seeded custom database is all banner and no glycans until they add some.
        /// </remarks>
        /// <param name="warn">
        /// Where the loader's per-line warnings go. <see cref="GlycanSearchSpace.Build"/> passes
        /// <see cref="WarnGlycanDatabase"/>, the engine's warning channel; a caller reading the database a second
        /// time, as GlycoSearchTask does to report on a selection, passes null so the same warnings are not raised twice.
        /// </param>
        public static Glycan[] LoadGlycanDatabase(List<string> databasePaths, string databaseFileName, string kind, bool isOGlycan, System.Action<string> warn = null)
        {
            string path = databasePaths.FirstOrDefault(p => System.IO.Path.GetFileName(p) == databaseFileName);
            if (path == null)
            {
                throw new MetaMorpheusException(
                    $"The {kind} database '{databaseFileName}' was not found. Available: {string.Join(", ", databasePaths.Select(System.IO.Path.GetFileName))}.");
            }

            Glycan[] glycans = GlycanDatabase.LoadGlycan(path, true, isOGlycan, warn).ToArray();
            if (glycans.Length == 0)
            {
                throw new MetaMorpheusException(
                    $"The {kind} database '{databaseFileName}' contains no glycans, so there is nothing to search for. " +
                    $"Add at least one glycan to it, or choose a different {kind} database.");
            }

            return glycans;
        }

        /// <summary>
        /// The glycan boxes the search will compare precursors against, having refused an empty set with
        /// something the user can act on.
        /// </summary>
        /// <remarks>
        /// <see cref="LoadGlycanDatabase"/> has already guaranteed the database holds at least one glycan,
        /// but the box builders skip every box heavier than the maximum box mass -- so a database whose
        /// glycans are all heavier than the cap yields no boxes at all. Left alone that is the same
        /// <c>Sequence contains no elements</c> the empty-database guard closes, arriving one step later,
        /// from <c>GlycanBoxes.First().Mass</c> inside the parallel search loop. The N-glycan branch builds
        /// no boxes, so it cannot come through here; it makes the same refusal itself, right after its mass filter.
        /// </remarks>
        internal static GlycanBox[] CheckedGlycanBoxes(GlycanBox[] boxes, string databaseDescription, double maxGlycanBoxMass)
        {
            if (boxes.Length == 0)
            {
                throw new MetaMorpheusException(
                    $"No combination of glycans from {databaseDescription} is within the maximum glycan box mass of {maxGlycanBoxMass} Da, " +
                    "so there is nothing to search for. Raise that maximum, or choose a database of lighter glycans.");
            }

            return boxes;
        }

        internal Glycan[] NGlycans { get; } // internal so a test can see what an N-glycan search will score against
        private double[] NGlycanMasses { get; } // NGlycans[i].Mass in Da, built once so each candidate peptide does not copy it.
        //private Glycan[] DecoyGlycans { get; }

        /// <summary>
        /// Run the glycoSearchEngine, the main function for the glycoSearchEngine.
        /// Four steps:
        /// (1) run a modern search engine to get the peptide candidates.
        /// (2) match the peptide candidates with the precursor mass.
        /// (3) use the mass shift to generate the route for the glycan localization.
        /// (4) evaluate the highest score for the glycan localization and generate the glycoSpectralMatch.
        /// </summary>
        /// <returns> SearchResult </returns>
        protected override MetaMorpheusEngineResults RunSpecific()
        {
            if (Candidates != null)
            {
                return SecondRoundSearch();
            }

            // Counted exactly across threads, and each percent announced once, by whichever thread moves the mark (as IndexingEngine does).
            long scansSearched = 0;
            int lastPercentReported = 0;
            ReportProgress(new ProgressEventArgs(lastPercentReported, "Performing crosslink search... " + CurrentPartition + "/" + CommonParameters.TotalPartitions, NestedIds));

            byte byteScoreCutoff = (byte)CommonParameters.ScoreCutoff;

            // Each worker takes the next unsearched scan until none are left or its thread is wanted by another file searching at the
            // same time. Results go to each scan's own slot, so which thread searched a scan does not change them.
            var threadBudget = ThreadBudget ?? new Util.SearchThreadBudget(CommonParameters.MaxThreadsToUsePerFile);
            threadBudget.Run(ListOfSortedMs2Scans.Length, nextScan =>
            {
                var scoringTable = new ScanScoringTable(PeptideIndex.Count, UseStampedScoringTable);
                List<int> idsOfPeptidesPossiblyObserved = new List<int>();

                var secondScoringTable = new ScanScoringTable(PeptideIndex.Count, UseStampedScoringTable); // We didn't use that right now.
                List<int> childIdsOfPeptidesPossiblyObserved = new List<int>();
                var scoreSorter = new DescendingScoreSorter();

                List<int> idsOfPeptidesTopN = new List<int>();

                for (int scanIndex = nextScan(); scanIndex >= 0; scanIndex = nextScan())
                {
                    // Stop loop if canceled
                    if (GlobalVariables.StopLoops) { return; }

                    // empty the scoring table to score the new scan (conserves memory compared to allocating a new array)
                    scoringTable.BeginScan();
                    idsOfPeptidesPossiblyObserved.Clear();
                    idsOfPeptidesTopN.Clear();

                    var scan = ListOfSortedMs2Scans[scanIndex];

                    // get fragment bins for this scan 
                    List<int> allBinsToSearch = GetBinsToSearch(scan, FragmentIndex, CommonParameters.DissociationType);
                  
                    // Only peptides no heavier than the precursor plus FirstPassMassMargin: 1 Da, plus the largest negative precursor mass offset.
                    var high_bound_limitation = scan.PrecursorMass + FirstPassMassMargin;

                    // first-pass scoring
                    IndexedScoring(FragmentIndex, allBinsToSearch, scoringTable, byteScoreCutoff, idsOfPeptidesPossiblyObserved, scan.PrecursorMass, Double.NegativeInfinity, high_bound_limitation, base.PeptideIndex, MassDiffAcceptor, 0, CommonParameters.DissociationType);

                    //child scan first-pass scoring
                    //List<int> childBinsToSearch = null;
                    //if (scan.ChildScans != null && scan.ChildScans.Count > 0 && CommonParameters.MS2ChildScanDissociationType != DissociationType.LowCID)
                    //{
                    //    Array.Clear(secondScoringTable, 0, secondScoringTable.Length);
                    //    childIdsOfPeptidesPossiblyObserved.Clear();

                    //    childBinsToSearch = new List<int>();

                    //    foreach (var aChildScan in scan.ChildScans)
                    //    {
                    //        var x = GetBinsToSearch(aChildScan, SecondFragmentIndex, CommonParameters.MS2ChildScanDissociationType);
                    //        childBinsToSearch.AddRange(x);
                    //    }

                    //    IndexedScoring(SecondFragmentIndex, childBinsToSearch, secondScoringTable, byteScoreCutoff, childIdsOfPeptidesPossiblyObserved, scan.PrecursorMass, Double.NegativeInfinity, high_bound_limitation, base.PeptideIndex, MassDiffAcceptor, 0, CommonParameters.MS2ChildScanDissociationType);

                    //    foreach (var childId in childIdsOfPeptidesPossiblyObserved)
                    //    {
                    //        if (!idsOfPeptidesPossiblyObserved.Contains(childId))
                    //        {
                    //            idsOfPeptidesPossiblyObserved.Add(childId);
                    //        }
                    //        scoringTable[childId] = (byte)(scoringTable[childId] + secondScoringTable[childId]);
                    //    }
                    //}

                    // filtering the peptides candidate with the cufoff and limit the topN peptides.
                    if (idsOfPeptidesPossiblyObserved.Any())
                    {
                        scoreSorter.SelectTop(idsOfPeptidesPossiblyObserved, scoringTable, byteScoreCutoff, TopN, idsOfPeptidesTopN);

                        List<GlycoSpectralMatch> gsms = MatchCandidates(scan, idsOfPeptidesTopN, scanIndex, (int)byteScoreCutoff, null);

                        if (gsms.Count == 0)
                        {
                            Interlocked.Increment(ref scansSearched);
                            continue;
                        }

                        MergeIntoGlobalGsms(gsms, scanIndex);

                    }

                    // report search progress
                    long searched = Interlocked.Increment(ref scansSearched);
                    int percentProgress = (int)(searched * 100 / ListOfSortedMs2Scans.Length);
                    int lastPercent = Volatile.Read(ref lastPercentReported);

                    if (percentProgress > lastPercent && Interlocked.CompareExchange(ref lastPercentReported, percentProgress, lastPercent) == lastPercent)
                    {
                        ReportProgress(new ProgressEventArgs(percentProgress, "Performing glyco search... " + CurrentPartition + "/" + CommonParameters.TotalPartitions, NestedIds));
                    }   //percentProgress = 100, "Performing glyco search...1/1", NestedIds = 3.
                }
            });

            return new MetaMorpheusEngineResults(this); //Storage the result information into the result class.
        }

        /// <summary>
        /// Coarse scoring only, for a search split over more than one partition. Records each scan's
        /// candidates from this partition into <see cref="Candidates"/> and trims the running list back to the
        /// TopN cut over every partition seen so far. No glycan matching happens here; that is Run(), once every
        /// partition has been through this.
        /// </summary>
        public void FirstRoundSearch()
        {
            double progress = 0;
            int oldPercentProgress = 0;
            ReportProgress(new ProgressEventArgs(oldPercentProgress, "Performing glyco search first round... " + CurrentPartition + "/" + CommonParameters.TotalPartitions, NestedIds));

            byte byteScoreCutoff = (byte)CommonParameters.ScoreCutoff;
            int maxThreadsPerFile = CommonParameters.MaxThreadsToUsePerFile;
            int[] threads = Enumerable.Range(0, maxThreadsPerFile).ToArray();
            Parallel.ForEach(threads, (scanIndex) =>
            {
                var scoringTable = new ScanScoringTable(PeptideIndex.Count, UseStampedScoringTable);
                List<int> idsOfPeptidesPossiblyObserved = new List<int>();
                List<int> idsOfPeptidesTopN = new List<int>();
                var scoreSorter = new DescendingScoreSorter();

                for (; scanIndex < ListOfSortedMs2Scans.Length; scanIndex += maxThreadsPerFile)
                {
                    if (GlobalVariables.StopLoops) { return; }

                    scoringTable.BeginScan();
                    idsOfPeptidesPossiblyObserved.Clear();
                    idsOfPeptidesTopN.Clear();

                    var scan = ListOfSortedMs2Scans[scanIndex];
                    List<int> allBinsToSearch = GetBinsToSearch(scan, FragmentIndex, CommonParameters.DissociationType);

                    // same bound as the single-pass search in RunSpecific
                    var high_bound_limitation = scan.PrecursorMass + FirstPassMassMargin;
                    IndexedScoring(FragmentIndex, allBinsToSearch, scoringTable, byteScoreCutoff, idsOfPeptidesPossiblyObserved, scan.PrecursorMass, Double.NegativeInfinity, high_bound_limitation, base.PeptideIndex, MassDiffAcceptor, 0, CommonParameters.DissociationType);

                    if (idsOfPeptidesPossiblyObserved.Any())
                    {
                        // Cutting this partition to TopN first cannot lose a global survivor: a partition's TopN-th
                        // score is never above the database's, so anything at or above the database's is kept here.
                        scoreSorter.SelectTop(idsOfPeptidesPossiblyObserved, scoringTable, byteScoreCutoff, TopN, idsOfPeptidesTopN);

                        if (idsOfPeptidesTopN.Count > 0)
                        {
                            var scanCandidates = Candidates[scanIndex] ?? new List<(int Partition, int PeptideId, byte Score)>();
                            foreach (int id in idsOfPeptidesTopN)
                            {
                                scanCandidates.Add((CurrentPartition - 1, id, scoringTable[id]));
                            }
                            Candidates[scanIndex] = KeepGlobalTopN(scanCandidates, TopN);
                        }
                    }

                    progress++;
                    var percentProgress = (int)((progress / ListOfSortedMs2Scans.Length) * 100);
                    if (percentProgress > oldPercentProgress)
                    {
                        oldPercentProgress = percentProgress;
                        ReportProgress(new ProgressEventArgs(percentProgress, "Performing glyco search first round... " + CurrentPartition + "/" + CommonParameters.TotalPartitions, NestedIds));
                    }
                }
            });
        }

        /// <summary>
        /// Glycan matching for this partition's share of the candidates <see cref="FirstRoundSearch"/> kept.
        /// A candidate's Rank is its position in the scan's cut over the whole database, not within this partition.
        /// </summary>
        private MetaMorpheusEngineResults SecondRoundSearch()
        {
            double progress = 0;
            int oldPercentProgress = 0;
            ReportProgress(new ProgressEventArgs(oldPercentProgress, "Performing glyco search... " + CurrentPartition + "/" + CommonParameters.TotalPartitions, NestedIds));

            byte byteScoreCutoff = (byte)CommonParameters.ScoreCutoff;
            int maxThreadsPerFile = CommonParameters.MaxThreadsToUsePerFile;
            int[] threads = Enumerable.Range(0, maxThreadsPerFile).ToArray();
            Parallel.ForEach(threads, (scanIndex) =>
            {
                List<int> ids = new List<int>();
                List<int> ranks = new List<int>();

                for (; scanIndex < ListOfSortedMs2Scans.Length; scanIndex += maxThreadsPerFile)
                {
                    if (GlobalVariables.StopLoops) { return; }

                    var scanCandidates = Candidates[scanIndex];
                    if (scanCandidates != null)
                    {
                        ids.Clear();
                        ranks.Clear();
                        for (int rank = 0; rank < scanCandidates.Count; rank++)
                        {
                            if (scanCandidates[rank].Partition == CurrentPartition - 1)
                            {
                                ids.Add(scanCandidates[rank].PeptideId);
                                ranks.Add(rank);
                            }
                        }

                        if (ids.Count > 0)
                        {
                            List<GlycoSpectralMatch> gsms = MatchCandidates(ListOfSortedMs2Scans[scanIndex], ids, scanIndex, (int)byteScoreCutoff, ranks);
                            if (gsms.Count > 0)
                            {
                                MergeIntoGlobalGsms(gsms, scanIndex);
                            }
                        }
                    }

                    progress++;
                    var percentProgress = (int)((progress / ListOfSortedMs2Scans.Length) * 100);
                    if (percentProgress > oldPercentProgress)
                    {
                        oldPercentProgress = percentProgress;
                        ReportProgress(new ProgressEventArgs(percentProgress, "Performing glyco search... " + CurrentPartition + "/" + CommonParameters.TotalPartitions, NestedIds));
                    }
                }
            });

            return new MetaMorpheusEngineResults(this);
        }

        /// <summary>
        /// The same cut as <see cref="DescendingScoreSorter.SelectTop"/>, applied to candidates pooled from several partitions. The sort
        /// is stable, so equal scores stay in the order they were added: partition order, then the order
        /// SelectTop produced within a partition.
        /// </summary>
        internal static List<(int Partition, int PeptideId, byte Score)> KeepGlobalTopN(List<(int Partition, int PeptideId, byte Score)> candidates, int topN)
        {
            var ordered = candidates.OrderByDescending(c => c.Score).ToList();
            if (topN <= 0 || ordered.Count <= topN)
            {
                return ordered;
            }

            byte scoreAtTopN = ordered[topN - 1].Score;
            int keep = topN;
            while (keep < ordered.Count && ordered[keep].Score >= scoreAtTopN)
            {
                keep++;
            }
            ordered.RemoveRange(keep, ordered.Count - keep);
            return ordered;
        }

        private List<GlycoSpectralMatch> MatchCandidates(Ms2ScanWithSpecificMass scan, List<int> ids, int scanIndex, int scoreCutOff, List<int> ranks)
        {
            if (GlycoSearchType == GlycoSearchType.OGlycanSearch || GlycoSearchType == GlycoSearchType.N_O_GlycanSearch)
            {
                return MatchGlycopeptide(scan, ids, scanIndex, scoreCutOff, ranks); // Use the peptide candidate and the scan to generate the gsms.
            }
            return MatchNGlycopeptide(scan, ids, scanIndex, scoreCutOff, ranks);
        }

        private void MergeIntoGlobalGsms(List<GlycoSpectralMatch> gsms, int scanIndex)
        {
            if (GlobalGsms[scanIndex] == null)
            {
                GlobalGsms[scanIndex] = new List<GlycoSpectralMatch>(); //the first one finished task, create teh new gsms list.
            }
            else
            {
                gsms.AddRange(GlobalGsms[scanIndex]);
                GlobalGsms[scanIndex].Clear();
            }

            Add2GlobalGsms(ref gsms, scanIndex);
        }

        private void Add2GlobalGsms(ref List<GlycoSpectralMatch> gsms, int scanIndex)
        {
            //keep top 10 candidates.
            double preScore = 0;
            int gsmsCount = 1;
            string preString = "";

            foreach (var gsm in gsms.Where(p => p != null).OrderByDescending(p => p.Score).ThenBy(c => c.FullSequence))
            {
                if (gsmsCount <= 10) 
                {
                    gsm.ResolveAllAmbiguities(); //Try to resolve any case that have the same sequence in the PSM.

                    if (gsmsCount == 1) //If the gsms number is 1, we don't need to check the score and sequence.
                    {
                        preScore = gsm.Score;
                        preString = gsm.FullSequence;

                        GlobalGsms[scanIndex].Add(gsm);
                        gsmsCount++;
                    }
                    else 
                    {
                        if (gsm.Score - preScore < ToleranceForMassDifferentiation && 
                        gsm.Score - preScore > -ToleranceForMassDifferentiation)
                        {
                            string currentString = gsm.FullSequence;

                            if (preString == currentString) //If peptides have the same sequence and their score is almost the same
                            {
                                foreach (SpectralMatchHypothesis bestMatchPeptide in gsm.BestMatchingBioPolymersWithSetMods) // We should add tje new ProteinMatch to the gsm. 
                                {                                                                                                               // Because the indentical sequence may from the different protein.
                                    GlobalGsms[scanIndex].Last().AddProteinMatch(bestMatchPeptide);
                                }
                            }
                            else
                            {
                                preString = currentString;
                                GlobalGsms[scanIndex].Add(gsm);
                                gsmsCount++;
                            }
                        }
                    }
                }
                else
                {
                    break;
                }
            }
        }

        /// <summary>
        /// Under the cleavage rule, the first of the tied top routes that meets the cleavage conditions of
        /// <paramref name="candidates"/>, the peptides the PSM will hold, in the order the task lists them (each graph's
        /// GetAllHighestScorePaths, whose first is GetFirstPath), so that the PSM and its localization describe one placement.
        /// <paramref name="first"/> when it meets them, when no route does, or when the candidates disagree.
        /// </summary>
        private Route RouteTheRuleReports(List<LocalizationGraph> graphs, IEnumerable<PeptideWithSetModifications> candidates, Route first)
        {
            var conditions = GlycoSpectralMatch.CleavageConditionsInside(candidates, CommonParameters.DigestionParams.DigestionAgent);
            if (conditions is null || GlycoSpectralMatch.MeetsCleavageConditions(first, conditions))
            {
                return first;
            }
            foreach (var graph in graphs)
            {
                foreach (var path in LocalizationGraph.GetAllHighestScorePaths(graph.array, graph.ChildModBoxes))
                {
                    var route = LocalizationGraph.GetLocalizedPath(graph, path);
                    if (GlycoSpectralMatch.MeetsCleavageConditions(route, conditions))
                    {
                        route.ModBoxId = graph.ModBoxId;
                        return route;
                    }
                }
            }
            return first;
        }

        //For FindOGlycan, generate the gsms for O-glycan search
        /// <param name="precursorMass"> The precursor mass this match explains: the observed one minus the offset of <paramref name="notch"/>. </param>
        /// <param name="notch"> The precursor mass offset's notch (0 when the observed precursor mass is used as is). </param>
        private GlycoSpectralMatch CreateGsm(Ms2ScanWithSpecificMass theScan, int scanIndex, int rank, PeptideWithSetModifications peptide, Route localization, double[] oxoniumIonIntensities, List<LocalizationGraph> localizationGraphs,
            double precursorMass, int notch)
        {
            int? missedCleavages = ApplyGlycoproteaseCleavageRule && localization.ModSitePairs.All(pair => pair.ModId >= 0)
                ? GlycoPeptides.MissedCleavagesGivenGlycans(peptide, localization, CommonParameters.DigestionParams.DigestionAgent)
                : null;
            var peptideWithMod = GlycoPeptides.OGlyGetTheoreticalPeptide(localization, peptide, missedCleavages);

            var fragmentsForEachGlycoPeptide = GlycoPeptides.OGlyGetTheoreticalFragments(CommonParameters.DissociationType, CommonParameters.CustomIons, peptide, peptideWithMod);

            // Only Glycan-typed N-linked mods with generated Y ions contribute Y ions here.
            // Non-Glycan annotations (DB/GPTMD) and mod-loaded glycans without ions are intentionally
            // excluded; correct N-glycan ID is the NO-search's job.
            var nGlycan = peptideWithMod.AllModsOneIsNterminus.Values
                .OfType<Glycan>()
                .FirstOrDefault(g => g.Type == GlycanType.N_glycan && g.HasIons);
            if (nGlycan != null)
            {
                fragmentsForEachGlycoPeptide.AddRange(GlycoPeptides.GetGlycanYIons(precursorMass, nGlycan));
            }

            var matchedIons = MatchFragmentIons(theScan, fragmentsForEachGlycoPeptide, CommonParameters);

            double score = CalculatePeptideScore(theScan.TheScan, matchedIons);

            var DiagnosticIonScore = CalculatePeptideScore(theScan.TheScan, matchedIons.Where(v => v.NeutralTheoreticalProduct.ProductType == ProductType.D).ToList());

            var GlycanScore = CalculatePeptideScore(theScan.TheScan, matchedIons.Where(v => v.NeutralTheoreticalProduct.ProductType == ProductType.M).ToList());

            var PeptideScore = score - DiagnosticIonScore;

            var p = theScan.TheScan.MassSpectrum.Size * CommonParameters.ProductMassTolerance.GetRange(1000).Width / theScan.TheScan.MassSpectrum.Range.Width;

            int n = fragmentsForEachGlycoPeptide.Where(v => v.ProductType == ProductType.c || v.ProductType == ProductType.zDot).Count();

            var allMatchedChildIons = new Dictionary<int, List<MatchedFragmentIon>>();

            foreach (var childScan in theScan.ChildScans)
            {
                var childFragments = GlycoPeptides.OGlyGetTheoreticalFragments(CommonParameters.MS2ChildScanDissociationType, CommonParameters.CustomIons, peptide, peptideWithMod);
                bool isIonTrapData = childScan.TheScan.MzAnalyzer == MZAnalyzerType.IonTrap2D || childScan.TheScan.MzAnalyzer == MZAnalyzerType.IonTrap3D;
                var matchedChildIons = MatchFragmentIons(childScan, childFragments, CommonParameters, isLowRes : isIonTrapData);

                n += childFragments.Where(v => v.ProductType == ProductType.c || v.ProductType == ProductType.zDot).Count();

                if (matchedChildIons == null)
                {
                    continue;
                }

                allMatchedChildIons.Add(childScan.OneBasedScanNumber, matchedChildIons);
                double childScore = CalculatePeptideScore(childScan.TheScan, matchedChildIons);

                double childDiagnosticIonScore = CalculatePeptideScore(childScan.TheScan, matchedChildIons.Where(v => v.NeutralTheoreticalProduct.ProductType == ProductType.D).ToList());
                double childGlycanScore = CalculatePeptideScore(childScan.TheScan, matchedChildIons.Where(v => v.NeutralTheoreticalProduct.ProductType == ProductType.M).ToList());

                DiagnosticIonScore += childDiagnosticIonScore;
                GlycanScore += childGlycanScore;

                PeptideScore += childScore - childDiagnosticIonScore;
                //TO THINK:may think a different way to use childScore
                score += childScore;

                var productTolerance = isIonTrapData ? CommonParameters.ProductMassTolerance_LowRes : CommonParameters.ProductMassTolerance;
                p += childScan.TheScan.MassSpectrum.Size * productTolerance.GetRange(1000).Width / childScan.TheScan.MassSpectrum.Range.Width;

            }

            var psmGlyco = new GlycoSpectralMatch(peptideWithMod, notch, PeptideScore, scanIndex, theScan, CommonParameters, matchedIons);

            //TO DO: This p is from childScan p, it works for HCD-pd-EThcD, which may not work for other type.
            psmGlyco.ScanInfo_p = p > 1? 1 : p;
            // p is the probability of randomly matching a single theoretical fragment ion.
            // With a wide mass tolerance (> 0.4 Da), the computed p may exceed 1,
            // which is not physically meaningful and can cause numerical issues.
            // In such cases, p is capped at 1.

            psmGlyco.Thero_n = n;

            psmGlyco.Rank = rank;

            psmGlyco.DiagnosticIonScore = DiagnosticIonScore;

            psmGlyco.GlycanScore = GlycanScore;

            psmGlyco.ChildMatchedFragmentIons = allMatchedChildIons;

            psmGlyco.LocalizationGraphs = localizationGraphs;

            if (oxoniumIonIntensities[OxoniumIonReservedIndices.R144] <= 0.00000001)
            {
                psmGlyco.R138vs144 = 100000000;
            }
            else
            {
                psmGlyco.R138vs144 = oxoniumIonIntensities[OxoniumIonReservedIndices.R138] / oxoniumIonIntensities[OxoniumIonReservedIndices.R144]; // if the ratio is high, that means the glycan is more likely to be N-glycan. Oppsitely, ration is small means close to O-glycan.
            }

            return psmGlyco;
        }

        /// <summary>
        /// If the peptide mass is perfectly match with the precursor mass, we can directly generate the gsms for the peptide. Store the gsms into the possibleMatches.
        /// </summary>
        /// <param name="theScan"></param>
        /// <param name="scanIndex"></param>
        /// <param name="scoreCutOff"></param>
        /// <param name="theScanBestPeptide"> The peptide candidate </param>
        /// <param name="ind"></param>
        /// <param name="possibleMatches"> The space to store the gsms </param>
        /// <param name="notch"> The precursor mass offset's notch the peptide mass matched at. </param>
        private void FindSingle(Ms2ScanWithSpecificMass theScan, int scanIndex, int scoreCutOff, PeptideWithSetModifications theScanBestPeptide, int ind, ref List<GlycoSpectralMatch> possibleMatches, int notch)
        {
            List<Product> products = new List<Product>();
            theScanBestPeptide.Fragment(CommonParameters.DissociationType, FragmentationTerminus.Both, products);
            var matchedFragmentIons = MatchFragmentIons(theScan, products, CommonParameters);
            double score = CalculatePeptideScore(theScan.TheScan, matchedFragmentIons);

            if (score > scoreCutOff)
            {
                var psmCrossSingle = new GlycoSpectralMatch(theScanBestPeptide, notch, score, scanIndex, theScan, CommonParameters, matchedFragmentIons);
                psmCrossSingle.Rank = ind;

                possibleMatches.Add(psmCrossSingle);
            }
        }

        /// <summary>
        /// Match the mass of the peptide candidate with the precursor mass. Try to generate the Gsms for the Scan. Gsms will be stored in the possibleMatches.
        /// </summary>
        /// <param name="theScan"></param>
        /// <param name="scanIndex"></param>
        /// <param name="scoreCutOff"></param>
        /// <param name="theScanBestPeptide"> peptide candidate </param>
        /// <param name="ind"></param>
        /// <param name="possibleGlycanMassLow"> The precursor mass </param>
        /// <param name="oxoniumIonIntensities"></param>
        /// <param name="possibleMatches"> The space to store the gsms </param>
        /// <param name="precursorMass"> The observed precursor mass minus the offset of <paramref name="notch"/>; glycan masses that fit are
        /// decided by the notch's own window, this mass is what the fragments of the match are built from. </param>
        /// <param name="notch"> The precursor mass offset's notch (0 when the observed precursor mass is used as is). </param>
        /// <param name="notchIndex"> The notch's index among the acceptor's notches. </param>
        /// <param name="idsOfPeptidesPossiblyObserved"> Every peptide candidate of the scan, <paramref name="theScanBestPeptide"/> among them </param>
        private void FindOGlycan(Ms2ScanWithSpecificMass theScan, int scanIndex, int scoreCutOff, PeptideWithSetModifications theScanBestPeptide, int ind, double possibleGlycanMassLow, double[] oxoniumIonIntensities, ref List<GlycoSpectralMatch> possibleMatches,
            double precursorMass, int notch, int notchIndex, List<int> idsOfPeptidesPossiblyObserved)
        {
            // The glycanBoxes will be filtered by the oxonium ions. If the oxonium ions don't make sense, we will remove the glycanBox.

            // Whether this notch accepts the peptide carrying the glycan box at index i, for the observed precursor mass.
            bool BoxFits(int i) => NotchAccepts(NotchAcceptor, notchIndex, theScan.PrecursorMass, theScanBestPeptide.MonoisotopicMass + GlycanBoxes[i].Mass);

            int iDLow = GlycoPeptides.BinarySearchGetIndex(GlycanBoxMasses, possibleGlycanMassLow); // try to find the index that closet match to the "possibleGlycanMassLow" within the glycanBox

            // possibleGlycanMassLow is a little below the lightest mass that can fit, so step over boxes still too light.
            while (iDLow < GlycanBoxes.Length && !BoxFits(iDLow) && theScanBestPeptide.MonoisotopicMass + GlycanBoxes[iDLow].Mass < precursorMass)
            {
                iDLow++;
            }

            // No glycan box fits the precursor: nothing below would run, so skip the site search and fragmentation altogether.
            if (iDLow >= GlycanBoxes.Length || !BoxFits(iDLow))
            {
                return;
            }

            SortedDictionary<int, string> modPos = GlycoSpectralMatch.GetPossibleModSites(theScanBestPeptide, Motifs); //list all of the possible glycoslation site/postition

            var localizationScan = theScan;
            var toleranceForLocalizationScan = CommonParameters.ProductMassTolerance;
            bool childScansCarryEtd = theScan.ChildScans.Count > 0 && GlycoPeptides.DissociationTypeContainETD(CommonParameters.MS2ChildScanDissociationType, CommonParameters.CustomIons);

            //For HCD-pd-ETD or CD-pd-EThcD type of data, we localize on the child scan.
            if (childScansCarryEtd)
            {
                localizationScan = GetLocalizationScan(theScan);
                // For the localization scan, if it is from ion trap, we will use a wider tolerance for the localization.
                toleranceForLocalizationScan = localizationScan.TheScan.MzAnalyzer == MZAnalyzerType.IonTrap2D ||
                    localizationScan.TheScan.MzAnalyzer == MZAnalyzerType.IonTrap3D ? CommonParameters.ProductMassTolerance_LowRes : CommonParameters.ProductMassTolerance;
            }

            //Localization for O-glycopeptides only works on ETD related dissociationtype
            //No localization can be done with MS2-HCD spectrum
            //TO THINK: there is a special situation. The HCD only scan from  HCD-pd-EThcD data can be a glycopeptide, but there is no ETD, so there is no localization. What to do with this?
            bool is_HCD_only_data = !GlycoPeptides.DissociationTypeContainETD(CommonParameters.DissociationType, CommonParameters.CustomIons) && !GlycoPeptides.DissociationTypeContainETD(CommonParameters.MS2ChildScanDissociationType, CommonParameters.CustomIons);

            // The theoretical fragments (product list) are only needed once a glycan box passes GraphCheck, so they are built then.
            List<Product> products = null;
            List<Product> GetProducts()
            {
                if (products != null)
                {
                    return products;
                }
                products = new List<Product>();

                //For HCD-pd-ETD or CD-pd-EThcD type of data, we generate the different rpoducts.
                if (childScansCarryEtd)
                {
                    theScanBestPeptide.Fragment(DissociationType.ETD, FragmentationTerminus.Both, products);
                }

                //For ETD type of data
                if (theScan.ChildScans.Count == 0 && GlycoPeptides.DissociationTypeContainETD(CommonParameters.DissociationType, CommonParameters.CustomIons))
                {
                    theScanBestPeptide.Fragment(DissociationType.ETD, FragmentationTerminus.Both, products);
                }

                if (is_HCD_only_data) // In the HCD, there is no Y  ion, so we don't need to consider the modification here.
                {
                    theScanBestPeptide.Fragment(DissociationType.HCD, FragmentationTerminus.Both, products);
                }
                return products;
            }

            double bestLocalizedScore = 0;

            List<LocalizationGraph> localizationGraphs = new List<LocalizationGraph>(); // if we also have ETD, then we will search the localization
            List<LocalizationGraph> allGraphs = new List<LocalizationGraph>(); // every box tried, to find the best boxes' site variants afterwards

            // These depend on the peptide alone, so every glycan box tried below shares them.
            string[] modPosMotifs = modPos.Values.ToArray();
            GlycoPeptides.SiteFragmentMasses[] siteFragments = null;

            while (iDLow < GlycanBoxes.Length && BoxFits(iDLow)) // the boxes that fit are consecutive in the mass-sorted list
            {
                if (OxoniumIonFilter && !GlycoPeptides.DiagonsticFilter(oxoniumIonIntensities, GlycanBoxes[iDLow], CustomOxoniumThreshold)) // if the filter is turned on, we need to check does the oxoiums make sense.
                {
                    iDLow++; // if the oxonium ions don't make sense (there is no 204, or without their diagnostic ion), we can skip this glycan.
                    continue;
                }
                if (GraphCheck(modPosMotifs, GlycanBoxes[iDLow])) // the glycosite number should be larger than the possible glycan number.
                {
                    siteFragments ??= GlycoPeptides.GetSiteFragmentMasses(GetProducts(), modPos.Keys.ToArray());
                    LocalizationGraph localizationGraph = new LocalizationGraph(modPos, GlycanBoxes[iDLow], GlycanBoxes[iDLow].ChildGlycanBoxes, iDLow);
                    LocalizationGraph.LocalizeOGlycan(localizationGraph, localizationScan, toleranceForLocalizationScan, GetProducts(), siteFragments); //create the localization graph with the glycan mass and the possible glycosite.

                    allGraphs.Add(localizationGraph);

                    double currentLocalizationScore = localizationGraph.TotalScore;
                    if (currentLocalizationScore > bestLocalizedScore) //Try to find the best glycanBox with the highest score.
                    {
                        bestLocalizedScore = currentLocalizationScore;
                        localizationGraphs.Clear();
                        localizationGraphs.Add(localizationGraph); // we only keep the best glycanBox and its localizationgraph.
                    }
                    else if ((is_HCD_only_data || bestLocalizedScore > 0) && (currentLocalizationScore <= bestLocalizedScore + 0.00000001 && currentLocalizationScore >= bestLocalizedScore - 0.00000001))
                    {
                        localizationGraphs.Add(localizationGraph);
                    }
                }

                iDLow++;
            }

            //In theory, the peptide_localization shouldn't be null, but it is possible that the real score is smaller than indexed score.
            if (localizationGraphs.Count > 0)
            {
                var firstPath = LocalizationGraph.GetFirstPath(localizationGraphs[0].array, localizationGraphs[0].ChildModBoxes); //Get the first path from the localization graph.
                var localizationCandidate = LocalizationGraph.GetLocalizedPath(localizationGraphs[0], firstPath); //Get the route of the localization from the first path inforation
                if (ApplyGlycoproteaseCleavageRule)
                {
                    // Add2GlobalGsms puts every candidate with this sequence, from any protein or position, in one PSM.
                    var sameSequence = idsOfPeptidesPossiblyObserved.Select(id => PeptideIndex[id]).Where(p => p.FullSequence == theScanBestPeptide.FullSequence);
                    localizationCandidate = RouteTheRuleReports(localizationGraphs, sameSequence, localizationCandidate);
                }

                var psmGlyco = CreateGsm(theScan, scanIndex, ind, theScanBestPeptide, localizationCandidate, oxoniumIonIntensities, localizationGraphs, precursorMass, notch); //Create the glycoSpectralMatch

                if (psmGlyco.Score > scoreCutOff)
                {
                    // The same glycans on the other residue type lost on score, sometimes by a sliver of one ion's intensity.
                    // Without them, a candidate site on that residue would get no probability at all.
                    psmGlyco.LowerScoringSiteVariants = allGraphs.Except(localizationGraphs)
                        .Where(g => localizationGraphs.Any(best => ((GlycanBox)best.ModBox).HasSameGlycansAs((GlycanBox)g.ModBox))).ToList();
                    possibleMatches.Add(psmGlyco);
                }
            }
        }

        /// <summary>
        /// Chooses which child scan is used as the localization spectrum.
        /// Glycosite localization is scored with c/zDot ions, so it is only meaningful against an
        /// electron-based child scan. The child scans of a precursor are ordered by scan number, so
        /// simply taking the first one selects the lowest-numbered child whatever its activation. On an
        /// acquisition that places more than one activation on the same precursor (for example
        /// HCD-ETciD-CID) that can select the collision-based child and score c/zDot theoretical ions
        /// against a spectrum which cannot contain them.
        /// The child scan header is consulted first, and the previous first-child behavior is kept as the
        /// fallback when no child reports a usable activation. Files with a single child scan, which is
        /// every acquisition shape this method was originally written for, are unaffected either way.
        /// </summary>
        /// <param name="theScan">The parent scan whose children are candidates. Must have at least one child.</param>
        /// <returns>The child scan to localize against.</returns>
        private Ms2ScanWithSpecificMass GetLocalizationScan(Ms2ScanWithSpecificMass theScan)
        {
            foreach (var childScan in theScan.ChildScans)
            {
                DissociationType? childDissociationType = childScan.TheScan.DissociationType;

                // An absent or Autodetect header carries no activation information, so it cannot be trusted here.
                if (childDissociationType == null || childDissociationType == DissociationType.Autodetect)
                {
                    continue;
                }

                if (GlycoPeptides.DissociationTypeContainETD(childDissociationType.Value, CommonParameters.CustomIons))
                {
                    return childScan;
                }
            }

            // No child advertised an electron-based activation. Preserve the historical behavior rather than
            // dropping localization, because the declared MS2ChildScanDissociationType already asserted ETD.
            return theScan.ChildScans.First();
        }

        /// <param name="precursorMass"> The observed precursor mass minus the offset of <paramref name="notch"/>. The glycan Y ions are
        /// built from it, so a corrected precursor also corrects them; which glycans fit is decided by the notch's own window. </param>
        /// <param name="notch"> The precursor mass offset's notch (0 when the observed precursor mass is used as is). </param>
        /// <param name="notchIndex"> The notch's index among the acceptor's notches. </param>
        private void FindNGlycan(Ms2ScanWithSpecificMass theScan, int scanIndex, int scoreCutOff, PeptideWithSetModifications theScanBestPeptide, int ind, double possibleGlycanMassLow, double[] oxoniumIonIntensities, ref List<GlycoSpectralMatch> possibleMatches,
            double precursorMass, int notch, int notchIndex)
        {
            List<int> modPos_Nxs = GlycoSpectralMatch.GetPossibleModSites(theScanBestPeptide, new string[] { "Nxs" }).Select(p => p.Key).ToList();
            List<int> modPos_Nxt = GlycoSpectralMatch.GetPossibleModSites(theScanBestPeptide, new string[] { "Nxt" }).Select(p => p.Key).ToList();
            if (modPos_Nxs.Count < 1 && modPos_Nxt.Count < 1) // if there is no possible glycosylation site, we can skip this peptide.
            {
                return;
            }

            // Whether this notch accepts the peptide carrying the N-glycan at index i, for the observed precursor mass.
            bool GlycanFits(int i) => NotchAccepts(NotchAcceptor, notchIndex, theScan.PrecursorMass, theScanBestPeptide.MonoisotopicMass + (double)NGlycans[i].Mass / 1E5);

            int iDLow = GlycoPeptides.BinarySearchGetIndex(NGlycanMasses, possibleGlycanMassLow);
            // possibleGlycanMassLow is a little below the lightest mass that can fit, so step over glycans still too light.
            while (iDLow < NGlycans.Length && !GlycanFits(iDLow) && theScanBestPeptide.MonoisotopicMass + (double)NGlycans[iDLow].Mass / 1E5 < precursorMass)
            {
                iDLow++;
            }
            while (iDLow < NGlycans.Length && GlycanFits(iDLow)) // the glycans that fit are consecutive in the mass-sorted list
            {
                double bestLocalizedScore = scoreCutOff;
                int bestSite = 0;
                List<MatchedFragmentIon> bestMatchedIons = new List<MatchedFragmentIon>();
                PeptideWithSetModifications[] peptideWithSetModifications = new PeptideWithSetModifications[1];

                // Get the correct modification position based on the glycan target type
                List<int> modPos = NGlycans[iDLow].Target.ToString() == "Nxs" ? modPos_Nxs : modPos_Nxt;
                if (modPos.Count < 1)
                {
                    iDLow++;
                    continue; // if there is no possible glycosylation site, we can skip this glycan.
                }
                // The same strict custom-oxonium gate O and N+O searches apply per glycan box, applied here per N-glycan.
                // Only the custom-ion rule: the built-in NeuAc/HexHexNAc rules of DiagonsticFilter were never part of
                // N-search, and OxoniumIonFilt is on by default, so adding them would change every existing N-search.
                if (OxoniumIonFilter && !GlycoPeptides.CustomOxoniumFilter(oxoniumIonIntensities, NGlycans[iDLow].Kind, CustomOxoniumThreshold))
                {
                    iDLow++;
                    continue;
                }

                foreach (int possibleSite in modPos)
                {
                    var testPeptide = GlycoPeptides.GenerateGlycopeptide(possibleSite, theScanBestPeptide, NGlycans[iDLow]);

                    List<Product> theoreticalProducts = new List<Product>();
                    testPeptide.Fragment(CommonParameters.DissociationType, FragmentationTerminus.Both, theoreticalProducts);
                    theoreticalProducts = theoreticalProducts.Where(p => p.ProductType != ProductType.M).ToList();
                    theoreticalProducts.AddRange(GlycoPeptides.GetGlycanYIons(precursorMass, NGlycans[iDLow]));

                    //TO DO: the current MatchFragmentIons only match one charge states.
                    var matchedIons = MatchFragmentIons(theScan, theoreticalProducts, CommonParameters);

                    // The core Y ions are heavy and often multiply charged, so the deconvolution can miss them; when the matched ions fail
                    // the core rule, the two base cores (Y* and Y1) may still be found as raw peaks at any charge up to the precursor's.
                    if (!GlycoPeptides.ScanTrimannosylCoreFilter(matchedIons, NGlycans[iDLow])
                        && !GlycoPeptides.BaseCoresInRawPeaks(theScan, theScanBestPeptide.MonoisotopicMass, matchedIons, NGlycans[iDLow], CommonParameters.ProductMassTolerance,
                            CommonParameters.ProductDeconvolutionParameters.MaxAssumedChargeState))
                    {
                        continue;
                    }

                    double score = CalculatePeptideScore(theScan.TheScan, matchedIons);

                    if (score > bestLocalizedScore)
                    {
                        peptideWithSetModifications[0] = testPeptide;
                        bestLocalizedScore = score;
                        bestSite = possibleSite;
                        bestMatchedIons = matchedIons;
                    }

                }

                if (peptideWithSetModifications[0] != null)
                {
                    var psmGlyco = new GlycoSpectralMatch(peptideWithSetModifications[0], notch, bestLocalizedScore, scanIndex, theScan, CommonParameters, bestMatchedIons);
                    psmGlyco.NGlycan = new List<Glycan> { NGlycans[iDLow] };
                    psmGlyco.GlycanScore = CalculatePeptideScore(theScan.TheScan, bestMatchedIons.Where(p => p.NeutralTheoreticalProduct.ProductType == ProductType.M).ToList());
                    psmGlyco.DiagnosticIonScore = CalculatePeptideScore(theScan.TheScan, bestMatchedIons.Where(p => p.NeutralTheoreticalProduct.ProductType == ProductType.D).ToList());
                    psmGlyco.PeptideScore = psmGlyco.Score - psmGlyco.GlycanScore - psmGlyco.DiagnosticIonScore;
                    psmGlyco.Rank = ind;
                    psmGlyco.NGlycanLocalizations = new List<int> { bestSite - 1 }; //TO DO: ambiguity modification site

                    if (oxoniumIonIntensities[OxoniumIonReservedIndices.R144] <= 0.00000001)
                    {
                        psmGlyco.R138vs144 = 100000000;
                    }
                    else
                    {
                        psmGlyco.R138vs144 = oxoniumIonIntensities[OxoniumIonReservedIndices.R138] / oxoniumIonIntensities[OxoniumIonReservedIndices.R144];
                    }

                    possibleMatches.Add(psmGlyco);
                }

                iDLow++;
            }
        }

        // Conduct the search and generate the gsms for N-glycan search
        private List<GlycoSpectralMatch> MatchNGlycopeptide(Ms2ScanWithSpecificMass theScan, List<int> idsOfPeptidesPossiblyObserved, int scanIndex, int scoreCutOff, List<int> ranks = null)
        {
            List<GlycoSpectralMatch> possibleMatches = new List<GlycoSpectralMatch>();
            double[] oxoniumIonIntensities = null;

            for (int ind = 0; ind < idsOfPeptidesPossiblyObserved.Count; ind++)
            {
                var theScanBestPeptide = PeptideIndex[idsOfPeptidesPossiblyObserved[ind]];
                int rank = ranks?[ind] ?? ind;

                // Each notch is its own hypothesis: a mass is accepted by the notch's window, and the precursor mass the match explains
                // (what its glycan Y ions are built from) is the observed one minus the notch's offset.
                foreach (var (notchIndex, notch, offset) in PrecursorMassOffsets)
                {
                    double precursorMass = theScan.PrecursorMass - offset;

                    //Considering coisolation, it doesn't mean it must from a glycopeptide even the scan contains oxonium ions.
                    if (NotchAccepts(NotchAcceptor, notchIndex, theScan.PrecursorMass, theScanBestPeptide.MonoisotopicMass))
                    {
                        FindSingle(theScan, scanIndex, scoreCutOff, theScanBestPeptide, rank, ref possibleMatches, notch);
                    }
                    else
                    {
                        //Filter by glycanBoxes mass difference: a range holding every glycan mass this notch can accept.
                        var (theoreticalLow, theoreticalHigh) = TheoreticalMassRange(notchIndex, theScan.PrecursorMass, offset);
                        var possibleGlycanMassLow = theoreticalLow - theScanBestPeptide.MonoisotopicMass;

                        var possibleGlycanMassHigh = theoreticalHigh - theScanBestPeptide.MonoisotopicMass;

                        if (NGlycans.Length == 0 || possibleGlycanMassHigh < (double)NGlycans.First().Mass/1E5 || possibleGlycanMassLow > (double)NGlycans.Last().Mass/1E5)
                        {
                            continue;
                        }

                        //Filter by OxoniumIon. The intensities depend on the scan alone, so they are read once per scan.
                        oxoniumIonIntensities ??= GlycoPeptides.ScanOxoniumIonFilter(theScan, ProductSearchMode);

                        //The oxoniumIonIntensities is related with Glycan.AllOxoniumIons (the [9] is 204). A spectrum needs to have 204.0867 to be considered as a glycopeptide for now.
                        if (OxoniumIonFilter && oxoniumIonIntensities[OxoniumIon204Index] == 0)
                        {
                            continue;
                        }

                        //Find N-Glycan
                        FindNGlycan(theScan, scanIndex, scoreCutOff, theScanBestPeptide, rank, possibleGlycanMassLow, oxoniumIonIntensities, ref possibleMatches, precursorMass, notch, notchIndex);
                    }
                }
            }

            if (possibleMatches.Count != 0)
            {
                possibleMatches = possibleMatches.OrderByDescending(p => p.Score).ToList();
            }
            return possibleMatches;
        }

        
        // Match the mass of the peptide candiate with the precursor mass, then try to generate the gsms object as output
        /// <summary>
        /// This is a general function for gsm generating. It was operated after the Modern Search.
        /// Two Step:
        /// (1) Match the mass of the peptide candiate with the precursor mass, then decide to go to which function to generate the gsms object.
        /// (2) Catch the gsms object and store it into the possibleMatches then return.
        /// </summary>
        /// <param name="theScan"> The MS2 Scan </param>
        /// <param name="idsOfPeptidesPossiblyObserved"> The peptide candidate from the modern Search </param>
        /// <param name="scanIndex"></param>
        /// <param name="scoreCutOff"></param>
        /// <returns> The Gsms collection.</returns>
        private List<GlycoSpectralMatch> MatchGlycopeptide(Ms2ScanWithSpecificMass theScan, List<int> idsOfPeptidesPossiblyObserved, int scanIndex, int scoreCutOff, List<int> ranks = null)
        {
            List<GlycoSpectralMatch> possibleMatches = new List<GlycoSpectralMatch>();
            double[] oxoniumIonIntensities = null;


            for (int ind = 0; ind < idsOfPeptidesPossiblyObserved.Count; ind++)
            {
                var theScanBestPeptide = PeptideIndex[idsOfPeptidesPossiblyObserved[ind]]; // Get the peptide from the candidate list.
                int rank = ranks?[ind] ?? ind; // position in the TopN cut, which for a partitioned search spans every partition

                // Each notch is its own hypothesis: a mass is accepted by the notch's window, and the precursor mass the match explains
                // (what its fragments are built from) is the observed one minus the notch's offset.
                foreach (var (notchIndex, notch, offset) in PrecursorMassOffsets)
                {
                    double precursorMass = theScan.PrecursorMass - offset;

                    if (NotchAccepts(NotchAcceptor, notchIndex, theScan.PrecursorMass, theScanBestPeptide.MonoisotopicMass)) // If the peptide mass is indentical to the precursor mass (or within the tolerance), we can directly search the glycopeptide.
                    {
                        FindSingle(theScan, scanIndex, scoreCutOff, theScanBestPeptide, rank, ref possibleMatches, notch);
                    }
                    else if (precursorMass - theScanBestPeptide.MonoisotopicMass >= 100) //If not, we need to consider the glycan mass difference.
                    {
                        //Filter by glycanBoxes mass difference: a range holding every glycan box mass this notch can accept.
                        var (theoreticalLow, theoreticalHigh) = TheoreticalMassRange(notchIndex, theScan.PrecursorMass, offset);
                        var possibleGlycanMassLow = theoreticalLow - theScanBestPeptide.MonoisotopicMass;

                        var possibleGlycanMassHigh = theoreticalHigh - theScanBestPeptide.MonoisotopicMass;

                        if (possibleGlycanMassHigh < GlycanBoxes.First().Mass || possibleGlycanMassLow > GlycanBoxes.Last().Mass)
                        {
                            continue; // if the glycan mass difference is out of the range of the glycan box, we can skip this offset.
                        }

                        //Filter by OxoniumIon. The intensities depend on the scan alone, so they are read once per scan.
                        oxoniumIonIntensities ??= GlycoPeptides.ScanOxoniumIonFilter(theScan, ProductSearchMode);

                        //The oxoniumIonIntensities is related with Glycan.AllOxoniumIons (the [9] is 204). A spectrum needs to have 204.0867 to be considered as a glycopeptide for now.
                        if (OxoniumIonFilter && oxoniumIonIntensities[OxoniumIon204Index] == 0)
                        {
                            continue;
                        }

                        //Find O-Glycan
                        FindOGlycan(theScan, scanIndex, scoreCutOff, theScanBestPeptide, rank, possibleGlycanMassLow, oxoniumIonIntensities, ref possibleMatches, precursorMass, notch, notchIndex, idsOfPeptidesPossiblyObserved);
                    }
                }
            }

            // One stable sort after the loop orders the matches exactly as re-sorting after every candidate did.
            if (possibleMatches.Count != 0)
            {
                possibleMatches = possibleMatches.OrderByDescending(p => p.Score).ToList();
            }

            return possibleMatches;
        }

        /// <summary>
        /// Valid the Graph created by this modPos and glycanBox.
        /// Check if the motif in peptide is sufficient to cover the motif in glycanBox.
        /// </summary>
        /// <param name="modPosMotifs"> The motif at each candidate glycosite of the peptide. </param>
        /// <param name="glycanBox"></param>
        /// <returns></returns>
        private static bool GraphCheck(string[] modPosMotifs, GlycanBox glycanBox)
        {
            // If the motifs number is less than the glycanBox, we can skip this graph.
            if (modPosMotifs.Length < glycanBox.NumberOfMods)
                return false;

            // Check if the motif in peptide is sufficient to cover the motif in glycanBox.
            return glycanBox.GetMotifCount().CoveredBy(modPosMotifs, modPosMotifs.Length - 1);
        }

    }
}

