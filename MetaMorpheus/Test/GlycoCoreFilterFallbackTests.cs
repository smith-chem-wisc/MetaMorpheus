using Chemistry;
using EngineLayer;
using EngineLayer.GlycoSearch;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics.Fragmentation;
using Omics.Modifications;
using Proteomics;
using Proteomics.ProteolyticDigestion;
using System.Collections.Generic;
using System.Linq;
using System.Reflection;

namespace Test
{
    /// <summary>
    /// The conservative fallback of the N-glycan trimannosyl core filter: when the matched ions fail the core rule, the two base
    /// cores, Y* (peptide + 83.038) and Y1 (peptide + 203.079), are looked for as raw peaks at any charge up to the precursor charge,
    /// because the fragment deconvolution can miss these heavy, multiply charged ions. Both must be present, and at least one Y ion
    /// must have matched the usual way, so a candidate without glycan score is never let through.
    /// </summary>
    [TestFixture]
    public static class GlycoCoreFilterFallbackTests
    {
        private const double PeptideMass = 2000.0;
        private static readonly double YStar = PeptideMass + Glycan.TrimannosylCores[83];
        private static readonly double Y1 = PeptideMass + Glycan.TrimannosylCores[203];
        private static readonly Tolerance ProductTolerance = new AbsoluteTolerance(0.01);
        private const int MaxFragmentCharge = 10; // the default product deconvolution maximum charge

        // HexNAc(2)Hex(5): an N-glycan whose cores include Y* and Y1
        private static readonly Glycan HighMannose = Glycan.Struct2Glycan("(N(N(H(H(H))(H(H)))))", 0).First();

        // a matched Y ion that is not a core (the glycan minus one Hex is still on the peptide), so it adds glycan score but no core
        private static List<MatchedFragmentIon> OneMatchedNonCoreYIon => new() { MatchedYIon(lostGlycan: 162.05282, charge: 1) };

        [Test]
        public static void PeakAtAnyCharge_FindsAPeakAtAnyChargeUpToThePrecursorCharge_WithinTheProductTolerance()
        {
            var scanWithY1AtTwoPlus = Scan(precursorCharge: 3, insertedPeaks: Y1.ToMz(2));
            Assert.That(GlycoPeptides.PeakAtAnyCharge(scanWithY1AtTwoPlus, Y1, ProductTolerance, MaxFragmentCharge), Is.True, "a 2+ peak is found when the precursor is 3+");

            var scanWithY1AtOnePlus = Scan(precursorCharge: 3, insertedPeaks: Y1.ToMz(1));
            Assert.That(GlycoPeptides.PeakAtAnyCharge(scanWithY1AtOnePlus, Y1, ProductTolerance, MaxFragmentCharge), Is.True, "a 1+ peak is found too");

            var singlyChargedPrecursor = Scan(precursorCharge: 1, insertedPeaks: Y1.ToMz(2));
            Assert.That(GlycoPeptides.PeakAtAnyCharge(singlyChargedPrecursor, Y1, ProductTolerance, MaxFragmentCharge), Is.False,
                "charges above the precursor charge are not tried");

            var offByFiveHundredths = Scan(precursorCharge: 3, insertedPeaks: (Y1 + 0.05).ToMz(2));
            Assert.That(GlycoPeptides.PeakAtAnyCharge(offByFiveHundredths, Y1, ProductTolerance, MaxFragmentCharge), Is.False, "0.05 Da off is outside the tolerance");

            // the search's fragment charge limit applies when it is lower than the precursor charge
            var quadruplyChargedPrecursor = Scan(precursorCharge: 4, insertedPeaks: Y1.ToMz(2));
            Assert.That(GlycoPeptides.PeakAtAnyCharge(quadruplyChargedPrecursor, Y1, ProductTolerance, maxFragmentCharge: 1), Is.False,
                "fragments limited to 1+ by the settings: a 2+ peak is not looked for");
            Assert.That(GlycoPeptides.PeakAtAnyCharge(quadruplyChargedPrecursor, Y1, ProductTolerance, maxFragmentCharge: 2), Is.True);

            // positive mode only, as glyco search is
            var negativePrecursor = Scan(precursorCharge: -3, insertedPeaks: Y1.ToMz(2));
            Assert.That(GlycoPeptides.PeakAtAnyCharge(negativePrecursor, Y1, ProductTolerance, MaxFragmentCharge), Is.False, "a negative precursor finds nothing");
        }

        [Test]
        public static void BaseCoresInRawPeaks_PassesOnlyWithBothYStarAndY1_AndAMatchedYIon()
        {
            Assert.That(GlycoPeptides.ScanTrimannosylCoreFilter(OneMatchedNonCoreYIon, HighMannose), Is.False,
                "premise: one matched non-core Y ion does not pass the core filter");

            var both = Scan(precursorCharge: 4, insertedPeaks: new[] { YStar.ToMz(2), Y1.ToMz(2) });
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(both, PeptideMass, OneMatchedNonCoreYIon, HighMannose, ProductTolerance, MaxFragmentCharge), Is.True,
                "Y* and Y1 present as 2+ raw peaks, and one Y ion matched");
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(both, PeptideMass, new List<MatchedFragmentIon>(), HighMannose, ProductTolerance, MaxFragmentCharge), Is.False,
                "no matched Y ion: no glycan score, so the candidate is not let through even with both cores present");

            var onlyY1 = Scan(precursorCharge: 4, insertedPeaks: Y1.ToMz(2));
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(onlyY1, PeptideMass, OneMatchedNonCoreYIon, HighMannose, ProductTolerance, MaxFragmentCharge), Is.False,
                "one base core is not enough");

            // a core already matched the usual way counts with the other found as a raw peak, either way round
            var onlyYStar = Scan(precursorCharge: 4, insertedPeaks: YStar.ToMz(3));
            var matchedY1 = new List<MatchedFragmentIon> { MatchedCore(203, Y1, charge: 1) };
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(onlyYStar, PeptideMass, matchedY1, HighMannose, ProductTolerance, MaxFragmentCharge), Is.True,
                "Y1 matched, Y* as a raw 3+ peak");

            var onlyY1Raw = Scan(precursorCharge: 4, insertedPeaks: Y1.ToMz(3));
            var matchedYStar = new List<MatchedFragmentIon> { MatchedCore(83, YStar, charge: 1) };
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(onlyY1Raw, PeptideMass, matchedYStar, HighMannose, ProductTolerance, MaxFragmentCharge), Is.True,
                "Y* matched, Y1 as a raw 3+ peak");
        }

        /// <summary> Peaks where cores would be, but shifted by a mass no core has: nothing may pass. </summary>
        [Test]
        public static void BaseCoresInRawPeaks_RejectsPeaksAtShiftedCoreMasses()
        {
            var shifted = Scan(precursorCharge: 4, insertedPeaks: new[] { (YStar + 5.5).ToMz(1), (YStar + 5.5).ToMz(2), (Y1 + 5.5).ToMz(1), (Y1 + 5.5).ToMz(2) });
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(shifted, PeptideMass, OneMatchedNonCoreYIon, HighMannose, ProductTolerance, MaxFragmentCharge), Is.False);
        }

        /// <summary>
        /// The fallback inside the N-glycan search itself. A synthetic scan of PEPNGSIDEK carrying HexNAc(2)Hex(5): its backbone ions and
        /// one non-core Y ion are singly charged, but its two base cores are present only as 2+ peaks, which the deconvolution reads as
        /// 1+ and so never matches. Without those 2+ peaks the core filter rejects the glycopeptide; with them, FindNGlycan reports it,
        /// with a glycan score above 0.
        /// </summary>
        [Test]
        public static void FindNGlycan_ReportsTheGlycopeptide_WhenItsBaseCoresAreOnlyDoublyCharged()
        {
            var parameters = new CommonParameters(dissociationType: DissociationType.HCD, trimMsMsPeaks: false,
                precursorMassTolerance: new PpmTolerance(10), productMassTolerance: new PpmTolerance(20));
            PeptideWithSetModifications peptide = new Protein("PEPNGSIDEK", "P_N")
                .Digest(new DigestionParams(minPeptideLength: 5), new List<Modification>(), new List<Modification>())
                .Cast<PeptideWithSetModifications>().Single(p => p.BaseSequence == "PEPNGSIDEK");

            var engine = new GlycoSearchEngine(new List<GlycoSpectralMatch>[0], new Ms2ScanWithSpecificMass[0], new List<PeptideWithSetModifications> { peptide },
                null, null, 0, parameters, null, "OGlycan.gdb", "NGlycan.gdb", GlycoSearchType.NGlycanSearch, 30, 3, false, null);
            Glycan glycan = engine.NGlycans.First(g => Glycan.GetKindString(g.Kind) == "H5N2" && g.Target.ToString() == "Nxs");
            double glycanMass = (double)glycan.Mass / 1E5;
            double precursorMass = peptide.MonoisotopicMass + glycanMass;
            double yStar = peptide.MonoisotopicMass + Glycan.TrimannosylCores[83];
            double y1 = peptide.MonoisotopicMass + Glycan.TrimannosylCores[203];

            // All HCD fragments of the glycopeptide: the peptide's b/y ions plus the glycan's Y ions (ProductType.M).
            int site = GlycoSpectralMatch.GetPossibleModSites(peptide, new[] { "Nxs" }).Keys.First();
            var hcdFragments = new List<Product>();
            GlycoPeptides.GenerateGlycopeptide(site, peptide, glycan).Fragment(DissociationType.HCD, FragmentationTerminus.Both, hcdFragments);

            // The backbone (b/y) ions only, put in the spectrum as 1+ peaks: they match normally and give the peptide its score.
            List<Product> backboneIons = hcdFragments.Where(p => p.ProductType != ProductType.M).ToList();
            List<double> singlyChargedPeaks = backboneIons.Select(p => p.NeutralMass.ToMz(1)).ToList();

            // Add one non-core Y ion to the spectrum (1+), so the candidate has the matched Y ion BaseCoresInRawPeaks requires.
            // It is not a core, so the normal core filter still fails, and only the fallback can let the glycopeptide through.
            Product nonCoreYIon = GlycoPeptides.GetGlycanYIons(precursorMass, glycan)
                .First(p => p.NeutralLoss > 0 && !Glycan.TrimannosylCores.ContainsKey((int)(glycanMass - p.NeutralLoss)));
            singlyChargedPeaks.Add(nonCoreYIon.NeutralMass.ToMz(1));

            List<GlycoSpectralMatch> withoutCores = FindNGlycan(engine, peptide, SyntheticScan(singlyChargedPeaks, precursorMass, 3, parameters), glycanMass);
            Assert.That(withoutCores.Where(g => g.NGlycan?.Single() == glycan), Is.Empty, "premise: without its cores the core filter rejects the glycopeptide");

            // The same spectrum plus the two base cores, Y* and Y1, only as 2+ peaks.
            double[] doublyChargedCorePeaks = { yStar.ToMz(2), y1.ToMz(2) };
            List<GlycoSpectralMatch> withDoublyChargedCores = FindNGlycan(engine, peptide,
                SyntheticScan(singlyChargedPeaks.Concat(doublyChargedCorePeaks), precursorMass, 3, parameters), glycanMass);
            GlycoSpectralMatch found = withDoublyChargedCores.SingleOrDefault(g => g.NGlycan?.Single() == glycan);
            Assert.That(found, Is.Not.Null, "the fallback finds the 2+ cores and lets the glycopeptide through");
            Assert.That(found.GlycanScore, Is.GreaterThan(0), "it has glycan score, so it is reported as an N-glycopeptide");
        }

        /// <summary> Runs the private FindNGlycan for one peptide on one scan, at the observed precursor mass, and returns its matches. </summary>
        private static List<GlycoSpectralMatch> FindNGlycan(GlycoSearchEngine engine, PeptideWithSetModifications peptide, Ms2ScanWithSpecificMass scan, double glycanMass)
        {
            var possibleMatches = new List<GlycoSpectralMatch>();
            double[] oxoniumIonIntensities = new double[Glycan.AllOxoniumIonsIncludingCustoms.Length];
            // scan, scan index, score cutoff, peptide, rank, lowest glycan mass, oxonium intensities, matches, precursor mass, notch, notch index
            object[] args = { scan, 0, 3, peptide, 0, glycanMass - 1, oxoniumIonIntensities, possibleMatches, scan.PrecursorMass, 0, 0 };
            MethodInfo findNGlycan = typeof(GlycoSearchEngine).GetMethod("FindNGlycan", BindingFlags.NonPublic | BindingFlags.Instance);
            Assert.That(findNGlycan, Is.Not.Null, "FindNGlycan was renamed or its signature changed.");
            findNGlycan.Invoke(engine, args);
            return possibleMatches;
        }

        /// <summary>
        /// A centroided MS2 scan with a precursor of the given charge, holding the inserted Y ion peaks (m/z) plus a few unrelated peaks.
        /// </summary>
        private static Ms2ScanWithSpecificMass Scan(int precursorCharge, params double[] insertedPeaks)
        {
            double precursorMass = PeptideMass + (double)HighMannose.Mass / 1E5;
            return SyntheticScan(insertedPeaks.Concat(new[] { 204.0867, 366.1395, 512.27, 1500.71 }), precursorMass, precursorCharge, new CommonParameters());
        }

        /// <summary> A centroided HCD MS2 scan holding exactly the given peaks (m/z), all at the same intensity. </summary>
        private static Ms2ScanWithSpecificMass SyntheticScan(IEnumerable<double> peakMzs, double precursorMass, int precursorCharge, CommonParameters parameters)
        {
            double[] mzs = peakMzs.Distinct().OrderBy(m => m).ToArray();
            double[] intensities = mzs.Select(_ => 1000.0).ToArray();
            // the total ion current is set, since the score's intensity fraction divides by it
            var dataScan = new MsDataScan(new MzSpectrum(mzs, intensities, false), 2, 2, true, Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap,
                intensities.Sum(), null, null, "scan=2", double.NaN, null, null, double.NaN, null, DissociationType.HCD, 1, null);
            return new Ms2ScanWithSpecificMass(dataScan, precursorMass.ToMz(precursorCharge), precursorCharge, null, parameters);
        }

        /// <summary>
        /// A matched Y ion keeping the given core on the peptide, as the glycan search builds it: its neutral loss is the part of the
        /// glycan that was lost (the whole glycan minus the core).
        /// </summary>
        private static MatchedFragmentIon MatchedCore(int coreKey, double neutralMass, int charge)
        {
            double lostGlycan = (double)HighMannose.Mass / 1E5 - Glycan.TrimannosylCores[coreKey];
            var product = new Product(ProductType.M, FragmentationTerminus.Both, neutralMass, 0, 0, lostGlycan);
            return new MatchedFragmentIon(product, neutralMass.ToMz(charge), 1000, charge);
        }

        /// <summary> A matched Y ion that lost <paramref name="lostGlycan"/> of the glycan (whatever is left stays on the peptide). </summary>
        private static MatchedFragmentIon MatchedYIon(double lostGlycan, int charge)
        {
            double neutralMass = PeptideMass + (double)HighMannose.Mass / 1E5 - lostGlycan;
            var product = new Product(ProductType.M, FragmentationTerminus.Both, neutralMass, 0, 0, lostGlycan);
            return new MatchedFragmentIon(product, neutralMass.ToMz(charge), 1000, charge);
        }
    }
}
