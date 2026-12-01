using Chemistry;
using EngineLayer;
using EngineLayer.GlycoSearch;
using MassSpectrometry;
using MzLibUtil;
using NUnit.Framework;
using Omics.Fragmentation;
using System.Collections.Generic;
using System.Linq;

namespace Test
{
    /// <summary>
    /// The conservative fallback of the N-glycan trimannosyl core filter: when the matched ions fail the core rule, the two base
    /// cores, Y* (peptide + 83.038) and Y1 (peptide + 203.079), are looked for as raw peaks at any charge up to the precursor charge,
    /// because the fragment deconvolution can miss these heavy, multiply charged ions. Both must be present.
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

        [Test]
        public static void PeakAtAnyCharge_FindsAMultiplyChargedPeak_UpToThePrecursorCharge_WithinTheProductTolerance()
        {
            var scan = Scan(precursorCharge: 3, insertedPeaks: Y1.ToMz(2));
            Assert.That(GlycoPeptides.PeakAtAnyCharge(scan, Y1, ProductTolerance, MaxFragmentCharge), Is.True, "a 2+ peak is found when the precursor is 3+");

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
        }

        [Test]
        public static void BaseCoresInRawPeaks_PassesOnlyWhenBothYStarAndY1AreFound()
        {
            Assert.That(GlycoPeptides.ScanTrimannosylCoreFilter(new List<MatchedFragmentIon>(), HighMannose), Is.False,
                "premise: with no matched core ions the core filter rejects the candidate");

            var both = Scan(precursorCharge: 4, insertedPeaks: new[] { YStar.ToMz(2), Y1.ToMz(2) });
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(both, PeptideMass, new List<MatchedFragmentIon>(), HighMannose, ProductTolerance, MaxFragmentCharge), Is.True,
                "Y* and Y1 present as 2+ raw peaks");

            var onlyY1 = Scan(precursorCharge: 4, insertedPeaks: Y1.ToMz(2));
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(onlyY1, PeptideMass, new List<MatchedFragmentIon>(), HighMannose, ProductTolerance, MaxFragmentCharge), Is.False,
                "one base core is not enough");

            // Y1 already matched the usual way, Y* only as a raw 3+ peak: the two sources count together
            var matchedY1 = new List<MatchedFragmentIon> { MatchedCore(203, Y1, charge: 1) };
            var onlyYStar = Scan(precursorCharge: 4, insertedPeaks: YStar.ToMz(3));
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(onlyYStar, PeptideMass, matchedY1, HighMannose, ProductTolerance, MaxFragmentCharge), Is.True);
        }

        /// <summary> Peaks where cores would be, but shifted by a mass no core has: nothing may pass. </summary>
        [Test]
        public static void BaseCoresInRawPeaks_RejectsPeaksAtShiftedCoreMasses()
        {
            var shifted = Scan(precursorCharge: 4, insertedPeaks: new[] { (YStar + 5.5).ToMz(1), (YStar + 5.5).ToMz(2), (Y1 + 5.5).ToMz(1), (Y1 + 5.5).ToMz(2) });
            Assert.That(GlycoPeptides.BaseCoresInRawPeaks(shifted, PeptideMass, new List<MatchedFragmentIon>(), HighMannose, ProductTolerance, MaxFragmentCharge), Is.False);
        }

        /// <summary>
        /// A centroided MS2 scan with a precursor of the given charge, holding the inserted Y ion peaks (m/z) plus a few unrelated peaks.
        /// </summary>
        private static Ms2ScanWithSpecificMass Scan(int precursorCharge, params double[] insertedPeaks)
        {
            double[] mzs = insertedPeaks.Concat(new[] { 204.0867, 366.1395, 512.27, 1500.71 }).OrderBy(m => m).ToArray();
            double[] intensities = mzs.Select(_ => 1000.0).ToArray();
            var dataScan = new MsDataScan(new MzSpectrum(mzs, intensities, false), 2, 2, true, Polarity.Positive, double.NaN, null, null, MZAnalyzerType.Orbitrap,
                double.NaN, null, null, "scan=2", double.NaN, null, null, double.NaN, null, DissociationType.HCD, 1, null);
            double precursorMass = PeptideMass + (double)HighMannose.Mass / 1E5;
            return new Ms2ScanWithSpecificMass(dataScan, precursorMass.ToMz(precursorCharge), precursorCharge, null, new CommonParameters());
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
    }
}
