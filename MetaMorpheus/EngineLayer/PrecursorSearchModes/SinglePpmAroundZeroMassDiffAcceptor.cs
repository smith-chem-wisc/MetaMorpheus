using System;
using System.Collections.Generic;

namespace EngineLayer
{
    public class SinglePpmAroundZeroSearchMode : MassDiffAcceptor, IDiscreteNotchMassDiffAcceptor
    {
        private readonly double PpmTolerance;

        public SinglePpmAroundZeroSearchMode(double ppmTolerance) : base(ppmTolerance + "ppmAroundZero")
        {
            this.PpmTolerance = ppmTolerance;
        }

        public override int Accepts(double scanPrecursorMass, double peptideMass)
        {
            return Math.Abs(((scanPrecursorMass - peptideMass) / (peptideMass)) * 1e6) < PpmTolerance ? 0 : -1;
        }

        public override IEnumerable<AllowedIntervalWithNotch> GetAllowedPrecursorMassIntervalsFromTheoreticalMass(double peptideMonoisotopicMass)
        {
            var diff = PpmTolerance / 1e6 * peptideMonoisotopicMass;
            yield return new AllowedIntervalWithNotch(peptideMonoisotopicMass - diff, peptideMonoisotopicMass + diff, 0);
        }
        public int NotchCount => 1;

        public int GetNotch(int j) => 0;

        public double GetOffset(int j) => 0;

        /// <summary> The same interval as <see cref="GetAllowedPrecursorMassIntervalsFromTheoreticalMass"/>. </summary>
        public void GetObservedMassBounds(int j, double theoreticalMass, out double minimum, out double maximum)
        {
            var diff = PpmTolerance / 1e6 * theoreticalMass;
            minimum = theoreticalMass - diff;
            maximum = theoreticalMass + diff;
        }

        public override IEnumerable<AllowedIntervalWithNotch> GetAllowedPrecursorMassIntervalsFromObservedMass(double peptideMonoisotopicMass)
        {
            var diff = PpmTolerance / 1e6 * peptideMonoisotopicMass;
            yield return new AllowedIntervalWithNotch(peptideMonoisotopicMass - diff, peptideMonoisotopicMass + diff, 0);
        }

        public override string ToProseString()
        {
            return (String.Format("{0:0.0}", PpmTolerance) + " ppm around zero");
        }

        public override string ToString()
        {
            return FileNameAddition + " ppmAroundZero " + PpmTolerance;
        }
    }
}