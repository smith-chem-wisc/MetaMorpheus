namespace EngineLayer
{
    /// <summary>
    /// A precursor mass difference acceptor whose accepted masses are a fixed set of discrete offsets (notches), each with its own
    /// tolerance window: the exact acceptors (one notch, at 0) and the dot acceptor (one notch per mass shift). A search that tries
    /// each offset as its own hypothesis, as glyco search does, needs the offsets and their windows themselves; an interval or open
    /// acceptor has a range rather than offsets, so it does not implement this and such a search can reject it.
    /// </summary>
    public interface IDiscreteNotchMassDiffAcceptor
    {
        /// <summary> How many notches there are, in the order <see cref="GetNotch"/>, <see cref="GetOffset"/> and
        /// <see cref="GetObservedMassBounds"/> index them. </summary>
        int NotchCount { get; }

        /// <summary> The notch ID of the <paramref name="j"/>th notch, as <see cref="MassDiffAcceptor.Accepts"/> returns it and a match stores it. </summary>
        int GetNotch(int j);

        /// <summary> The mass offset of the <paramref name="j"/>th notch in Da: the observed precursor mass minus the theoretical mass. </summary>
        double GetOffset(int j);

        /// <summary>
        /// The observed precursor masses the <paramref name="j"/>th notch accepts for <paramref name="theoreticalMass"/>: the tolerance
        /// window around the theoretical mass plus the offset, computed exactly as the Classic search computes it.
        /// </summary>
        void GetObservedMassBounds(int j, double theoreticalMass, out double minimum, out double maximum);
    }
}
