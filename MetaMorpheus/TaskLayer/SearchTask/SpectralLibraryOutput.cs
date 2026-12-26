namespace TaskLayer
{
    /// <summary>The file or files a search's new spectral library is written as.</summary>
    public enum SpectralLibraryFormat
    {
        Msp,
        Msl,
        MspAndMsl
    }

    /// <summary>The retention times in a search's new spectral library.</summary>
    public enum SpectralLibraryRetentionTime
    {
        /// <summary>
        /// The scan time of the spectrum written, in minutes. It holds only for the run the spectrum came from, and a DIA
        /// library search refuses a library of them.
        /// </summary>
        Experimental,

        /// <summary>
        /// Each measured time on the iRT scale of the Biognosys iRT kit (GAGSSEPVTGLDAK at 0, LFLQFGAQGSPFLK at 100), so times
        /// from different runs compare. The kit does not have to be in the samples.
        /// </summary>
        BiognosysIrt
    }
}
