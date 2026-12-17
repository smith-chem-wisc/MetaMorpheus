using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Text;
using EngineLayer;
using EngineLayer.DiaLibrarySearch;
using FlashLFQ;
using MassSpectrometry;
using Readers;

namespace TaskLayer
{
    /// <summary>What a label-free quantification did: the settings FlashLFQ ran with, and what went into it and came out.</summary>
    internal sealed record LabelFreeQuantificationFacts
    {
        /// <summary>The settings FlashLFQ ran with (<see cref="FlashLfqEngine.FlashParams"/>).</summary>
        public required FlashLfqParameters Settings { get; init; }
        /// <summary>The spectra files, as the design placed them.</summary>
        public required IReadOnlyList<SpectraFileInfo> Files { get; init; }
        /// <summary>The files were placed by an ExperimentalDesign.tsv; otherwise each file is its own sample.</summary>
        public bool DesignFromFile { get; init; }
        /// <summary>The identification filter, as results.txt states it.</summary>
        public required string Filter { get; init; }
        /// <summary>Target spectral matches handed to FlashLFQ.</summary>
        public int SpectralMatches { get; init; }
        /// <summary>The search built protein groups by parsimony.</summary>
        public bool Parsimony { get; init; }
        /// <summary>Parsimony treated peptides that differ only in their modifications as different peptides.</summary>
        public bool ModifiedPeptidesAreDifferent { get; init; }
        /// <summary>Parsimony left out protein groups with one peptide.</summary>
        public bool NoOneHitWonders { get; init; }
        /// <summary>The SILAC labels, if any.</summary>
        public IReadOnlyList<string> SilacLabels { get; init; } = Array.Empty<string>();
        /// <summary>Contaminants are written to the tables.</summary>
        public bool ContaminantsWritten { get; init; }
    }

    /// <summary>What an isobaric quantification did.</summary>
    internal sealed record MultiplexQuantificationFacts
    {
        /// <summary>The label, e.g. TMT11.</summary>
        public required string Tag { get; init; }
        /// <summary>Its channels.</summary>
        public int Channels { get; init; }
        /// <summary>Spectra files.</summary>
        public int Files { get; init; }
        /// <summary>Plexes.</summary>
        public int Plexes { get; init; }
        /// <summary>The identification filter, as results.txt states it.</summary>
        public required string Filter { get; init; }
        /// <summary>Spectral matches quantified.</summary>
        public int SpectralMatches { get; init; }
        /// <summary>Spectral matches with reporter ions but no label, left out.</summary>
        public int Unlabelled { get; init; }
        /// <summary>Peptides shared between protein groups count towards each.</summary>
        public bool SharedPeptides { get; init; }
        /// <summary>Contaminants are quantified and written.</summary>
        public bool ContaminantsWritten { get; init; }
    }

    /// <summary>What a DIA library search's quantification did.</summary>
    internal sealed record DiaQuantificationFacts
    {
        /// <summary>The settings the quantities were made with.</summary>
        public required DiaLibrarySearchParameters Settings { get; init; }
        /// <summary>Spectra files searched.</summary>
        public int Files { get; init; }
        /// <summary>The library given, or null when the search predicted its own.</summary>
        public string Library { get; init; }
        /// <summary>The q-value threshold, as results.txt states it.</summary>
        public required string Threshold { get; init; }
        /// <summary>The target rows of AllDiaPrecursors.tsv.</summary>
        public required IReadOnlyCollection<DiaPrecursorFromTsv> Precursors { get; init; }
        /// <summary>Contaminants are written to the tables.</summary>
        public bool ContaminantsWritten { get; init; }
    }

    /// <summary>
    /// <c>QuantificationMethods.md</c>: how the quantities a search writes were made, in words and with references, written
    /// from what the search did beside the tables it describes. A search that was asked to quantify and did not says why.
    /// </summary>
    public static class QuantificationMethods
    {
        /// <summary>The file's name.</summary>
        public const string FileName = "QuantificationMethods.md";

        /// <summary>The text: a label-free section, an isobaric section, a DIA section, or why quantification was not done.</summary>
        /// <param name="metaMorpheusVersion">MetaMorpheus's version.</param>
        /// <param name="labelFree">What label-free quantification did, or null.</param>
        /// <param name="labelFreeResults">Its results, after contaminant rows were removed, or null.</param>
        /// <param name="multiplex">What isobaric quantification did, or null.</param>
        /// <param name="notDone">Why quantification was asked for and not done, or null.</param>
        /// <param name="dia">What a DIA library search's quantification did, or null.</param>
        internal static string Text(string metaMorpheusVersion, LabelFreeQuantificationFacts labelFree, FlashLfqResults labelFreeResults,
            MultiplexQuantificationFacts multiplex, string notDone, DiaQuantificationFacts dia = null)
        {
            var md = new StringBuilder("# Quantification methods\n\n");
            string metaMorpheus = metaMorpheusVersion.Length > 0 && char.IsDigit(metaMorpheusVersion[0]) ? $"MetaMorpheus {metaMorpheusVersion}" : "a MetaMorpheus build that is not a release";
            md.Append($"How the quantities in this folder were made. Written by {metaMorpheus} with mzLib {MzLibVersion} ")
                .Append("from what this search did; nothing here is written by hand. No statistics are part of a search: a differential analysis ")
                .Append("writes its own `StatisticalReport.md`.\n\n");
            var references = new List<string>();
            string Cite(string reference)
            {
                if (!references.Contains(reference)) references.Add(reference);
                return $"[{references.IndexOf(reference) + 1}]";
            }

            if (notDone != null)
                md.Append($"**Not quantified.** Quantification was asked for and not done: {notDone.TrimEnd('.')}. No quantity in this folder comes from it.\n");
            else if (labelFree != null && labelFreeResults != null)
                LabelFree(md, labelFree, labelFreeResults, Cite);
            else if (multiplex != null)
                Multiplex(md, multiplex, Cite);
            else if (dia != null)
                Dia(md, dia, Cite);
            else
                md.Append("**Not quantified.** Quantification was asked for and not done: no identification passed the filters. No quantity in this folder comes from it.\n");

            if (references.Count > 0)
            {
                md.Append("\nReferences:\n\n");
                for (int i = 0; i < references.Count; i++) md.Append($"{i + 1}. {references[i]}\n");
            }
            return md.ToString();
        }

        private static void LabelFree(StringBuilder md, LabelFreeQuantificationFacts f, FlashLfqResults results, Func<string, string> cite)
        {
            var s = f.Settings;
            string group = GlobalVariables.AnalyteType.GetBioPolymerLabel();
            string form = GlobalVariables.AnalyteType.ToString().ToLowerInvariant();
            md.Append("## Label-free quantification\n\n")
                .Append($"{char.ToUpperInvariant(form[0])}{form[1..]} intensities were measured by FlashLFQ {cite(FlashLfq)} within MetaMorpheus {cite(MetaMorpheus)}. The tables: `AllQuantifiedPeaks.tsv`, one row per ")
                .Append($"chromatographic peak, match-between-runs candidates included and not filtered; `AllQuantified{GlobalVariables.AnalyteType}s.tsv`, one row per {form} ")
                .Append($"(a sequence with its modifications); and the `Intensity_` columns of `AllQuantified{group}Groups.tsv`.\n\n");

            var steps = new List<string>();
            int samples = f.Files.Select(x => (x.Condition, x.BiologicalReplicate)).Distinct().Count();
            steps.Add("**Samples.** " + (f.DesignFromFile
                ? $"`ExperimentalDesign.tsv` (copied here) places the {Count(f.Files.Count, "spectra file")} in {Count(samples, "sample")} of " +
                  $"{Count(f.Files.Select(x => x.Condition).Distinct().Count(), "condition")}, with {Count(f.Files.Select(x => x.Fraction).Distinct().Count(), "fraction")} " +
                  $"and at most {Count(f.Files.GroupBy(x => (x.Condition, x.BiologicalReplicate, x.Fraction)).Max(g => g.Count()), "technical replicate")} per fraction."
                : f.Files.Count == 1 ? "No `ExperimentalDesign.tsv`: the one spectra file is its own sample."
                : $"No `ExperimentalDesign.tsv`: each of the {Count(f.Files.Count, "spectra file")} is its own sample."));

            steps.Add($"**What was quantified.** {Count(f.SpectralMatches, "target spectral match", "target spectral matches")} at {f.Filter}. Each names one {form}" +
                (f.SilacLabels.Count > 0 ? "." : $", or several that differ only in where a modification sits and belong to one protein group; such a match counts as one {form} named by every site it leaves open.") +
                $" A {form} is reported when it passes the same threshold at the {form} level: {Count(results.PeptideModifiedSequences.Count, form)} {(results.PeptideModifiedSequences.Count == 1 ? "is" : "are")}." +
                (f.ContaminantsWritten ? " Contaminants are quantified and written." : $" Contaminants are quantified, and {form}s seen only in contaminants are left out of the tables.") +
                (s.MatchBetweenRuns ? " Decoy matches are used only to judge match-between-runs." : ""));

            string charges = s.IdSpecificChargeState ? "at each charge state it was identified at" : "at every charge state from the lowest to the highest identified in the search";
            steps.Add($"**A {form}'s intensity in a file.** Its peaks were traced in the MS1 scans {charges}, within {Num(s.PpmTolerance)} ppm, with at least " +
                $"{Count(s.NumIsotopesRequired, "isotope")} within {Num(s.IsotopePpmTolerance)} ppm. " +
                (s.Integrate
                    ? "A peak's intensity is the area under its elution profile. "
                    : "A peak's intensity is that of its most intense isotopic envelope: the summed isotopes in one MS1 scan and one charge state, not an area. ") +
                $"A {form}'s value in a file is that of its most intense peak there. A peak claimed by two {form}s that makes up more than 30% of one's value gives that {form} no value in that file.");

            if (s.MatchBetweenRuns)
            {
                // A transfer that was kept is a value whose detection type is MBR. A file with candidate transfers and no such value
                // lost every transfer: its q-values never reached the threshold.
                int Values(SpectraFileInfo file) => results.PeptideModifiedSequences.Values.Count(p => p.GetDetectionType(file) == DetectionType.MBR);
                var lost = results.Peaks.Where(p => p.Value.Any(x => x.DetectionType == DetectionType.MBR) && Values(p.Key) == 0)
                    .Select(p => p.Key.FilenameWithoutExtension).OrderBy(n => n, StringComparer.Ordinal).ToList();
                steps.Add($"**Match-between-runs.** A {form} identified in some files was looked for in the others, near the retention time predicted from {form}s both files share " +
                    $"(within {Num(s.MaxMbrRtWindow)} min). Each transfer was given a q-value, in each file, against decoy transfers at random retention times and of decoy {form}s " +
                    $"{cite(PipEcho)}. Transfers with q < {Num(s.MbrQValueThreshold)} were kept, and give {Count(results.SpectraFiles.Sum(Values), "value")} in the {form} table" +
                    (lost.Count == 0 ? "." : $"; {Count(lost.Count, "file")} lost every transfer and {(lost.Count == 1 ? "holds" : "hold")} MS/MS values only: {string.Join(", ", lost.Select(n => $"`{n}`"))}."));
            }
            else
                steps.Add("**Match-between-runs.** Off: every value comes from an identification in its own file.");

            steps.Add("**Normalization.** " + (s.Normalize
                ? $"FlashLFQ's {cite(FlashLfq)}, in three steps: fractions, by factors that make {form} intensities vary least between samples; then each sample, so that its median " +
                  $"{form} ratio to the first sample is 1; then each technical replicate, so that its median ratio to the first is 1. It assumes that most {form}s do not change."
                : "None: the values are as measured."));

            steps.Add("**Protein values.** " + (f.Parsimony
                ? $"Protein groups come from MetaMorpheus's parsimony {cite(MetaMorpheus)}" +
                  (f.ModifiedPeptidesAreDifferent ? $", with {form}s that differ only in their modifications treated as different" : "") +
                  (f.NoOneHitWonders ? $", leaving out groups with one {form}" : "") + ". "
                : "Without parsimony, each protein accession is its own group. ") +
                $"A group's value comes from its {form}s {(s.UseSharedPeptidesForProteinQuant || f.SilacLabels.Count > 0 ? "unique to it and shared with other groups" : "unique to it")}, modified forms included. " +
                $"In each sample a {form}'s value is the mean of its technical replicates in each fraction, from its most intense fraction. " +
                $"A median polish {cite(Tukey)} of those values' log2 sets each {form}'s own level aside; the group's value in a sample is 2 to the power of the overall level " +
                $"plus that sample's, times the group's number of {form}s. FlashLFQ's polish weighs each value by its inverse squared distance from the median, so it is close to Tukey's, " +
                $"not the same. A {form} seen in one sample only is set aside when another of the group's {form}s is seen in two or more.");

            if (f.SilacLabels.Count > 0)
                steps.Add($"**SILAC.** Labels: {string.Join("; ", f.SilacLabels)}. Each {form}'s labelled forms were quantified as above, and each label is written as a channel of its file.");

            steps.Add($"**Missing values.** Nothing was imputed. In `AllQuantified{GlobalVariables.AnalyteType}s.tsv` a 0 means no value, and its `Detection Type_` column says why; " +
                $"in `AllQuantified{group}Groups.tsv` a blank cell means no value. Neither is a measured zero.");
            steps.Add("**Site occupancy.** `CountOccupancy_` columns count spectral matches. `IntensityOccupancy_` columns divide the intensity of a site's modified forms by that of " +
                "every form covering it, from identifications in the file itself (no match-between-runs). They assume modified and unmodified forms ionize alike.");
            Steps(md, steps);
        }

        private static void Multiplex(StringBuilder md, MultiplexQuantificationFacts f, Func<string, string> cite)
        {
            md.Append($"## Isobaric quantification ({f.Tag})\n\n")
                .Append($"Reporter-ion intensities were read and summed by MetaMorpheus {cite(MetaMorpheus)} with mzLib's quantification engine. The tables: `RawQuantification.tsv`, ")
                .Append("one row per spectral match; `PeptideQuantification.tsv`; `ProteinGroupQuantification.tsv`; and the `Intensity_` columns of the protein group table.\n\n");
            Steps(md, new List<string>
            {
                $"**Samples.** `TmtDesign.txt` (copied here) names the samples of {Count(f.Plexes, "plex", "plexes")} in {Count(f.Files, "spectra file")}, {Count(f.Channels, "channel")} each.",
                $"**What was quantified.** {Count(f.SpectralMatches, "spectral match", "spectral matches")} at {f.Filter}. Each names one peptide, or several that differ only in where a " +
                "modification sits and belong to one protein group, and carries the label and reporter ions." +
                (f.Unlabelled > 0 ? $" {Count(f.Unlabelled, "match", "matches")} with reporter ions but no label were left out: their reporter signal came from co-isolated peptides." : "") +
                (f.ContaminantsWritten ? " Contaminants are quantified and written." : " Contaminants are left out."),
                "**Reporter intensity.** For each channel, the most intense peak within the label's reporter tolerance, in the scan the match came from, or in its most intense child " +
                "scan (MS3) when it has one. No correction was made for isotope impurities or for ions isolated with the peptide's.",
                $"**Peptide and protein values.** A peptide's value in a file and channel is the sum of its matches'; a protein group's is the sum of the values of its peptides " +
                $"{(f.SharedPeptides ? "unique to it and shared with other groups" : "unique to it")}, modified forms included. Nothing was normalized, and a plex's fractions stay separate columns.",
                "**Missing values.** Nothing was imputed. A 0 means no reporter peak, or no match, and so no value; it is not a measured zero.",
            });
        }

        private static void Dia(StringBuilder md, DiaQuantificationFacts f, Func<string, string> cite)
        {
            var s = f.Settings;
            string Kinds(Func<DiaPrecursorFromTsv, PrecursorQuantityKind?> kindOf)
            {
                string Rows(PrecursorQuantityKind kind) => f.Precursors.Count(p => kindOf(p) == kind).ToString("N0", CultureInfo.InvariantCulture) + $" `{kind}`";
                return $"{Rows(PrecursorQuantityKind.Value)}, {Rows(PrecursorQuantityKind.BelowFloor)} and {Rows(PrecursorQuantityKind.NotLooked)}";
            }
            md.Append("## DIA quantification\n\n")
                .Append($"Precursors were quantified from their fragments in the MS2 scans, by the DIA library search of MetaMorpheus {cite(MetaMorpheus)}. The table is `AllDiaPrecursors.tsv`: one row per ")
                .Append("precursor (a sequence with its modifications, at one charge) and spectra file, with its `Precursor Quantity` and its `MS1 Quantity`. ")
                .Append("No peptide or protein value is made: `AllDiaPeptides.tsv` and `AllDiaProteinGroups.tsv` hold no quantity.\n\n");
            Steps(md, new List<string>
            {
                "**Samples.** No experimental design is read: " + (f.Files == 1 ? "the one spectra file is its own sample." : $"each of the {Count(f.Files, "spectra file")} is its own sample."),
                "**The library.** " + (f.Library == null ? "Predicted by this search from the protein databases." : $"`{f.Library}`, given to the search.") +
                " `results.txt` describes it, its decoys included. Decoys are not quantified.",
                $"**What was quantified.** {Count(f.Precursors.Count, "target precursor row")} at a q-value of at most {f.Threshold}, both in the file and across the files that share its protease." +
                (f.ContaminantsWritten ? " Contaminants are quantified and written." : " Contaminants are left out."),

                // DiaLibrarySearchEngine.ScoreCandidates chooses the fragments and reads the traces; mzLib's FragmentQuantity.Area
                // integrates them, or InterferenceCorrectedAreas; DiaLibrarySearchTask.QuantifyAcrossRuns selects and sums
                $"**A precursor's quantity in a file** is a sum of fragment areas. The fragments are the library's most intense, {s.TopFragmentCount} at most, by the library's intensities as " +
                $"adjusted to that file" + (s.DiaNnFragmentFilter ? $", from those between m/z {Num(s.FragmentMinimumMz)} and 1800 with at least {Count(s.FragmentMinimumResidues, "residue")} (from all of them when fewer than 3 qualify)" : "") +
                $". In each MS2 scan a fragment's intensity is that of {(s.MostIntenseFragmentPeak ? "the most intense peak" : "the peak nearest its m/z")} within the file's fragment tolerance " +
                "(`DiaCalibrationSummary.tsv`). Its area is summed over the scans of the precursor's elution peak, less a flat baseline at the lower of the peak's two ends. " +
                "It is intensity times scans, not time, so files with different cycle times are not on one scale. " +
                (s.QuantityInterferenceCorrection ? $"Each trace was first corrected for interference, by DIA-NN's method {cite(DiaNn)}. "
                    : "Nothing is corrected for interference: another peptide's signal at a fragment's m/z is part of its area, and pulls ratios between files towards 1. ") +
                (s.QuantityFragmentCount is { } chosen
                    ? $"The sum is of the {chosen} fragments that follow the elution profile best on average over the files, chosen once for every file, as DIA-NN does {cite(DiaNn)}"
                    : "The sum is of every one of these fragments. They are chosen file by file, so a precursor's sums in two files need not hold the same ones") +
                (s.QuantityCorrelationGate > 0 ? $", leaving out, in each file, any that correlates with the profile below {Num(s.QuantityCorrelationGate)}." : "."),

                "**The MS1 quantity** is the area of the precursor's monoisotopic peak over the same scans, read from the MS1 scan nearest each MS2 scan, with the same baseline. It is a quantity of its own, " +
                "never added to the fragments' or used in their place.",

                "**Normalization.** None: the values are as measured.",

                $"**Missing values.** Nothing was imputed, and nothing was carried from one file to another: a precursor with no row for a file was not identified there. A blank quantity is not a measured zero, and " +
                $"its state column says what it is. `BelowFloor`: it was looked for, and nothing rose above the floor ({Num(DiaLibrarySearchEngine.QuantityFloor)}). `NotLooked`: there was nothing to measure, " +
                $"because fewer than {FragmentQuantity.MinimumFragments} fragments (or, for MS1, the one peak) gave an area. " +
                $"`Quantity State` holds {Kinds(p => p.QuantityState)}; `MS1 Quantity State` holds {Kinds(p => p.Ms1QuantityState)}.",
            });
        }

        private static void Steps(StringBuilder md, IReadOnlyList<string> steps)
        {
            for (int i = 0; i < steps.Count; i++) md.Append($"{i + 1}. {steps[i]}\n");
        }

        /// <summary>mzLib's version, as its package names it.</summary>
        private static string MzLibVersion => typeof(FlashLfqEngine).Assembly.GetName().Version is { } v ? $"{v.Major}.{v.Minor}.{v.Build}" : "unknown";

        private static string Count(int n, string one, string many = null) =>
            n.ToString("N0", CultureInfo.InvariantCulture) + " " + (n == 1 ? one : many ?? one + "s");

        private static string Num(double value) => value.ToString("0.###", CultureInfo.InvariantCulture);

        private const string MetaMorpheus = "Solntsev, S. K.; Shortreed, M. R.; Frey, B. L.; Smith, L. M. Enhanced Global Post-translational Modification Discovery with MetaMorpheus. " +
            "*J. Proteome Res.* **2018**, 17 (5), 1844-1851. https://doi.org/10.1021/acs.jproteome.7b00873";
        private const string FlashLfq = "Millikin, R. J.; Solntsev, S. K.; Shortreed, M. R.; Smith, L. M. Ultrafast Peptide Label-Free Quantification with FlashLFQ. " +
            "*J. Proteome Res.* **2018**, 17 (1), 386-391. https://doi.org/10.1021/acs.jproteome.7b00608";
        private const string PipEcho = "Solivais, A. J.; Boekweg, H.; Smith, L. M.; Noble, W. S.; Shortreed, M. R.; Payne, S. H.; Keich, U. Improved Detection of Differentially Abundant " +
            "Proteins through FDR-Control of Peptide-Identity-Propagation. *J. Proteome Res.* **2025**, 24 (9), 4437-4449. https://doi.org/10.1021/acs.jproteome.5c00065";
        private const string DiaNn = "Demichev, V.; Messner, C. B.; Vernardis, S. I.; Lilley, K. S.; Ralser, M. DIA-NN: Neural Networks and Interference Correction Enable Deep Proteome " +
            "Coverage in High Throughput. *Nat. Methods* **2020**, 17 (1), 41-44. https://doi.org/10.1038/s41592-019-0638-x";
        private const string Tukey = "Tukey, J. W. *Exploratory Data Analysis*; Addison-Wesley: Reading, MA, **1977**.";
    }
}
