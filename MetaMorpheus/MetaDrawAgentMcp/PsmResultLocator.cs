using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;

namespace MetaDrawCli;

/// <summary>
/// Reads the identity a MetaDraw row needs straight out of a PSM result table so the
/// caller does not have to repeat the spectra file name. Nothing here loads mzLib or
/// the GUI; it only understands the tab-separated header.
/// </summary>
public static class PsmResultLocator
{
    private static readonly string[] SpectraExtensions =
    {
        ".raw", ".mzml", ".mgf", ".msalign", ".baf", ".tdf", ".tdf_bin", ".tsf", ".tsf_bin", ".d"
    };

    public static string ResolveFileName(string resultPath, int scanNumber, string fullSequence, int precursorCharge)
    {
        if (string.IsNullOrWhiteSpace(resultPath) || !File.Exists(resultPath))
            throw new FileNotFoundException("The result table was not found.", resultPath);

        using var reader = new StreamReader(resultPath);
        string headerLine = reader.ReadLine();
        if (headerLine == null)
            throw new InvalidOperationException($"'{resultPath}' is empty.");

        string[] header = headerLine.Split('\t');
        int fileNameIndex = FindColumn(header, "File Name Only", "File Name");
        int scanIndex = FindColumn(header, "MS2 Scan Number", "Scan Number");
        int sequenceIndex = FindColumn(header, "Full Sequence");
        int chargeIndex = FindColumn(header, "Precursor Charge");

        if (fileNameIndex < 0 || scanIndex < 0 || sequenceIndex < 0 || chargeIndex < 0)
        {
            throw new InvalidOperationException(
                $"'{Path.GetFileName(resultPath)}' is missing one of the columns MetaDraw needs: " +
                "File Name Only (or File Name), MS2 Scan Number (or Scan Number), Full Sequence, Precursor Charge. " +
                "Pass --file-name to supply the spectra name explicitly.");
        }

        int requiredIndex = Math.Max(Math.Max(fileNameIndex, scanIndex), Math.Max(sequenceIndex, chargeIndex));
        string matchedFileName = null;
        while (reader.ReadLine() is { } line)
        {
            string[] cells = line.Split('\t');
            if (cells.Length <= requiredIndex)
                continue;

            if (!int.TryParse(cells[scanIndex], NumberStyles.Integer, CultureInfo.InvariantCulture, out int scan)
                || scan != scanNumber)
                continue;

            if (!double.TryParse(cells[chargeIndex], NumberStyles.Float, CultureInfo.InvariantCulture, out double charge)
                || Math.Abs(charge - precursorCharge) > 0.01)
                continue;

            if (!string.Equals(cells[sequenceIndex], fullSequence, StringComparison.Ordinal))
                continue;

            string fileName = cells[fileNameIndex].Trim();
            if (fileName.Length > 0)
            {
                if (matchedFileName != null && !string.Equals(matchedFileName, fileName, StringComparison.OrdinalIgnoreCase))
                    throw new InvalidOperationException("Several spectra file names match this scan, sequence, and charge. Pass --file-name to select one explicitly.");
                matchedFileName = fileName;
            }
        }

        if (matchedFileName != null)
            return matchedFileName;

        throw new InvalidOperationException(
            $"No row in '{Path.GetFileName(resultPath)}' matched scan {scanNumber}, charge {precursorCharge}, " +
            $"and the supplied sequence. Pass --file-name to skip this lookup.");
    }

    /// <summary>
    /// Looks for a spectra file (or Bruker .d directory) beside the result table whose
    /// name matches the row's "File Name Only" value.
    /// </summary>
    public static string[] FindSpectra(string resultPath, string fileName)
    {
        string directory = Path.GetDirectoryName(Path.GetFullPath(resultPath));
        if (directory == null || !Directory.Exists(directory) || string.IsNullOrWhiteSpace(fileName))
            return Array.Empty<string>();

        var matches = new List<string>();
        foreach (string entry in Directory.EnumerateFileSystemEntries(directory))
        {
            string name = Path.GetFileName(entry);
            bool nameMatches = name.Equals(fileName, StringComparison.OrdinalIgnoreCase)
                || name.StartsWith(fileName + ".", StringComparison.OrdinalIgnoreCase);
            if (!nameMatches)
                continue;

            if (Directory.Exists(entry))
            {
                if (name.EndsWith(".d", StringComparison.OrdinalIgnoreCase))
                    matches.Add(entry);
                continue;
            }

            if (SpectraExtensions.Any(extension => name.EndsWith(extension, StringComparison.OrdinalIgnoreCase)))
                matches.Add(entry);
        }

        return matches.OrderBy(path => path, StringComparer.OrdinalIgnoreCase).ToArray();
    }

    private static int FindColumn(string[] header, params string[] names)
    {
        foreach (string name in names)
        {
            for (int i = 0; i < header.Length; i++)
            {
                if (string.Equals(header[i].Trim(), name, StringComparison.OrdinalIgnoreCase))
                    return i;
            }
        }

        return -1;
    }
}
