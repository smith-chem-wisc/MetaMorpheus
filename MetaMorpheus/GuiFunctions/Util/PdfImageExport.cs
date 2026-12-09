using System;
using System.Drawing;
using System.IO;
using Awazira.Pdf.Document;
using Awazira.Pdf.Graphics;
using Awazira.Pdf.Imaging;

namespace GuiFunctions.Util;

/// <summary>
/// Writes a bitmap as a single-page PDF file. The layout matches the earlier iText export:
/// a 36 pt page margin, and for <see cref="WriteFitted"/> a page 30 pt smaller than the
/// requested size with the image moved 30 pt up and to the left.
/// </summary>
internal static class PdfImageExport
{
    private const double PageMargin = 36;
    private const double PlotOffset = 30;

    /// <summary>
    /// Writes the bitmap on an A4 page at its natural size (from its resolution), shrunk to fit
    /// the page margins if needed, in the top-left corner of the content area.
    /// </summary>
    internal static void WriteOnA4Page(Bitmap bitmap, string path)
    {
        PdfImageXObject image = Load(bitmap);
        PdfPageSize pageSize = PdfPageSize.A4;

        double width = image.Width * 72 / Resolution(bitmap.HorizontalResolution);
        double height = image.Height * 72 / Resolution(bitmap.VerticalResolution);
        double scale = Math.Min(1, Math.Min(
            (pageSize.Width - 2 * PageMargin) / width,
            (pageSize.Height - 2 * PageMargin) / height));
        width *= scale;
        height *= scale;

        Write(path, pageSize, image, PageMargin, pageSize.Height - PageMargin - height, width, height);
    }

    /// <summary>
    /// Writes the bitmap scaled to fit <paramref name="width"/> x <paramref name="height"/> points,
    /// keeping its aspect ratio, on a page of (width - 30) x (height - 30) points.
    /// </summary>
    internal static void WriteFitted(Bitmap bitmap, string path, double width, double height)
    {
        PdfImageXObject image = Load(bitmap);
        var pageSize = new PdfPageSize(width - PlotOffset, height - PlotOffset);

        double scale = Math.Min(width / image.Width, height / image.Height);
        double imageWidth = image.Width * scale;
        double imageHeight = image.Height * scale;
        const double offset = PageMargin - PlotOffset;

        Write(path, pageSize, image, offset, pageSize.Height - offset - imageHeight, imageWidth, imageHeight);
    }

    private static PdfImageXObject Load(Bitmap bitmap)
    {
        using var png = new MemoryStream();
        bitmap.Save(png, System.Drawing.Imaging.ImageFormat.Png);
        return PdfImages.Load(png.ToArray());
    }

    private static double Resolution(float dpi) => dpi > 0 ? dpi : 96;

    private static void Write(string path, PdfPageSize pageSize, PdfImageXObject image,
        double x, double y, double width, double height)
    {
        using PdfDocument document = PdfDocument.Create();
        document.Pages.Add(pageSize).Overlay(canvas => canvas.DrawImage(image, x, y, width, height));
        document.Save(path);
    }
}
