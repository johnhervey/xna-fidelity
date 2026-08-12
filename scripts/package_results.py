#!/usr/bin/env python3
"""
package_results.py -- wrap the figures for reading and for keeping.

Two artefacts, from the vector figures plots.py has already written:

  all_figures.pdf     every figure, in order, as one document. Nothing is
                      re-rendered -- the pages ARE the figure files -- so this
                      is a convenience for flipping through them, not a
                      separate output with its own fidelity.

  figures_vector.zip  the individual figures, for dropping into a manuscript.

The loose figure files are then removed, leaving the report directory holding
just those two. Nothing is lost: the zip contains them, and re-running
plots.py regenerates them from the TSVs in seconds.

A tables workbook is written alongside if openpyxl is available, holding the
analysis TSVs as sheets so the numbers can be read without a text editor.

Usage:
  package_results.py --report-dir results/report --error-dir results/error_analysis \\
                     --demux-dir results/demux --large-deletion-dir results/large_deletions
"""

import argparse
import csv
import glob
import os
import shutil
import subprocess
import sys
import zipfile


def merge_pdfs(paths, out):
    """Concatenate PDFs. pdfunite (poppler) if present, else pypdf."""
    if shutil.which("pdfunite"):
        subprocess.run(["pdfunite", *paths, out], check=True)
        return "pdfunite"
    try:
        from pypdf import PdfWriter
    except ImportError:
        try:
            from PyPDF2 import PdfWriter          # older name
        except ImportError:
            return None
    w = PdfWriter()
    for p in paths:
        w.append(p)
    with open(out, "wb") as fh:
        w.write(fh)
    return "pypdf"


def write_workbook(out_path, sources):
    """Each TSV as a sheet. Skipped if openpyxl is not installed."""
    try:
        import openpyxl
    except ImportError:
        print("  openpyxl not installed; skipping the tables workbook")
        return False
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for sheet, path in sources:
        if not os.path.isfile(path):
            continue
        ws = wb.create_sheet(sheet[:31])          # Excel's sheet-name limit
        with open(path) as fh:
            for row in csv.reader(fh, delimiter="\t"):
                # Numeric strings become numbers so the sheet is usable for
                # arithmetic; anything else is left exactly as written.
                out = []
                for v in row:
                    try:
                        out.append(int(v))
                    except ValueError:
                        try:
                            out.append(float(v))
                        except ValueError:
                            out.append(v)
                ws.append(out)
    if not wb.sheetnames:
        return False
    wb.save(out_path)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report-dir", required=True)
    ap.add_argument("--error-dir", required=True)
    ap.add_argument("--demux-dir", required=True)
    ap.add_argument("--large-deletion-dir", required=True)
    ap.add_argument("--keep-loose-figures", action="store_true",
                    help="Leave the individual figure files in place as well "
                         "as archiving them")
    a = ap.parse_args()

    figdir = os.path.join(a.report_dir, "figures")
    figures = sorted(glob.glob(os.path.join(figdir, "*.pdf")))
    if not figures:
        sys.exit(f"No figures in {figdir}; run plots.py first")

    combined = os.path.join(a.report_dir, "all_figures.pdf")
    how = merge_pdfs(figures, combined)
    if how is None:
        print("  no combined PDF: neither pdfunite (poppler) nor pypdf is "
              "available. The individual figures are kept in place so they can "
              "still be opened one at a time.", file=sys.stderr)
    else:
        print(f"  all_figures.pdf ({len(figures)} figures, via {how})")

    archive = os.path.join(a.report_dir, "figures_vector.zip")
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
        for f in figures:
            z.write(f, os.path.join("figures", os.path.basename(f)))
        z.writestr("figures/README.txt",
                   "Vector PDF, one file per figure, as written by plots.py.\n"
                   "Text is live (not outlined), so labels stay editable in\n"
                   "Illustrator or Inkscape.\n\n"
                   "Regenerate with:\n"
                   "  python scripts/plots.py --error-dir ... --demux-dir ...\n")
    print(f"  figures_vector.zip ({len(figures)} files)")

    qc = os.path.join(a.demux_dir, "qc")
    sources = [("read_accounting", os.path.join(qc, "read_accounting.tsv")),
               ("per_sample", os.path.join(qc, "per_sample.tsv")),
               ("template_lengths", os.path.join(qc, "template_lengths.tsv")),
               ("discriminator", os.path.join(qc, "discriminator.tsv")),
               ("large_deletion_summary",
                os.path.join(a.large_deletion_dir, "large_deletion_summary.tsv"))]
    for f in sorted(glob.glob(os.path.join(a.error_dir, "*_err.tsv"))):
        sources.append((os.path.basename(f)[:-len("_err.tsv")], f))
    xlsx = os.path.join(a.report_dir, "tables.xlsx")
    if write_workbook(xlsx, sources):
        print(f"  tables.xlsx ({len(sources)} sheets)")

    # Remove the loose figures only once they are safely inside the archive AND
    # there is a combined PDF to read them in. Tidying them away when the merge
    # failed would leave no browsable form at all, only a zip.
    if (not a.keep_loose_figures
            and os.path.isfile(archive)
            and os.path.isfile(combined)):
        shutil.rmtree(figdir, ignore_errors=True)

    print(f"  report in {a.report_dir}")


if __name__ == "__main__":
    main()
