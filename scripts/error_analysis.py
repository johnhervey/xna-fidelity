#!/usr/bin/env python3
"""
error_analysis.py -- align extracted templates to the reference and tally
error per reference position.

For each per-sample FASTQ from demultiplex.py:

  align (exact global Needleman-Wunsch)  ->  samtools sort  ->  samtools
  mpileup  ->  per-position table

The output TSV is the primary result of this pipeline. Everything else --
figures, workbook, combined PDF -- is derived from it.

WHAT IS COUNTED

Three outcomes are distinguished at each reference position:

  substitution          a read has a different base here
  deletion-spanned base a read has NO base here, because it lies inside a
                        deletion that opened earlier
  insertion             a read has extra bases immediately after this position

Insertions are reported but kept OUT of the combined substitution+deletion
rate. An insertion does not replace the base call at its position, so it is
not a competing outcome for the same event; adding it to a per-position rate
mixes two different denominators. The combined rate including insertions is
also printed, for comparison with methods that report a single figure.

READING THE READ-BASE COLUMN

mpileup packs a lot into one field, and the characters inside indel
annotations ('+2AG', '-1T') and after a read-start marker ('^' plus one
mapping-quality character) are NOT base calls at the current position.
Counting occurrences of 'A' in that field therefore over-counts
substitutions, and does so most in the samples with the most indels. This
parser walks the field token by token instead, and checks that the calls it
parsed reconcile with the depth samtools reported.

BAQ IS DISABLED (-B)

samtools' base-alignment-quality realignment downweights base qualities
around indels. Since calling indels correctly is the point of aligning
globally, leaving it on would suppress exactly the signal being measured,
and would do so hardest in the worst-performing samples.

Usage:
  error_analysis.py --demux-dir results/demux --reference reference \\
                    --outdir results/error_analysis
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import align

MPILEUP_MAX_DEPTH = 10_000_000   # effectively uncapped; the default (250) would
                                 # silently truncate every position here
MPILEUP_MIN_BASEQ = 20


def parse_read_bases(read_data):
    """Tokenise one mpileup read-base column.

    Returns (matches, {base: count}, deletion_spans, insertion_events,
    deletion_events).
    """
    matches = 0
    mismatches = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
    deletion_spans = 0
    insertion_events = 0
    deletion_events = 0

    i, n = 0, len(read_data)
    while i < n:
        c = read_data[i]
        if c == "^":
            # Read start: '^' plus one mapping-quality character. Neither is
            # a base call, and that second character can be any ASCII value --
            # including 'A' or 'T'.
            i += 2
        elif c == "$":
            i += 1
        elif c in ".,":
            matches += 1
            i += 1
        elif c in "ACGTNacgtn":
            mismatches[c.upper()] += 1
            i += 1
        elif c == "*":
            # No base here: this read is inside a deletion opened earlier.
            deletion_spans += 1
            i += 1
        elif c in "+-":
            # Indel attached to the call just consumed. The digits give its
            # length and the letters after them are the indel sequence, not
            # calls at this position.
            j = i + 1
            digits = ""
            while j < n and read_data[j].isdigit():
                digits += read_data[j]
                j += 1
            if c == "+":
                insertion_events += 1
            else:
                deletion_events += 1
            i = j + int(digits)
        else:
            # Not expected in well-formed output; skip rather than miscount.
            i += 1
    return matches, mismatches, deletion_spans, insertion_events, deletion_events


def tally(pileup_path, out_path, sample):
    """Write the per-position table for one sample. Returns summary totals."""
    totals = dict(depth=0, matches=0, subs=0, del_spans=0, del_events=0, ins=0)
    ref_table = {b: {x: 0 for x in "ACGTN"} for b in "ACGTN"}
    per_pos_sd, per_pos_sdi = [], []
    rows = []

    with open(pileup_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            position, ref_nt, depth, read_data = int(f[1]), f[2].upper(), int(f[3]), f[4]
            if depth == 0:
                continue
            matches, mism, del_spans, ins_events, del_events = parse_read_bases(read_data)

            parsed = matches + sum(mism.values()) + del_spans
            if parsed != depth:
                print(f"  WARNING: {sample} position {position}: parsed {parsed} "
                      f"base calls but mpileup reports depth {depth}", file=sys.stderr)

            # For display only, the reference base's own column carries the
            # match count, so an A-reference position shows its match rate
            # rather than zero. Every rate below uses the unfolded counts, so
            # this cannot affect a computed statistic. It is only safe because
            # the counts come from the tokeniser above.
            display = dict(mism)
            if ref_nt in display:
                display[ref_nt] += matches
            if ref_nt in ref_table:
                for b in "ACGTN":
                    ref_table[ref_nt][b] += display[b]

            sd = (depth - matches) / depth
            sdi = sd + ins_events / depth
            per_pos_sd.append(sd)
            per_pos_sdi.append(sdi)

            totals["depth"] += depth
            totals["matches"] += matches
            totals["subs"] += sum(mism.values())
            totals["del_spans"] += del_spans
            totals["ins"] += ins_events
            totals["del_events"] += del_events

            rows.append("%d\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t\t"
                        "%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%.2E\t%.2E" % (
                            position, ref_nt, depth, matches,
                            display["A"], display["C"], display["G"],
                            display["T"], display["N"], del_spans, ins_events,
                            matches / depth * 100,
                            display["A"] / depth * 100, display["C"] / depth * 100,
                            display["G"] / depth * 100, display["T"] / depth * 100,
                            display["N"] / depth * 100,
                            del_spans / depth * 100, ins_events / depth * 100,
                            sd, sdi))

    d = max(totals["depth"], 1)
    with open(out_path, "w") as out:
        out.write("Position\tRef nt\tReads\tMatch\tA\tC\tG\tT\tN\tDel\tIns\t\t"
                  "Match%\tA%\tC%\tG%\tT%\tN%\tDel%\tIns%\t"
                  "SubDelError\tSubDelInsError\n")
        out.write("\n".join(rows) + "\n")
        mean = lambda v: sum(v) / len(v) if v else 0.0
        out.write("\nMean per-position (substitution + deletion) error\t%.2E\n"
                  % mean(per_pos_sd))
        out.write("Mean per-position (substitution + deletion + insertion) error\t%.2E\n"
                  % mean(per_pos_sdi))
        out.write("\n\tA\tC\tG\tT\tN  (columns = observed base; rows = reference base)\n")
        for b in "ACGT":
            r = ref_table[b]
            out.write("ref %s\t%d\t%d\t%d\t%d\t%d\n"
                      % (b, r["A"], r["C"], r["G"], r["T"], r["N"]))
        out.write("\nTotal reference-base positions surveyed (sum of per-position depth)\t%d\n"
                  % totals["depth"])
        out.write("Total matches\t%d\n" % totals["matches"])
        out.write("Total substitutions\t%d\n" % totals["subs"])
        out.write("Total deletion-spanned bases\t%d\n" % totals["del_spans"])
        out.write("Total deletion events (new deletions opened)\t%d\n" % totals["del_events"])
        out.write("Total insertion events\t%d\n" % totals["ins"])
        out.write("\nSubstitution rate\t%.2E\n" % (totals["subs"] / d))
        out.write("Deletion rate (bases missing at a reference position)\t%.2E\n"
                  % (totals["del_spans"] / d))
        out.write("Insertion rate (per reference position surveyed)\t%.2E\n"
                  % (totals["ins"] / d))
        out.write("Combined substitution + deletion error rate\t%.2E\n"
                  % ((totals["subs"] + totals["del_spans"]) / d))
        out.write("Combined substitution + deletion + insertion error rate\t%.2E\n"
                  % ((totals["subs"] + totals["del_spans"] + totals["ins"]) / d))
    return totals


def need(tool):
    if shutil.which(tool) is None:
        sys.exit(f"{tool} not found on PATH. See the README: "
                 f"conda env create -f environment.yml && conda activate xna-fidelity")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--demux-dir", required=True,
                    help="Directory of per-sample FASTQ from demultiplex.py")
    ap.add_argument("--reference", default="reference",
                    help="Directory holding template.fasta (default: reference)")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--keep-intermediates", action="store_true",
                    help="Keep SAM/BAM/pileup files. They are large and fully "
                         "regenerable; off by default.")
    args = ap.parse_args()

    need("samtools")
    template = os.path.join(args.reference, "template.fasta")
    if not os.path.isfile(template):
        sys.exit(f"No template at {template}")

    fastqs = sorted(glob.glob(os.path.join(args.demux_dir, "*.fastq")))
    if not fastqs:
        sys.exit(f"No FASTQ files in {args.demux_dir}")

    os.makedirs(args.outdir, exist_ok=True)
    work = os.path.join(args.outdir, "intermediates")
    os.makedirs(work, exist_ok=True)

    for fq in fastqs:
        sample = os.path.basename(fq)[:-len(".fastq")]
        sam = os.path.join(work, sample + ".sam")
        bam = os.path.join(work, sample + ".bam")
        pile = os.path.join(work, sample + ".pileup")
        tsv = os.path.join(args.outdir, sample + "_err.tsv")

        print(f"  {sample}")
        align.align_file(fq, template, sam, sample=sample)
        subprocess.run(["samtools", "sort", "-T", os.path.join(work, sample + ".srt"),
                        "-o", bam, sam], check=True)
        with open(pile, "w") as fh:
            subprocess.run(["samtools", "mpileup",
                            "-d", str(MPILEUP_MAX_DEPTH),
                            "-Q", str(MPILEUP_MIN_BASEQ),
                            "-B",
                            "-f", template, bam],
                           stdout=fh, stderr=subprocess.DEVNULL, check=True)
        tally(pile, tsv, sample)

    if not args.keep_intermediates:
        shutil.rmtree(work, ignore_errors=True)

    print(f"  wrote {len(fastqs)} tables to {args.outdir}")


if __name__ == "__main__":
    main()
