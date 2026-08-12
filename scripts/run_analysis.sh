#!/usr/bin/env bash
#
# run_analysis.sh -- run the whole pipeline and lay out the results.
#
#   merge (vsearch) -> demultiplex -> error analysis -> large deletions -> report
#
# Each stage is a script that can also be run on its own; this file exists to
# order them, name the directories, and fail early on a missing tool or input.
#
# Usage:
#   scripts/run_analysis.sh --r1 data/raw/X_R1_001.fastq \
#                           --r2 data/raw/X_R2_001.fastq \
#                           [--outdir results] \
#                           [--reference reference] \
#                           [--min-template-len 35] \
#                           [--skip-report]
#
# Merged reads may be supplied directly instead of a pair:
#   scripts/run_analysis.sh --merged merged.fastq
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"

R1=""; R2=""; MERGED=""
OUTDIR="$ROOT/results"
REFERENCE="$ROOT/reference"
MIN_TEMPLATE_LEN=35
SKIP_REPORT=0
THREADS=8

die() { echo "error: $*" >&2; exit 1; }
have() { command -v "$1" >/dev/null 2>&1 || die "$1 not found on PATH. See the README: conda env create -f environment.yml && conda activate xna-fidelity"; }

while [ $# -gt 0 ]; do
    case "$1" in
        --r1)                R1="${2:?--r1 needs a path}"; shift 2 ;;
        --r2)                R2="${2:?--r2 needs a path}"; shift 2 ;;
        --merged)            MERGED="${2:?--merged needs a path}"; shift 2 ;;
        --outdir)            OUTDIR="${2:?--outdir needs a path}"; shift 2 ;;
        --reference)         REFERENCE="${2:?--reference needs a path}"; shift 2 ;;
        --min-template-len)  MIN_TEMPLATE_LEN="${2:?needs a value}"; shift 2 ;;
        --threads)           THREADS="${2:?needs a value}"; shift 2 ;;
        --skip-report)       SKIP_REPORT=1; shift ;;
        -h|--help)           sed -n '2,25p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) die "unknown option: $1" ;;
    esac
done

# --- preflight ---------------------------------------------------------------
# Arguments before tools, deliberately: a user who forgets --r1 should be told
# that, not that samtools is missing because they have not activated the
# environment yet.
NEED_VSEARCH=0
if [ -n "$MERGED" ]; then
    [ -f "$MERGED" ] || die "no such file: $MERGED"
    [ -s "$MERGED" ] || die "merged reads file is empty: $MERGED"
else
    [ -n "$R1" ] && [ -n "$R2" ] || die "give either --merged, or both --r1 and --r2"
    for f in "$R1" "$R2"; do
        [ -f "$f" ] || die "no such file: $f"
        [ -s "$f" ] || die "input is empty: $f"
    done
    NEED_VSEARCH=1
fi

[ -d "$REFERENCE" ] || die "no reference directory at $REFERENCE"
for f in template.fasta barcodes.fasta primers.fasta; do
    [ -f "$REFERENCE/$f" ] || die "missing $REFERENCE/$f"
done

have python
have samtools
[ "$NEED_VSEARCH" -eq 1 ] && have vsearch
python -c "import parasail" 2>/dev/null || die "the parasail Python package is not installed"

DEMUX="$OUTDIR/demux"
ERRORS="$OUTDIR/error_analysis"
LARGEDEL="$OUTDIR/large_deletions"
REPORT="$OUTDIR/report"
mkdir -p "$OUTDIR"

# --- 1. merge ----------------------------------------------------------------
# Both mates span the insert, so merging resolves disagreements between them
# and recomputes the quality scores. Pairs that do not merge are not carried
# forward: a read whose mates disagree over the length of the overlap cannot be
# trusted to give an accurate template length, which is the measurement here.
if [ -z "$MERGED" ]; then
    MERGED="$OUTDIR/merged_reads.fastq"
    echo "==> merging read pairs"
    vsearch --fastq_mergepairs "$R1" --reverse "$R2" \
            --fastqout "$MERGED" \
            --fastq_allowmergestagger \
            --fastq_maxdiffs 30 \
            --fastq_minovlen 20 \
            --fastq_minmergelen 50 \
            --fastq_maxmergelen 200 \
            --threads "$THREADS" \
            --log "$OUTDIR/vsearch_merge.log"
    grep -E 'Pairs|Merged|Not merged' "$OUTDIR/vsearch_merge.log" || true
    TOTAL_PAIRS=$(awk '$2=="Pairs"{print $1}' "$OUTDIR/vsearch_merge.log" | head -1)
else
    TOTAL_PAIRS=""
fi

# --- 2. demultiplex ----------------------------------------------------------
echo "==> demultiplexing and extracting templates"
python "$HERE/demultiplex.py" \
    --reads "$MERGED" \
    --reference "$REFERENCE" \
    --outdir "$DEMUX" \
    --min-template-len "$MIN_TEMPLATE_LEN" \
    ${TOTAL_PAIRS:+--total-input-pairs "$TOTAL_PAIRS"}

# --- 3. per-base error -------------------------------------------------------
echo "==> aligning and tallying error per position"
python "$HERE/error_analysis.py" \
    --demux-dir "$DEMUX" \
    --reference "$REFERENCE" \
    --outdir "$ERRORS"

# --- 4. large-deletion products ----------------------------------------------
# The molecules set aside by demultiplex.py: both primers present, almost no
# template between them. Analysed separately because a read carrying a few
# template bases would otherwise register as a long run of deleted positions
# and swamp the per-base rates.
echo "==> analysing large-deletion products"
python "$HERE/large_deletions.py" \
    --shortproduct-dir "$DEMUX/shortproduct" \
    --reference "$REFERENCE" \
    --outdir "$LARGEDEL"

# --- 5. figures and packaged report ------------------------------------------
if [ "$SKIP_REPORT" -eq 0 ]; then
    echo "==> drawing figures"
    python "$HERE/plots.py" \
        --error-dir "$ERRORS" \
        --demux-dir "$DEMUX" \
        --large-deletion-dir "$LARGEDEL" \
        --reference "$REFERENCE" \
        --outdir "$REPORT"

    echo "==> packaging"
    python "$HERE/package_results.py" \
        --report-dir "$REPORT" \
        --error-dir "$ERRORS" \
        --demux-dir "$DEMUX" \
        --large-deletion-dir "$LARGEDEL"
fi

echo
echo "Done. Results in $OUTDIR"
echo "  $DEMUX/            per-sample templates and read accounting"
echo "  $ERRORS/           per-position error tables (the primary output)"
echo "  $LARGEDEL/         large-deletion junctions and summary"
[ "$SKIP_REPORT" -eq 0 ] && echo "  $REPORT/           figures, combined PDF, workbook, vector archive"
exit 0
