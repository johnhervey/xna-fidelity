#!/usr/bin/env python3
"""
demultiplex.py -- assign merged reads to samples, keep polymerase products,
and extract the template.

Input is a single FASTQ of merged read pairs. For each read:

  1. locate the 5' primer, and take the sample index from the bases
     immediately before it;
  2. locate the 3' primer downstream of it;
  3. test the strand discriminator inside the 3' primer, discarding molecules
     that were never copied;
  4. take the template as everything between the two primers.

Three properties of that order are worth stating, because they are what the
method depends on.

The index is found RELATIVE TO AN ANCHOR, not at a fixed offset. Anything
upstream of the index -- a diversity region, an indel in it -- shifts the
whole read, and slicing a fixed window would then read the wrong bases.

The template is extracted BETWEEN BOTH ANCHORS, so its length is measured
rather than assumed. A fixed-length slice would pull primer bases into the
template when a deletion had occurred, and drop template bases when an
insertion had; either corrupts the ends of every affected read. Measuring the
length instead is what makes large-deletion products visible at all.

Molecules retaining less than --min-template-len of the template are a
different species, not heavily-deleted copies of it, and are written to
shortproduct/ to be counted and analysed separately. Reads whose 3' primer
cannot be found go to no3prime/: their template length cannot be measured, so
they can be neither analysed nor classified, and they are kept so that the
exclusion can be quantified rather than silently inherited.

Outputs (under --outdir):
  <sample>.fastq                 extracted templates, one file per sample
  no3prime/<sample>.fastq        3' primer not found
  shortproduct/<sample>.fastq    template shorter than the threshold
  qc/*.tsv                       read accounting

Usage:
  demultiplex.py --reads merged.fastq --reference reference --outdir results/demux
"""

import argparse
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import construct

# Fuzzy-matching tolerances. Exact matching is tried first and succeeds on the
# large majority of reads; these bound the fallback search for reads carrying
# sequencing errors inside a primer.
MAX_MM_5P = 3
MAX_MM_3P = 2
MAX_INDEX_MM = 1

# How far before the index the read may begin, e.g. a diversity region added
# for cluster calling. Only used to centre the fuzzy search for the 5' primer.
DEFAULT_LEADING = 3


def hamming_at_most(s, t, limit):
    """Hamming distance, abandoned once it exceeds `limit` (returns limit+1)."""
    mm = 0
    for a, b in zip(s, t):
        if a != b:
            mm += 1
            if mm > limit:
                return limit + 1
    return mm


def find_forward(seq, primer, window):
    """Locate the 5' primer. Returns (position, mismatches) or (-1, -1)."""
    p = seq.find(primer)
    if p >= 0:
        return p, 0
    best_pos, best_mm = -1, MAX_MM_5P + 1
    for off in range(window[0], window[1] + 1):
        if off + len(primer) > len(seq):
            break
        mm = hamming_at_most(seq[off:off + len(primer)], primer, best_mm - 1)
        if mm < best_mm:
            best_pos, best_mm = off, mm
    return (best_pos, best_mm) if best_pos >= 0 else (-1, -1)


def find_reverse(seq, anchor, tstart, min_tlen, max_tlen):
    """Locate the 3' primer at or after tstart. Returns (position, mismatches).

    The exact search is BOUNDED as well as the fuzzy one: an unbounded find()
    can match a chance occurrence of a short anchor far downstream, in the
    adapter or beyond, producing an absurdly long "template".
    """
    q = seq.find(anchor, tstart + min_tlen, tstart + max_tlen + len(anchor))
    if q >= 0:
        return q, 0
    best_pos, best_mm = -1, MAX_MM_3P + 1
    for tlen in range(min_tlen, max_tlen + 1):
        off = tstart + tlen
        if off + len(anchor) > len(seq):
            break
        mm = hamming_at_most(seq[off:off + len(anchor)], anchor, best_mm - 1)
        if mm < best_mm:
            best_pos, best_mm = off, mm
    return (best_pos, best_mm) if best_pos >= 0 else (-1, -1)


def match_index(bc, mapping):
    """Return (sample, mismatches) or (None, -1)."""
    hit = mapping.get(bc)
    if hit:
        return hit, 0
    best, best_d = None, MAX_INDEX_MM + 1
    for k, v in mapping.items():
        d = hamming_at_most(bc, k, best_d - 1)
        if d < best_d:
            best, best_d = v, d
    return (best, best_d) if best else (None, -1)


def fastq_records(path):
    with open(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().rstrip("\n")
            fh.readline()
            q = fh.readline().rstrip("\n")
            yield h.rstrip("\n"), s, q


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reads", required=True, help="Merged reads, FASTQ")
    ap.add_argument("--reference", default="reference",
                    help="Directory holding template/barcodes/primers FASTA "
                         "(default: reference)")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--min-template-len", type=int, default=35,
                    help="Templates shorter than this are written to "
                         "shortproduct/ instead of the main set (default 35). "
                         "Recorded in qc/run_params.tsv, which every "
                         "downstream script reads rather than re-declaring it.")
    ap.add_argument("--leading-bases", type=int, default=DEFAULT_LEADING,
                    help="Bases expected before the sample index, e.g. a "
                         "diversity region (default 3). Only centres the "
                         "fuzzy search for the 5' primer.")
    ap.add_argument("--total-input-pairs", type=int, default=None,
                    help="Raw pair count before merging, for the first row of "
                         "the read-accounting table")
    args = ap.parse_args()

    # An empty input demultiplexes to zero reads in every sample and reports it
    # as a clean run, so it has to be an error rather than a result.
    if not os.path.isfile(args.reads):
        sys.exit(f"No such file: {args.reads}")
    if os.path.getsize(args.reads) == 0:
        sys.exit(f"Input is empty: {args.reads}")

    cfg = construct.load_all(args.reference)
    fwd = cfg["primers"]["forward"]
    anchor3 = cfg["primers"]["reverse_anchor"]
    disc_offset = cfg["primers"]["disc_offset"]
    disc_keep = cfg["primers"]["disc_keep"]
    samples = cfg["barcodes"]["samples"]
    bc_map = cfg["barcodes"]["map"]
    bc_len = cfg["barcodes"]["length"]
    ref_len = cfg["template_len"]

    # Search bounds, derived from the construct rather than hard-coded.
    expected_5p = args.leading_bases + bc_len
    window_5p = (max(0, expected_5p - 5), expected_5p + 7)
    min_tlen, max_tlen = max(1, ref_len - 40), ref_len + 20

    print(f"  template {ref_len} nt, {len(samples)} samples, "
          f"index {bc_len} nt (min distance {cfg['barcodes']['min_distance']})")
    if disc_offset is None:
        print("  no strand discriminator declared; strand filtering disabled")

    outdir = args.outdir
    no3_dir = os.path.join(outdir, "no3prime")
    short_dir = os.path.join(outdir, "shortproduct")
    qc_dir = os.path.join(outdir, "qc")
    for d in (outdir, no3_dir, short_dir, qc_dir):
        os.makedirs(d, exist_ok=True)

    handles = {s: open(os.path.join(outdir, s + ".fastq"), "w") for s in samples}
    h_no3 = {s: open(os.path.join(no3_dir, s + ".fastq"), "w") for s in samples}
    h_short = {s: open(os.path.join(short_dir, s + ".fastq"), "w") for s in samples}

    c = collections.Counter()
    per = collections.defaultdict(collections.Counter)
    disc = collections.defaultdict(collections.Counter)
    tlen = collections.defaultdict(collections.Counter)
    bc_obs = collections.Counter()
    anchor_off = collections.Counter()

    for _rid, seq, qual in fastq_records(args.reads):
        c["input"] += 1

        p, mm5 = find_forward(seq, fwd, window_5p)
        if p < 0:
            c["no_5p_anchor"] += 1
            continue
        c["anchor5_exact" if mm5 == 0 else "anchor5_fuzzy"] += 1
        anchor_off[p] += 1
        if p < bc_len:
            c["index_truncated"] += 1
            continue

        bc = seq[p - bc_len:p]
        bc_obs[bc] += 1
        sample, mmbc = match_index(bc, bc_map)
        if sample is None:
            c["index_unassigned"] += 1
            continue
        c["index_exact" if mmbc == 0 else "index_1mm"] += 1
        per[sample]["assigned"] += 1

        tstart = p + len(fwd)
        q3, mm3 = find_reverse(seq, anchor3, tstart, min_tlen, max_tlen)
        if q3 < 0:
            # Template length cannot be measured, so this read can be neither
            # analysed nor classified. Kept, not deleted, so the exclusion is
            # quantifiable.
            per[sample]["no_3p"] += 1
            c["no_3p_anchor"] += 1
            sub, subq = seq[tstart:tstart + ref_len], qual[tstart:tstart + ref_len]
            if sub:
                tag = f"{sample}_no3p_{per[sample]['no_3p']}"
                h_no3[sample].write(f"@{tag}\n{sub}\n+\n{subq}\n")
            continue

        per[sample]["has_3p"] += 1
        c["anchor3_exact" if mm3 == 0 else "anchor3_fuzzy"] += 1

        if disc_offset is not None:
            d_idx = q3 + disc_offset
            if d_idx >= len(seq):
                per[sample]["disc_untestable"] += 1
                c["disc_untestable"] += 1
                continue
            base = seq[d_idx]
            disc[sample][base] += 1
            if base != disc_keep:
                per[sample]["disc_rejected"] += 1
                c["disc_rejected"] += 1
                continue

        template, tq = seq[tstart:q3], qual[tstart:q3]
        if not template:
            per[sample]["empty_template"] += 1
            continue
        tlen[sample][len(template)] += 1
        if len(template) < args.min_template_len:
            per[sample]["short_product"] += 1
            c["short_product"] += 1
            tag = f"{sample}_short_{per[sample]['short_product']}"
            h_short[sample].write(f"@{tag}\n{template}\n+\n{tq}\n")
            continue
        per[sample]["passed"] += 1
        c["passed"] += 1
        tag = f"{sample}_{per[sample]['passed']}"
        handles[sample].write(f"@{tag}\n{template}\n+\n{tq}\n")

    for h in list(handles.values()) + list(h_no3.values()) + list(h_short.values()):
        h.close()

    write_qc(qc_dir, c, per, disc, tlen, bc_obs, anchor_off, cfg,
             args.total_input_pairs, args.min_template_len, bc_map)

    print(f"  input={c['input']}  passed={c['passed']} "
          f"({100 * c['passed'] / max(c['input'], 1):.1f}%)")


def write_qc(qc_dir, c, per, disc, tlen, bc_obs, anchor_off, cfg,
             total_pairs, min_template_len, bc_map):
    samples = cfg["barcodes"]["samples"]
    ref_len = cfg["template_len"]
    keep = cfg["primers"]["disc_keep"]

    def w(name):
        return open(os.path.join(qc_dir, f"{name}.tsv"), "w")

    # The single source of truth for the threshold. Downstream scripts read it
    # from here rather than declaring their own copy, so the value used to
    # split the reads and the value drawn on a plot cannot disagree.
    with w("run_params") as f:
        f.write("param\tvalue\n")
        f.write(f"min_template_len\t{min_template_len}\n")
        f.write(f"template_len\t{ref_len}\n")

    with w("read_accounting") as f:
        f.write("step\treads\tpct_of_input\n")
        n = max(c["input"], 1)
        rows = [
            ("0_raw_pairs", total_pairs if total_pairs else c["input"]),
            ("1_input_reads", c["input"]),
            ("2_5p_primer_exact", c["anchor5_exact"]),
            ("2_5p_primer_fuzzy", c["anchor5_fuzzy"]),
            ("2_5p_primer_not_found_DROPPED", c["no_5p_anchor"]),
            ("3_index_truncated_DROPPED", c["index_truncated"]),
            ("3_index_exact", c["index_exact"]),
            ("3_index_1mismatch", c["index_1mm"]),
            ("3_index_unassigned_DROPPED", c["index_unassigned"]),
            ("4_3p_primer_exact", c["anchor3_exact"]),
            ("4_3p_primer_fuzzy", c["anchor3_fuzzy"]),
            ("4_3p_primer_not_found_TO_NO3PRIME", c["no_3p_anchor"]),
            ("5_discriminator_untestable_DROPPED", c["disc_untestable"]),
            (f"5_discriminator_not_{keep or 'NA'}_DROPPED", c["disc_rejected"]),
            (f"6_short_product_lt{min_template_len}nt_TO_SHORTPRODUCT", c["short_product"]),
            ("7_PASSED", c["passed"]),
        ]
        for k, v in rows:
            f.write(f"{k}\t{v}\t{100 * v / n:.2f}\n")

    with w("per_sample") as f:
        f.write("sample\tassigned\thas_3p\tno_3p\tdisc_rejected\tdisc_untestable\t"
                "short_product\tpassed\tpct_passed_of_assigned\tpct_template_derived\t"
                "pct_short_of_products\n")
        for s in samples:
            d = per[s]
            a = max(d["assigned"], 1)
            dd = disc[s]
            tot_d = max(sum(dd.values()), 1)
            # Template-derived is a fraction of reads whose discriminator could
            # be read. Short-product is a fraction of classifiable products
            # (short + passed), NOT of assigned: assigned is counted before the
            # 3' primer is sought, so it also holds reads whose template length
            # cannot be measured and reads that were never copied.
            not_keep = sum(v for k, v in dd.items() if k != keep) if keep else 0
            f.write(f"{s}\t{d['assigned']}\t{d['has_3p']}\t{d['no_3p']}\t"
                    f"{d['disc_rejected']}\t{d['disc_untestable']}\t{d['short_product']}\t"
                    f"{d['passed']}\t{100 * d['passed'] / a:.2f}\t"
                    f"{100 * not_keep / tot_d:.2f}\t"
                    f"{100 * d['short_product'] / max(d['short_product'] + d['passed'], 1):.2f}\n")

    if keep:
        with w("discriminator") as f:
            f.write("sample\tA\tC\tG\tT\tpct_copied\tpct_uncopied\n")
            for s in samples:
                d = disc[s]
                t = max(sum(d.values()), 1)
                f.write(f"{s}\t{d['A']}\t{d['C']}\t{d['G']}\t{d['T']}\t"
                        f"{100 * d[keep] / t:.2f}\t"
                        f"{100 * (t - d[keep]) / t:.2f}\n")

    with w("template_lengths") as f:
        f.write("sample\tlength\tcount\n")
        for s in samples:
            for L in sorted(tlen[s]):
                f.write(f"{s}\t{L}\t{tlen[s][L]}\n")

    with w("template_length_summary") as f:
        f.write(f"sample\tn\tmedian\tpct_full_length\tpct_within_2\tpct_short\tpct_long\n")
        for s in samples:
            d = tlen[s]
            t = sum(d.values())
            if not t:
                continue
            med = sorted(d.elements())[t // 2]
            f.write(f"{s}\t{t}\t{med}\t{100 * d[ref_len] / t:.2f}\t"
                    f"{100 * sum(v for k, v in d.items() if abs(k - ref_len) <= 2) / t:.2f}\t"
                    f"{100 * sum(v for k, v in d.items() if k < ref_len - 2) / t:.2f}\t"
                    f"{100 * sum(v for k, v in d.items() if k > ref_len + 2) / t:.2f}\n")

    with w("indices_observed") as f:
        f.write("observed_index\tcount\tassigned_sample\tmismatches\n")
        for b, n in bc_obs.most_common():
            s, mm = match_index(b, bc_map)
            f.write(f"{b}\t{n}\t{s or 'unassigned'}\t{mm}\n")

    with w("primer_offsets") as f:
        f.write("offset_of_5p_primer\treads\n")
        for off in sorted(anchor_off):
            f.write(f"{off}\t{anchor_off[off]}\n")


if __name__ == "__main__":
    main()
