#!/usr/bin/env python3
"""
large_deletions.py -- where the template was lost in the short products.

demultiplex.py sets aside molecules that carry both primer binding sites and
the strand marker but almost no template between them. They are polymerase
products, so their rate is a fidelity measure in its own right -- but that says
nothing about WHERE the template went. If the junctions fall at random the
mechanism is unremarkable; if they cluster on direct repeats, it is slippage.

THE MODEL

Each read is fitted to the simplest hypothesis that can explain it: ONE
contiguous deletion. A read of length L against a reference of length N implies
a deletion of exactly g = N - L, so only its POSITION is unknown. Scoring every
split point is O(N) per read, and the optimum is exact rather than heuristic.

Reads are then filtered on whether the junction is actually determined:

  --min-deletion    below this the molecule is not a large-deletion product
  --min-read-len    a very short read can be pinned within the reference and
                    still say almost nothing about the molecule it came from
  --min-identity    a poor fit means one contiguous deletion is the wrong model
  --min-margin      no substantially different placement scores nearly as well

That last filter is the one that matters, and the obvious alternative is
wrong. Requiring a minimum anchor on BOTH sides of the junction discards
exactly the events of interest: a deletion flanked by a direct repeat
normalises to one end, so a real, well-supported event can have almost nothing
on one side. What matters instead is whether a placement far enough away to be
a DIFFERENT event scores nearly as well. Comparing against the immediately
adjacent shift is useless -- for a perfect fit it always costs one match
becoming one mismatch, so that margin is pinned at the same value for every
clean read and discriminates nothing.

MICROHOMOLOGY

The width of the optimal plateau is the length of the direct repeat at the
junction: the number of positions the junction can slide while describing the
same product. It is compared against a null built by placing deletions of the
SAME length uniformly at random in the same reference, so the reference's own
repeat content is accounted for rather than being mistaken for signal.

Outputs:
  large_deletion_junctions.tsv   one row per fitted read
  large_deletion_summary.tsv     one row per sample

Usage:
  large_deletions.py --shortproduct-dir results/demux/shortproduct \\
                     --reference reference --outdir results/large_deletions
"""

import argparse
import collections
import glob
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import construct

MATCH, MISMATCH = 1, -3

# Placements within this many bases of the optimal plateau describe essentially
# the same junction, so they are not treated as competing alternatives.
NEIGHBOURHOOD = 3

# Draws used to estimate the null microhomology distribution.
NULL_DRAWS = 20000


def fastq_seqs(path):
    with open(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield line.strip().upper()


def fit_single_deletion(read, ref, min_margin):
    """Best single-contiguous-deletion placement.

    Returns None when the read is not shorter than the reference. Otherwise
    (k, g, score, identity, mh, localised, margin), where k is the leftmost
    optimal split, g the deleted length, and mh the width of the optimal
    plateau minus one -- the direct-repeat length at the junction.
    """
    L, N = len(read), len(ref)
    g = N - L
    if g <= 0 or L == 0:
        return None

    # prefix[k] = score of aligning read[:k] to ref[:k]
    prefix = [0] * (L + 1)
    for i in range(L):
        prefix[i + 1] = prefix[i] + (MATCH if read[i] == ref[i] else MISMATCH)
    # suffix[k] = score of aligning read[k:] to ref[k+g:]
    suffix = [0] * (L + 1)
    for i in range(L - 1, -1, -1):
        suffix[i] = suffix[i + 1] + (MATCH if read[i] == ref[i + g] else MISMATCH)

    scores = [prefix[k] + suffix[k] for k in range(L + 1)]
    best = max(scores)
    ks = [k for k, s in enumerate(scores) if s == best]

    # Plateau width: the contiguous run of optimal k containing the first one.
    # Only a contiguous run reflects a real repeat; scattered ties are chance.
    lo = hi = ks[0]
    opt = set(ks)
    while hi + 1 in opt:
        hi += 1
    mh = hi - lo

    matches = sum(1 for i in range(lo) if read[i] == ref[i])
    matches += sum(1 for i in range(lo, L) if read[i] == ref[i + g])
    identity = matches / L

    far = [s for k, s in enumerate(scores)
           if k < lo - NEIGHBOURHOOD or k > hi + NEIGHBOURHOOD]
    margin = (best - max(far)) if far else best
    return lo, g, best, identity, mh, margin >= min_margin, margin


def null_microhomology(ref, g, rng, n):
    """Microhomology from placing n deletions of length g uniformly at random.

    Holds the observed deletion length fixed and randomises only position, so
    the reference's own repeat content is controlled for.
    """
    N = len(ref)
    out = []
    for _ in range(n):
        k = rng.randrange(0, N - g + 1)
        mh = 0
        while k + mh + g < N and ref[k + mh] == ref[k + mh + g]:
            mh += 1
        out.append(mh)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--shortproduct-dir", required=True,
                    help="Directory of short-product FASTQ from demultiplex.py")
    ap.add_argument("--reference", default="reference",
                    help="Directory holding template.fasta (default: reference)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-read-len", type=int, default=12,
                    help="Reads shorter than this carry too little sequence to "
                         "place a junction (default 12)")
    ap.add_argument("--min-margin", type=int, default=8,
                    help="Required score margin over the best substantially "
                         "different placement (default 8)")
    ap.add_argument("--min-identity", type=float, default=0.85,
                    help="Minimum identity of the fitted alignment (default 0.85)")
    ap.add_argument("--min-deletion", type=int, default=10,
                    help="Minimum deleted length to count as a large deletion "
                         "(default 10)")
    ap.add_argument("--seed", type=int, default=0,
                    help="Seed for the null microhomology draws (default 0)")
    args = ap.parse_args()

    ref = construct.load_template(os.path.join(args.reference, "template.fasta"))
    files = sorted(glob.glob(os.path.join(args.shortproduct_dir, "*.fastq")))
    if not files:
        sys.exit(f"No FASTQ files in {args.shortproduct_dir}")

    os.makedirs(args.outdir, exist_ok=True)

    per_sample, rows = {}, []
    for f in files:
        s = os.path.basename(f)[:-len(".fastq")]
        junc, mh_obs, glens = collections.Counter(), [], []
        lendist = collections.Counter()
        n = n_short = n_unloc = n_lowid = n_tiny = n_ok = 0
        for read in fastq_seqs(f):
            n += 1
            lendist[len(read)] += 1
            fit = fit_single_deletion(read, ref, args.min_margin)
            if fit is None:
                continue
            k, g, _score, ident, mh, localised, _margin = fit
            if g < args.min_deletion:
                n_short += 1; continue
            if len(read) < args.min_read_len:
                n_tiny += 1; continue
            if not localised:
                n_unloc += 1; continue
            if ident < args.min_identity:
                n_lowid += 1; continue
            n_ok += 1
            junc[(k, k + g)] += 1
            mh_obs.append(mh); glens.append(g)
            rows.append((s, k, k + g, g, round(ident, 3), mh))
        per_sample[s] = dict(n=n, short=n_short, unloc=n_unloc, lowid=n_lowid,
                             tiny=n_tiny, ok=n_ok, junc=junc,
                             mh=mh_obs, glens=glens, lendist=lendist)
        u8 = sum(v for k_, v in lendist.items() if k_ < 8)
        print(f"  {s:16s} {n:>7d} reads -> under 8nt {100*u8/max(n,1):>5.1f}%, "
              f"median {sorted(lendist.elements())[n//2] if n else 0:>2}nt, "
              f"fitted {n_ok:>6d} ({100*n_ok/max(n,1):>5.1f}%)")

    with open(os.path.join(args.outdir, "large_deletion_junctions.tsv"), "w") as fh:
        fh.write("sample\tdel_start\tdel_end\tdel_len\tidentity\tmicrohomology\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    with open(os.path.join(args.outdir, "large_deletion_summary.tsv"), "w") as fh:
        fh.write("sample\treads\tpct_under8nt\tmedian_len\tfitted\tpct_fitted\t"
                 "too_short\tambiguous\tlow_identity\tmedian_del_len\t"
                 "mean_microhomology\tnull_mean_microhomology\ttop_junction\n")
        for s, d in per_sample.items():
            if not d["ok"]:
                continue
            # Seeded per sample, not from one stream shared across samples.
            # A shared stream makes each sample's null depend on how many
            # samples were processed before it, so renaming or reordering the
            # inputs silently changes the numbers -- observed here as a shift
            # of up to 0.007 when the files were renamed.
            rng = random.Random(f"{args.seed}:{s}")
            null = null_microhomology(ref, int(np.median(d["glens"])), rng, NULL_DRAWS)
            top = d["junc"].most_common(1)[0]
            ld = d["lendist"]
            u8 = sum(v for k_, v in ld.items() if k_ < 8)
            med = sorted(ld.elements())[d["n"] // 2] if d["n"] else 0
            fh.write(f"{s}\t{d['n']}\t{100*u8/max(d['n'],1):.2f}\t{med}\t"
                     f"{d['ok']}\t{100*d['ok']/max(d['n'],1):.2f}\t"
                     f"{d['tiny']}\t{d['unloc']}\t{d['lowid']}\t{int(np.median(d['glens']))}\t"
                     f"{np.mean(d['mh']):.3f}\t{np.mean(null):.3f}\t"
                     f"{top[0][0]+1}-{top[0][1]} ({top[1]})\n")

    print(f"  wrote 2 tables to {args.outdir}")


if __name__ == "__main__":
    main()
