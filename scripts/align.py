#!/usr/bin/env python3
"""
align.py -- exact global (Needleman-Wunsch) alignment of extracted templates
to the reference, emitting SAM.

Imported by error_analysis.py; also runnable directly for one file.

WHY GLOBAL, AND WHY NOT A READ MAPPER

demultiplex.py extracts the template by locating BOTH primer binding sites and
taking what lies between them. Every read therefore spans the whole template
region by construction: read base 1 is reference base 1, and a read of length
L means the molecule carried L bases where the reference has N. L - N is a NET
INDEL, not missing data.

That changes the problem class. There is nothing to search for, because the
position is known a priori; nothing to clip, because the read IS the template;
and terminal gaps are real deletions rather than unsequenced ends. Hence:

  GLOBAL, not local or semi-global. An aligner with free reference end gaps
  lets a read carrying a genuine terminal deletion slide along the reference
  at no cost, which makes 5' and 3' deletions indistinguishable and
  unpenalised. Terminal gaps are signal here.

  NO SEEDING. Seeded mappers impose a quality gate on recruitment -- a read
  too different from the reference near its start is never placed at all. Since
  the measurement IS the difference from the reference, that discards the reads
  that carry the most information, and does so unevenly across samples.

  EXHAUSTIVE DP IS AFFORDABLE. The matrix is a few thousand cells, so the
  provably optimal alignment costs microseconds. There is no reason to accept
  a heuristic.

INDEL NORMALISATION

Inside a homopolymer a gap's position is ambiguous and the traceback picks one
arbitrarily. Every alignment is left-shifted to a canonical position, so
per-position indel rates do not depend on the direction the traceback happened
to run.
"""

import argparse
import re
import sys

import parasail

CIGAR_RE = re.compile(r"(\d+)([=XIDM])")

# Match/mismatch/gap penalties. Gap costs are deliberately non-zero: with free
# gaps, every mismatch can be rewritten as an insertion plus a deletion at no
# cost, which drives the reported substitution rate toward zero and the indel
# rate upward.
MATCH = 1
MISMATCH = 3
GAP_OPEN = 11
GAP_EXTEND = 4


def read_reference(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                seq.append(line.upper())
    if not name or not seq:
        sys.exit(f"Could not read a reference sequence from {path}")
    return name, "".join(seq)


def fastq_records(path):
    with open(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().rstrip("\n")
            fh.readline()
            q = fh.readline().rstrip("\n")
            yield h[1:].rstrip("\n").split()[0], s.upper(), q


def build_aligned(cigar, read, ref):
    """Expand a CIGAR into gapped read/reference strings."""
    aread, aref = [], []
    qi = ri = 0
    for n, op in CIGAR_RE.findall(cigar):
        n = int(n)
        if op in "=XM":
            aread.append(read[qi:qi + n]); aref.append(ref[ri:ri + n])
            qi += n; ri += n
        elif op == "I":
            aread.append(read[qi:qi + n]); aref.append("-" * n)
            qi += n
        elif op == "D":
            aread.append("-" * n); aref.append(ref[ri:ri + n])
            ri += n
    return list("".join(aread)), list("".join(aref))


def left_align(aread, aref):
    """Shift every gap as far left as it can go without changing the pairing.

    A gap block moves one position left when the base immediately left of it
    equals the base at the block's right edge -- the standard
    left-normalisation used for variant representation.
    """
    n = len(aread)
    moved = True
    while moved:
        moved = False
        for gapped, other in ((aread, aref), (aref, aread)):
            i = 0
            while i < n:
                if gapped[i] != "-":
                    i += 1
                    continue
                s = i
                while i < n and gapped[i] == "-":
                    i += 1
                e = i
                while (s > 0 and gapped[s - 1] != "-" and other[s - 1] != "-"
                       and other[s - 1] == other[e - 1]):
                    gapped[e - 1] = gapped[s - 1]
                    gapped[s - 1] = "-"
                    s -= 1
                    e -= 1
                    moved = True
    return aread, aref


def to_cigar(aread, aref):
    """Rebuild a CIGAR from gapped strings, using M for aligned columns."""
    ops = []
    for a, b in zip(aread, aref):
        if a == "-":
            op = "D"
        elif b == "-":
            op = "I"
        else:
            op = "M"
        if ops and ops[-1][1] == op:
            ops[-1][0] += 1
        else:
            ops.append([1, op])
    return "".join(f"{n}{op}" for n, op in ops), ops


def align_file(reads, reference, out_sam, sample=None, quiet=False):
    """Align one FASTQ to the reference, writing SAM. Returns a count dict."""
    ref_name, ref = read_reference(reference)

    # N scores 0 against everything: neutral, rather than a forced mismatch.
    matrix = parasail.matrix_create("ACGTN", MATCH, -MISMATCH)
    for i in range(5):
        matrix[i, 4] = 0
        matrix[4, i] = 0

    out = sys.stdout if out_sam == "-" else open(out_sam, "w")
    out.write("@HD\tVN:1.6\tSO:unsorted\n")
    out.write(f"@SQ\tSN:{ref_name}\tLN:{len(ref)}\n")
    if sample:
        out.write(f"@RG\tID:{sample}\tSM:{sample}\n")
    out.write("@PG\tID:align.py\tPN:align.py\tCL:" + " ".join(sys.argv) + "\n")

    n = n_indel = n_termdel = 0
    stats = {"sub": 0, "ins": 0, "del": 0, "matched": 0}
    for name, seq, qual in fastq_records(reads):
        n += 1
        if not seq:
            continue
        r = parasail.nw_trace_striped_16(seq, ref, GAP_OPEN, GAP_EXTEND, matrix)
        aread, aref = build_aligned(r.cigar.decode.decode(), seq, ref)
        aread, aref = left_align(aread, aref)
        cigar, ops = to_cigar(aread, aref)

        for a, b in zip(aread, aref):
            if a == "-":
                stats["del"] += 1
            elif b == "-":
                stats["ins"] += 1
            elif a == b:
                stats["matched"] += 1
            else:
                stats["sub"] += 1
        if any(op in "DI" for _, op in ops):
            n_indel += 1
        if ops and (ops[0][1] == "D" or ops[-1][1] == "D"):
            n_termdel += 1

        out.write(f"{name}\t0\t{ref_name}\t1\t60\t{cigar}\t*\t0\t0\t"
                  f"{seq}\t{qual or '*'}"
                  + (f"\tRG:Z:{sample}" if sample else "")
                  + f"\tAS:i:{r.score}\n")

    if out is not sys.stdout:
        out.close()
    if not quiet:
        print(f"    {n} reads, {n_indel} with an indel "
              f"({100 * n_indel / max(n, 1):.1f}%), {n_termdel} with a terminal "
              f"deletion ({100 * n_termdel / max(n, 1):.2f}%)", file=sys.stderr)
    return dict(reads=n, with_indel=n_indel, with_terminal_del=n_termdel, **stats)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--out", required=True, help="Output SAM ('-' for stdout)")
    ap.add_argument("--sample", default=None, help="SM tag for @RG")
    a = ap.parse_args()
    align_file(a.reads, a.reference, a.out, a.sample)


if __name__ == "__main__":
    main()
