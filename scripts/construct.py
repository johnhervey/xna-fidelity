#!/usr/bin/env python3
"""
construct.py -- read the construct definition from the FASTA files in
reference/.

Everything specific to an amplicon lives in those files, so running this
pipeline on a different construct means editing FASTA, not code. This module
is the single place that parses them; the analysis scripts import it rather
than each re-deriving anchors and lengths.

  template.fasta   one record: the template being copied.
  barcodes.fasta   one record per sample; name = sample name, sequence = index.
  primers.fasta    the two primer binding sites flanking the template.

The 3' primer record may declare a strand discriminator in its header:

  >primer_3p role=reverse_transcription discriminator_pos=13 keep=T
  AAGAATCGCCCAWCTCAGGA

`discriminator_pos` is 1-based within that primer. The base there is expected
to vary between molecules -- it is written as an IUPAC ambiguity code -- and
`keep` names the base that marks a copied product. Searching for the full
primer would fail on every read, so the invariant prefix before that position
is used as the anchor.

A construct with no strand discriminator simply omits both header fields; the
whole primer is then the anchor and no strand filtering is applied.
"""

import re
import sys

IUPAC = set("RYSWKMBDHVN")


def read_fasta(path):
    """[(header, sequence)] in file order. Blank and comment lines ignored."""
    records, name, seq = [], None, []
    try:
        lines = open(path).read().splitlines()
    except OSError as e:
        sys.exit(f"Cannot read {path}: {e}")
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name, seq = line[1:].strip(), []
        elif name is not None:
            seq.append(line.upper())
    if name is not None:
        records.append((name, "".join(seq)))
    if not records:
        sys.exit(f"No FASTA records in {path}")
    return records


def _header_fields(header):
    """key=value pairs from a FASTA header; the leading token is the id."""
    parts = header.split()
    return parts[0], dict(re.findall(r"(\w+)=(\S+)", header))


def load_template(path):
    recs = read_fasta(path)
    if len(recs) != 1:
        sys.exit(f"{path}: expected exactly one template record, found {len(recs)}")
    seq = recs[0][1]
    bad = set(seq) - set("ACGT")
    if bad:
        sys.exit(f"{path}: template contains non-ACGT characters: {sorted(bad)}")
    return seq


def load_barcodes(path, max_mismatches=1):
    """{index: sample_name}, in file order, checked for safe error correction.

    Correcting one mismatch is only unambiguous if the indices are at least
    2*n+1 apart. This refuses to run otherwise rather than silently assigning
    reads to whichever sample happened to be checked first.
    """
    recs = read_fasta(path)
    mapping, order = {}, []
    for name, seq in recs:
        name = name.split()[0]
        if seq in mapping:
            sys.exit(f"{path}: duplicate index {seq}")
        mapping[seq], _ = name, order.append(seq)
    if len(set(mapping.values())) != len(mapping):
        sys.exit(f"{path}: duplicate sample names")
    lengths = {len(b) for b in mapping}
    if len(lengths) != 1:
        sys.exit(f"{path}: indices are not all the same length: {sorted(lengths)}")
    bad = {c for b in mapping for c in b} - set("ACGT")
    if bad:
        sys.exit(f"{path}: indices contain non-ACGT characters: {sorted(bad)}")

    keys = list(mapping)
    if len(keys) > 1:
        d = min(sum(a != b for a, b in zip(x, y))
                for i, x in enumerate(keys) for y in keys[i + 1:])
        if d < 2 * max_mismatches + 1:
            sys.exit(f"{path}: minimum Hamming distance between indices is {d}; "
                     f"correcting {max_mismatches} mismatch(es) would be "
                     f"ambiguous. Reduce --max-index-mismatches or use a more "
                     f"separated index set.")
    else:
        d = None
    return {"map": mapping, "order": order,
            "samples": [mapping[b] for b in order],
            "length": lengths.pop(), "min_distance": d}


def load_primers(path):
    """The two flanking primers, and the discriminator if one is declared.

    Returns a dict with:
      forward           full 5' primer sequence (the search anchor)
      reverse           full 3' primer sequence, as written
      reverse_anchor    invariant prefix used to locate the 3' primer
      disc_offset       offset of the discriminator from the anchor start,
                        or None if the construct has no discriminator
      disc_keep         base marking a copied product, or None
    """
    fwd = rev = None
    fields = {}
    for header, seq in read_fasta(path):
        _, kv = _header_fields(header)
        role = kv.get("role", "")
        if role.startswith("forward") or "5p" in header.split()[0]:
            fwd = seq
        elif role.startswith("reverse") or "3p" in header.split()[0]:
            rev, fields = seq, kv
    if not fwd or not rev:
        sys.exit(f"{path}: need one forward and one reverse primer record "
                 f"(tag them role=forward and role=reverse_transcription)")

    bad = set(fwd) - set("ACGT")
    if bad:
        sys.exit(f"{path}: forward primer contains non-ACGT characters: {sorted(bad)}")

    pos = fields.get("discriminator_pos")
    keep = fields.get("keep")
    if pos is None and keep is None:
        # No strand marker: the whole primer is the anchor.
        if set(rev) - set("ACGT"):
            sys.exit(f"{path}: reverse primer contains ambiguity codes but "
                     f"declares no discriminator_pos")
        return {"forward": fwd, "reverse": rev, "reverse_anchor": rev,
                "disc_offset": None, "disc_keep": None}

    if pos is None or keep is None:
        sys.exit(f"{path}: reverse primer declares one of discriminator_pos / "
                 f"keep but not the other; both are required")
    try:
        pos = int(pos)
    except ValueError:
        sys.exit(f"{path}: discriminator_pos must be an integer, got {pos!r}")
    if not 1 <= pos <= len(rev):
        sys.exit(f"{path}: discriminator_pos {pos} is outside the reverse "
                 f"primer (length {len(rev)})")
    keep = keep.upper()
    if keep not in "ACGT":
        sys.exit(f"{path}: keep must be one of A/C/G/T, got {keep!r}")

    anchor = rev[:pos - 1]
    if not anchor:
        sys.exit(f"{path}: discriminator_pos {pos} leaves no invariant prefix "
                 f"to anchor on")
    bad = set(anchor) - set("ACGT")
    if bad:
        sys.exit(f"{path}: the {len(anchor)} nt before discriminator_pos must be "
                 f"invariant, but contain {sorted(bad)}")
    if rev[pos - 1] not in IUPAC:
        print(f"  note: {path}: base {pos} of the reverse primer is "
              f"{rev[pos - 1]!r}, not an IUPAC ambiguity code. The "
              f"discriminator is expected to vary between molecules; writing "
              f"it as W/N documents that.", file=sys.stderr)

    return {"forward": fwd, "reverse": rev, "reverse_anchor": anchor,
            "disc_offset": len(anchor), "disc_keep": keep}


def load_all(reference_dir):
    """Everything in reference/, as one dict."""
    import os
    j = lambda n: os.path.join(reference_dir, n)
    template = load_template(j("template.fasta"))
    barcodes = load_barcodes(j("barcodes.fasta"))
    primers = load_primers(j("primers.fasta"))
    return {"template": template, "template_len": len(template),
            "barcodes": barcodes, "primers": primers}
