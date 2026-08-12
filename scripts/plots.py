#!/usr/bin/env python3
"""
plots.py -- draw the figures, one vector file per plot.

Reads only the TSVs written by the analysis scripts, so figures can be
redrawn without repeating the analysis. Each figure is written as its own
vector PDF into <outdir>/figures/; package_results.py then wraps them into a
single browsable document and archives them.

WHY PDF AND NOT EPS OR SVG

PDF is vector, keeps live text (fonttype 42, so labels stay editable in
Illustrator or Inkscape), and is accepted by every major publisher.

EPS was the traditional choice and is the wrong one here: PostScript has no
alpha channel, so any figure encoding a quantity as opacity is silently
flattened on export. The junction plots below do exactly that. The loss is
invisible in the file and only shows up when someone looks at the figure.

SVG keeps transparency but is not universally accepted for submission, and
nothing in a standard environment converts it to a browsable PDF, which the
packaging step needs.

Usage:
  plots.py --error-dir results/error_analysis --demux-dir results/demux \\
           --large-deletion-dir results/large_deletions \\
           --reference reference --outdir results/report
"""

import argparse
import collections
import csv
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import construct

matplotlib.rcParams["pdf.fonttype"] = 42     # keep text as text, not outlines
matplotlib.rcParams["font.size"] = 9

INK, MUTED = "#222222", "#666666"

# Okabe-Ito, colour-universal-design. Extended by cycling lightness when there
# are more samples than base hues, so an arbitrary panel still gets distinct
# colours without hard-coding any sample name.
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#CC79A7",
             "#56B4E9", "#D55E00", "#F0E442", "#000000"]

# One hue per reference base, three tints for its three substitution targets.
SUB_HUES = {"A": "#0072B2", "C": "#E69F00", "G": "#009E73", "T": "#CC79A7"}


def _tints(hex_colour):
    """Light / medium / dark variants of one hue."""
    h = hex_colour.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    out = []
    for f in (0.55, 1.0, 0.65):
        if f <= 1.0 and f != 1.0 and f > 0.6:      # lighten
            rr, gg, bb = (int(c + (255 - c) * (1 - f)) for c in (r, g, b))
        elif f == 1.0:
            rr, gg, bb = r, g, b
        else:                                       # darken
            rr, gg, bb = (int(c * f) for c in (r, g, b))
        out.append(f"#{rr:02X}{gg:02X}{bb:02X}")
    return out


def substitution_palette():
    pal = {}
    for base, hue in SUB_HUES.items():
        targets = [b for b in "ACGT" if b != base]
        for target, colour in zip(targets, _tints(hue)):
            pal[f"{base}->{target}"] = colour
    return pal


def sample_colours(samples):
    return {s: OKABE_ITO[i % len(OKABE_ITO)] for i, s in enumerate(samples)}


# ------------------------------------------------------------------ data ----

def read_position_table(path):
    """The per-position block of an *_err.tsv, as a list of dicts."""
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                break                      # summary block follows
            f = line.rstrip("\n").split("\t")
            if not f[0].isdigit():
                break
            rows.append(dict(zip(header, f)))
    return rows


def read_summary(path):
    """The trailing key/value block of an *_err.tsv."""
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 2 and not f[0].isdigit():
                try:
                    out[f[0]] = float(f[1])
                except ValueError:
                    pass
    return out


def read_tsv(path):
    if not os.path.isfile(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load(error_dir, demux_dir, largedel_dir, reference):
    files = sorted(glob.glob(os.path.join(error_dir, "*_err.tsv")))
    if not files:
        sys.exit(f"No *_err.tsv in {error_dir}")
    samples = [os.path.basename(f)[:-len("_err.tsv")] for f in files]
    qc = os.path.join(demux_dir, "qc")
    params = {r["param"]: r["value"] for r in read_tsv(os.path.join(qc, "run_params.tsv"))}
    return {
        "samples": samples,
        "tables": {s: read_position_table(f) for s, f in zip(samples, files)},
        "summary": {s: read_summary(f) for s, f in zip(samples, files)},
        "per_sample": {r["sample"]: r for r in read_tsv(os.path.join(qc, "per_sample.tsv"))},
        "lengths": read_tsv(os.path.join(qc, "template_lengths.tsv")),
        "accounting": read_tsv(os.path.join(qc, "read_accounting.tsv")),
        "junctions": read_tsv(os.path.join(largedel_dir, "large_deletion_junctions.tsv")),
        "ld_summary": {r["sample"]: r for r in
                       read_tsv(os.path.join(largedel_dir, "large_deletion_summary.tsv"))},
        "template": construct.load_template(os.path.join(reference, "template.fasta")),
        "min_template_len": int(params.get("min_template_len", 0)),
    }


# ----------------------------------------------------------------- plots ----

def _save(fig, outdir, name):
    path = os.path.join(outdir, f"{name}.pdf")
    fig.savefig(path, format="pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"    {name}.pdf")


def _grid(n):
    cols = 3 if n > 4 else min(n, 2)
    return (n + cols - 1) // cols, cols


def plot_read_accounting(d, outdir, name):
    rows = [d["per_sample"][s] for s in d["samples"] if s in d["per_sample"]]
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    x = np.arange(len(rows))
    passed = np.array([int(r["passed"]) for r in rows])
    short = np.array([int(r["short_product"]) for r in rows])
    uncopied = np.array([int(r["disc_rejected"]) for r in rows])
    no3 = np.array([int(r["no_3p"]) for r in rows])
    ax.bar(x, passed, 0.66, label="analysed", color="#0072B2")
    ax.bar(x, short, 0.66, bottom=passed, label="short product", color="#E69F00")
    ax.bar(x, uncopied, 0.66, bottom=passed + short, label="uncopied template",
           color="#999999")
    ax.bar(x, no3, 0.66, bottom=passed + short + uncopied, label="no 3' primer",
           color="#CCCCCC")
    ax.set_xticks(x); ax.set_xticklabels([r["sample"] for r in rows], rotation=45, ha="right")
    ax.set_ylabel("reads assigned to sample")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Where each sample's reads go", fontsize=9.5, color=MUTED,
                 loc="left", pad=8)
    _save(fig, outdir, name)


def plot_error_by_position(d, outdir, name):
    n = len(d["samples"])
    rows, cols = _grid(n)
    fig, axes = plt.subplots(rows, cols, figsize=(3.2 * cols, 2.1 * rows),
                             sharex=True, sharey=True, squeeze=False)
    ref = d["template"]
    for i, s in enumerate(d["samples"]):
        ax = axes[i // cols][i % cols]
        t = d["tables"][s]
        pos = [int(r["Position"]) for r in t]
        sub = [float(r["Match%"]) for r in t]
        sub = [100 - v for v in sub]                       # everything not a match
        dele = [float(r["Del%"]) for r in t]
        ax.fill_between(pos, 0, sub, color="#0072B2", alpha=0.85, linewidth=0,
                        label="substitution + deletion")
        ax.plot(pos, dele, color="#D55E00", lw=1.0, label="deletion")
        ax.set_title(s, fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
    for j in range(n, rows * cols):
        axes[j // cols][j % cols].axis("off")
    axes[0][0].legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.supxlabel(f"position in the {len(ref)} nt template", fontsize=9)
    fig.supylabel("error (% of reads at that position)", fontsize=9)
    fig.tight_layout()
    _save(fig, outdir, name)


def plot_error_composition(d, outdir, name):
    order = sorted(d["samples"],
                   key=lambda s: d["summary"][s].get(
                       "Combined substitution + deletion + insertion error rate", 0))
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    x = np.arange(len(order))
    sub = np.array([d["summary"][s].get("Substitution rate", 0) * 100 for s in order])
    dele = np.array([d["summary"][s].get(
        "Deletion rate (bases missing at a reference position)", 0) * 100 for s in order])
    ins = np.array([d["summary"][s].get(
        "Insertion rate (per reference position surveyed)", 0) * 100 for s in order])
    ax.bar(x, sub, 0.62, label="substitutions", color="#0072B2")
    ax.bar(x, dele, 0.62, bottom=sub, label="deletions", color="#E69F00")
    ax.bar(x, ins, 0.62, bottom=sub + dele, label="insertions", color="#009E73")
    ax.set_xticks(x); ax.set_xticklabels(order, rotation=45, ha="right")
    ax.set_ylabel("error rate per base (%)")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"Molecules retaining at least {d['min_template_len']} nt of template",
                 fontsize=9.5, color=MUTED, loc="left", pad=8)
    _save(fig, outdir, name)


def plot_substitution_spectrum(d, outdir, name):
    pal = substitution_palette()
    types = [f"{b}->{t}" for b in "ACGT" for t in "ACGT" if b != t]
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    width = 0.8 / len(types)
    x = np.arange(len(d["samples"]))
    for k, ty in enumerate(types):
        ref_b, alt = ty.split("->")
        vals = []
        for s in d["samples"]:
            tot = obs = 0
            for r in d["tables"][s]:
                depth = float(r["Reads"])
                if r["Ref nt"] == ref_b:
                    obs += float(r[alt])
                tot += depth
            vals.append(100 * obs / tot if tot else 0)
        ax.bar(x + k * width - 0.4, vals, width, label=ty, color=pal[ty])
    ax.set_xticks(x); ax.set_xticklabels(d["samples"], rotation=45, ha="right")
    ax.set_ylabel("% of surveyed positions")
    ax.legend(frameon=False, fontsize=6.5, ncol=6, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Substitution types. One template fixes base composition and "
                 "context, so proportions describe this substrate as much as the "
                 "chemistry.", fontsize=8, color=MUTED, loc="left", pad=8, wrap=True)
    _save(fig, outdir, name)


def plot_template_lengths(d, outdir, name):
    by_sample = collections.defaultdict(dict)
    for r in d["lengths"]:
        by_sample[r["sample"]][int(r["length"])] = int(r["count"])
    if not by_sample:
        return
    n = len(d["samples"])
    rows, cols = _grid(n)
    fig, axes = plt.subplots(rows, cols, figsize=(3.2 * cols, 2.0 * rows),
                             sharex=True, squeeze=False)
    cut = d["min_template_len"]
    ref_len = len(d["template"])
    for i, s in enumerate(d["samples"]):
        ax = axes[i // cols][i % cols]
        h = by_sample.get(s, {})
        if h:
            xs = sorted(h)
            colours = ["#E69F00" if L < cut else "#0072B2" for L in xs]
            ax.bar(xs, [h[L] for L in xs], width=1.0, color=colours, linewidth=0)
        ax.axvline(cut - 0.5, color=INK, ls="--", lw=0.8)
        ax.set_xlim(0, ref_len + 8)
        ax.set_yscale("log")
        ax.set_title(s, fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
    for j in range(n, rows * cols):
        axes[j // cols][j % cols].axis("off")
    fig.supxlabel("extracted template length (nt)", fontsize=9)
    fig.supylabel("reads (log scale)", fontsize=9)
    fig.suptitle(f"Orange: below the {cut} nt cut-off, analysed as large-deletion "
                 f"products. Dashed line marks the cut-off.",
                 fontsize=8.5, color=MUTED, y=1.0)
    fig.tight_layout()
    _save(fig, outdir, name)


def plot_deletion_coverage(d, outdir, name):
    if not d["junctions"]:
        return
    ref_len = len(d["template"])
    by_sample = collections.defaultdict(lambda: np.zeros(ref_len))
    for r in d["junctions"]:
        s = r["sample"]
        for p in range(int(r["del_start"]), min(int(r["del_end"]), ref_len)):
            by_sample[s][p] += 1
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    cols = sample_colours(sorted(by_sample))
    for s in sorted(by_sample):
        v = by_sample[s]
        tot = v.max() or 1
        ax.plot(np.arange(1, ref_len + 1), 100 * v / tot, lw=1.2,
                color=cols[s], label=s)
    ax.set_xlabel(f"position in the {ref_len} nt template")
    ax.set_ylabel("% of fitted deletions spanning this position")
    ax.legend(frameon=False, fontsize=7.5, ncol=3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Which parts of the template are lost, scaled to each sample's "
                 "own maximum", fontsize=9.5, color=MUTED, loc="left", pad=8)
    _save(fig, outdir, name)


def plot_junction_map(d, outdir, name):
    if not d["junctions"]:
        return
    ref_len = len(d["template"])
    by_sample = collections.defaultdict(collections.Counter)
    for r in d["junctions"]:
        by_sample[r["sample"]][(int(r["del_start"]), int(r["del_end"]))] += 1
    samples = [s for s in d["samples"] if s in by_sample]
    if not samples:
        return
    rows, cols = _grid(len(samples))
    fig, axes = plt.subplots(rows, cols, figsize=(2.9 * cols, 2.6 * rows),
                             squeeze=False)
    for i, s in enumerate(samples):
        ax = axes[i // cols][i % cols]
        grid = np.zeros((ref_len + 1, ref_len + 1))
        for (a, b), c in by_sample[s].items():
            if a <= ref_len and b <= ref_len:
                grid[a, b] = c
        m = np.ma.masked_where(grid == 0, grid)
        # pcolormesh, not imshow: imshow embeds a bitmap, which would make this
        # the one figure in the set that is not vector.
        edges = np.arange(ref_len + 2) - 0.5
        im = ax.pcolormesh(edges, edges, m, cmap="viridis", shading="flat")
        ax.set_aspect("equal")
        ax.set_xlim(-0.5, ref_len + 0.5); ax.set_ylim(-0.5, ref_len + 0.5)
        ax.set_title(s, fontsize=9)
        ax.set_xlabel("deletion end (nt)", fontsize=7.5, labelpad=2)
        ax.set_ylabel("deletion start (nt)", fontsize=7.5, labelpad=2)
        ax.tick_params(labelsize=6.5)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.ax.tick_params(labelsize=6)
        # matplotlib rasterises colourbar solids by default, which would put a
        # bitmap back into an otherwise fully vector figure.
        if cb.solids is not None:
            cb.solids.set_rasterized(False)
    for j in range(len(samples), rows * cols):
        axes[j // cols][j % cols].axis("off")
    fig.suptitle("Deletion junctions: where each deletion starts and ends",
                 fontsize=9.5, color=MUTED)
    fig.tight_layout()
    _save(fig, outdir, name)


def plot_microhomology(d, outdir, name):
    rows = [r for r in d["ld_summary"].values()
            if r.get("mean_microhomology") not in (None, "")]
    if not rows:
        return
    rows.sort(key=lambda r: float(r["mean_microhomology"]))
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    x = np.arange(len(rows))
    obs = [float(r["mean_microhomology"]) for r in rows]
    null = [float(r["null_mean_microhomology"]) for r in rows]
    ax.bar(x - 0.2, obs, 0.4, label="observed", color="#0072B2")
    ax.bar(x + 0.2, null, 0.4, label="random placement", color="#BBBBBB")
    ax.set_xticks(x); ax.set_xticklabels([r["sample"] for r in rows],
                                         rotation=45, ha="right")
    ax.set_ylabel("mean microhomology at the junction (nt)")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Direct repeat at the junction, against deletions of the same "
                 "length placed at random in the same template",
                 fontsize=8.5, color=MUTED, loc="left", pad=8)
    _save(fig, outdir, name)


FIGURES = [
    ("01_read_accounting", plot_read_accounting),
    ("02_error_by_position", plot_error_by_position),
    ("03_error_composition", plot_error_composition),
    ("04_substitution_spectrum", plot_substitution_spectrum),
    ("05_template_length_distribution", plot_template_lengths),
    ("06_deletion_coverage", plot_deletion_coverage),
    ("07_deletion_junction_map", plot_junction_map),
    ("08_microhomology", plot_microhomology),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--error-dir", required=True)
    ap.add_argument("--demux-dir", required=True)
    ap.add_argument("--large-deletion-dir", required=True)
    ap.add_argument("--reference", default="reference")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    d = load(a.error_dir, a.demux_dir, a.large_deletion_dir, a.reference)
    figdir = os.path.join(a.outdir, "figures")
    os.makedirs(figdir, exist_ok=True)
    for name, fn in FIGURES:
        fn(d, figdir, name)
    print(f"  figures in {figdir}")


if __name__ == "__main__":
    main()
