# xna-fidelity

Per-base error analysis of XNA polymerase products from paired-end Illumina sequencing.

Reads are merged, assigned to a sample by an indexed primer, filtered to polymerase products, and the template is extracted from between the two primer binding sites. Products retaining most of the template are aligned to it by exact global alignment and tallied per position; products that lost most of the template are counted separately as large-deletion products.

## Method

The amplicon:

```
[ NNN ][ index ][ 5' primer ][ template ][ 3' RT primer ]
    3       6         20           45            20
```

Read pairs are merged with vsearch; both mates span the insert, so merging resolves disagreements between them and recomputes the quality scores. Pairs that fail to merge are not carried forward. Each merged read is then processed in four steps, each of which follows from the layout above.

**Sample assignment.** The 6 nt index lies immediately before the 20 nt 5' primer and is read relative to that anchor rather than at a fixed offset, so indels in the preceding NNN region do not displace it. Indices are error-corrected to one mismatch.

**Strand filtering.** Base 13 of the 20 nt reverse-transcription primer is T in a polymerase product and A in a molecule of template that was never copied. Uncopied molecules carry no polymerase error and are discarded; their fraction is recorded per sample.

**Template extraction.** The template is taken from between the two primer binding sites, so its length is measured rather than assumed. An insertion or deletion changes the extracted length instead of corrupting the ends of a fixed-length slice. Molecules retaining less than 35 of the 45 template nucleotides are set aside as large-deletion products and analysed separately.

**Alignment and tally.** Both flanks are known, so read base 1 is reference base 1 and every read spans the template by construction. Alignment is exact global Needleman–Wunsch over the full read: there is no position to search for, nothing to clip, and terminal gaps are called as deletions rather than treated as unaligned ends. Base counts per reference position come from `samtools mpileup -B -Q 20`, and error at each position is the sum of substitutions, deletion-spanned bases and insertions divided by the depth. BAQ is disabled because it downweights base qualities around indels, which is the signal being measured.

## Construct definition

The construct is held in three FASTA files in `reference/`, which the scripts read rather than hard-coding:

| file | contents |
|---|---|
| `template.fasta` | the 45 nt template |
| `barcodes.fasta` | nine records; name = sample, sequence = 6 nt index |
| `primers.fasta` | the two primer binding sites flanking the template |

The strand discriminator is encoded in the primer record header, with an IUPAC ambiguity code at the variable position:

```
>primer_5p role=forward
CGCGACACTTAACCGACATT
>primer_3p role=reverse_transcription discriminator_pos=13 keep=T
AAGAATCGCCCAWCTCAGGA
```

`W` marks the base that differs between copied and uncopied molecules, and `keep=T` names the one indicating a polymerase product. The invariant 12 nt prefix before that position serves as the search anchor, since the full primer matches no read.

The nine indices are a minimum Hamming distance of four apart, so correcting one mismatch is unambiguous. The scripts verify this and stop if it does not hold.

## Software

The analysis ran in a conda environment built from `environment.yml`, which must be active for the duration:

```bash
conda env create -f environment.yml
conda activate xna-fidelity
```

| tool | version | purpose |
|---|---|---|
| vsearch | 2.31.0 | merging read pairs |
| samtools | 1.24 | pileup |
| Python | 3.12 | analysis scripts |
| parasail | 1.3.4 | global alignment |
| numpy | | tabulation |
| matplotlib | | figures |
| openpyxl | | workbook output |
| poppler | | `pdfunite`, to concatenate the figures |

vsearch, samtools and parasail are pinned, since each can alter the reported numbers; the plotting and tabulation packages are not, so the environment remains solvable as they move on. openpyxl and poppler are optional and their absence skips the workbook and the combined PDF respectively, leaving the analysis unaffected.

## Input data

Raw paired-end FASTQ files are read from `data/raw/`. They are not distributed with this repository — see the accession in the accompanying publication.

```
data/raw/
├── <sample>_R1_001.fastq
└── <sample>_R2_001.fastq
```

## Usage

```bash
scripts/run_analysis.sh --r1 data/raw/<...>_R1_001.fastq \
                        --r2 data/raw/<...>_R2_001.fastq \
                        --outdir results
```

## Outputs

```
results/
├── demux/            per-sample template FASTQ, plus read-accounting TSVs
├── error_analysis/   per-position error tables, one TSV per sample
├── large_deletions/  junction positions and summary TSVs
└── report/
    ├── all_figures.pdf      every figure in one document, for reading
    ├── figures_vector.zip   the same figures individually, for a manuscript
    └── tables.xlsx          the analysis TSVs as sheets
```

The TSVs are the primary output. Everything in `report/` is derived from them and can be regenerated in seconds without re-running the analysis.

Figures are vector PDF with live text, so labels remain editable. `all_figures.pdf` is a concatenation of those same files rather than a re-render. EPS was not used: PostScript has no alpha channel, and the junction figures encode a quantity as opacity, which EPS flattens without warning.

## Large-deletion products

A subset of products carry both primer binding sites and the strand marker but retain almost none of the template between them. Molecules retaining less than `--min-template-len` are separated from the per-base analysis and treated as a distinct class by `scripts/large_deletions.py`, since a read retaining five bases of a 45 nt template would otherwise register as forty deleted positions and dominate the per-base rate of its sample. Both the per-base rates and the large-deletion rate are conditional on this threshold, which is a stated choice rather than a derived one and is reported alongside them.

Detection depends on extraction between two anchors. Under fixed-length trimming every read is the same length by construction, so length carries no information and these products are scored as heavily substituted rather than identified.

Each read is fitted to a single contiguous deletion. A read of length L against a reference of length N implies a deletion of `g = N - L`, leaving only its position unknown; scoring every split point is O(N) per read and gives the exact optimum. Fitted reads are filtered on whether the junction is determined:

| option | rejects |
|---|---|
| `--min-deletion` | deletions too small to be this class of product |
| `--min-read-len` | reads too short to place a junction, however well they fit |
| `--min-identity` | poor fits, where one contiguous deletion is the wrong model |
| `--min-margin` | reads where a substantially different placement scores nearly as well |

`--min-margin` compares the optimum against the best placement outside its immediate neighbourhood. A minimum anchor on both sides of the junction was rejected as the criterion: a deletion flanked by a direct repeat normalises to one end, leaving a well-supported event with almost no anchor on the other. The adjacent shift is equally uninformative, always costing one match for one mismatch and so taking the same value for every clean read.

Microhomology is the width of the optimal plateau — the distance the junction can slide while describing the same product — and equals the direct repeat length at the junction. Because the reference carries its own repeat content, it is compared against a null of deletions of the same length placed uniformly at random in the same reference. Each sample's null is seeded from `--seed` and the sample name, so it is independent of which other samples were processed.

Outputs are `large_deletion_junctions.tsv`, one row per fitted read, and `large_deletion_summary.tsv`, one row per sample with the counts rejected by each filter. A low fitted fraction indicates poorly determined junctions for that sample.

Two limitations. The model admits one deletion per molecule, so a molecule carrying two separate deletions either fits poorly and is rejected, or is described by whichever single deletion best approximates it. PCR template-switching during library preparation produces the same signature as deletion during synthesis and this assay cannot separate them; a control not subject to the polymerase step of interest bounds that contribution.

## Attribution

**The per-base error analysis** — demultiplexing by an indexed primer, filtering to polymerase products, aligning the extracted template and tallying substitutions, deletions and insertions per reference position — is adapted from the polymerase fidelity analysis of the Holliger laboratory, <https://github.com/holliger-lab/fidelity-analysis>, described in:

- Houlihan G, Arangundy-Franklin S, Porebski BT, Subramanian N, Taylor AI, Holliger P. Discovery and evolution of RNA and XNA reverse transcriptase function and fidelity. *Nature Chemistry* 2020;12:683–690.
- Freund N, Taylor AI, Arangundy-Franklin S, *et al.* A two-residue nascent-strand steric gate controls synthesis of 2′-O-methyl- and 2′-O-(2-methoxyethyl)-RNA. *Nature Chemistry* 2023;15:91–100.

Three things differ from it.

- **No consensus step.** Their design carries a random per-molecule tag (UMI), which lets sequencing and PCR error be removed by consensus before the fidelity calculation. The design here uses a fixed per-sample index, so no consensus step is applicable and reported rates includes sequencing and PCR error, with a natural-DNA control as the baseline for that combined background.
- **Extraction between both primer binding sites**, rather than by fixed-length trimming, so the template length is measured.
- **Exact global alignment in place of read mapping.** Their pipeline maps the extracted reads with `bwa`. Because extraction here is anchored at both ends, every read spans the whole template by construction, so there is no position to search for. Alignment is therefore exact global Needleman–Wunsch over the full read. This also removes the recruitment step: a seeded mapper decides whether to place a read using a similarity threshold near its start, and a read too different from the reference is dropped rather than reported. Terminal gaps are likewise treated as deletions rather than as unaligned ends.

The pileup parser here is an independent implementation written against the documented `samtools mpileup` output format.

**The large-deletion analysis is independent from the Holliger Lab method.**

## Citation

See `CITATION.cff`.

## Licence

MIT — see `LICENSE`.
