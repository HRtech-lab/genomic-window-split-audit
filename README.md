# Genomic Window Split Audit

A human computational genomics tool for checking coordinate leakage before
training and evaluating machine learning models. It flags overlapping windows
and short distances between splits, names a nearby counterpart, and counts
unique bases shared by each pair of splits.

## Quick start

Requires Python 3.10 or later. The command has no runtime dependencies.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
genomic-split-audit examples/windows.tsv --buffer-bp 10 --output audit
python -m unittest discover -s tests -v
```

The example uses 12 synthetic GRCh38 windows. Training and test windows share
35 unique bases. One test window is covered across its full 50 bp by windows
from two other splits. Overlapping contributions from those splits are counted
only once for that window. A separate test window touches a training boundary
without sharing a base. Output copies are in `examples/expected/`.

## Input and outputs

Use a plain or gzip-compressed TSV with exactly these header columns.

| Column | Meaning |
| --- | --- |
| `chrom` | GRCh38 primary chromosome, such as `chr1` or `1` |
| `start` | Zero-based inclusive start |
| `end` | Exclusive end |
| `window_id` | Unique window identifier |
| `split` | Partition label, such as `train`, `validation` or `test` |

At least two splits are required. Identifier characters can be letters,
digits, underscores, dots, colons and hyphens, starting with a letter or digit.
Supply the actual intervals used by the model, including any flanking context
added during preprocessing. When evaluating multiple cross-validation rounds,
audit each round's split manifest separately.

`windows.tsv` includes the exact length, number of bases shared with the union
of all other splits, fraction shared, nearest-window witness, gap and outcome.
A window qualifies as `overlap` if it shares at least one base. An edge-to-edge
gap of at most `--buffer-bp` yields `within_buffer` when there is no overlap.
Touching intervals have a zero gap. Windows on chromosomes with no other
split are tracked separately.

`summary.json` and `report.md` summarise outcomes and pairwise intersections.
Pairwise sharing counts each base once within a split pair, even when
several windows cover it. If three splits cover one base, that base can appear
once in each of the three pairwise results.

Use `--fail-on-overlap` in a validation pipeline to return exit code 1 if
any bases are shared across splits. Reports are written before this exit.
Input or I/O errors return 2.

## Algorithm and limits

The audit sorts intervals by chromosome and builds merged unions. Prefix
sums and binary searches compute exact window-level coverage, while a
two-pointer sweep measures intersection between two unions. A prefix index
of the farthest end prevents short nested windows hiding a longer overlapping
window. If several windows tie for the minimum gap, the report selects a
deterministic witness. It does not list all intersecting pairs.

The audit uses coordinates only. Sequence similarity, homologous regions,
sample identity and other sources of leakage require separate checks. A
proximity alert does not establish inflated benchmark performance. Coordinates
are checked against GRCh38 chromosome bounds, but the manifest needs to come
from a consistent reference build. Memory scales with the input windows.
Work increases with the number of splits represented on each chromosome.

## References

- [UCSC coordinate conventions](https://genome.ucsc.edu/docs/genomeBrowserGlossary.html)
- [Genome Reference Consortium GRCh38 chromosome lengths](https://www.ncbi.nlm.nih.gov/grc/human/data)
- [Homology-based leakage in genome-trained sequence models](https://zenodo.org/records/14715096)
