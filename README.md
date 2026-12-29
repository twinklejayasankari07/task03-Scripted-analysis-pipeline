# DNA sequence QC pipeline

## Run
Needs Python 3.8+ and no extra packages.

    python pipeline.py

On macOS or Linux, use `python3 pipeline.py`.

## Steps
| Step | Output |
|---|---|
| Remove short or N-rich sequences | `results/01_filtered.fasta` |
| Length and GC fraction per sequence | `results/02_stats.csv` |
| Summary of passing sequences | `results/03_summary.txt` |
| List of high-GC sequences | `results/04_high_gc.csv` |

Parameters are at the top of `pipeline.py`.

## Data
`data/ecoli_cds.fna` holds the coding sequences of *E. coli* K-12 MG1655,
from NCBI accession NC_000913.3, downloaded 29 December 2026.

## Decisions
- Standard library only, so a clean checkout runs without installing anything.
- GC fraction counts only A, C, G and T.
- `results/` is not committed because every run recreates it.