"""DNA sequence QC pipeline: filter -> per-sequence stats -> summary.
Run: python3 pipeline.py
"""
import csv
from pathlib import Path

# ---------- Parameters ----------
ROOT = Path(__file__).resolve().parent
INPUT_FASTA = ROOT / "data" / "ecoli_cds.fna"
OUT_DIR = ROOT / "results"
MIN_LENGTH = 100        # drop sequences shorter than this (bases)
MAX_N_FRACTION = 0.05   # drop sequences with a larger share of N
HIGH_GC = 0.55          # GC fraction at or above this is "high GC"
# --------------------------------


def read_fasta(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts)
                name, parts = line[1:], []
            elif line:
                parts.append(line.upper())
    if name:
        yield name, "".join(parts)


def filter_sequences(src, dst):
    with open(dst, "w") as out:
        for name, seq in read_fasta(src):
            if len(seq) >= MIN_LENGTH and seq.count("N") / len(seq) <= MAX_N_FRACTION:
                out.write(f">{name}\n{seq}\n")


def compute_stats(src, dst):
    with open(dst, "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["name", "length", "gc_fraction"])
        for name, seq in read_fasta(src):
            acgt = sum(seq.count(b) for b in "ACGT")
            gc = (seq.count("G") + seq.count("C")) / acgt if acgt else 0
            writer.writerow([name, len(seq), f"{gc:.4f}"])


def summarise(src, dst, n_input):
    with open(src, newline="") as f:
        rows = list(csv.DictReader(f))
    lines = [f"Input sequences: {n_input}", f"Passed filter: {len(rows)}"]
    if rows:
        lengths = [int(r["length"]) for r in rows]
        gcs = [float(r["gc_fraction"]) for r in rows]
        lines += [
            f"Mean length: {sum(lengths) / len(rows):.1f}",
            f"Mean GC fraction: {sum(gcs) / len(rows):.3f}",
            f"High-GC sequences: {sum(g >= HIGH_GC for g in gcs)}",
        ]
    dst.write_text("\n".join(lines) + "\n")


def write_high_gc(src, dst):
    with open(src, newline="") as f, open(dst, "w", newline="") as out:
        reader = csv.DictReader(f)
        writer = csv.DictWriter(out, fieldnames=reader.fieldnames)
        writer.writeheader()
        for row in reader:
            if float(row["gc_fraction"]) >= HIGH_GC:
                writer.writerow(row)


def main():
    OUT_DIR.mkdir(exist_ok=True)
    filtered = OUT_DIR / "01_filtered.fasta"
    stats = OUT_DIR / "02_stats.csv"
    summary = OUT_DIR / "03_summary.txt"

    filter_sequences(INPUT_FASTA, filtered)
    compute_stats(filtered, stats)
    write_high_gc(stats, OUT_DIR / "04_high_gc.csv")
    summarise(stats, summary, sum(1 for _ in read_fasta(INPUT_FASTA)))
    print(summary.read_text(), end="")


if __name__ == "__main__":
    main()
