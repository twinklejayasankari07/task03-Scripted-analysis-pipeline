from pathlib import Path
import pandas as pd

#Parameters
INPUT_FASTA = Path("ecoli_cds.fna")
OUT_DIR = Path("results")
MIN_LENGTH = 100
MAX_N_FRACTION = 0.05
HIGH_GC = 0.55

#Parse FASTA into a list of dictionaries
sequences = []
with open(INPUT_FASTA) as f:
    name, seq_parts = None, []
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if name:
                sequences.append({"name": name, "seq": "".join(seq_parts).upper()})
            name, seq_parts = line[1:], []
        elif line:
            seq_parts.append(line)
    if name:
        sequences.append({"name": name, "seq": "".join(seq_parts).upper()})

#Convert to a DataFrame and calculate metrics
df = pd.DataFrame(sequences)
df["length"] = df["seq"].str.len()
df["n_fraction"] = df["seq"].str.count("N") / df["length"]

#Filter sequences
passed_df = df[(df["length"] >= MIN_LENGTH) & (df["n_fraction"] <= MAX_N_FRACTION)].copy()

#Compute GC Fraction
#Sum counts of G and C, then divide by valid base counts (A, C, G, T)
acgt_counts = passed_df["seq"].str.count("[ACGT]")
gc_counts = passed_df["seq"].str.count("[GC]")
passed_df["gc_fraction"] = (gc_counts / acgt_counts).fillna(0).round(4)

#Save results
OUT_DIR.mkdir(exist_ok=True)

#Save filtered FASTA
with open(OUT_DIR / "01_filtered.fasta", "w") as f:
    for _, row in passed_df.iterrows():
        f.write(f">{row["name"]}\n{row["seq"]}\n")

#Save stats CSVs
stats_cols = ["name", "length", "gc_fraction"]
passed_df[stats_cols].to_csv(OUT_DIR / "02_stats.csv", index=False)
passed_df[passed_df["gc_fraction"] >= HIGH_GC][stats_cols].to_csv(OUT_DIR / "04_high_gc.csv", index=False)

#Write and display summary
summary_text = f"""Input sequences: {len(df)}
Passed filter: {len(passed_df)}
Mean length: {passed_df["length"].mean():.1f}
Mean GC fraction: {passed_df["gc_fraction"].mean():.3f}
High-GC sequences: {sum(passed_df["gc_fraction"] >= HIGH_GC)}
"""

(OUT_DIR / "03_summary.txt").write_text(summary_text)
print(summary_text)