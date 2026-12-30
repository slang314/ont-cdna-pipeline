#!/usr/bin/env python3
"""Merge per-sample RSeQC geneBodyCoverage.txt files into one table.

Output columns: sample, transcripts, then pct_1 .. pct_100 (summed read coverage at each
percentile of transcript length, 5' -> 3'), then norm_1 .. norm_100 (RSeQC's own scaling:
(x - min) / (max - min) per sample), and the share of coverage in the 5' and 3' thirds.
"""
import argparse
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--files", nargs="+", required=True)
ap.add_argument("--bed", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()

n_tx = sum(1 for _ in open(a.bed))
rows = []
for f in a.files:
    lines = [line.rstrip("\n").split("\t") for line in open(f) if line.strip()]
    for r in lines[1:]:                     # header: Percentile 1 .. 100
        v = pd.Series([float(x) for x in r[1:]], index=range(1, len(r)))
        rng = v.max() - v.min()
        norm = (v - v.min()) / rng if rng > 0 else v * 0
        tot = v.sum()
        row = {"sample": Path(f).name.replace(".geneBodyCoverage.txt", ""), "transcripts": n_tx,
               "share_5prime_third": round(v.loc[1:33].sum() / tot, 4) if tot else None,
               "share_3prime_third": round(v.loc[68:100].sum() / tot, 4) if tot else None}
        row.update({f"pct_{i}": int(x) for i, x in v.items()})
        row.update({f"norm_{i}": round(x, 4) for i, x in norm.items()})
        rows.append(row)
pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
print(f"wrote {a.out}: {len(rows)} samples, {n_tx:,} transcripts")
