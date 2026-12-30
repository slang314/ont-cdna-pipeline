#!/usr/bin/env python3
"""BED12 of transcripts for RSeQC geneBody_coverage.py.

One transcript per gene (the GENCODE "Ensembl_canonical" one) for nuclear genes with at least
--min-count deduplicated molecules summed over all samples (IsoQuant gene counts). Using the same
gene set for every sample keeps the curves comparable; restricting to expressed genes keeps the
run short (genes without reads add nothing to the curve). chrM is left out: its genes are
transcribed as long polycistronic units and would dominate the summed coverage.
"""
import argparse
import re

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--gtf", required=True)
ap.add_argument("--gene-counts", required=True)
ap.add_argument("--min-count", type=float, default=10)
ap.add_argument("--min-length", type=int, default=100)
ap.add_argument("--out", required=True)
a = ap.parse_args()

counts = pd.read_csv(a.gene_counts, sep="\t", index_col=0)
expressed = set(counts.index[counts.sum(axis=1) >= a.min_count])

attr = re.compile(r'(\S+) "([^"]*)"')
tx = {}                                     # transcript_id -> [chrom, strand, gene_id, gene_name, exons]
with open(a.gtf) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[2] != "exon" or f[0] in ("chrM", "MT") or '"Ensembl_canonical"' not in f[8]:
            continue
        d = dict(attr.findall(f[8]))
        if d["gene_id"] not in expressed:
            continue
        t = tx.setdefault(d["transcript_id"], [f[0], f[6], d["gene_id"], d.get("gene_name", ""), []])
        t[4].append((int(f[3]) - 1, int(f[4])))  # 0-based half-open

n = 0
with open(a.out, "w") as out:
    for tid, (chrom, strand, gid, gname, exons) in sorted(tx.items(), key=lambda kv: (kv[1][0], min(kv[1][4]))):
        exons.sort()
        if sum(e - s for s, e in exons) < a.min_length:
            continue
        start, end = exons[0][0], exons[-1][1]
        out.write("\t".join(map(str, [
            chrom, start, end, f"{tid}|{gname}", 0, strand, start, end, 0, len(exons),
            ",".join(str(e - s) for s, e in exons) + ",", ",".join(str(s - start) for s, _ in exons) + ","])) + "\n")
        n += 1
print(f"{len(expressed):,} genes with >= {a.min_count:g} molecules; {n:,} canonical nuclear transcripts written to {a.out}")
