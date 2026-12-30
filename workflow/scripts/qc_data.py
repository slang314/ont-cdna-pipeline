#!/usr/bin/env python3
"""Collect QC numbers for the HTML report from finished pipeline outputs (streams; low RAM).

Inputs (relative to the results dir): qc/read_funnel.tsv, samples/<s>.bam (deduplicated
molecules), isoquant/cdna/cdna.gene_grouped_counts.tsv; plus the annotation GTF for gene_type.
"""
import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import pysam

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True)
ap.add_argument("--gtf", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--top", type=int, default=15)
a = ap.parse_args()
R = Path(a.results)

# ---- read funnel (one row per library) ----
funnel = list(csv.DictReader(open(R / "qc/read_funnel.tsv"), delimiter="\t"))
for row in funnel:
    for k, v in row.items():
        if k not in ("library", "sample"):
            row[k] = float(v) if "." in v else int(v)

# ---- molecule lengths from the deduplicated, pooled sample BAMs ----
BIN, MAXLEN = 50, 3000
lengths = {}
samples = sorted({r["sample"] for r in funnel}, key=[r["sample"] for r in funnel].index)
for s in samples:
    h = Counter()
    with pysam.AlignmentFile(str(R / f"samples/{s}.bam")) as b:
        for r in b.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            h[min(r.query_length // BIN, MAXLEN // BIN)] += 1
    lengths[s] = [h.get(i, 0) for i in range(MAXLEN // BIN + 1)]

# ---- gene annotation: gene_type and gene_name (gene lines only) ----
op = gzip.open if a.gtf.endswith(".gz") else open
ann = {}
pat = {k: re.compile(k + r' "([^"]+)"') for k in ("gene_id", "gene_type", "gene_name")}
with op(a.gtf, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 8)
        if p[2] != "gene":
            continue
        m = {k: (x.search(p[8]) or [None, ""])[1] for k, x in pat.items()}
        ann[m["gene_id"]] = (p[0], m["gene_type"], m["gene_name"])


def group(chrom, t):
    if chrom == "chrM":
        return "Mito rRNA" if t == "Mt_rRNA" else "Mito mRNA & tRNA"
    if t == "protein_coding":
        return "Protein coding"
    if t == "lncRNA":
        return "lncRNA"
    if "pseudogene" in t:
        return "Pseudogene"
    return "Other"


def iq_file(d, name):
    """IsoQuant <3.?: cdna.gene_grouped_counts.tsv; 3.13+: cdna.gene_grouped_file_name_counts.tsv (group = file_name)."""
    d = Path(d)
    for n in (name, name.replace("_grouped_", "_grouped_file_name_")):
        if (d / n).exists():
            return d / n
    return d / name


GROUPS = ["Mito rRNA", "Mito mRNA & tRNA", "Protein coding", "lncRNA", "Pseudogene", "Other"]

# ---- gene counts (IsoQuant, deduplicated molecules) ----
rows = list(csv.reader(open(iq_file(R / "isoquant/cdna", "cdna.gene_grouped_counts.tsv")), delimiter="\t"))
hdr = rows[0][1:]
types = {s: Counter() for s in hdr}
genes = {}
detected = Counter()
for r in rows[1:]:
    gid, vals = r[0], [float(x) for x in r[1:]]
    chrom, gt, name = ann.get(gid, ("", "unknown", gid))
    g = group(chrom, gt)
    for s, v in zip(hdr, vals):
        types[s][g] += v
        detected[s] += v >= 1
    if sum(vals):
        genes[gid] = (name, gt, g, vals)

tot = {s: sum(types[s].values()) for s in hdr}
# top genes ranked among NUCLEAR molecules: chrM dominates EV libraries and would fill the list
nuc = {s: sum(v for g, v in types[s].items() if not g.startswith("Mito")) for s in hdr}
ngenes = [g for g in genes if not genes[g][2].startswith("Mito")]
share = lambda gid: sum(v / nuc[s] for s, v in zip(hdr, genes[gid][3]) if nuc[s]) / len(hdr)
top = sorted(ngenes, key=share, reverse=True)[: a.top]
json.dump({
    "funnel": funnel,
    "length_bin": BIN, "length_max": MAXLEN, "lengths": lengths,
    "groups": GROUPS,
    "rna_types": {s: {g: round(types[s][g]) for g in GROUPS} for s in hdr},
    "assigned": {s: round(tot[s]) for s in hdr},
    "nuclear": {s: round(nuc[s]) for s in hdr},
    "genes_detected": dict(detected),
    "top_genes": [{"id": g, "name": genes[g][0], "type": genes[g][1], "group": genes[g][2],
                   "share": {s: (genes[g][3][i] / nuc[s] if nuc[s] else 0) for i, s in enumerate(hdr)}}
                  for g in top],
}, open(a.out, "w"), indent=1)
print("wrote", a.out)
