#!/usr/bin/env python3
"""Isoform and gene detection at equal sequencing depth (rarefaction of unique molecules).

Detection (is an isoform present? how many genes?) depends on depth, so samples are compared after
randomly subsampling every sample to the same number of deduplicated molecules, repeated --reps times.
DE/DTU do not use this: they model depth themselves and keep all data.

Each molecule is counted exactly as IsoQuant counts it (verified to reproduce IsoQuant's tables):
  transcript: the molecule has one row in transcript_model_reads.tsv.gz, and it is not '*'
  gene:       the molecule's rows in read_assignments.tsv.gz name one gene, and none is
              'inconsistent' or 'inconsistent_ambiguous'
The pool to subsample is every primary-mapped molecule in samples/<s>.bam (assigned or not).

Outputs
  isoform_presence_equal_depth.tsv  per transcript: fraction of draws in which it is present
                                    (>= --min-count molecules) in each included sample
  equal_depth_summary.tsv           per sample: genes / known / novel transcripts detected at full and
                                    equal depth (mean, min, max over draws)
"""
import argparse
from pathlib import Path
import gzip

import numpy as np
import pandas as pd
import pysam

ap = argparse.ArgumentParser()
ap.add_argument("--bams", nargs="+", required=True)
ap.add_argument("--labels", nargs="+", required=True)
ap.add_argument("--isoquant", required=True, help="IsoQuant output dir holding cdna.* files")
ap.add_argument("--presence", required=True, help="isoform_presence.tsv (status, flags, names)")
ap.add_argument("--target", type=int, default=0, help="molecules per sample; 0 = smallest sample with >= --min-library")
ap.add_argument("--min-library", type=int, default=10000)
ap.add_argument("--min-count", type=float, default=2)
ap.add_argument("--reps", type=int, default=10)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--out-presence", required=True)
ap.add_argument("--out-summary", required=True)
a = ap.parse_args()
assert len(a.bams) == len(a.labels)

# ---- molecule pools ----
mol = {}                                  # read -> (sample index, position in that sample's pool)
depth = []
for k, bam in enumerate(a.bams):
    n = 0
    with pysam.AlignmentFile(bam) as b:
        for r in b.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            mol[r.query_name] = (k, n)
            n += 1
    depth.append(n)
tx_of = [np.full(n, -1, dtype=np.int32) for n in depth]
gene_of = [np.full(n, -1, dtype=np.int32) for n in depth]

# ---- transcript per molecule ----
# Preferred: IsoQuant's molecule -> transcript model file (known AND novel models). IsoQuant 3.13 writes it
# only with --large_output ... read2transcripts; without it, fall back to read_assignments (known transcripts
# only: a molecule counts for an isoform when all its rows give that one isoform as a unique assignment).
tx_ids, tx_idx, rows = [], {}, {}
MODEL_READS = Path(f"{a.isoquant}/cdna.transcript_model_reads.tsv.gz")
NOVEL_OK = MODEL_READS.exists()
if NOVEL_OK:
    with gzip.open(MODEL_READS, "rt") as f:
        for line in f:
            if line[0] == "#" or line.startswith("read_id\t"):
                continue
            read, tx = line.rstrip("\n").split("\t")[:2]
            rows[read] = None if read in rows else tx      # None = more than one row: not counted
else:
    print("note: cdna.transcript_model_reads.tsv.gz not found - known transcripts from read_assignments; "
          "novel transcripts at equal depth not available for this run")
    with gzip.open(f"{a.isoquant}/cdna.read_assignments.tsv.gz", "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.split("\t", 6)
            iso = p[3] if p[5] in ("unique", "unique_minor_difference") and p[3] not in (".", "*") else None
            if p[0] in rows and rows[p[0]] != iso:
                rows[p[0]] = None
            elif p[0] not in rows:
                rows[p[0]] = iso
for read, tx in rows.items():
    if tx and tx != "*" and read in mol:
        if tx not in tx_idx:
            tx_idx[tx] = len(tx_ids)
            tx_ids.append(tx)
        k, i = mol[read]
        tx_of[k][i] = tx_idx[tx]
del rows

# ---- gene per molecule ----
BAD = {"inconsistent", "inconsistent_ambiguous"}
genes_of_read = {}
with gzip.open(f"{a.isoquant}/cdna.read_assignments.tsv.gz", "rt") as f:
    for line in f:
        if line[0] == "#":
            continue
        p = line.split("\t", 6)
        g = genes_of_read.get(p[0])
        if g is False:
            continue
        if p[4] == "." or p[5] in BAD or (g is not None and g != p[4]):
            genes_of_read[p[0]] = False
        else:
            genes_of_read[p[0]] = p[4]
gene_ids, gene_idx = [], {}
for read, g in genes_of_read.items():
    if g and read in mol:
        if g not in gene_idx:
            gene_idx[g] = len(gene_ids)
            gene_ids.append(g)
        k, i = mol[read]
        gene_of[k][i] = gene_idx[g]
del genes_of_read, mol

# ---- target depth ----
labels = a.labels
target = a.target or min((d for d in depth if d >= a.min_library), default=0)
inc = [k for k, d in enumerate(depth) if target and d >= target]
if not inc:
    raise SystemExit(f"no sample reaches the target depth ({target}); depths: {dict(zip(labels, depth))}")

pres = pd.read_csv(a.presence, sep="\t", index_col=0)
is_known = np.array([pres["status"].get(t, "novel") == "known" for t in tx_ids])
is_art = np.array([isinstance(pres["flag"].get(t, ""), str) and pres["flag"].get(t, "") != "" for t in tx_ids])
nT, nG = len(tx_ids), len(gene_ids)


def detect(tx, gn):
    ct = np.bincount(tx[tx >= 0], minlength=nT) >= a.min_count
    cg = np.bincount(gn[gn >= 0], minlength=nG) >= a.min_count
    return ct, cg


rng = np.random.default_rng(a.seed)
frac = np.zeros((nT, len(labels)))
summ = []
for k, s in enumerate(labels):
    ct, cg = detect(tx_of[k], gene_of[k])
    row = {"sample": s, "molecules": depth[k], "target": target, "included": k in inc,
           "min_count": a.min_count, "draws": a.reps,
           "genes_full": int(cg.sum()), "known_tx_full": int((ct & is_known).sum()),
           "novel_tx_full": int((ct & ~is_known & ~is_art).sum()), "novel_chrM_artefact_full": int((ct & is_art).sum())}
    if k in inc:
        g_, kn, nv, ar = [], [], [], []
        for _ in range(a.reps):
            pick = rng.choice(depth[k], size=target, replace=False)
            ct, cg = detect(tx_of[k][pick], gene_of[k][pick])
            frac[:, k] += ct
            g_.append(cg.sum()); kn.append((ct & is_known).sum())
            nv.append((ct & ~is_known & ~is_art).sum()); ar.append((ct & is_art).sum())
        frac[:, k] /= a.reps
        for name, v in (("genes", g_), ("known_tx", kn), ("novel_tx", nv), ("novel_chrM_artefact", ar)):
            row |= {f"{name}_eq_mean": round(float(np.mean(v)), 1), f"{name}_eq_min": int(np.min(v)),
                    f"{name}_eq_max": int(np.max(v))}
    summ.append(row)
summ = pd.DataFrame(summ).convert_dtypes()
if not NOVEL_OK:                           # unknown, not zero
    for c in [c for c in summ.columns if c.startswith("novel_")]:
        summ[c] = pd.NA
summ.to_csv(a.out_summary, sep="\t", index=False)

cols = [labels[k] for k in inc]
t = pd.DataFrame(frac[:, inc], index=tx_ids, columns=cols)
t = t[t.max(axis=1) > 0]
present = t >= 0.5                       # present in at least half of the draws
meta = pres.reindex(t.index)[["gene_id", "gene_name", "transcript_name", "chrom", "status",
                               "structural_category", "flag"]]
out = meta.copy()
out["n_samples_present"] = present.sum(axis=1)
k = out["n_samples_present"]
out["pattern"] = np.select([k == 0, k == len(cols), k == 1], ["below_min_count", "all_samples", "single_sample"], "recurrent")
out["samples_present"] = [",".join(c for c, p in zip(cols, r) if p) for r in present.values]
out = pd.concat([out, t.round(2)], axis=1)
out = out.sort_values(["status", "flag", "n_samples_present"], ascending=[False, True, False], na_position="first")
out.rename_axis("transcript_id").to_csv(a.out_presence, sep="\t")
excl = [f"{labels[k]} ({depth[k]})" for k in range(len(labels)) if k not in inc]
print(f"target {target} molecules x {a.reps} draws; {len(cols)} samples included"
      + (f"; excluded (fewer molecules): {', '.join(excl)}" if excl else ""))
