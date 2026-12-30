#!/usr/bin/env python3
"""PyDESeq2 for every pair of conditions. One column per BIOLOGICAL sample.
Conditions with fewer than --min-reps samples are not tested; reasons go to status.tsv."""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--counts", required=True, help="TSV: feature_id, then one column per sample")
ap.add_argument("--samples", required=True, help="JSON from samplesheet")
ap.add_argument("--outdir", required=True)
ap.add_argument("--covariates", default="", help="comma-separated samplesheet columns")
ap.add_argument("--min-reps", type=int, default=3)
ap.add_argument("--min-count", type=int, default=10)
ap.add_argument("--min-library", type=int, default=10000)
ap.add_argument("--alpha", type=float, default=0.05)
a = ap.parse_args()
out = Path(a.outdir)
out.mkdir(parents=True, exist_ok=True)
status = []


def finish():
    pd.DataFrame(status, columns=["comparison", "status", "detail"]).to_csv(
        out / "status.tsv", sep="\t", index=False)
    raise SystemExit(0)


meta = pd.DataFrame(json.load(open(a.samples))).T
X = pd.read_csv(a.counts, sep="\t", index_col=0).round().astype(int).T
meta = meta.loc[X.index]
depth = X.sum(axis=1)
low = depth[depth < a.min_library]
for s, d in low.items():
    status.append((s, "sample_excluded", f"{d} assigned molecules < {a.min_library}"))
(np.log2(X.div(depth.clip(lower=1), axis=0) * 1e6 + 1)).T.to_csv(out / "log2_cpm.tsv.gz", sep="\t")

keep = meta.index[(meta["condition"] != "") & (depth >= a.min_library)]
meta, X = meta.loc[keep], X.loc[keep]
n = meta["condition"].value_counts()
for k, v in n[n < a.min_reps].items():
    status.append((k, "condition_excluded", f"{v} biological samples < {a.min_reps}"))
good = sorted(n.index[n >= a.min_reps])
if len(good) < 2:
    status.append(("all", "skipped", "fewer than 2 conditions with enough biological samples"))
    finish()
meta = meta[meta["condition"].isin(good)].copy()
X = X.loc[meta.index]
X = X.loc[:, (X >= a.min_count).sum(axis=0) >= meta["condition"].value_counts().min()]
if X.shape[1] < 50:
    status.append(("all", "skipped", f"only {X.shape[1]} features pass the count filter"))
    finish()

cov = [c for c in a.covariates.split(",") if c]
for c in cov:
    if c not in meta:
        raise SystemExit(f"covariate '{c}' is not a samplesheet column")
    num = pd.to_numeric(meta[c], errors="coerce")
    if num.notna().all():
        meta[c] = (num - num.mean()) / (num.std() or 1)
D = pd.get_dummies(meta[cov + ["condition"]], drop_first=True, dtype=float)
D.insert(0, "Intercept", 1.0)
if np.linalg.matrix_rank(D.values) < D.shape[1]:
    status.append(("all", "skipped", f"design not full rank: condition is confounded with {cov}"))
    finish()
if len(meta) <= D.shape[1]:
    status.append(("all", "skipped", "no residual degrees of freedom"))
    finish()

from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402

dds = DeseqDataSet(counts=X, metadata=meta, design="~" + " + ".join(cov + ["condition"]),
                   size_factors_fit_type="poscounts", quiet=True)
dds.deseq2()
for ref, test in itertools.combinations(good, 2):
    ds = DeseqStats(dds, contrast=["condition", test, ref], alpha=a.alpha, quiet=True)
    ds.summary()
    r = ds.results_df.sort_values("padj")
    r.to_csv(out / f"{test}_vs_{ref}.tsv", sep="\t")
    status.append((f"{test}_vs_{ref}", "tested",
                   f"{(r.padj < a.alpha).sum()} significant of {r.padj.notna().sum()}; positive log2FC = higher in {test}"))
finish()
