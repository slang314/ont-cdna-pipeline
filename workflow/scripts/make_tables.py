#!/usr/bin/env python3
"""Count tables and the isoform presence table from IsoQuant output (deduplicated molecules).

Writes (one column per biological sample):
  gene_counts.tsv            gene_id + counts                      (input for DE)
  transcript_counts.tsv      transcript_id + counts, known + novel (input for DE)
  transcript_counts_dtu.tsv  feature_id, gene_id + counts          (input for DTU)
  gene_counts_annotated.tsv  gene_id, gene_name, gene_type, chrom + counts
  isoform_presence.tsv       one row per transcript: known/novel, structural category,
                             in how many samples it is detected (>= --min-count molecules), and which
"""
import argparse
import re
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--isoquant", required=True, help="IsoQuant output dir holding cdna.* files")
ap.add_argument("--gtf", required=True, help="reference annotation (gene_name / gene_type)")
ap.add_argument("--outdir", required=True)
ap.add_argument("--min-count", type=float, default=2, help="molecules for an isoform to count as present")
a = ap.parse_args()
Q, out = Path(a.isoquant), Path(a.outdir)
out.mkdir(parents=True, exist_ok=True)


def iq_file(d, name):
    """IsoQuant <3.?: cdna.gene_grouped_counts.tsv; 3.13+: cdna.gene_grouped_file_name_counts.tsv (group = file_name)."""
    d = Path(d)
    for n in (name, name.replace("_grouped_", "_grouped_file_name_")):
        if (d / n).exists():
            return d / n
    return d / name


def counts(name):
    t = pd.read_csv(Q / name, sep="\t", index_col=0)   # IsoQuant labels the id column 'gene_id' even for transcripts
    t.index.name = None
    return t


def attrs(s, keys):
    return {k: (re.search(k + r' "([^"]+)"', s) or [None, ""])[1] for k in keys}


# ---- annotation: genes and transcript -> gene (stream; only gene/transcript lines) ----
genes, tx2gene, txname, txchrom, ref_tx = {}, {}, {}, {}, set()
for path in (a.gtf, Q / "cdna.transcript_models.gtf"):      # reference, then IsoQuant's novel models
    with open(path) as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            if len(p) < 9:
                continue
            if p[2] == "gene" and path == a.gtf:
                m = attrs(p[8], ("gene_id", "gene_name", "gene_type"))
                genes[m["gene_id"]] = (m["gene_name"], m["gene_type"], p[0])
            elif p[2] == "transcript":
                m = attrs(p[8], ("gene_id", "transcript_id", "transcript_name"))
                tx2gene.setdefault(m["transcript_id"], m["gene_id"])
                txname.setdefault(m["transcript_id"], m["transcript_name"])
                txchrom.setdefault(m["transcript_id"], p[0])
                if path == a.gtf:
                    ref_tx.add(m["transcript_id"])

g = counts(iq_file(a.isoquant, "cdna.gene_grouped_counts.tsv").name)
samples = list(g.columns)
g.rename_axis("gene_id").to_csv(out / "gene_counts.tsv", sep="\t")
ga = g.copy()
ga.insert(0, "chrom", [genes.get(i, ("", "", ""))[2] for i in g.index])
ga.insert(0, "gene_type", [genes.get(i, ("", "unknown", ""))[1] for i in g.index])
ga.insert(0, "gene_name", [genes.get(i, (i, "", ""))[0] for i in g.index])
ga[ga[samples].sum(axis=1) > 0].rename_axis("gene_id").to_csv(out / "gene_counts_annotated.tsv", sep="\t")

t = counts(iq_file(a.isoquant, "cdna.discovered_transcript_grouped_counts.tsv").name)   # known + novel models
assert list(t.columns) == samples, "gene and transcript tables list different samples"
t.rename_axis("transcript_id").to_csv(out / "transcript_counts.tsv", sep="\t")
missing = [i for i in t.index if i not in tx2gene]
if missing:
    raise SystemExit(f"{len(missing)} transcripts have no gene in the GTFs, e.g. {missing[:3]}")
d = t.copy()
d.insert(0, "gene_id", [tx2gene[i] for i in t.index])
d.rename_axis("feature_id").to_csv(out / "transcript_counts_dtu.tsv", sep="\t")

# ---- isoform presence ----
sq = pd.read_csv(Q / "cdna.novel_vs_known.SQANTI-like.tsv", sep="\t", index_col=0)
cat = sq["structural_category"].to_dict() if "structural_category" in sq else {}
pres = t[samples] >= a.min_count
n = pres.sum(axis=1)
rows = pd.DataFrame(index=t.index)
rows["gene_id"] = [tx2gene[i] for i in t.index]
rows["gene_name"] = [genes.get(x, (x, "", ""))[0] for x in rows["gene_id"]]
rows["transcript_name"] = [txname.get(i, "") for i in t.index]
rows["chrom"] = [txchrom.get(i, "") for i in t.index]
rows["status"] = ["known" if i in ref_tx else "novel" for i in t.index]
rows["structural_category"] = [cat.get(i, "annotated" if s == "known" else "") for i, s in zip(t.index, rows["status"])]
# mitochondrial transcripts are not spliced: a novel spliced chrM model is almost always an mtDNA deletion
# or an alignment gap, not a real isoform
rows["flag"] = ["chrM_novel_likely_artefact" if s == "novel" and c == "chrM" else ""
                for s, c in zip(rows["status"], rows["chrom"])]
rows["n_samples_present"] = n
rows["pattern"] = ["below_min_count" if k == 0 else "all_samples" if k == len(samples) else "single_sample" if k == 1
                   else "recurrent" for k in n]
rows["samples_present"] = [",".join(s for s, p in zip(samples, r) if p) for r in pres.values]
rows["total_molecules"] = t[samples].sum(axis=1)
rows = pd.concat([rows, t[samples]], axis=1)
rows = rows[rows["total_molecules"] > 0].sort_values(["status", "flag", "n_samples_present", "total_molecules"],
                                                     ascending=[False, True, False, False])
rows.rename_axis("transcript_id").to_csv(out / "isoform_presence.tsv", sep="\t", float_format="%.2f")
print(f"{len(g)} genes, {len(t)} transcripts ({(rows['status'] == 'novel').sum()} novel with molecules); "
      f"presence = >= {a.min_count:g} molecules")
