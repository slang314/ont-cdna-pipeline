#!/usr/bin/env python3
"""Novel transcripts discovered by bambu, with gene name, locus and per-sample counts.

Writes novel_transcripts.gtf (transcript lines only) and novel_transcripts.tsv (sorted by total reads).
"""
import argparse
import re

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--extended-gtf", required=True, help="bambu extended_annotations.gtf")
ap.add_argument("--counts", required=True, help="bambu counts_transcript.txt")
ap.add_argument("--gtf", required=True, help="reference annotation, for gene names")
ap.add_argument("--out-gtf", required=True)
ap.add_argument("--out-tsv", required=True)
a = ap.parse_args()

names = {}
with open(a.gtf) as f:
    for line in f:
        p = line.split("\t", 8)
        if len(p) > 8 and p[2] == "gene":
            gid = re.search(r'gene_id "([^"]+)"', p[8])[1]
            names[gid] = (re.search(r'gene_name "([^"]+)"', p[8]) or [None, gid])[1]

rows = []
with open(a.extended_gtf) as f, open(a.out_gtf, "w") as o:
    for line in f:
        p = line.split("\t", 8)
        if len(p) > 8 and p[2] == "transcript" and 'transcript_id "Bambu' in p[8]:
            o.write(line)
            gid = re.search(r'gene_id "([^"]+)"', p[8])[1]
            rows.append({"TXNAME": re.search(r'transcript_id "([^"]+)"', p[8])[1], "GENEID": gid,
                         "gene_name": names.get(gid, gid), "locus": f"{p[0]}:{p[3]}-{p[4]}({p[6]})"})

c = pd.read_csv(a.counts, sep="\t")
samples = list(c.columns[2:])
t = pd.DataFrame(rows, columns=["TXNAME", "GENEID", "gene_name", "locus"])
t = t.merge(c.drop(columns="GENEID"), on="TXNAME", how="left").fillna({s: 0 for s in samples})
t["total"] = t[samples].sum(axis=1)
t["n_samples"] = (t[samples] >= 1).sum(axis=1)
t.sort_values("total", ascending=False).to_csv(a.out_tsv, sep="\t", index=False, float_format="%.2f")
print(f"{len(t)} novel transcripts ({t.GENEID.str.startswith('Bambu').sum()} in novel genes) -> {a.out_tsv}")
