#!/usr/bin/env python3
"""Collapse PCR duplicates: one representative read per (gene or locus, UMI cluster).

Grouping is by gene, not exact position, because nanopore cDNA read ends are ragged.
Reads with no gene are grouped by strand-specific bundles of overlapping alignments.
The representative is the read with the most aligned bases (ties: higher MAPQ).
"""
import argparse
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).parent))
from umi_cluster import cluster  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--bam", required=True)
ap.add_argument("--assignments", required=True, help="featureCounts -R CORE output")
ap.add_argument("--out", required=True)
ap.add_argument("--stats", required=True)
ap.add_argument("--threshold", type=int, default=2)
ap.add_argument("--missing-umi", choices=["drop", "keep"], default="drop")
ap.add_argument("--threads", type=int, default=1)
a = ap.parse_args()

gene = {}
with open(a.assignments) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[1] == "Assigned":
            gene[f[0]] = f[3]

c = Counter()
groups = defaultdict(lambda: defaultdict(list))   # group -> umi -> [(score, name)]
no_umi, bundle, bundle_id = [], {}, 0
with pysam.AlignmentFile(a.bam) as bam:
    for r in bam:
        if r.is_unmapped:
            c["unmapped"] += 1
            continue
        if r.is_secondary or r.is_supplementary:
            continue
        c["primary_mapped"] += 1
        strand = "-" if r.is_reverse else "+"
        g = gene.get(r.query_name)
        if g is None:
            c["no_gene"] += 1
            key = (r.reference_id, strand)
            end, bid = bundle.get(key, (-1, None))
            if r.reference_start >= end:
                bundle_id += 1
                bid = f"locus{bundle_id}"
            bundle[key] = (max(end, r.reference_end), bid)
            g = bid
        if not r.has_tag("RX"):
            c["no_umi"] += 1
            if a.missing_umi == "keep":
                no_umi.append(r.query_name)
            continue
        groups[g][r.get_tag("RX")].append(((r.query_alignment_length, r.mapping_quality), r.query_name))

keep, fam = {}, Counter()
for g, umis in groups.items():
    for comp in cluster({u: len(v) for u, v in umis.items()}, a.threshold, a.threads):
        reads = [x for u in comp for x in umis[u]]
        keep[max(reads)[1]] = (comp[0], len(reads))
        fam[len(reads)] += 1
for n in no_umi:
    keep[n] = (None, 1)

with pysam.AlignmentFile(a.bam) as bam, pysam.AlignmentFile(a.out, "wb", template=bam) as out:
    for r in bam:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_name not in keep:
            continue
        umi, size = keep[r.query_name]
        if umi:
            r.set_tag("BX", umi)          # consensus (most abundant) UMI of the cluster
        r.set_tag("fs", size, "i")        # reads in the UMI family
        g = gene.get(r.query_name)
        if g:
            r.set_tag("GX", g)
        out.write(r)
pysam.index(a.out)
with_umi = c["primary_mapped"] - c["no_umi"]
mol = sum(fam.values())
json.dump({**c, "reads_with_umi": with_umi, "unique_molecules": mol, "written": len(keep),
           "duplication_rate": round(1 - mol / with_umi, 4) if with_umi else None,
           "family_size_hist": dict(sorted(fam.items()))}, open(a.stats, "w"), indent=1)
