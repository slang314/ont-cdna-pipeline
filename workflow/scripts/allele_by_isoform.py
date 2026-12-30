#!/usr/bin/env python3
"""Count each SNP allele per isoform: which isoforms carry the alternative allele.

For every SNP in the longcallR VCF, the deduplicated molecules covering it are split by the allele
they carry and by the isoform IsoQuant assigned them to. Only unique IsoQuant assignments name an
isoform; the rest are grouped per gene as 'ambiguous' (several isoforms fit), 'inconsistent'
(structure matches no annotated isoform) or 'unassigned'.
These are RNA variants: without matched DNA they are not classified as germline or somatic.
"""
import argparse
import gzip
from collections import Counter, defaultdict

import pysam

ap = argparse.ArgumentParser()
ap.add_argument("--vcf", required=True)
ap.add_argument("--bam", required=True, help="deduplicated sample BAM (the one longcallR read)")
ap.add_argument("--assignments", required=True, help="IsoQuant read_assignments.tsv.gz")
ap.add_argument("--sample", required=True, help="IsoQuant label of this sample")
ap.add_argument("--out", required=True)
ap.add_argument("--min-baseq", type=int, default=10)
a = ap.parse_args()


def af(x):
    x = x[0] if isinstance(x, tuple) else x
    return "." if x is None else f"{x:.3f}"


snps = []
with pysam.VariantFile(a.vcf) as v:
    for r in v:
        if len(r.ref) != 1 or not r.alts or any(len(x) != 1 for x in r.alts):
            continue
        f = r.samples[0]
        snps.append((r.chrom, r.pos, r.ref, r.alts[0], ";".join(r.filter.keys()) or ".",
                     ("|" if f.phased else "/").join("." if x is None else str(x) for x in f.get("GT", ()) or ()),
                     f.get("DP", "."), af(f.get("AF"))))

# read -> allele at each SNP
calls = defaultdict(dict)   # snp index -> {read: allele}
with pysam.AlignmentFile(a.bam) as b:
    for k, (chrom, pos, ref, alt, *_) in enumerate(snps):
        for col in b.pileup(chrom, pos - 1, pos, truncate=True, stepper="nofilter", max_depth=10**7,
                            min_base_quality=a.min_baseq, ignore_orphans=False):
            for pr in col.pileups:
                r = pr.alignment
                if pr.is_del or pr.is_refskip or r.is_secondary or r.is_supplementary:
                    continue
                base = r.query_sequence[pr.query_position]
                calls[k][r.query_name] = "ref" if base == ref else "alt" if base == alt else "other"

need = {r for d in calls.values() for r in d}
iso = {}
with gzip.open(a.assignments, "rt") as f:
    for line in f:
        if line[0] == "#":
            continue
        p = line.rstrip("\n").split("\t")
        if p[0] in need and p[-1] == a.sample:
            kind, gene = p[5], p[4] if p[4] not in ("", ".") else "."
            if kind in ("unique", "unique_minor_difference"):
                iso[p[0]] = (gene, p[3], "unique")
            else:   # ambiguous: several isoforms fit; inconsistent*: matches no annotated isoform
                cls = "ambiguous" if kind.startswith("ambiguous") else \
                    "inconsistent" if kind.startswith("inconsistent") else "unassigned"
                iso[p[0]] = (gene, ".", cls)

with open(a.out, "w") as o:
    o.write("\t".join(["chrom", "pos", "ref", "alt", "filter", "genotype", "depth", "allele_freq",
                       "gene_id", "isoform", "isoform_assignment", "ref_molecules", "alt_molecules", "other_molecules"]) + "\n")
    for k, (chrom, pos, ref, alt, flt, gt, dp, freq) in enumerate(snps):
        c = defaultdict(Counter)
        for read, allele in calls[k].items():
            c[iso.get(read, (".", ".", "unassigned"))][allele] += 1
        for (gene, isoform, cls), n in sorted(c.items(), key=lambda x: -sum(x[1].values())):
            o.write("\t".join(map(str, [chrom, pos, ref, alt, flt, gt, dp, freq, gene, isoform, cls,
                                        n["ref"], n["alt"], n["other"]])) + "\n")
print(f"{len(snps)} SNPs, {len(need)} molecules, {len(iso)} with IsoQuant assignments -> {a.out}")
