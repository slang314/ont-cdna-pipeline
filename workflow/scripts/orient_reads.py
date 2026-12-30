#!/usr/bin/env python3
"""Trimmed dorado BAM(s) -> transcript-strand FASTQ, carrying the UMI as RX:Z.

dorado records cDNA orientation in TS:A but does not reverse-complement reads, and
reports RX in transcript orientation regardless of strand. Reads without TS had no
recognisable cDNA primers and cannot be oriented, so they are excluded (and counted).
"""
import argparse
import gzip
import json
from collections import Counter

import pysam

ap = argparse.ArgumentParser()
ap.add_argument("--bams", nargs="+", required=True)
ap.add_argument("--fastq", required=True)
ap.add_argument("--stats", required=True)
ap.add_argument("--min-q", type=float, default=10)
ap.add_argument("--min-len", type=int, default=100)
a = ap.parse_args()

c, lengths, seen = Counter(), Counter(), set()
with gzip.open(a.fastq, "wt", compresslevel=3) as out:
    for path in a.bams:
        with pysam.AlignmentFile(path, check_sq=False) as bam:
            for r in bam.fetch(until_eof=True):
                if r.is_secondary or r.is_supplementary:
                    continue
                c["input"] += 1
                h = hash(r.query_name)
                if h in seen:
                    c["duplicate_read_id"] += 1
                    continue
                seen.add(h)
                seq = r.get_forward_sequence()
                qual = r.get_forward_qualities()
                if not seq or len(seq) < a.min_len:
                    c["too_short"] += 1
                    continue
                if qual is None:
                    raise SystemExit(f"{path}: reads have no base qualities")
                q = r.get_tag("qs") if r.has_tag("qs") else sum(qual) / len(qual)
                if q < a.min_q:
                    c["low_quality"] += 1
                    continue
                if not r.has_tag("TS"):
                    c["no_primers_unoriented"] += 1
                    continue
                qs = pysam.qualities_to_qualitystring(qual)
                if r.get_tag("TS") == "-":
                    seq, qs = seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1], qs[::-1]
                    c["reverse"] += 1
                else:
                    c["forward"] += 1
                tags = []
                if r.has_tag("RX"):
                    c["with_umi"] += 1
                    lengths[len(r.get_tag("RX"))] += 1
                    tags.append(f"RX:Z:{r.get_tag('RX')}")
                if r.has_tag("pt"):
                    tags.append(f"pt:i:{r.get_tag('pt')}")
                c["kept"] += 1
                out.write(f"@{r.query_name}\t" + "\t".join(tags) + f"\n{seq}\n+\n{qs}\n")
json.dump({**c, "umi_lengths": dict(sorted(lengths.items()))}, open(a.stats, "w"), indent=1)
if not c["kept"]:
    raise SystemExit(f"No usable reads. Counts: {dict(c)}. If most are no_primers_unoriented, the "
                     "BAM was primer-trimmed without TS/RX tags, or the kit setting is wrong.")
