#!/usr/bin/env python3
"""Split one basecalled run (dorado basecaller --kit-name ...) into one BAM per barcode.

Reads the barcode from dorado's BC tag (falls back to the read group, which also names it).
Writes <outdir>/<barcode>.bam for each barcode asked for, and a counts table of EVERY barcode
seen (including unclassified and barcodes not in the samplesheet) for the demultiplexing rate.
"""
import argparse
import re
from collections import Counter
from pathlib import Path

import pysam

BC = re.compile(r"barcode(\d+)")


def barcode_of(r):
    v = r.get_tag("BC") if r.has_tag("BC") else (r.get_tag("RG") if r.has_tag("RG") else "")
    m = BC.search(str(v))
    return f"barcode{int(m[1]):02d}" if m else "unclassified"


ap = argparse.ArgumentParser()
ap.add_argument("--bam", required=True)
ap.add_argument("--barcodes", nargs="+", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--counts", required=True)
a = ap.parse_args()
out = Path(a.outdir)
out.mkdir(parents=True, exist_ok=True)

c = Counter()
with pysam.AlignmentFile(a.bam, check_sq=False) as b:
    files = {bc: pysam.AlignmentFile(str(out / f"{bc}.bam.tmp"), "wb", template=b) for bc in a.barcodes}
    for r in b.fetch(until_eof=True):
        if r.is_secondary or r.is_supplementary:
            continue
        bc = barcode_of(r)
        c[bc] += 1
        if bc in files:
            files[bc].write(r)
    for f in files.values():
        f.close()
for bc in a.barcodes:                       # rename last, so a crash never leaves a complete-looking file
    (out / f"{bc}.bam.tmp").rename(out / f"{bc}.bam")

total = sum(c.values())
with open(a.counts, "w") as f:
    f.write("barcode\treads\tfraction\tin_samplesheet\n")
    for bc, n in sorted(c.items(), key=lambda x: -x[1]):
        f.write(f"{bc}\t{n}\t{n / total:.4f}\t{'yes' if bc in a.barcodes else 'no'}\n")
missing = [bc for bc in a.barcodes if not c[bc]]
print(f"{total:,} reads; classified {1 - c['unclassified'] / total:.1%}" if total else "no reads")
if missing:
    raise SystemExit(f"no reads for {', '.join(missing)}: check the barcode column and the kit")
