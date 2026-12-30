#!/usr/bin/env python3
"""Run `dorado trim` unless the BAM already carries dorado's cDNA tags (TS/RX)."""
import os
import subprocess
import sys
from itertools import islice

import pysam

src, dst, dorado, kit, threads = sys.argv[1:6]
with pysam.AlignmentFile(src, check_sq=False) as b:
    n = tagged = 0
    for r in islice(b.fetch(until_eof=True), 5000):
        n += 1
        tagged += r.has_tag("TS") or r.has_tag("RX")
if n == 0:
    sys.exit(f"{src} is empty")
if tagged:
    print(f"already trimmed ({tagged}/{n} tagged): {src}", file=sys.stderr)
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(os.path.abspath(src), dst)
else:
    with open(dst, "wb") as out:
        subprocess.run([dorado, "trim", "-t", threads, "-k", kit, src], stdout=out, check=True)
