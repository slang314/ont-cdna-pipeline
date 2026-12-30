"""Directional UMI clustering (Smith et al. 2017, UMI-tools) with Levenshtein distance.

UMI-tools requires equal-length UMIs (Hamming). Nanopore indels make RX lengths vary,
so edit distance replaces Hamming. The network rule is unchanged: a links to b when
dist(a,b) <= threshold and count(a) >= 2*count(b) - 1.
"""
import numpy as np
from rapidfuzz.distance import Levenshtein
from rapidfuzz.process import cdist


def cluster(counts, threshold=2, workers=1, chunk=512):
    """counts: {umi: n}. Returns list of clusters (lists of UMIs, most abundant first)."""
    umis = sorted(counts, key=lambda u: (-counts[u], u))
    n = len(umis)
    if n == 1:
        return [umis]
    cnt = np.array([counts[u] for u in umis])
    adj = [None] * n
    for s in range(0, n, chunk):
        d = cdist(umis[s:s + chunk], umis, scorer=Levenshtein.distance,
                  score_cutoff=threshold, dtype=np.uint8, workers=workers)
        for k in range(d.shape[0]):
            i = s + k
            near = np.flatnonzero(d[k] <= threshold)
            adj[i] = [j for j in near if j != i and cnt[i] >= 2 * cnt[j] - 1]
    seen, out = np.zeros(n, bool), []
    for i in range(n):
        if seen[i]:
            continue
        seen[i] = True
        comp, queue = [i], [i]
        while queue:
            for j in adj[queue.pop()]:
                if not seen[j]:
                    seen[j] = True
                    comp.append(j)
                    queue.append(j)
        out.append([umis[j] for j in sorted(comp)])
    return out
