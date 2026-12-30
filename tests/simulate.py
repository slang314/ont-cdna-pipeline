"""Simulated untrimmed PCB114 reads (SSP+UMI+GGG+cDNA+polyA+rcVNP) with known molecules."""
import random, sys, json, collections
import pysam
fa, gtf, out, n_genes = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rng = random.Random(11); G = pysam.FastaFile(fa); rc = lambda s: s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]
SSP, VNP = "TTTCTGTTGGTGCTGATATTGC", "ACTTGCCTGTCGCTCTATCTTCAGAGGAGAGTCCGCCGCCCGCAAG"
import re
tx = collections.defaultdict(list); info = {}
for l in open(gtf):
    f = l.split("\t")
    if len(f) < 9 or f[2] != "exon" or 'gene_type "protein_coding"' not in f[8] or 'transcript_type "protein_coding"' not in f[8]: continue
    t, g = re.search('transcript_id "([^"]+)', f[8])[1], re.search('gene_id "([^"]+)', f[8])[1]
    tx[t].append((int(f[3])-1, int(f[4]))); info[t] = (g, f[0], f[6])
by = collections.defaultdict(list)
for t in tx:
    if len(tx[t]) > 2: by[info[t][0]].append(t)
genes = rng.sample(sorted(g for g in by if len(by[g]) >= 2), n_genes)
def seq(t):
    s = "".join(G.fetch(info[t][1], a, b) for a, b in sorted(tx[t])).upper()
    return s if info[t][2] == "+" else rc(s)
S = {g: [(t, seq(t)) for t in sorted(by[g])[:2]] for g in genes}
base = {g: int(rng.lognormvariate(3.2, .7)) + 8 for g in genes}
de, dtu = set(genes[:10]), set(genes[10:20])
def err(s, p=.015):
    o = []
    for b in s:
        x = rng.random()
        if x < p/2: o.append(rng.choice("ACGT"))
        elif x < p*.75: pass
        elif x < p: o += [b, rng.choice("ACGT")]
        else: o.append(b)
    return "".join(o)
hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "unknown"}})
truth = {}
for s, cond in [(f"P{i}", "ABC"[(i-1)//3]) for i in range(1, 10)]:
    truth[s] = {}; reads = []
    for g in genes:
        n = max(1, int(base[g] * rng.uniform(.8, 1.25) * (6 if g in de and cond == "B" else 1)))
        truth[s][g] = n; p1 = .15 if g in dtu and cond == "B" else .8
        for _ in range(n):
            t, q = S[g][0 if rng.random() < p1 else 1]
            umi = "TTT" + "TT".join("".join(rng.choice("ACG") for _ in range(4)) for _ in range(4)) + "TTT"
            mol = SSP + umi + "GGG" + q + "A"*rng.randint(20, 60) + rc(VNP)
            for _ in range(rng.randint(1, 6)):
                r = err("CCTGTACTTCGTTCAGTTACGTATTGCT" + mol + "AGCAATACGTAACTGAACGAAGT"); reads.append(r if rng.random() < .5 else rc(r))
    rng.shuffle(reads)
    with pysam.AlignmentFile(f"{out}/{s}.bam", "wb", header=hdr) as b:
        for i, r in enumerate(reads):
            a = pysam.AlignedSegment(hdr); a.query_name = f"{s}-{i:08d}"; a.flag = 4; a.query_sequence = r
            a.query_qualities = pysam.qualitystring_to_array("3"*len(r)); b.write(a)
json.dump({"molecules": truth, "de": sorted(de), "dtu": sorted(dtu)}, open(f"{out}/truth.json", "w"))
with open(f"{out}/samplesheet.csv", "w") as f:
    f.write("library,path,sample,condition,batch\n")
    for i in range(1, 10): f.write(f"L{i},P{i}.bam,P{i},{'ABC'[(i-1)//3]},b{i%2}\n")
