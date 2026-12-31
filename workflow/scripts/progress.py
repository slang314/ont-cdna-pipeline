#!/usr/bin/env python3
"""Pipeline progress: basecalling reads (pod5 inputs only), then per-library stage status."""
import argparse, json, os, re, subprocess, sys, time
from datetime import datetime
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import samplesheet
import warnings
import pod5, pysam
warnings.filterwarnings("ignore", message="no BGZF EOF marker")
pysam.set_verbosity(0)   # in-progress BAMs have no EOF marker yet

ap = argparse.ArgumentParser(prog="cdna-progress")
ap.add_argument("samplesheet"); ap.add_argument("-o", "--outdir", required=True)
ap.add_argument("-w", "--watch", type=int, default=0, metavar="SECONDS", help="refresh every N seconds")
a = ap.parse_args()
out = Path(a.outdir); cache = out / "logs/.pod5_read_counts.json"
sheet = samplesheet.load(a.samplesheet)
cfg = Path(__file__).resolve().parents[2] / "config/config.yaml"
_ref = re.search(r"^refdir:\s*(\S+)", cfg.read_text(), re.M)[1]
REF = Path(_ref) if Path(_ref).is_absolute() else cfg.parents[1] / _ref

def sources():
    """basecalling jobs: key -> (pod5 folder, output BAM). Mirrors PARTS in the Snakefile."""
    src = {}
    for lib, d in sheet["libraries"].items():
        i = 0
        for r in d["runs"]:
            if r["kind"] == "pod5_run":
                src[r["run"]] = (r["files"][0], f"basecalled_runs/{r['run']}.bam"); i += 1
                continue
            for f in r["files"]:
                if r["kind"] == "pod5":
                    src[f"{lib}.{i}"] = (f, f"basecalled/{lib}.{i}.bam")
                i += 1
    return src

SRC = sources()

def totals():
    c = json.load(open(cache)) if cache.exists() else {}
    for key, (run, _) in SRC.items():
        if key in c:
            continue
        n = 0
        for p in Path(run).rglob("*.pod5"):
            with pod5.Reader(p) as r:
                n += r.num_reads
        c[key] = n
    cache.parent.mkdir(parents=True, exist_ok=True); json.dump(c, open(cache, "w"))
    return {k: c[k] for k in SRC}

def count(p):
    n = 0
    try:
        with pysam.AlignmentFile(str(p), check_sq=False, ignore_truncation=True) as b:
            for _ in b.fetch(until_eof=True): n += 1
    except (OSError, ValueError):
        pass  # file still being written: count what is readable
    return n

def started(key):
    log = out / f"logs/basecall.{key}.log"
    if not log.exists(): return None
    m = re.match(r"\[(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)", log.read_text(errors="ignore"))
    return datetime.strptime(m[1], "%Y-%m-%d %H:%M:%S").timestamp() if m else None

def bar(f, w=30): return "█" * int(f * w) + "░" * (w - int(f * w))
def hm(s): return f"{int(s // 3600)}h{int(s % 3600 // 60):02d}m"

done_cache = {}
def show():
    T = totals(); tot_all = done_all = 0; rate = None; lines = []
    for key, tot in T.items():
        final = out / SRC[key][1]; part = Path(f"{final}.partial")
        if final.exists():
            st = final.stat().st_mtime
            if done_cache.get(key, (None,))[0] != st: done_cache[key] = (st, count(final))
            n, state = done_cache[key][1], "done"
        elif part.exists() or Path(f"{part}.prev").exists():
            n = count(part) + (count(f"{part}.prev") if Path(f"{part}.prev").exists() else 0); state = "running"
            t0 = started(key)
            if t0 and n: rate = n / max(1, time.time() - t0)
        else:
            n, state = 0, "waiting"
        f = min(1.0, n / tot) if tot else 0
        tot_all += tot; done_all += min(n, tot)
        lines.append(f"{key:14s} {bar(f)} {100*f:5.1f}%  {n:>9,}/{tot:<9,} {state}")
    f = done_all / tot_all if tot_all else 0
    eta = f"   ~{hm((tot_all - done_all) / rate)} left" if rate else ""
    if not T:
        return ""
    return "\n".join(["basecalling", *lines, "",
                      f"{'TOTAL':14s} {bar(f)} {100*f:5.1f}%  {done_all:,}/{tot_all:,} reads{eta}", ""])

def writing():
    """Outputs snakemake has marked as still being written."""
    import base64
    d = out / ".snakemake/incomplete"
    names = set()
    for f in (d.iterdir() if d.exists() else []):
        try: names.add(base64.urlsafe_b64decode(f.name).decode())
        except Exception: pass
    return names

def run_state():
    """From the CURRENT run's own snakemake log: steps done/total, rules running now, overall state.
    Leftover markers from an interrupted run cannot fool this: a step counts as running only if this
    run's log started it and has not finished it, and snakemake is still alive."""
    logs = sorted((out / ".snakemake/log").glob("*.snakemake.log"), key=lambda x: x.stat().st_mtime)
    if not logs:
        return None
    txt = logs[-1].read_text(errors="ignore")
    started = {}
    for rule, block in re.findall(r"^(?:local)?rule (\S+):\n((?:[ \t]+.*\n?)+)", txt, re.M):
        j = re.search(r"jobid: (\d+)", block)
        if j and rule != "all":
            started[j[1]] = rule
    finished = set(re.findall(r"Finished jobid: (\d+)", txt)) | set(re.findall(r"Finished job (\d+)\.", txt))
    m = re.findall(r"(\d+) of (\d+) steps \((\d+)%\) done", txt)
    tot = re.search(r"^total\s+(\d+)", txt, re.M)
    done, total = (int(m[-1][0]), int(m[-1][1])) if m else (0, int(tot[1]) if tot else 0)
    alive = subprocess.run(["pgrep", "-f", f"snakemake .*-d {out.resolve()}( |$)"], capture_output=True).returncode == 0
    failed = "Exiting because a job execution failed" in txt or "Error in rule" in txt
    if total and done == total:
        state = "finished"
    elif alive:
        state = "running" + ("  (a step FAILED - the rest will stop)" if failed else "")
    else:
        state = ("FAILED - see " + str(logs[-1])) if failed else "stopped (not running)"
    running = sorted({r for j, r in started.items() if j not in finished}) if alive else []
    return {"done": done, "total": total, "state": state, "running": running, "alive": alive}

def ok(p):
    return (out / p).exists() and not (RS and RS["alive"] and str(p) in BUSY)

def mark(p, rule=None):
    if RS and rule and rule in RS["running"]:
        return "running"
    return "done" if Path(out, p).exists() and not (RS and RS["alive"] and str(p) in BUSY) else "-"

def stages():
    libs = sheet["libraries"]
    rows = [f"{'library':14s} {'trim':>7s}  orient  align  assign  dedup"]
    for lib, d in libs.items():
        n = sum(len(r["files"]) for r in d["runs"])
        t = sum(ok(f"trimmed/{lib}.{i}.bam") for i in range(n))
        cells = [ok(f"fastq/{lib}.fastq.gz"), ok(f"aligned/{lib}.bam.bai"),
                 ok(f"assigned/{lib}.bam.featureCounts"), ok(f"dedup/{lib}.bam")]
        rows.append(f"{lib:14s} {f'{t}/{n}':>7s}  " + "  ".join(f"{'done' if c else '-':^5s}" for c in cells))
    smp = sheet["samples"]
    pooled = sum(ok(f"samples/{s}.bam.bai") for s in smp)
    rows += ["", f"pooled samples   {pooled}/{len(smp)}",
             f"genome index     {mark(Path(REF, 'genome.splice.mmi'), 'index')}",
             f"isoquant         {mark('isoquant/done', 'isoquant')}",
             f"bambu            {mark('bambu/counts_transcript.txt', 'bambu')}",
             f"count tables     {mark('tables/isoform_presence.tsv', 'tables')}",
             f"DE gene / tx     {mark('de_gene/status.tsv', 'de')} / {mark('de_transcript/status.tsv', 'de')}",
             f"DE figures       {mark('de_gene/figures/.done', 'de_report')} / {mark('de_transcript/figures/.done', 'de_report')}",
             f"DTU              {mark('dtu/status.tsv', 'dtu')}",
             f"variants         {sum(ok(f'variants/{s}.vcf') for s in smp)}/{len(smp)} called, "
             f"{sum(ok(f'variants/{s}.allele_by_isoform.tsv') for s in smp)}/{len(smp)} by isoform",
             f"equal depth      {mark('tables/equal_depth_summary.tsv', 'equal_depth')}",
             f"gene body cov.   {sum(ok(f'genebody/{s}.geneBodyCoverage.txt') for s in smp)}/{len(smp)}",
             f"figures          {mark('data_vis/figures_all_in_one.html', 'data_vis')}"]
    if RS:
        f = RS["done"] / RS["total"] if RS["total"] else 0
        rows += ["", f"{'PIPELINE':14s} {bar(f)} {100*f:5.1f}%  {RS['done']}/{RS['total']} steps  {RS['state']}"]
        if RS["running"]:
            rows.append(f"{'running now':14s} {', '.join(RS['running'])}")
    return "\n".join(rows)

while True:
    BUSY = writing(); RS = run_state()
    s = time.strftime("%H:%M:%S") + "\n" + show() + stages()
    if a.watch: print("\033[2J\033[H", end="")
    print(s, flush=True)
    if not a.watch: break
    time.sleep(a.watch)
