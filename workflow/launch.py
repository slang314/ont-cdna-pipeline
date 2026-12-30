import argparse
import sys
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
import samplesheet  # noqa: E402

ap = argparse.ArgumentParser(prog="cdna-pipeline", description="ONT PCR-cDNA barcoding pipeline with UMIs")
ap.add_argument("samplesheet")
ap.add_argument("-o", "--outdir", required=True)
ap.add_argument("--config", help="YAML overriding config/config.yaml")
ap.add_argument("--set", nargs="+", action="extend", default=[], metavar="KEY=VALUE",
                help="config overrides; may be repeated, e.g. --set model=sup@v5.2.0 device=cuda:0")
ap.add_argument("--cores", type=int, default=16, help="CPU cores to use in total")
ap.add_argument("--mem-mb", type=int, default=100000)
ap.add_argument("-n", "--dry-run", action="store_true")
ap.add_argument("--unlock", action="store_true", help="clear a stale lock after an interrupted run")
ap.add_argument("--keep-finished", action="store_true",
                help="after updating the pipeline, rerun a finished step only if its input files changed, not because its command changed")
ap.add_argument("--stop-on-error", action="store_true",
                help="stop everything at the first failed step (default: keep running steps that do not depend on it)")
ap.add_argument("--targets", nargs="+", action="extend", default=[], help="stop at specific output files")
a = ap.parse_args()
# KEY=VALUE is never an output file: if one ended up among the targets (argument order), it is a setting
a.set += [t for t in a.targets if "=" in t]
a.targets = [t for t in a.targets if "=" not in t]
try:
    s = samplesheet.load(a.samplesheet)
except (samplesheet.SheetError, OSError) as e:
    sys.exit(f"samplesheet error: {e}")
groups = {}
for n, m in s["samples"].items():
    groups.setdefault(m["condition"] or "(none)", []).append(n)
if a.set:
    print("settings:", " ".join(a.set))
print(f"{len(s['libraries'])} libraries, {len(s['samples'])} biological samples")
for g, v in groups.items():
    print(f"  condition {g}: n={len(v)}  {', '.join(v)}")
out = Path(a.outdir).resolve()
(out / "logs").mkdir(parents=True, exist_ok=True)
cfg = [str(ROOT / "config/config.yaml")] + ([str(Path(a.config).resolve())] if a.config else [])
cmd = ["snakemake", "-s", str(ROOT / "workflow/Snakefile"), "-d", str(out), *a.targets,
       "--cores", str(a.cores), "--resources", f"mem_mb={a.mem_mb}", "--rerun-incomplete",
       "--configfile", *cfg, "--config", f"samplesheet={Path(a.samplesheet).resolve()}", *a.set,
       "--software-deployment-method", "conda"] + ([] if a.stop_on_error else ["--keep-going"]) + (["--rerun-triggers", "mtime"] if a.keep_finished else []) + (["-n"] if a.dry_run else []) + (["--unlock"] if a.unlock else [])
sys.exit(subprocess.call(cmd))
