"""Samplesheet parsing and validation.

Required columns
  library  one RT/PCR reaction (one barcode). Rows sharing a library are repeat
           sequencing of the same tube; they are merged BEFORE UMI deduplication.
  path     directory of pod5 files, a .bam file, or a directory of .bam files
Optional columns
  barcode    barcode of this library on the run (e.g. barcode05, or 5). With a barcode, `path`
             is the run's pod5 folder: the whole run is basecalled ONCE (with barcode
             classification, primer trimming and UMI extraction) and split by barcode, so several
             rows may share one pod5 folder. Any .bam/.fastq files next to the pod5 are ignored.
  sample     biological unit (e.g. patient). Libraries sharing a sample are technical
             replicates and are pooled AFTER deduplication. Default: library
  condition  any number of levels; blank = not used in differential tests
  anything else (batch, sex, age, ...) is carried as sample metadata / covariates
"""
import csv
import hashlib
import re
from collections import OrderedDict
from pathlib import Path

NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
RESERVED = {"library", "path", "sample", "condition", "barcode"}


class SheetError(ValueError):
    pass


def barcode_name(v):
    """'barcode05', 'BC05', '05' or '5' -> 'barcode05'."""
    m = re.fullmatch(r"(?:barcode|bc|nb)?0*(\d{1,2})", v.strip().lower())
    if not m or not 1 <= int(m[1]) <= 96:
        raise SheetError(f"barcode '{v}' not understood; use e.g. barcode05")
    return f"barcode{int(m[1]):02d}"


def run_id(pod5_dir):
    """Stable name for a pod5 folder: its readable name plus a short hash of the full path."""
    p = Path(pod5_dir)
    label = p.parent.name if p.name.lower().startswith("pod5") else p.name
    label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)[-40:] or "run"
    return f"{label}_{hashlib.sha1(str(p).encode()).hexdigest()[:6]}"


def input_kind(path):
    p = Path(path)
    if p.is_file() and p.suffix == ".bam":
        return "bam", [str(p)]
    if p.is_dir():
        pod5 = sorted(p.rglob("*.pod5"))
        bams = sorted(p.rglob("*.bam"))
        if pod5 and bams:
            raise SheetError(f"{p} contains both pod5 and bam files; point at one kind")
        if pod5:
            return "pod5", [str(p)]
        if bams:
            return "bam", [str(b) for b in bams]
        raise SheetError(f"{p} contains no .pod5 or .bam files")
    raise SheetError(f"path not found, or not a directory/.bam: {p}")


def load(path, check_paths=True):
    path = Path(path)
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        fields = [(f or "").strip() for f in reader.fieldnames or []]
        reader.fieldnames = fields
        rows = []
        for n, r in enumerate(reader, 2):
            if None in r:
                raise SheetError(f"line {n}: more values than header columns")
            row = {k: (v or "").strip() for k, v in r.items() if k}
            if any(row.values()):
                rows.append((n, row))
    missing = {"library", "path"} - set(fields)
    if missing:
        raise SheetError(f"missing required column(s): {', '.join(sorted(missing))}")
    if not rows:
        raise SheetError("samplesheet has no rows")
    covariates = [f for f in fields if f and f not in RESERVED]

    libs, samples, runs, seen = OrderedDict(), OrderedDict(), OrderedDict(), set()
    for n, r in rows:
        lib, smp = r["library"], r.get("sample") or r["library"]
        for label, v in (("library", lib), ("sample", smp)):
            if not NAME.match(v):
                raise SheetError(f"line {n}: {label} '{v}' must use only letters, digits, _ . -")
        p = Path(r["path"]).expanduser()
        if not p.is_absolute():
            p = (path.parent / p).resolve()
        bc = r.get("barcode", "")
        if bc:
            try:
                bc = barcode_name(bc)
            except SheetError as e:
                raise SheetError(f"line {n}: {e}") from None
        key = (str(p), bc)
        if key in seen:
            raise SheetError(f"line {n}: path listed twice: {p}" + (f" with {bc}" if bc else ""))
        seen.add(key)
        if bc:
            if check_paths and not (p.is_dir() and next(p.rglob("*.pod5"), None)):
                raise SheetError(f"line {n}: a barcode is given, so path must be a folder of pod5 files: {p}")
            rid = run_id(p)
            if runs.get(rid, str(p)) != str(p):
                raise SheetError(f"line {n}: two pod5 folders get the same run name {rid}; rename one")
            runs[rid] = str(p)
            run = {"kind": "pod5_run", "run": rid, "barcode": bc, "files": [str(p)]}
        else:
            kind, files = input_kind(p) if check_paths else ("bam", [str(p)])
            run = {"kind": kind, "files": files}
        if lib in libs and libs[lib]["sample"] != smp:
            raise SheetError(f"line {n}: library {lib} assigned to two samples")
        libs.setdefault(lib, {"sample": smp, "runs": []})["runs"].append(run)
        meta = {"condition": r.get("condition", ""), **{c: r.get(c, "") for c in covariates}}
        if smp in samples and samples[smp] != meta:
            # run-level columns may legitimately differ between rows; conditions may not
            if samples[smp]["condition"] != meta["condition"]:
                raise SheetError(f"line {n}: sample {smp} has conflicting conditions")
            for c in covariates:
                if samples[smp][c] != meta[c]:
                    samples[smp][c] = "mixed"
        else:
            samples.setdefault(smp, meta)
    return {"libraries": libs, "samples": samples, "covariates": covariates, "runs": runs}
