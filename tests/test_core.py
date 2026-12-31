import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "workflow/scripts"))
import samplesheet  # noqa: E402
from umi_cluster import cluster  # noqa: E402


def umi(rng):
    return "TTT" + "TT".join("".join(rng.choice("ACG") for _ in range(4)) for _ in range(4)) + "TTT"


def mutate(u, rng, p=0.01, indels=True):
    out = []
    for b in u:
        x = rng.random()
        if x < p / 2:
            out.append(rng.choice("ACGT"))
        elif indels and x < p * 0.75:
            continue
        elif indels and x < p:
            out += [b, rng.choice("ACGT")]
        else:
            out.append(b)
    return "".join(out)


def test_matches_umi_tools_on_fixed_length():
    from umi_tools import UMIClusterer
    rng = random.Random(1)
    for _ in range(50):
        counts = {}
        for _ in range(20):
            u = umi(rng)
            for _ in range(rng.randint(1, 15)):
                m = mutate(u, rng, 0.03, indels=False)
                counts[m] = counts.get(m, 0) + 1
        ref = UMIClusterer("directional")({k.encode(): v for k, v in counts.items()}, threshold=1)
        ref = {frozenset(x.decode() for x in g) for g in ref}
        assert {frozenset(g) for g in cluster(counts, 1)} == ref


def test_recovers_molecule_number_with_indels():
    rng = random.Random(2)
    counts, n = {}, 1000
    for _ in range(n):
        u = umi(rng)
        for _ in range(rng.randint(1, 12)):
            m = mutate(u, rng, 0.015)
            counts[m] = counts.get(m, 0) + 1
    assert abs(len(cluster(counts, 2)) - n) / n < 0.03


def sheet(tmp_path, text):
    for d in "abc":
        (tmp_path / f"{d}.bam").touch()
    p = tmp_path / "s.csv"
    p.write_text(text)
    return samplesheet.load(p)


def test_levels(tmp_path):
    s = sheet(tmp_path, "library,path,sample,condition\nL1,a.bam,P1,x\nL1,b.bam,P1,x\nL2,c.bam,P1,x\n")
    assert len(s["libraries"]["L1"]["runs"]) == 2 and list(s["samples"]) == ["P1"]


def test_minimal(tmp_path):
    assert sheet(tmp_path, "library,path\nL1,a.bam\n")["samples"]["L1"]["condition"] == ""


@pytest.mark.parametrize("text", [
    "library\nL1\n", "library,path\nL 1,a.bam\n", "library,path\nL1,zz.bam\n",
    "library,path\nL1,a.bam\nL2,a.bam\n",
    "library,path,sample,condition\nL1,a.bam,P,x\nL2,b.bam,P,y\n"])
def test_rejects(tmp_path, text):
    with pytest.raises(samplesheet.SheetError):
        sheet(tmp_path, text)


# ---- barcoded runs: one pod5 folder, several libraries ----
def run_sheet(tmp_path, text):
    for r in ("run1", "run2"):
        d = tmp_path / r / "pod5"
        d.mkdir(parents=True, exist_ok=True)
        (d / "x.pod5").touch()
        (tmp_path / r / "bam_pass").mkdir(exist_ok=True)
        (tmp_path / r / "bam_pass" / "y.bam").touch()   # MinKNOW output next to the pod5 is ignored
    p = tmp_path / "s.csv"
    p.write_text(text)
    return samplesheet.load(p)


def test_barcoded_runs(tmp_path):
    s = run_sheet(tmp_path, "library,path,barcode\nA,run1/pod5,barcode01\nB,run1/pod5,2\nC,run2/pod5,BC01\n")
    assert len(s["runs"]) == 2
    a, b = s["libraries"]["A"]["runs"][0], s["libraries"]["B"]["runs"][0]
    assert a["run"] == b["run"] and a["barcode"] == "barcode01" and b["barcode"] == "barcode02"
    assert a["run"].startswith("run1_") and s["libraries"]["C"]["runs"][0]["barcode"] == "barcode01"
    assert "barcode" not in s["covariates"]


@pytest.mark.parametrize("text", [
    "library,path,barcode\nA,run1/pod5,barcode01\nB,run1/pod5,barcode01\n",   # same barcode twice
    "library,path,barcode\nA,run1/pod5,barcode99x\n",                          # bad barcode
    "library,path,barcode\nA,run1/bam_pass,barcode01\n"])                      # barcode but no pod5
def test_barcoded_rejects(tmp_path, text):
    with pytest.raises(samplesheet.SheetError):
        run_sheet(tmp_path, text)


def test_split_barcodes(tmp_path):
    import subprocess
    import pysam
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}})
    src = tmp_path / "run.bam"
    tags = ["SQK-PCB114-24_barcode01"] * 3 + ["SQK-PCB114-24_barcode02"] * 2 + ["unclassified"] + [None]
    with pysam.AlignmentFile(str(src), "wb", header=hdr) as b:
        for i, t in enumerate(tags):
            a = pysam.AlignedSegment(hdr)
            a.query_name, a.flag, a.query_sequence = f"r{i}", 4, "ACGT"
            a.query_qualities = pysam.qualitystring_to_array("IIII")
            if t:
                a.set_tag("BC", t)
            b.write(a)
    script = Path(__file__).parents[1] / "workflow/scripts/split_barcodes.py"
    subprocess.run([sys.executable, str(script), "--bam", str(src), "--barcodes", "barcode01",
                    "--outdir", str(tmp_path / "d"), "--counts", str(tmp_path / "c.tsv")], check=True)
    with pysam.AlignmentFile(str(tmp_path / "d/barcode01.bam"), check_sq=False) as b:
        assert sum(1 for _ in b) == 3
    rows = {l.split("\t")[0]: l.split("\t")[1] for l in list(open(tmp_path / "c.tsv"))[1:]}
    assert rows == {"barcode01": "3", "barcode02": "2", "unclassified": "2"}


@pytest.mark.parametrize("level", ["gene", "transcript"])
@pytest.mark.parametrize("effect", [0, 3])
def test_de_report(tmp_path, level, effect):
    """Annotated table keeps every row and value; all figures are drawn, with and without significant features."""
    import json
    import subprocess
    import numpy as np
    import pandas as pd
    rng = np.random.default_rng(0)
    S = [f"P{i}" for i in range(4)] + [f"H{i}" for i in range(4)]
    n, ids = 80, {"gene": [f"ENSG{i:011d}.1" for i in range(80)], "transcript": [f"ENST{i:011d}.1" for i in range(80)]}
    ids["transcript"][0], ids["transcript"][1] = "transcript1.chr1.nic", "transcript2.chrM.nnic"
    (tmp_path / "metadata").mkdir()
    (tmp_path / "tables").mkdir()
    json.dump({s: {"condition": "patient" if s[0] == "P" else "healthy"} for s in S}, open(tmp_path / "metadata/samples.json", "w"))
    for lv in ("gene", "transcript"):
        d = tmp_path / f"de_{lv}"
        d.mkdir()
        idx = pd.Index(ids[lv], name=f"{lv}_id")
        pd.DataFrame(rng.normal(6, 1, (n, 8)), idx, S).to_csv(d / "log2_cpm.tsv.gz", sep="\t")
        p = np.linspace(1e-6 if effect else 0.2, 0.9, n)
        pd.DataFrame({"baseMean": 50.0, "log2FoldChange": rng.normal(0, 0.3, n) + effect * (np.arange(n) < 10), "lfcSE": 1.0,
                      "stat": 1.0, "pvalue": p, "padj": np.where(np.arange(n) < 10, p / 100 if effect else p, 0.9)}, idx
                     ).to_csv(d / "patient_vs_healthy.tsv", sep="\t")
        (d / "status.tsv").write_text("comparison\tstatus\tdetail\npatient_vs_healthy\ttested\tx\n")
    pd.DataFrame({"gene_id": ids["gene"], "gene_name": [f"G{i}" for i in range(n)], "gene_type": "protein_coding",
                  "chrom": "chr1"}).to_csv(tmp_path / "tables/gene_counts_annotated.tsv", sep="\t", index=False)
    pd.DataFrame({"transcript_id": ids["transcript"], "transcript_name": ["", ""] + [f"G{i}-201" for i in range(2, n)],
                  "gene_id": ids["gene"], "gene_name": [f"G{i}" for i in range(n)], "chrom": "chr1", "status": "known",
                  "structural_category": "annotated", "flag": ["", "chrM_novel_likely_artefact"] + [""] * (n - 2),
                  "n_samples_present": 8}).to_csv(tmp_path / "tables/isoform_presence.tsv", sep="\t", index=False)
    (tmp_path / "hgnc.txt").write_text("symbol\tname\tensembl_gene_id\nG0\tgene zero\tENSG00000000000\n")
    r = subprocess.run([sys.executable, Path(__file__).parents[1] / "workflow/scripts/de_report.py", "--level", level,
                        "--samples", "metadata/samples.json", "--hgnc", "hgnc.txt"], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "skipped" not in r.stdout, r.stdout
    d = tmp_path / f"de_{level}"
    raw = pd.read_csv(d / "patient_vs_healthy.tsv", sep="\t")
    ann = pd.read_csv(d / "patient_vs_healthy.annotated.tsv", sep="\t")
    pd.testing.assert_frame_equal(ann[raw.columns], raw)
    assert ann["gene_name"].notna().all() and ann.loc[0, "description"] == "gene zero"
    assert len(list((d / "figures").glob("*.png"))) == (5 if level == "gene" else 6)
