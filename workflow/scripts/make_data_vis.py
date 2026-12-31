#!/usr/bin/env python3
"""Assemble data_vis/: copies of the outputs worth looking at, plus a README.

Run from the results directory. The figures themselves are made afterwards by qc_report.py and
vis_plotly.py, which read only from data_vis/.
"""
import argparse
import shutil
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="data_vis")
ap.add_argument("--title", default="")
a = ap.parse_args()
R, V = Path("."), Path(a.out)

def iq_file(d, name):
    """IsoQuant <3.?: cdna.gene_grouped_counts.tsv; 3.13+: cdna.gene_grouped_file_name_counts.tsv (group = file_name)."""
    d = Path(d)
    for n in (name, name.replace("_grouped_", "_grouped_file_name_")):
        if (d / n).exists():
            return d / n
    return d / name


COPY = {
    "qc": ["qc/read_funnel.tsv", "report/qc_data.json"],
    "isoquant": [f"isoquant/cdna/cdna.{n}.tsv" for n in (
        "gene_grouped_counts", "gene_grouped_tpm", "transcript_grouped_counts", "transcript_grouped_tpm",
        "discovered_transcript_grouped_counts", "discovered_transcript_grouped_tpm",
        "discovered_gene_grouped_counts", "novel_vs_known.SQANTI-like")],
    "tables": sorted(str(p) for p in R.glob("tables/*.tsv")),
    "bambu": [f"bambu/{n}" for n in ("counts_transcript.txt", "counts_gene.txt", "CPM_transcript.txt",
                                     "novel_transcripts.gtf", "novel_transcripts.tsv")],
    "variants": sorted(str(p) for p in R.glob("variants/*.vcf")) + sorted(str(p) for p in R.glob("variants/*.allele_by_isoform.tsv")),
}
for d in ("de_gene", "de_transcript", "dtu"):   # status + any comparison tables
    COPY[d] = sorted(str(p) for p in R.glob(f"{d}/*.tsv"))
    COPY[f"{d}/figures"] = sorted(str(p) for e in ("png", "pdf") for p in R.glob(f"{d}/figures/*.{e}"))

copied = {}
for dest, files in COPY.items():
    for f in files:
        if (R / f).exists():
            (V / dest).mkdir(parents=True, exist_ok=True)
            shutil.copy2(R / f, V / dest / Path(f).name)
            copied.setdefault(dest, []).append(Path(f).name)
        elif dest == "isoquant" and iq_file(R / Path(f).parent, Path(f).name).exists():
            (V / dest).mkdir(parents=True, exist_ok=True)   # 3.13+ name -> copied under the classic name
            shutil.copy2(iq_file(R / Path(f).parent, Path(f).name), V / dest / Path(f).name)
            copied.setdefault(dest, []).append(Path(f).name)


def status(d):
    p = R / d / "status.tsv"
    if not p.exists():
        return "not run"
    rows = [line.rstrip("\n").split("\t") for line in open(p)][1:]
    return "; ".join(f"{c}: {s} ({x})" for c, s, x in rows) or "no comparisons"


readme = f"""{a.title or 'Pipeline outputs'} - selected outputs (copies; originals stay in {R.resolve()})

qc_report.html           QC report: read fates, duplication vs depth, molecule length, RNA types,
                         top nuclear genes. Open in a browser.
figures_all_in_one.html  every plotly figure in ONE self-contained file - use this to email/share
figures/                 plotly figures, one HTML each; index.html shows them all on one page.
                         Keep plotly.min.js next to them (no internet needed). Camera icon = SVG export.

qc/        read_funnel.tsv (per-library read counts at each filtering step), qc_data.json (numbers behind the report)
isoquant/  IsoQuant counts (deduplicated molecules, one column per sample): known genes/transcripts,
           discovered (known + novel) transcripts, and novel_vs_known.SQANTI-like.tsv (structural category)
tables/    gene_counts.tsv, transcript_counts.tsv (known + novel), transcript_counts_dtu.tsv,
           gene_counts_annotated.tsv (gene name, type, chromosome),
           isoform_presence.tsv (known/novel, category, chrM artefact flag, samples where present)
           isoform_presence_equal_depth.tsv  the same at EQUAL depth: every sample randomly subsampled to the
             same number of unique molecules (repeated draws); per-sample values = fraction of draws in which the
             isoform is present. Use this, not isoform_presence.tsv, to compare samples (e.g. sample-specific isoforms).
           equal_depth_summary.tsv  genes / known / novel transcripts detected per sample, all molecules vs equal depth
           gene_body_coverage.tsv  RSeQC gene body coverage per sample: summed reads at each percentile of
             transcript length (pct_*, 5'->3'), the same scaled 0-1 (norm_*), and 5'/3' third shares
"""
if "bambu" in copied:
    readme += """bambu/     bambu counts (counts_transcript.txt, counts_gene.txt, CPM_transcript.txt);
           novel_transcripts.tsv/.gtf: novel transcripts with gene name, locus, per-sample counts
"""
if "variants" in copied:
    readme += """variants/  longcallR RNA variants (<sample>.vcf) and <sample>.allele_by_isoform.tsv (molecules carrying
           ref/alt per isoform). No matched DNA, so variants are not classed germline vs somatic.
"""
readme += f"""
de_gene/        {status('de_gene')}
de_transcript/  {status('de_transcript')}
dtu/            {status('dtu')}
DE tables: <test>_vs_<ref>.annotated.tsv has gene/transcript names and types next to the statistics
(positive log2FoldChange = higher in <test>); figures/ holds the plots as PNG and PDF.
(DE and DTU need a 'condition' column in the samplesheet with >= min_reps samples per group.)
"""
(V / "README.txt").write_text(readme)
print("data_vis:", {k: len(v) for k, v in copied.items()})
