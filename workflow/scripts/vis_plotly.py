#!/usr/bin/env python3
"""Plotly figures from a data_vis folder (pandas in, interactive HTML out).

Reads   qc/read_funnel.tsv, qc/qc_data.json, isoquant/*.tsv, and bambu/*.txt if present;
        de_*/figures/*.png (from de_report.py) are added to the two pages with all figures.
Writes  figures_all_in_one.html (self-contained, for sharing),
        figures/<name>.html (one per figure, sharing figures/plotly.min.js) and
        figures/index.html (all figures on one page). PNGs too with --png (needs kaleido).
"""
import argparse
import base64
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.io as pio
from plotly.subplots import make_subplots

ap = argparse.ArgumentParser()
ap.add_argument("data_vis")
ap.add_argument("--title", default="QC figures")
ap.add_argument("--png", action="store_true")
a = ap.parse_args()
V = Path(a.data_vis)
OUT = V / "figures"
OUT.mkdir(exist_ok=True)

# Validated categorical order (fixed, never cycled) and chart chrome
S = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
BLUES = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
FONT = "system-ui, -apple-system, Segoe UI, sans-serif"
pio.templates["qc"] = go.layout.Template(layout=dict(
    font=dict(family=FONT, size=13, color=INK), paper_bgcolor="#ffffff", plot_bgcolor="#ffffff",
    title=dict(font=dict(size=17), x=0, xanchor="left", y=0.97),
    xaxis=dict(gridcolor=GRID, linecolor=AXIS, zeroline=False, ticks="", tickfont=dict(color=INK2)),
    yaxis=dict(gridcolor=GRID, linecolor=AXIS, zeroline=False, ticks="", tickfont=dict(color=INK2)),
    legend=dict(orientation="h", yanchor="bottom", y=1.0, x=0, font=dict(color=INK2), title_text=""),
    hoverlabel=dict(bgcolor="#ffffff", bordercolor=AXIS, font=dict(family=FONT, color=INK)),
    margin=dict(l=90, r=30, t=90, b=60), colorway=S))
pio.templates.default = "qc"
FIGS = []


def save(fig, name, caption):
    fig.write_html(OUT / f"{name}.html", include_plotlyjs="directory", full_html=True,
                   config={"displaylogo": False, "toImageButtonOptions": {"format": "svg", "filename": name}})
    if a.png:
        fig.write_image(OUT / f"{name}.png", scale=2)
    FIGS.append((name, caption, fig))


def subtitle(text):
    return f"<br><span style='font-size:13px;color:{INK2}'>{text}</span>"


# ---------------- data (every input optional: figures are drawn for whatever exists so far) ----------------
def opt_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", **kw) if Path(path).exists() else None


funnel = opt_tsv(V / "qc/read_funnel.tsv")
funnel = funnel.set_index("library") if funnel is not None else None
qcf = V / "qc/qc_data.json"
qc = json.load(open(qcf)) if qcf.exists() else None
samples = list(qc["lengths"]) if qc else []
iq = V / "isoquant"
gene_counts = opt_tsv(iq / "cdna.gene_grouped_counts.tsv", index_col=0)
tx_counts = opt_tsv(iq / "cdna.transcript_grouped_counts.tsv", index_col=0)
sqanti = opt_tsv(iq / "cdna.novel_vs_known.SQANTI-like.tsv")
disc = opt_tsv(iq / "cdna.discovered_transcript_grouped_counts.tsv", index_col=0)
SKIPPED = []

# ---------------- 1. read fates ----------------
if funnel is not None:
    try:
        f = funnel
        fates = pd.DataFrame({
            "Unique molecule": f.unique_molecules,
            "PCR duplicate": f.primary_mapped - f.no_umi - f.unique_molecules,
            "No UMI": f.no_umi,
            "Unaligned": f.kept - f.primary_mapped,
            "No primers": f.no_primers_unoriented,
            "Too short": f.too_short,
            "Low quality": f.low_quality,
        })
        assert (fates.sum(axis=1) == f.input).all(), "read fates must add up to reads sequenced"
        share = fates.div(f.input, axis=0)
        fig = go.Figure()
        for i, c in enumerate(fates.columns):
            fig.add_bar(y=share.index, x=share[c], name=c, orientation="h", marker_color=S[i],
                        marker_line=dict(color="#ffffff", width=2),
                        text=[f"{v:.0%}" if v >= 0.05 else "" for v in share[c]], textposition="inside",
                        insidetextanchor="middle", textfont=dict(color="#0b0b0b" if i == 3 else "#ffffff"),
                        customdata=np.c_[fates[c], f.input],
                        hovertemplate="<b>%{y}</b><br>" + c + ": %{customdata[0]:,} (%{x:.1%})<br>of %{customdata[1]:,} reads<extra></extra>")
        fig.update_layout(barmode="stack", bargap=0.35, height=420, legend_traceorder="normal",
                          title="What happened to every read" + subtitle("Share of sequenced reads per library"),
                          xaxis=dict(tickformat=".0%", range=[0, 1]), yaxis=dict(autorange="reversed"))
        save(fig, "1_read_fates", "Read fates per library, from basecalled read to unique molecule.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("1. read fates"); print("figure skipped: 1. read fates:", e)

# ---------------- 2. duplication vs depth ----------------
if funnel is not None:
    try:
        pos = ["middle left" if ((f.kept > x) & (f.kept - x < 0.12 * f.kept.max()) & ((f.duplication_rate - y).abs() < 0.03)).any()
               else "middle right" for x, y in zip(f.kept, f.duplication_rate)]
        fig = go.Figure(go.Scatter(
            x=f.kept, y=f.duplication_rate, mode="markers+text", text=f.index, textposition=pos,
            textfont=dict(color=INK), marker=dict(size=11, color=S[0], line=dict(color="#ffffff", width=2)),
            customdata=np.c_[f.unique_molecules],
            hovertemplate="<b>%{text}</b><br>%{x:,} reads kept<br>%{y:.1%} duplicates<br>%{customdata[0]:,} unique molecules<extra></extra>"))
        fig.update_layout(height=440, showlegend=False,
                          title="Duplication rises with sequencing depth" + subtitle("PCR duplication rate vs reads kept after filtering"),
                          xaxis=dict(title="Reads kept after filtering", rangemode="tozero", range=[0, f.kept.max() * 1.15]),
                          yaxis=dict(title="Duplication rate", tickformat=".0%", rangemode="tozero"))
        save(fig, "2_duplication_vs_depth", "PCR duplication rate against library depth.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("2. duplication vs depth"); print("figure skipped: 2. duplication vs depth:", e)

# ---------------- 3. molecule length ----------------
if qc is not None:
    try:
        binw, maxlen = qc["length_bin"], qc["length_max"]
        L = pd.DataFrame(qc["lengths"], index=np.arange(0, maxlen + binw, binw))
        Ls = L / L.sum()
        med = {s: int(L.index[(L[s].cumsum() >= L[s].sum() / 2).argmax()] + binw / 2) for s in samples}
        fig = make_subplots(rows=2, cols=4, shared_xaxes=True, shared_yaxes=True, horizontal_spacing=0.03, vertical_spacing=0.14,
                            subplot_titles=[f"<b>{s}</b>  <span style='color:{INK2}'>median {med[s]} nt</span>" for s in samples])
        for k, s in enumerate(samples):
            r, c = k // 4 + 1, k % 4 + 1
            fig.add_scatter(x=Ls.index, y=Ls[s], mode="lines", line=dict(color=S[0], width=2), fill="tozeroy",
                            fillcolor="rgba(37,125,224,0.10)", name=s, showlegend=False, customdata=L[s],
                            hovertemplate=f"<b>{s}</b><br>%{{x}}–%{{x}}+{binw - 1} nt<br>%{{y:.1%}} (%{{customdata:,}} molecules)<extra></extra>",
                            row=r, col=c)
        for ann in fig.layout.annotations:
            ann.update(font=dict(size=12), x=ann.x, xanchor="center")
        fig.update_yaxes(tickformat=".0%", range=[0, float(Ls.values.max()) * 1.1], autorange=False)
        fig.update_xaxes(range=[0, maxlen], tickvals=[0, 1000, 2000, 3000], ticktext=["0", "1k", "2k", "≥3k"])
        fig.update_layout(height=520, title="Molecule length" + subtitle(f"Deduplicated molecules per {binw}-nt bin, share of each sample"),
                          hovermode="closest", margin=dict(t=110))
        save(fig, "3_molecule_length", "Length distribution of deduplicated molecules per sample.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("3. molecule length"); print("figure skipped: 3. molecule length:", e)

# ---------------- 3b. gene body coverage (RSeQC) ----------------
if True:
    try:
        gbf = V / "tables/gene_body_coverage.tsv"
        if gbf.exists():
            gb = pd.read_csv(gbf, sep="\t").set_index("sample")
            pct = np.arange(1, 101)
            norm = gb[[f"norm_{i}" for i in pct]].to_numpy()
            raw = gb[[f"pct_{i}" for i in pct]].to_numpy()
            names = list(gb.index)
            sub = subtitle(f"Read coverage along {int(gb['transcripts'].iloc[0]):,} canonical transcripts of expressed nuclear genes, "
                           "5′ → 3′; scaled 0–1 per sample (RSeQC)")
            hover = "<b>%{fullData.name}</b><br>%{x}% of transcript length<br>scaled %{y:.2f} (%{customdata:,} reads summed)<extra></extra>"
            if len(names) <= len(S):            # one chart, one colour per sample
                fig = go.Figure()
                for k, s_ in enumerate(names):
                    fig.add_scatter(x=pct, y=norm[k], customdata=raw[k], mode="lines", name=s_,
                                    line=dict(color=S[k], width=2), hovertemplate=hover)
                fig.update_layout(height=480, margin=dict(t=130), legend=dict(y=1.04),
                                  xaxis=dict(title="Position along transcript (percentile, 5′ → 3′)", range=[1, 100]),
                                  yaxis=dict(title="Coverage (scaled)", range=[0, 1.05]))
            else:                               # too many samples to colour apart: small multiples
                nc = 4
                nr = -(-len(names) // nc)
                fig = make_subplots(rows=nr, cols=nc, shared_xaxes=True, shared_yaxes=True,
                                    horizontal_spacing=0.03, vertical_spacing=0.08, subplot_titles=[f"<b>{s_}</b>" for s_ in names])
                for k, s_ in enumerate(names):
                    fig.add_scatter(x=pct, y=norm[k], customdata=raw[k], mode="lines", name=s_, showlegend=False,
                                    line=dict(color=S[0], width=2), hovertemplate=hover, row=k // nc + 1, col=k % nc + 1)
                fig.update_yaxes(range=[0, 1.05])
                fig.update_annotations(font=dict(size=12))
                fig.update_layout(height=200 + 180 * nr, margin=dict(t=130))
            fig.update_layout(title="Gene body coverage" + sub, hovermode="closest")
            save(fig, "3b_gene_body_coverage",
                 "Where reads land along transcripts. Flat = full-length; rising to the right = 3′ bias (degradation or "
                 "truncated cDNA). Per-sample values and 5′/3′ shares: tables/gene_body_coverage.tsv.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("3b. gene body coverage (RSeQC)"); print("figure skipped: 3b. gene body coverage (RSeQC):", e)

# ---------------- 4. RNA types ----------------
if qc is not None:
    try:
        T = pd.DataFrame(qc["rna_types"]).T[qc["groups"]]
        Tsh = T.div(T.sum(axis=1), axis=0)
        fig = go.Figure()
        for i, c in enumerate(T.columns):
            fig.add_bar(y=Tsh.index, x=Tsh[c], name=c, orientation="h", marker_color=S[i],
                        marker_line=dict(color="#ffffff", width=2),
                        text=[f"{v:.0%}" if v >= 0.05 else "" for v in Tsh[c]], textposition="inside",
                        insidetextanchor="middle", textfont=dict(color="#0b0b0b" if i == 3 else "#ffffff"),
                        customdata=T[c], hovertemplate="<b>%{y}</b><br>" + c + ": %{customdata:,.0f} (%{x:.1%})<extra></extra>")
        fig.update_layout(barmode="stack", bargap=0.35, height=420, legend_traceorder="normal",
                          title="RNA types" + subtitle("Gene-assigned molecules by GENCODE gene type (chrM grouped as mitochondrial)"),
                          xaxis=dict(tickformat=".0%", range=[0, 1]), yaxis=dict(autorange="reversed"))
        save(fig, "4_rna_types", "Composition of gene-assigned molecules by RNA type.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("4. RNA types"); print("figure skipped: 4. RNA types:", e)

# ---------------- 5. top nuclear genes ----------------
if qc is not None:
    try:
        top = pd.DataFrame([{**g["share"], "gene": g["name"]} for g in qc["top_genes"]]).set_index("gene")[samples]
        fig = go.Figure(go.Heatmap(
            z=top.values, x=top.columns, y=top.index, colorscale=[[i / 6, c] for i, c in enumerate(BLUES)],
            zmin=0, text=[[f"{v:.1%}" for v in row] for row in top.values], texttemplate="%{text}",
            textfont=dict(size=11), xgap=2, ygap=2, colorbar=dict(tickformat=".0%", title="", thickness=12),
            hovertemplate="<b>%{y}</b> in %{x}<br>%{z:.2%} of nuclear molecules<extra></extra>"))
        fig.update_layout(height=620, title="Most abundant nuclear genes" + subtitle("Share of each sample's non-chrM gene-assigned molecules"),
                          yaxis=dict(autorange="reversed", showgrid=False), xaxis=dict(side="top", showgrid=False),
                          margin=dict(t=130))
        save(fig, "5_top_nuclear_genes", "Top 15 nuclear genes by mean share across samples.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("5. top nuclear genes"); print("figure skipped: 5. top nuclear genes:", e)

# ---------------- 6. genes and transcripts detected ----------------
if gene_counts is not None and tx_counts is not None:
    try:
        det = pd.DataFrame({"Genes": (gene_counts >= 1).sum(), "Transcripts": (tx_counts >= 1).sum()})
        fig = go.Figure()
        for i, c in enumerate(det.columns):
            fig.add_bar(x=det.index, y=det[c], name=c, marker_color=S[i], text=det[c], textposition="outside",
                        texttemplate="%{y:,}", hovertemplate="<b>%{x}</b><br>" + c + " with ≥1 molecule: %{y:,}<extra></extra>")
        fig.update_layout(barmode="group", bargap=0.35, bargroupgap=0.08, height=440,
                          title="Genes and transcripts detected" + subtitle("Known GENCODE features with at least one molecule (IsoQuant)"),
                          yaxis=dict(title="Detected"))
        save(fig, "6_detection", "Known genes and transcripts detected per sample.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("6. genes and transcripts detected"); print("figure skipped: 6. genes and transcripts detected:", e)

# ---------------- 6b. detection at equal depth ----------------
if True:
    try:
        eqf = V / "tables/equal_depth_summary.tsv"
        if eqf.exists():
            eq = pd.read_csv(eqf, sep="\t").set_index("sample")
            eq["included"] = eq["included"].astype(str).str.lower() == "true"
            target = int(eq["target"].iloc[0])
            panels = [("genes", "Genes"), ("known_tx", "Known transcripts"), ("novel_tx", "Novel transcripts (nuclear)")]
            fig = make_subplots(rows=1, cols=3, horizontal_spacing=0.07, subplot_titles=[p[1] for p in panels])
            GRAYBAR = "#c2c2c2"
            for j, (key, label) in enumerate(panels):
                fig.add_bar(x=eq.index, y=eq[f"{key}_full"], name="All molecules", marker_color=GRAYBAR,
                            legendgroup="full", showlegend=j == 0, row=1, col=j + 1,
                            customdata=eq[["molecules"]].values,
                            hovertemplate="<b>%{x}</b><br>" + label + ", all %{customdata[0]:,} molecules: %{y:,}<extra></extra>")
                inc = eq[eq["included"]]
                fig.add_bar(x=inc.index, y=inc[f"{key}_eq_mean"], name=f"Equal depth ({target:,} molecules)",
                            marker_color=S[0], legendgroup="eq", showlegend=j == 0, row=1, col=j + 1,
                            error_y=dict(type="data", symmetric=False, color=INK2, thickness=1.5, width=3,
                                         array=inc[f"{key}_eq_max"] - inc[f"{key}_eq_mean"],
                                         arrayminus=inc[f"{key}_eq_mean"] - inc[f"{key}_eq_min"]),
                            customdata=inc[[f"{key}_eq_min", f"{key}_eq_max"]].values,
                            hovertemplate="<b>%{x}</b><br>" + label + f" at {target:,} molecules: " +
                                          "%{y:,.1f} (range %{customdata[0]}–%{customdata[1]})<extra></extra>")
                for s_ in eq.index[~eq["included"]]:
                    fig.add_annotation(x=s_, y=eq.loc[s_, f"{key}_full"], text="below<br>target", showarrow=False,
                                       yshift=18, font=dict(size=10, color=INK2), row=1, col=j + 1)
            fig.update_xaxes(tickangle=-45)
            fig.update_annotations(selector=dict(xref="paper"), font=dict(size=13, color=INK2))
            mc, reps = float(eq["min_count"].iloc[0]), int(eq["draws"].iloc[0])
            fig.update_layout(barmode="group", bargap=0.3, bargroupgap=0.05, height=500, margin=dict(t=140, b=100),
                              legend=dict(y=1.13),
                              title="Detection at equal depth" + subtitle(
                                  f"Features with ≥{mc:g} molecules; each sample subsampled to {target:,} unique molecules "
                                  f"({reps} random draws; bar = mean, whisker = range)"))
            save(fig, "6b_detection_equal_depth",
                 "Detection depends on depth: grey = all molecules, blue = every sample subsampled to the same depth. "
                 "Compare samples on the blue bars. Full table: tables/isoform_presence_equal_depth.tsv.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("6b. detection at equal depth"); print("figure skipped: 6b. detection at equal depth:", e)

# ---------------- 7. sample correlation ----------------
if gene_counts is not None:
    try:
        cpm = gene_counts.div(gene_counts.sum(), axis=1) * 1e6
        keep = (gene_counts >= 5).sum(axis=1) >= 2           # genes seen in at least two samples
        corr = np.log1p(cpm[keep]).corr(method="spearman")
        fig = go.Figure(go.Heatmap(
            z=corr.values, x=corr.columns, y=corr.index, colorscale=[[i / 6, c] for i, c in enumerate(BLUES)],
            zmin=max(0, float(np.floor(corr.values.min() * 10) / 10)), zmax=1, texttemplate="%{z:.2f}", textfont=dict(size=11),
            xgap=2, ygap=2, colorbar=dict(thickness=12),
            hovertemplate="%{y} vs %{x}<br>Spearman ρ = %{z:.3f}<extra></extra>"))
        fig.update_layout(height=560, width=700, title="Sample similarity" + subtitle(f"Spearman correlation of log CPM, {keep.sum():,} genes with ≥5 molecules in ≥2 samples"),
                          yaxis=dict(autorange="reversed", showgrid=False), xaxis=dict(showgrid=False), margin=dict(t=110))
        save(fig, "7_sample_correlation", "Gene-level similarity between samples.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("7. sample correlation"); print("figure skipped: 7. sample correlation:", e)

# ---------------- 8. novel transcripts ----------------
if sqanti is not None and disc is not None:
    try:
        # chrM transcripts are not spliced, so spliced chrM models are alignment artefacts (deletions read as introns)
        sq = sqanti.set_index("#isoform")
        sq["where"] = np.where(sq["chrom"] == "chrM", "chrM (likely artefact)", "Nuclear")
        sq["category"] = sq["structural_category"].str.replace("_", " ")
        mol = disc.reindex(sq.index).fillna(0).sum(axis=1)
        models = sq.groupby(["category", "where"]).size().unstack(fill_value=0)
        support = mol.groupby([sq["category"], sq["where"]]).sum().unstack(fill_value=0)
        order = models.sum(axis=1).sort_values().index
        fig = make_subplots(rows=1, cols=2, shared_yaxes=True, horizontal_spacing=0.05,
                            subplot_titles=["Transcript models", "Molecules supporting them (all samples)"])
        for i, w in enumerate(["Nuclear", "chrM (likely artefact)"]):
            for k, tab in enumerate([models, support]):
                v = tab.reindex(index=order).get(w, pd.Series(0, index=order)).fillna(0)
                fig.add_bar(y=order, x=v, orientation="h", name=w, legendgroup=w, showlegend=k == 0, marker_color=S[i],
                            marker_line=dict(color="#ffffff", width=2),
                            hovertemplate="<b>%{y}</b><br>" + w + ": %{x:,.0f}<extra></extra>", row=1, col=k + 1)
        for k, tab in enumerate([models, support]):
            tot = tab.reindex(order).sum(axis=1)
            for cat_, t in tot.items():
                fig.add_annotation(x=t, y=cat_, text=f"{t:,.0f}", showarrow=False, xanchor="left", xshift=4,
                                   font=dict(color=INK2, size=12), row=1, col=k + 1)
            fig.update_xaxes(range=[0, tot.max() * 1.18], row=1, col=k + 1)
        nn = int(models.get("Nuclear", pd.Series(dtype=int)).drop(["full splice match", "incomplete splice match"], errors="ignore").sum())
        fig.update_layout(barmode="stack", height=420, bargap=0.4, margin=dict(l=170, t=140), legend_traceorder="normal",
                          legend=dict(y=1.12),
                          title="IsoQuant transcript discovery" + subtitle(f"{nn} nuclear novel candidates; spliced chrM models are flagged as likely artefacts"))
        save(fig, "8_novel_transcripts", "Discovered transcript models by SQANTI-like category, nuclear vs chrM.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("8. novel transcripts"); print("figure skipped: 8. novel transcripts:", e)

# ---------------- 9. bambu (once it exists) ----------------
if True:
    try:
        bb = V / "bambu/counts_transcript.txt"
        if bb.exists():
            b = pd.read_csv(bb, sep="\t")
            cols = [c for c in b.columns if c in samples]
            novel = b["TXNAME"].astype(str).str.startswith("Bambu")
            sm = pd.DataFrame({"Known": (b.loc[~novel, cols] >= 1).sum(), "Novel": (b.loc[novel, cols] >= 1).sum()})
            # counts differ ~50x, so two panels with their own y-axis (small multiples, not a dual axis)
            fig = make_subplots(rows=1, cols=2, horizontal_spacing=0.1,
                                subplot_titles=["Known (annotated) transcripts", "Novel transcripts (bambu)"])
            for i, c in enumerate(sm.columns):
                fig.add_bar(x=sm.index, y=sm[c], name=c, marker_color=S[i], texttemplate="%{y:,}", textposition="outside",
                            cliponaxis=False, showlegend=False, row=1, col=i + 1,
                            hovertemplate="<b>%{x}</b><br>" + c + " transcripts: %{y:,}<extra></extra>")
                fig.update_yaxes(range=[0, sm[c].max() * 1.15], row=1, col=i + 1)
            fig.update_annotations(font=dict(size=13, color=INK2))
            fig.update_layout(bargap=0.35, height=460, margin=dict(t=130),
                              title="bambu transcripts detected" + subtitle(
                                  f"Transcripts with at least one read per sample; {int(novel.sum())} novel transcripts discovered in total"))
            save(fig, "9_bambu_transcripts", "Known and novel transcripts quantified by bambu (separate y-axes).")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("9. bambu (once it exists)"); print("figure skipped: 9. bambu (once it exists):", e)

# ---------------- 10. best-supported bambu novel transcripts ----------------
if True:
    try:
        nt = V / "bambu/novel_transcripts.tsv"
        if nt.exists():
            t = pd.read_csv(nt, sep="\t").sort_values("total", ascending=False).head(20)
            cols = [c for c in t.columns if c in samples]
            t["label"] = t["gene_name"] + " · " + t["TXNAME"]
            t = t.iloc[::-1]
            fig = go.Figure(go.Bar(
                y=t["label"], x=t["total"], orientation="h", marker_color=S[1], cliponaxis=False,
                text=[f"{v:.0f} reads · {n}/{len(cols)} samples" for v, n in zip(t["total"], t["n_samples"])],
                textposition="outside", textfont=dict(color=INK2, size=12),
                customdata=t[["locus"]].values,
                hovertemplate="<b>%{y}</b><br>%{customdata[0]}<br>%{x:.1f} reads (all samples)<extra></extra>"))
            fig.update_xaxes(range=[0, t["total"].max() * 1.45], title="Reads assigned (summed over samples)")
            fig.update_layout(height=640, margin=dict(l=210, t=100),
                              title="Top 20 novel transcripts (bambu)" + subtitle("Gene · bambu ID; full table in bambu/novel_transcripts.tsv"))
            save(fig, "10_bambu_novel_top", "Best-supported novel transcripts by reads, with how many samples detect them.")
    except Exception as e:   # one broken figure must not stop the others
        SKIPPED.append("10. best-supported bambu novel transcripts"); print("figure skipped: 10. best-supported bambu novel transcripts:", e)

# ---------------- index page ----------------
parts = [f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{a.title}</title>",
         "<script src='plotly.min.js'></script>",
         f"<style>body{{font-family:{FONT};background:#f9f9f9;color:{INK};margin:0;padding:24px}}"
         "main{max-width:1100px;margin:auto}.f{background:#fff;border:1px solid rgba(11,11,11,.1);border-radius:12px;"
         f"padding:8px;margin:16px 0}}p{{color:{INK2};margin:4px 8px}}</style></head><body><main><h1>{a.title}</h1>"]
for name, cap, fg in FIGS:
    parts.append(f"<div class='f'>{fg.to_html(include_plotlyjs=False, full_html=False, config={'displaylogo': False})}"
                 f"<p>{cap} <a href='{name}.html'>Open alone</a></p></div>")
DE_PNG = [(lv, p) for lv in ("gene", "transcript") for p in sorted((V / f"de_{lv}/figures").glob("*.png"))]
for lv, p in DE_PNG:
    cmp_, fig_ = p.stem.rsplit(".", 1)
    cap = f"{lv.capitalize()}-level differential expression, {cmp_.replace('_vs_', ' vs ')}: {re.sub('^[0-9]+_', '', fig_).replace('_', ' ')}."
    parts.append(f"<div class='f'><img src='../de_{lv}/figures/{p.name}' alt='{cap}' style='max-width:100%;max-height:900px;"
                 f"display:block;margin:auto'><p>{cap}</p></div>")
parts.append("</main></body></html>")
(OUT / "index.html").write_text("\n".join(parts))
# one self-contained file (plotly inlined, no links) for email / sharing: works offline anywhere
from plotly.offline import get_plotlyjs
share = "\n".join(parts).replace("<script src='plotly.min.js'></script>",
                                 "<script>" + get_plotlyjs().replace("</script", "<\\/script") + "</script>")
share = re.sub(r" <a href='[^']+\.html'>Open alone</a>", "", share)
for lv, p in DE_PNG:
    share = share.replace(f"src='../de_{lv}/figures/{p.name}'",
                          f"src='data:image/png;base64,{base64.b64encode(p.read_bytes()).decode()}'")
(V / "figures_all_in_one.html").write_text(share)
print("wrote", V / "figures_all_in_one.html")
print(f"wrote {len(FIGS)} figures to {OUT}" + (f"; skipped (error): {SKIPPED}" if SKIPPED else ""))
