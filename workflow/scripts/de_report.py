#!/usr/bin/env python3
"""Readable tables and figures from the PyDESeq2 results of one level (gene or transcript).

For every tested comparison in de_<level>/ (run from the results directory):
  <test>_vs_<ref>.annotated.tsv   the DE table with names, types and (transcripts) isoform status added
  figures/<test>_vs_<ref>.*       volcano, MA, PCA, heatmap, per-sample values; for transcripts also
                                  transcript vs gene change. PNG (300 dpi) and PDF.
The PyDESeq2 tables themselves are not changed. Full gene names come from HGNC, downloaded once to --hgnc;
without internet the 'description' column is left empty.
"""
import argparse
import json
import os
import urllib.request
from pathlib import Path
from types import SimpleNamespace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.text import Text  # noqa: E402
from scipy.cluster.hierarchy import leaves_list, linkage  # noqa: E402

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
ap = argparse.ArgumentParser()
ap.add_argument("--level", required=True, choices=["gene", "transcript"])
ap.add_argument("--samples", required=True, help="JSON from samplesheet")
ap.add_argument("--hgnc", required=True, help="HGNC complete set (TSV); downloaded here if missing")
ap.add_argument("--alpha", type=float, default=0.05, help="adjusted p-value cutoff for colouring")
ap.add_argument("--min-lfc", type=float, default=1, help="|log2FC| cutoff for colouring")
a = ap.parse_args()
unit, Unit = a.level, a.level.capitalize()
D = Path(f"de_{unit}")
OUT = D / "figures"
OUT.mkdir(parents=True, exist_ok=True)
RED, BLUE, GREY, INK, INK2, GRID = "#ec4647", "#257de0", "#c2c2c2", "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "axes.titlesize": 13, "pdf.fonttype": 42})



# ---------------- annotation ----------------
def hgnc_names():
    """Ensembl gene ID (no version) -> full gene name. A failed download is not an error and is retried next run."""
    f = Path(a.hgnc)
    if not (f.exists() and f.stat().st_size):
        tmp = f.with_name(f"{f.name}.{os.getpid()}.partial")
        try:
            f.parent.mkdir(parents=True, exist_ok=True)
            with urllib.request.urlopen(HGNC_URL, timeout=60) as r:
                tmp.write_bytes(r.read())
            tmp.replace(f)
        except OSError as e:
            tmp.unlink(missing_ok=True)
            print(f"WARNING: no full gene names, HGNC download failed ({e}). Save {HGNC_URL} as {f} to add them.")
            return {}
    h = pd.read_csv(f, sep="\t", dtype=str, usecols=["name", "ensembl_gene_id"]).dropna()
    return h.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")["name"].to_dict()


def short(t):
    """Known: TP53-201. Novel: TP53 (transcript12.nic); the full ID stays in the table."""
    if pd.isna(t.gene_id):
        return t.transcript_id
    if t.transcript_name:
        return t.transcript_name
    tid = ".".join(q for q in t.transcript_id.split(".") if not q.startswith("chr"))
    return tid if t.gene_name == t.gene_id else f"{t.gene_name} ({tid})"


def annotate(cmp, names):
    """Write <cmp>.annotated.tsv and return the table with a 'label' column for the figures."""
    raw = pd.read_csv(D / f"{cmp}.tsv", sep="\t")
    raw = raw.rename(columns={raw.columns[0]: f"{unit}_id"})
    genes = pd.read_csv("tables/gene_counts_annotated.tsv", sep="\t", keep_default_na=False,
                        usecols=["gene_id", "gene_name", "gene_type", "chrom"])
    if unit == "gene":
        t = raw.merge(genes, on="gene_id", how="left", validate="one_to_one")
        t["label"] = t["gene_name"].fillna(t["gene_id"])
        first = ["gene_id", "gene_name", "description", "gene_type", "chrom"]
    else:
        iso = pd.read_csv("tables/isoform_presence.tsv", sep="\t", keep_default_na=False, usecols=[
            "transcript_id", "transcript_name", "gene_id", "gene_name", "chrom", "status",
            "structural_category", "flag", "n_samples_present"])
        t = raw.merge(iso, on="transcript_id", how="left", validate="one_to_one")
        t["gene_type"] = t["gene_id"].map(genes.set_index("gene_id")["gene_type"])
        t["label"] = [short(x) for x in t.itertuples()]
        first = ["transcript_id", "transcript_name", "gene_name", "description", "status", "structural_category",
                 "flag", "gene_id", "gene_type", "chrom", "n_samples_present"]
        gf = Path(f"de_gene/{cmp}.tsv")              # the same comparison at gene level, for context
        if gf.exists():
            g = pd.read_csv(gf, sep="\t", index_col=0)
            t["gene_log2FoldChange"] = t["gene_id"].map(g["log2FoldChange"])
            t["gene_padj"] = t["gene_id"].map(g["padj"])
    t["description"] = t["gene_id"].str.split(".").str[0].map(names)
    t[first + [c for c in t.columns if c not in first + ["label"]]].to_csv(
        D / f"{cmp}.annotated.tsv", sep="\t", index=False)
    return t


# ---------------- drawing helpers ----------------
def save(c, fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{c.name}.{name}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def label(ax, x, y, text, avoid=None):
    """Place each label at the first nearby spot that hits no other label or colored point; skip it if there is none."""
    fig = ax.figure; fig.canvas.draw(); r = fig.canvas.get_renderer()
    k = fig.dpi / 72
    pts, boxes, area = ax.transData.transform(np.c_[x, y]), [], ax.get_window_extent()
    block = pts if avoid is None else np.r_[pts, ax.transData.transform(avoid)]
    for (px, py), xi, yi, t in zip(pts, x, y, text):
        for d in (8, 16, 26, 38, 52, 68):
            for ang in (30, -30, 150, -150, 90, -90, 0, 180):
                dx, dy = d * np.cos(np.radians(ang)), d * np.sin(np.radians(ang))
                an = ax.annotate(t, (xi, yi), xytext=(dx, dy), textcoords="offset points", fontsize=9, va="center",
                                 ha="left" if dx > 1 else "right" if dx < -1 else "center", style="italic",
                                 arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5, shrinkA=0, shrinkB=2))
                an.update_positions(r)
                b = Text.get_window_extent(an, r).expanded(1.03, 1.1)
                if (area.x0 <= b.x0 and b.x1 <= area.x1 and area.y0 <= b.y0 and b.y1 <= area.y1
                        and not any(b.overlaps(o) for o in boxes)
                        and not any(b.x0 - 3*k < q[0] < b.x1 + 3*k and b.y0 - 3*k < q[1] < b.y1 + 3*k for q in block)):
                    boxes.append(b); break
                an.remove()
            else:
                continue
            break


def scatter_de(c, ax, x, y):
    ns = ~c.de["sig"]
    ax.scatter(x[ns], y[ns], s=9, c=GREY, lw=0, alpha=0.6, rasterized=True)
    for m, col in ((c.up, RED), (c.down, BLUE)):
        ax.scatter(x[m], y[m], s=22, c=col, lw=0.5, ec="white", zorder=3)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=col, label=s) for col, s in (
        (RED, f"Higher in {c.test} ({c.up.sum()})"), (BLUE, f"Higher in {c.ref} ({c.down.sum()})"),
        (GREY, f"Other tested {unit}s ({ns.sum():,})"))], frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0),
        ncol=3, fontsize=9, handletextpad=0.1, columnspacing=1.2)


# ---------------- figures ----------------
def volcano(c):
    """Fold change vs p-value."""
    de, test, ref, cut, top = c.de, c.test, c.ref, c.cut, c.top
    p = de["pvalue"].clip(lower=max(de.loc[de.pvalue > 0, "pvalue"].min(), 1e-300))
    y = -np.log10(p)
    fig, ax = plt.subplots(figsize=(8, 6.5))
    scatter_de(c, ax, de.log2FoldChange, y)
    ax.set(xlim=(-c.lim, c.lim), ylim=(0, y.max() * 1.1), xlabel=f"log2 fold change ({test} / {ref})", ylabel="−log10 p-value")
    for v in (-a.min_lfc, a.min_lfc):
        ax.axvline(v, color=GRID, lw=1, zorder=0)
    if (de.padj < a.alpha).any():
        ax.axhline(y[de.padj < a.alpha].min(), color=GRID, lw=1, zorder=0)
    ax.set_title(f"{Unit} volcano: {test} vs {ref}", pad=26)
    label(ax, top.log2FoldChange, y[top.index], top.label, np.c_[de.log2FoldChange, y][de.sig])
    fig.text(0.125, -0.01, f"Colored: {cut}. n = {c.n[test]} {test}, {c.n[ref]} {ref}.", fontsize=9, color=INK2)
    save(c, fig, "1_volcano")


def ma_plot(c):
    """Fold change vs expression level."""
    de, test, ref, cut, top = c.de, c.test, c.ref, c.cut, c.top
    x = np.log10(de.baseMean)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    scatter_de(c, ax, x, de.log2FoldChange)
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set(ylim=(-c.lim, c.lim), xlabel="log10 mean normalized count", ylabel=f"log2 fold change ({test} / {ref})")
    ax.set_title(f"{Unit} fold change by expression level: {test} vs {ref}", pad=26)
    label(ax, x[top.index], top.log2FoldChange, top.label, np.c_[x, de.log2FoldChange][de.sig])
    fig.text(0.125, -0.01, f"Colored: {cut}.", fontsize=9, color=INK2)
    save(c, fig, "2_MA")


def pca(c):
    """Samples on the 500 most variable tested features."""
    cpm, cond, samples, test, ref = c.cpm, c.cond, c.samples, c.test, c.ref
    v = cpm.loc[cpm.var(axis=1).nlargest(500).index]
    Z = v.sub(v.mean(axis=1), axis=0).T.to_numpy()
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    pc, ve = U * S, S**2 / (S**2).sum()
    fig, ax = plt.subplots(figsize=(7, 6))
    for g_ in (ref, test):
        m = (cond == g_).to_numpy()
        ax.scatter(pc[m, 0], pc[m, 1], s=80, c=c.colour[g_], ec="white", lw=1.5, label=f"{g_} (n = {m.sum()})", zorder=3)
    ax.margins(0.18); ax.grid(color=GRID, lw=0.7); ax.set_axisbelow(True)
    ax.set(xlabel=f"PC1 ({ve[0]:.0%} of variance)", ylabel=f"PC2 ({ve[1]:.0%} of variance)")
    ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, handletextpad=0.1)
    ax.set_title(f"Sample PCA ({unit}s)", pad=26)
    label(ax, pc[:, 0], pc[:, 1], samples)
    fig.text(0.125, 0.0, f"{len(v)} most variable tested {unit}s, log2 CPM.", fontsize=9, color=INK2)
    save(c, fig, "3_PCA")


def heatmap(c):
    """Top features by p-value, z-scored; samples clustered within each group only."""
    de, cpm, cond, samples, test, ref = c.de, c.cpm, c.cond, c.samples, c.test, c.ref
    sig = de[de.sig]
    h = (sig if len(sig) >= 5 else de).head(40)
    h = h[h.index.isin(cpm.index)]
    z = cpm.loc[h.index]
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1).replace(0, 1), axis=0)
    z = z.iloc[leaves_list(linkage(z.to_numpy(), "average"))]
    z = z.loc[sorted(z.index, key=lambda g: de.log2FoldChange[g] < 0)]        # up block, then down; clustered within
    order = []
    for g_ in (ref, test):                                                    # cluster samples within each group only
        s = [q for q in samples if cond[q] == g_]
        order += [s[i] for i in leaves_list(linkage(z[s].T.to_numpy(), "average"))] if len(s) > 2 else s
    z = z[order]
    cm = LinearSegmentedColormap.from_list("d", [BLUE, "#f0f0f0", RED])
    fig, ax = plt.subplots(figsize=(4 + 0.4 * len(order), 1.8 + 0.23 * len(z)))
    im = ax.pcolormesh(z.to_numpy(), cmap=cm, vmin=-2, vmax=2, edgecolors="white", linewidth=0.8)
    ax.set_yticks(np.arange(len(z)) + 0.5, de.label[z.index], fontsize=9, style="italic", color=INK)
    ax.set_xticks(np.arange(len(order)) + 0.5, order, rotation=90, fontsize=9, color=INK)
    ax.invert_yaxis(); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    k = int((cond == ref).sum())
    ax.axvline(k, color="white", lw=5)
    for a0, a1, g_ in ((0, k, ref), (k, len(order), test)):
        ax.plot([a0 + 0.1, a1 - 0.1], [-0.35, -0.35], color=c.colour[g_], lw=5, clip_on=False, solid_capstyle="butt")
        ax.text((a0 + a1) / 2, -0.75, g_, ha="center", va="bottom", fontsize=10)
    what = f"Top {len(h)} significant {unit}s" if len(sig) >= 5 else f"Top {len(h)} {unit}s by p-value ({len(sig)} significant)"
    ax.set_title(what, pad=24)
    fig.colorbar(im, ax=ax, shrink=min(1, 12 / len(z)), aspect=12, pad=0.03, extend="both").set_label("Row z-score of log2 CPM", fontsize=9)
    save(c, fig, "4_heatmap")


def top_features(c):
    """Every sample's value for the top 12 features."""
    de, cpm, cond, test, ref = c.de, c.cpm, c.cond, c.test, c.ref
    t = de.loc[[g for g in (de[de.sig] if de.sig.any() else de).index if g in cpm.index][:12]]
    nc = 4; nr = -(-len(t) // nc)
    fig, axs = plt.subplots(nr, nc, figsize=(11, 2.9 * nr), squeeze=False)
    rng = np.random.default_rng(0)
    for ax, (g, row) in zip(axs.flat, t.iterrows()):
        for i, g_ in enumerate((ref, test)):
            val = cpm.loc[g, cond.index[cond == g_]].to_numpy()
            ax.scatter(i + rng.uniform(-0.13, 0.13, len(val)), val, s=34, c=c.colour[g_], ec="white", lw=0.8, zorder=3)
            ax.plot([i - 0.25, i + 0.25], [np.median(val)] * 2, color=INK, lw=1.5, zorder=4)
        ax.set_xticks([0, 1], [ref, test], color=INK); ax.set_xlim(-0.5, 1.5); ax.set_ylim(-0.4, cpm.loc[g].max() * 1.08 + 0.2)
        ax.grid(axis="y", color=GRID, lw=0.7); ax.set_axisbelow(True)
        ax.set_title(row.label, fontsize=11 if len(row.label) < 20 else 8, style="italic", pad=18)
        ax.text(0, 1.03, "adj. p = " + ("NA" if pd.isna(row.padj) else f"{row.padj:.2g}"), transform=ax.transAxes, fontsize=9, color=INK2)
    for ax in axs.flat[len(t):]:
        ax.axis("off")
    for ax in axs[:, 0]:
        ax.set_ylabel("log2(CPM + 1)")
    fig.tight_layout()
    fig.text(0.01, -0.02, "Each dot is one sample; line = median.", fontsize=9, color=INK2)
    save(c, fig, f"5_top_{unit}s")


def transcript_vs_gene(c):
    """Which transcripts change without their gene (candidates for isoform-specific change)."""
    de, test, ref, cut = c.de, c.test, c.ref, c.cut
    q = de.dropna(subset=["gene_log2FoldChange"])
    fig, ax = plt.subplots(figsize=(7.5, 7))
    gs = (q.gene_padj < a.alpha) & (q.gene_log2FoldChange.abs() >= a.min_lfc)
    same = gs & (np.sign(q.gene_log2FoldChange) == np.sign(q.log2FoldChange))
    only = q.sig & ~same
    sets = ((~q.sig, GREY, 9, "Transcript not significant"), (q.sig & same, "#8a8a8a", 24, "Gene passes too, same direction"),
            (only, "#6a4ce2", 28, "Transcript passes, gene does not follow"))
    for m, col, sz, l in sets:
        ax.scatter(q.gene_log2FoldChange[m], q.log2FoldChange[m], s=sz, c=col, lw=0 if sz < 10 else 0.5, ec="white",
                   alpha=0.6 if sz < 10 else 1, zorder=2 if sz < 10 else 3, rasterized=sz < 10)
    L2 = max(q.gene_log2FoldChange.abs().max(), q.log2FoldChange.abs().max()) * 1.12
    ax.plot([-L2, L2], [-L2, L2], color=INK2, lw=0.8, zorder=1)
    ax.axhline(0, color=GRID, lw=1, zorder=0); ax.axvline(0, color=GRID, lw=1, zorder=0)
    ax.set(xlim=(-L2, L2), ylim=(-L2, L2), xlabel=f"Gene log2 fold change ({test} / {ref})",
           ylabel=f"Transcript log2 fold change ({test} / {ref})")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=col, label=f"{l} ({m.sum():,})") for m, col, _, l in sets[::-1]],
              frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, fontsize=9, handletextpad=0.1)
    ax.set_title("Transcript change vs whole-gene change", pad=42)
    lab = q[only].head(15)
    label(ax, lab.gene_log2FoldChange, lab.log2FoldChange, lab.label, np.c_[q.gene_log2FoldChange, q.log2FoldChange][q.sig])
    fig.text(0.125, 0.0, f"Line: transcript and gene change equally. Passes: {cut}.", fontsize=9, color=INK2)
    save(c, fig, "6_transcript_vs_gene")


# ---------------- run ----------------
def load(cmp, names, meta, cpm, dropped):
    t = annotate(cmp, names)
    c = SimpleNamespace(name=cmp)
    c.test, c.ref = next((x, y) for x in meta["condition"].unique() for y in meta["condition"].unique()
                         if f"{x}_vs_{y}" == cmp)
    c.colour = {c.test: RED, c.ref: BLUE}
    c.cut = f"adjusted p < {a.alpha:g} and |log2FC| ≥ {a.min_lfc:g}"
    de = t.dropna(subset=["log2FoldChange", "pvalue"])
    if unit == "transcript":                         # novel spliced chrM models stay in the table, not in the figures
        de = de[de["flag"].fillna("") == ""]
    de = de.sort_values("pvalue").set_index(f"{unit}_id")
    de["sig"] = (de["padj"] < a.alpha) & (de["log2FoldChange"].abs() >= a.min_lfc)
    c.de, c.lim = de, de["log2FoldChange"].abs().max() * 1.12
    c.up, c.down = de["sig"] & (de["log2FoldChange"] > 0), de["sig"] & (de["log2FoldChange"] < 0)
    c.top = pd.concat([de[c.up].head(10), de[c.down].head(10)]) if de["sig"].any() else de.head(10)
    c.samples = [s for g in (c.ref, c.test) for s in meta.index[meta["condition"] == g]
                 if s in cpm.columns and s not in dropped]
    c.cond = meta.loc[c.samples, "condition"]
    c.n = c.cond.value_counts()
    c.cpm = cpm.loc[cpm.index.isin(de.index), c.samples]
    return c


st = pd.read_csv(D / "status.tsv", sep="\t", dtype=str)
tables = [D / f"{c}.tsv" for c in st.loc[st["status"] == "tested", "comparison"]]
if not tables:
    print(f"no {unit}-level comparison was tested (see {D}/status.tsv)")
    raise SystemExit(0)
names = hgnc_names()
meta = pd.DataFrame(json.load(open(a.samples))).T
cpm = pd.read_csv(D / "log2_cpm.tsv.gz", sep="\t", index_col=0)
dropped = set(st.loc[st["status"] == "sample_excluded", "comparison"])
figures = [volcano, ma_plot, pca, heatmap, top_features]
for f in tables:
    c = load(f.stem, names, meta, cpm, dropped)
    todo = figures + ([transcript_vs_gene] if "gene_log2FoldChange" in c.de else [])
    for draw in todo:
        try:
            draw(c)
        except Exception as e:                       # one broken figure must not stop the others
            plt.close("all")
            print(f"figure skipped: {f.stem} {draw.__name__}: {e}")
    print(f"{f.stem}: {len(c.de):,} {unit}s; {c.up.sum()} higher in {c.test}, {c.down.sum()} higher in {c.ref} at {c.cut}")
