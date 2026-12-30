#!/usr/bin/env python3
"""Render qc_data.json (from qc_data.py) into one self-contained HTML QC report."""
import argparse
import json
from datetime import date

ap = argparse.ArgumentParser()
ap.add_argument("--data", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--title", default="ONT cDNA QC report")
ap.add_argument("--subtitle", default="")
a = ap.parse_args()
data = json.load(open(a.data))
html = TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
.viz-root {
  color-scheme: light;
  --page: #f9f9f9; --surface-1: #ffffff; --text-primary: #191919; --text-secondary: #666666;
  --grid: #e7e7e7; --axis: #c2c2c2; --border: rgba(11,11,11,0.10);
  --s1: #257de0; --s2: #f47230; --s3: #00b894; --s4: #f2a600; --s5: #ee7fac; --s6: #008a17; --s7: #6a4ce2;
  --q100:#cce3fd; --q200:#9dc8f7; --q300:#6aabf1; --q400:#338ced; --q500:#2370cd; --q600:#1757ac; --q700:#0e3d7e;
  --wash: rgba(37,125,224,0.10);
}
@media (prefers-color-scheme: dark) {
  :root:where(:not([data-theme="light"])) .viz-root {
    color-scheme: dark;
    --page: #0b0b0b; --surface-1: #191919; --text-primary: #efefef; --text-secondary: #9c9c9c;
    --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
    --s1: #338ced; --s2: #e76624; --s3: #00a888; --s4: #d28e05; --s5: #e24d8b; --s6: #0aac23; --s7: #9887ef;
    --wash: rgba(51,140,237,0.14);
  }
}
:root[data-theme="dark"] .viz-root {
  color-scheme: dark;
  --page: #0b0b0b; --surface-1: #191919; --text-primary: #efefef; --text-secondary: #9c9c9c;
  --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
  --s1: #338ced; --s2: #e76624; --s3: #00a888; --s4: #d28e05; --s5: #e24d8b; --s6: #0aac23; --s7: #9887ef;
  --wash: rgba(51,140,237,0.14);
}
* { box-sizing: border-box; }
body { margin: 0; }
.viz-root { background: var(--page); color: var(--text-primary); min-height: 100vh;
  font: 14px/1.45 system-ui, -apple-system, "Segoe UI", sans-serif; padding: 32px 24px 64px; }
main { max-width: 1040px; margin: 0 auto; }
h1 { font-size: 24px; font-weight: 600; margin: 0 0 4px; }
h2 { font-size: 17px; font-weight: 600; margin: 0 0 2px; }
.sub { color: var(--text-secondary); margin: 0 0 16px; }
.tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 12px; margin: 20px 0 28px; }
.tile, .card { background: var(--surface-1); border: 1px solid var(--border); border-radius: 12px; }
.tile { padding: 14px 16px; }
.tile .label { color: var(--text-secondary); font-size: 13px; }
.tile .value { font-size: 26px; font-weight: 600; margin-top: 2px; }
.tile .note { color: var(--text-secondary); font-size: 12px; }
.card { padding: 20px 20px 14px; margin-bottom: 20px; }
.legend { display: flex; flex-wrap: wrap; gap: 6px 16px; margin: 10px 0 6px; color: var(--text-secondary); font-size: 13px; }
.legend span { display: inline-flex; align-items: center; gap: 6px; }
.legend i { width: 10px; height: 10px; border-radius: 3px; display: inline-block; }
svg { display: block; width: 100%; height: auto; overflow: visible; }
svg text { font: 12px system-ui, -apple-system, "Segoe UI", sans-serif; fill: var(--text-secondary); font-variant-numeric: tabular-nums; }
svg text.ink { fill: var(--text-primary); }
.grid line { stroke: var(--grid); stroke-width: 1; }
.axis { stroke: var(--axis); stroke-width: 1; }
details { margin-top: 8px; color: var(--text-secondary); font-size: 13px; }
summary { cursor: pointer; }
table { border-collapse: collapse; margin-top: 8px; font-variant-numeric: tabular-nums; width: 100%; }
th, td { padding: 4px 8px; text-align: right; border-bottom: 1px solid var(--grid); white-space: nowrap; }
th:first-child, td:first-child { text-align: left; }
th { color: var(--text-secondary); font-weight: 500; }
td { color: var(--text-primary); }
.heat { font-size: 13px; } .heat th { padding: 4px; } .heat td.cell { text-align: center; padding: 3px 4px; border: 2px solid var(--surface-1); border-radius: 4px; }
.heat { border-collapse: separate; border-spacing: 0; }
.notes { color: var(--text-secondary); font-size: 13px; margin: 8px 0 0; padding-left: 18px; }
.notes li { margin: 2px 0; }
#tip { position: fixed; pointer-events: none; background: var(--surface-1); color: var(--text-primary);
  border: 1px solid var(--border); border-radius: 8px; padding: 8px 10px; font-size: 12px;
  box-shadow: 0 4px 16px rgba(0,0,0,.12); display: none; z-index: 10; max-width: 260px; }
#tip b { font-weight: 600; } #tip .k { display: inline-block; width: 8px; height: 8px; border-radius: 2px; margin-right: 6px; }
.hit { cursor: default; }
.smgrid { display: grid; grid-template-columns: repeat(4, 1fr); gap: 4px 16px; }
@media (max-width: 760px) { .smgrid { grid-template-columns: repeat(2, 1fr); } }
@media (forced-colors: active) { .legend i, #tip .k { forced-color-adjust: none; } }
</style>
</head>
<body>
<div class="viz-root">
<main>
  <h1>__TITLE__</h1>
  <p class="sub">__SUBTITLE__</p>
  <div class="tiles" id="tiles"></div>

  <section class="card">
    <h2>What happened to every read</h2>
    <p class="sub">Share of sequenced reads per library, from basecalled read to unique molecule.</p>
    <div class="legend" id="lg-fate"></div>
    <div id="fate"></div>
    <details><summary>Table view</summary><div id="t-fate"></div></details>
  </section>

  <section class="card">
    <h2>Duplication rises with sequencing depth</h2>
    <p class="sub">PCR duplication rate (UMI-tagged aligned reads that were copies) against reads kept after filtering.</p>
    <div id="dup"></div>
    <details><summary>Table view</summary><div id="t-dup"></div></details>
  </section>

  <section class="card">
    <h2>Molecule length</h2>
    <p class="sub">Deduplicated molecules per 50-nt bin, as a share of each sample. Last bin holds everything &ge; __MAXLEN__ nt. Dot marks the median.</p>
    <div class="smgrid" id="len"></div>
    <details><summary>Table view</summary><div id="t-len"></div></details>
  </section>

  <section class="card">
    <h2>RNA types</h2>
    <p class="sub">Gene-assigned molecules (IsoQuant, after deduplication) by GENCODE gene type. Mitochondrial genes are grouped by chrM.</p>
    <div class="legend" id="lg-type"></div>
    <div id="type"></div>
    <details><summary>Table view</summary><div id="t-type"></div></details>
  </section>

  <section class="card">
    <h2>Most abundant nuclear genes</h2>
    <p class="sub">Share of each sample&rsquo;s <em>nuclear</em> (non-chrM) gene-assigned molecules, ranked by the mean across samples. Darker = larger share.</p>
    <div id="top" style="overflow-x:auto"></div>
  </section>

  <section class="card">
    <h2>Notes</h2>
    <ul class="notes" id="notes"></ul>
  </section>
  <p class="sub">Generated __DATE__ from pipeline outputs: qc/read_funnel.tsv, samples/*.bam, isoquant/cdna/cdna.gene_grouped_counts.tsv.</p>
</main>
<div id="tip" role="tooltip"></div>
</div>
<script>
const D = __DATA__;
const NS = "http://www.w3.org/2000/svg";
const fmt = n => n.toLocaleString("en-US");
const compact = n => n >= 1e6 ? (n/1e6).toFixed(2).replace(/\.?0+$/,"") + "M" : n >= 1e4 ? Math.round(n/1e3) + "K" : fmt(n);
const pct = (x, d=1) => (100*x).toFixed(d) + "%";
function el(tag, attrs, parent) { const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]); if (parent) parent.appendChild(e); return e; }
function svg(w, h, host) { return el("svg", {viewBox: `0 0 ${w} ${h}`, role: "img"}, host); }
const tip = document.getElementById("tip");
function hover(node, html) {
  node.classList.add("hit");
  node.addEventListener("mousemove", e => { tip.innerHTML = html; tip.style.display = "block";
    const x = Math.min(e.clientX + 14, innerWidth - tip.offsetWidth - 8);
    const y = e.clientY + 14 + tip.offsetHeight > innerHeight ? e.clientY - tip.offsetHeight - 10 : e.clientY + 14;
    tip.style.left = x + "px"; tip.style.top = y + "px"; });
  node.addEventListener("mouseleave", () => tip.style.display = "none");
}
function legend(id, items) { document.getElementById(id).innerHTML =
  items.map(([n, c]) => `<span><i style="background:var(${c})"></i>${n}</span>`).join(""); }
function table(id, head, rows) { document.getElementById(id).innerHTML = "<table><tr>" +
  head.map(h => `<th>${h}</th>`).join("") + "</tr>" + rows.map(r => "<tr>" + r.map(c => `<td>${c}</td>`).join("") + "</tr>").join("") + "</table>"; }
// bar whose right end is rounded (4px), square at the baseline
function endBar(g, x, y, w, h, r, style) {
  r = Math.min(r, w, h/2);
  return el("path", {d: `M${x},${y}h${w-r}a${r},${r} 0 0 1 ${r},${r}v${h-2*r}a${r},${r} 0 0 1 -${r},${r}h-${w-r}z`, style}, g);
}
const ON_LIGHT_TEXT = {"--s4": "#0b0b0b"};   // label inside a fill: white, except near-black on yellow

// 100% stacked horizontal bars, one row per entity
function stacked(host, rows, cats, valueOf, totalOf, tipExtra) {
  const W = 1000, L = 96, R = 8, BAR = 22, ROW = 34, T = 22, H = T + rows.length*ROW + 4;
  const s = svg(W, H, document.getElementById(host)); const pw = W - L - R;
  const g = el("g", {class: "grid"}, s);
  [0, .25, .5, .75, 1].forEach(t => { const x = L + t*pw; el("line", {x1: x, x2: x, y1: T-6, y2: H}, g);
    el("text", {x, y: 12, "text-anchor": t === 0 ? "start" : t === 1 ? "end" : "middle"}, s).textContent = (t*100) + "%"; });
  rows.forEach((r, i) => {
    const y = T + i*ROW + (ROW-BAR)/2, tot = totalOf(r);
    el("text", {x: L-10, y: y+BAR/2+4, "text-anchor": "end", class: "ink"}, s).textContent = r.name;
    let x = L; const segs = cats.map(c => [c, valueOf(r, c[0])]).filter(([, v]) => v > 0);
    segs.forEach(([c, v], j) => {
      const w = v/tot*pw, last = j === segs.length-1, gw = last ? w : Math.max(0, w-2);
      const node = last ? endBar(s, x, y, gw, BAR, 4, `fill:var(${c[1]})`)
                        : el("rect", {x, y, width: gw, height: BAR, style: `fill:var(${c[1]})`}, s);
      const label = pct(v/tot, 0);
      if (gw > label.length*7 + 14) el("text", {x: x+gw/2, y: y+BAR/2+4, "text-anchor": "middle",
        style: `fill:${ON_LIGHT_TEXT[c[1]] || "#ffffff"};pointer-events:none`}, s).textContent = label;
      hover(node, `<b>${r.name}</b><br><span class="k" style="background:var(${c[1]})"></span>${c[0]}<br>${fmt(Math.round(v))} (${pct(v/tot)})` + (tipExtra ? tipExtra(r) : ""));
      x += w;
    });
  });
}

// ---------- tiles ----------
const F = D.funnel, samples = Object.keys(D.lengths);
const sum = k => F.reduce((t, r) => t + r[k], 0);
const median = xs => { const v = [...xs].sort((a, b) => a-b), m = v.length >> 1; return v.length % 2 ? v[m] : (v[m-1]+v[m])/2; };
const mitoShare = s => { const t = D.rna_types[s], all = Object.values(t).reduce((a, b) => a+b, 0);
  return (t["Mito rRNA"] + t["Mito mRNA & tRNA"]) / all; };
document.getElementById("tiles").innerHTML = [
  ["Reads sequenced", compact(sum("input")), `${F.length} libraries`],
  ["Unique molecules", compact(sum("unique_molecules")), "after UMI deduplication"],
  ["Median duplication", pct(median(F.map(r => r.duplication_rate)), 0), "of UMI-tagged aligned reads"],
  ["Median mitochondrial share", pct(median(samples.map(mitoShare)), 0), "of gene-assigned molecules"],
].map(([l, v, n]) => `<div class="tile"><div class="label">${l}</div><div class="value">${v}</div><div class="note">${n}</div></div>`).join("");

// ---------- read fates ----------
const FATES = [["Unique molecule", "--s1"], ["PCR duplicate", "--s2"], ["No UMI", "--s3"], ["Unaligned", "--s4"],
               ["No primers", "--s5"], ["Too short", "--s6"], ["Low quality", "--s7"]];
const fate = (r, c) => ({"Unique molecule": r.unique_molecules, "PCR duplicate": r.with_umi_aligned - r.unique_molecules,
  "No UMI": r.no_umi, "Unaligned": r.kept - r.primary_mapped, "No primers": r.no_primers_unoriented,
  "Too short": r.too_short, "Low quality": r.low_quality})[c];
F.forEach(r => { r.name = r.library; r.with_umi_aligned = r.primary_mapped - r.no_umi; });
legend("lg-fate", FATES);
stacked("fate", F, FATES, fate, r => r.input, r => `<br><span style="color:var(--text-secondary)">${fmt(r.input)} reads sequenced</span>`);
table("t-fate", ["Library", "Reads", ...FATES.map(f => f[0])], F.map(r => [r.library, fmt(r.input), ...FATES.map(f => fmt(fate(r, f[0])))]));

// ---------- duplication vs depth ----------
(() => {
  const W = 1000, H = 340, L = 56, R = 120, T = 14, B = 40, pw = W-L-R, ph = H-T-B;
  const xmax = Math.ceil(Math.max(...F.map(r => r.kept))/50000)*50000, ymax = Math.ceil(Math.max(...F.map(r => r.duplication_rate))*10)/10;
  const X = v => L + v/xmax*pw, Y = v => T + ph - v/ymax*ph;
  const s = svg(W, H, document.getElementById("dup")), g = el("g", {class: "grid"}, s);
  for (let v = 0; v <= ymax + 1e-9; v += 0.1) { el("line", {x1: L, x2: L+pw, y1: Y(v), y2: Y(v)}, g);
    el("text", {x: L-8, y: Y(v)+4, "text-anchor": "end"}, s).textContent = Math.round(v*100) + "%"; }
  for (let v = 0; v <= xmax; v += 50000) el("text", {x: X(v), y: H-B+18, "text-anchor": "middle"}, s).textContent = v ? compact(v) : "0";
  el("line", {x1: L, x2: L+pw, y1: Y(0), y2: Y(0), class: "axis"}, s);
  el("text", {x: L+pw/2, y: H-4, "text-anchor": "middle"}, s).textContent = "Reads kept after filtering";
  el("text", {x: 14, y: T+ph/2, transform: `rotate(-90 14 ${T+ph/2})`, "text-anchor": "middle"}, s).textContent = "Duplication rate";
  // labels: right of the dot, flipped left when the next dot to the right is close in both axes
  F.forEach(r => {
    const cx = X(r.kept), cy = Y(r.duplication_rate);
    const crowd = F.some(o => o !== r && X(o.kept) > cx && X(o.kept) - cx < 90 && Math.abs(Y(o.duplication_rate) - cy) < 16);
    el("text", {x: crowd ? cx-10 : cx+10, y: cy+4, "text-anchor": crowd ? "end" : "start", class: "ink"}, s).textContent = r.library;
    const hit = el("circle", {cx, cy, r: 12, style: "fill:transparent"}, s);
    el("circle", {cx, cy, r: 5, style: "fill:var(--s1);stroke:var(--surface-1);stroke-width:2;pointer-events:none"}, s);
    hover(hit, `<b>${r.library}</b><br>${fmt(r.kept)} reads kept<br>${pct(r.duplication_rate)} duplicates<br>${fmt(r.unique_molecules)} unique molecules`);
  });
  table("t-dup", ["Library", "Reads kept", "UMI-tagged aligned", "Unique molecules", "Duplication"],
    F.map(r => [r.library, fmt(r.kept), fmt(r.with_umi_aligned), fmt(r.unique_molecules), pct(r.duplication_rate)]));
})();

// ---------- molecule length small multiples ----------
(() => {
  const bin = D.length_bin, host = document.getElementById("len");
  const shares = Object.fromEntries(samples.map(s => { const h = D.lengths[s], n = h.reduce((a, b) => a+b, 0); return [s, h.map(v => v/n)]; }));
  const meds = Object.fromEntries(samples.map(s => { const h = D.lengths[s], n = h.reduce((a, b) => a+b, 0); let c = 0;
    for (let i = 0; i < h.length; i++) { c += h[i]; if (c >= n/2) return [s, i*bin + bin/2]; } }));
  const ymax = Math.ceil(Math.max(...Object.values(shares).flat())*100/5)*5/100;
  const nb = D.lengths[samples[0]].length;
  samples.forEach(s => {
    const box = document.createElement("div"); host.appendChild(box);
    const W = 240, H = 150, L = 34, R = 6, T = 22, B = 22, pw = W-L-R, ph = H-T-B;
    const X = i => L + i/(nb-1)*pw, Y = v => T + ph - v/ymax*ph;
    const sv = svg(W, H, box), g = el("g", {class: "grid"}, sv);
    el("text", {x: L, y: 12, class: "ink", style: "font-weight:600"}, sv).textContent = s;
    el("text", {x: W-R, y: 12, "text-anchor": "end"}, sv).textContent = "median " + meds[s] + " nt";
    [0, ymax/2, ymax].forEach(v => { el("line", {x1: L, x2: L+pw, y1: Y(v), y2: Y(v)}, g);
      el("text", {x: L-5, y: Y(v)+4, "text-anchor": "end"}, sv).textContent = Math.round(v*100) + "%"; });
    [0, 1000, 2000, 3000].forEach(v => el("text", {x: X(v/bin), y: H-6, "text-anchor": v ? "middle" : "start"}, sv).textContent = v ? (v/1000) + "k" : "0");
    const pts = shares[s].map((v, i) => `${X(i)},${Y(v)}`);
    el("path", {d: `M${X(0)},${Y(0)}L${pts.join("L")}L${X(nb-1)},${Y(0)}Z`, style: "fill:var(--wash)"}, sv);
    el("path", {d: "M" + pts.join("L"), style: "fill:none;stroke:var(--s1);stroke-width:2;stroke-linejoin:round;stroke-linecap:round"}, sv);
    const mi = (meds[s] - bin/2)/bin;
    el("circle", {cx: X(mi), cy: Y(shares[s][mi]), r: 4, style: "fill:var(--s1);stroke:var(--surface-1);stroke-width:2"}, sv);
    // crosshair hover
    const cross = el("line", {x1: 0, x2: 0, y1: T, y2: T+ph, style: "stroke:var(--axis);stroke-width:1;display:none"}, sv);
    const dot = el("circle", {r: 4, style: "fill:var(--s1);stroke:var(--surface-1);stroke-width:2;display:none"}, sv);
    const hit = el("rect", {x: L, y: T, width: pw, height: ph, style: "fill:transparent"}, sv);
    hit.addEventListener("mousemove", e => {
      const p = sv.createSVGPoint(); p.x = e.clientX; p.y = e.clientY; const q = p.matrixTransform(sv.getScreenCTM().inverse());
      const i = Math.max(0, Math.min(nb-1, Math.round((q.x - L)/pw*(nb-1))));
      cross.setAttribute("x1", X(i)); cross.setAttribute("x2", X(i)); cross.style.display = "";
      dot.setAttribute("cx", X(i)); dot.setAttribute("cy", Y(shares[s][i])); dot.style.display = "";
      const lab = i === nb-1 ? `&ge; ${i*bin} nt` : `${i*bin}&ndash;${i*bin+bin-1} nt`;
      tip.innerHTML = `<b>${s}</b><br>${lab}<br>${pct(shares[s][i])} of molecules (${fmt(D.lengths[s][i])})`;
      tip.style.display = "block"; tip.style.left = Math.min(e.clientX+14, innerWidth-tip.offsetWidth-8) + "px"; tip.style.top = (e.clientY+14) + "px";
    });
    hit.addEventListener("mouseleave", () => { cross.style.display = dot.style.display = tip.style.display = "none"; });
  });
  const lim = [100, 200, 500, 1000, 2000];
  table("t-len", ["Sample", "Molecules", "Median (nt)", ...lim.map(v => "&lt; " + v + " nt")], samples.map(s => {
    const h = D.lengths[s], n = h.reduce((a, b) => a+b, 0);
    return [s, fmt(n), meds[s], ...lim.map(v => pct(h.slice(0, v/bin).reduce((a, b) => a+b, 0)/n, 0))]; }));
})();

// ---------- RNA types ----------
const TYPES = D.groups.map((g, i) => [g, "--s" + (i+1)]);
legend("lg-type", TYPES);
const TR = samples.map(s => ({name: s, t: D.rna_types[s]}));
stacked("type", TR, TYPES, (r, c) => r.t[c], r => Object.values(r.t).reduce((a, b) => a+b, 0),
  r => `<br><span style="color:var(--text-secondary)">${fmt(D.assigned[r.name])} gene-assigned molecules</span>`);
table("t-type", ["Sample", "Gene-assigned", "Genes detected", ...D.groups], TR.map(r => {
  const t = Object.values(r.t).reduce((a, b) => a+b, 0);
  return [r.name, fmt(D.assigned[r.name]), fmt(D.genes_detected[r.name]), ...D.groups.map(g => pct(r.t[g]/t))]; }));

// ---------- top nuclear genes heat table ----------
(() => {
  const steps = ["--q100", "--q200", "--q300", "--q400", "--q500", "--q600", "--q700"];
  const vmax = Math.max(...D.top_genes.flatMap(g => Object.values(g.share)));
  const step = v => steps[Math.min(steps.length-1, Math.floor(Math.sqrt(v/vmax)*steps.length))];
  const dark = st => ["--q400", "--q500", "--q600", "--q700"].includes(st);
  let h = `<table class="heat"><tr><th>Gene</th><th>Mean</th>${samples.map(s => `<th style="text-align:center">${s}</th>`).join("")}</tr>`;
  D.top_genes.forEach(g => {
    const mean = samples.reduce((t, s) => t + g.share[s], 0)/samples.length;
    h += `<tr><td title="${g.type.replace(/_/g, " ")}">${g.name}${g.type === "protein_coding" ? "" : ` <span style="color:var(--text-secondary)">(${g.type.replace(/_/g, " ")})</span>`}</td><td>${pct(mean)}</td>` +
      samples.map(s => { const v = g.share[s], st = step(v);
        return `<td class="cell" style="background:var(${st});color:${dark(st) ? "#ffffff" : "#191919"}" title="${g.name} in ${s}: ${pct(v, 2)}">${pct(v)}</td>`; }).join("") + "</tr>";
  });
  document.getElementById("top").innerHTML = h + "</table>";
})();

document.getElementById("notes").innerHTML = __NOTES__.map(n => `<li>${n}</li>`).join("");
</script>
</body>
</html>
"""
NOTES = [
    "Read fates add up to the reads sequenced. &ldquo;No gene&rdquo; is not a separate fate: reads outside annotated genes are still deduplicated, by genomic locus.",
    "Duplication rate = 1 &minus; unique molecules / UMI-tagged aligned reads (UMIs clustered within 2 edits).",
    "RNA types and top genes use IsoQuant gene counts from the deduplicated sample BAMs, so they count molecules, not reads.",
    "Top genes exclude chrM genes so nuclear transcripts are visible; a nuclear mitochondrial pseudogene (NUMT, e.g. an MTND*P gene) in the list most likely reflects mitochondrial reads assigned to its nuclear copy.",
]
html = (TEMPLATE.replace("__TITLE__", a.title).replace("__SUBTITLE__", a.subtitle)
        .replace("__MAXLEN__", str(data["length_max"])).replace("__DATE__", date.today().isoformat())
        .replace("__NOTES__", json.dumps(NOTES)).replace("__DATA__", json.dumps(data)))
open(a.out, "w").write(html)
print("wrote", a.out)
