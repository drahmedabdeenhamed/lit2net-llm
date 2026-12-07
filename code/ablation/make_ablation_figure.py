#!/usr/bin/env python3
"""Figure 6 (journal): ablation of the LLM panel. Row 1: the six models disagree (outs_ablation/a1_disagreement.json).
Row 2: single models vs five-model panels; row 3: agreement threshold (outs_ablation/a1_panel_consensus.csv,
a1_stability.json). Counts only. Writes manuscript/figures/fig6_ablation.pdf and .png. Run from hamed-litmine/."""
import csv, json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in font_manager.findSystemFonts():
    if "Inter" in os.path.basename(f): font_manager.fontManager.addfont(f)
plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#444", "axes.linewidth": 0.8, "xtick.color": "#444", "ytick.color": "#444",
                     "axes.labelcolor": "#222", "pdf.fonttype": 42})
BLUE, ORANGE, GREY, LGREY, INK = "#2B7BD6", "#E86A33", "#8A8A8A", "#B8B8B8", "#222"
OUT = sys.argv[1] if len(sys.argv) > 1 else "manuscript/figures/fig6_ablation"
A = list(csv.DictReader(open("outs_ablation/a1_panel_consensus.csv"))); S = json.load(open("outs_ablation/a1_stability.json"))
D = json.load(open("outs_ablation/a1_disagreement.json"))
sing = [r for r in A if r["kind"] == "single model"]; pan = [r for r in A if r["kind"] == "five-model panel"]
thr = sorted([r for r in A if r["kind"] == "threshold"], key=lambda r: int(r["min_agreement"])); pub = next(r for r in A if r["config"] == "k2")
fig = plt.figure(figsize=(7.6, 9.2))
gs = fig.add_gridspec(3, 3, height_ratios=[1.05, 1, 1], hspace=0.95, wspace=0.75, top=0.90, bottom=0.06, left=0.10, right=0.97)
TITLES = []
def title(a, letter, text): TITLES.append((a, letter, text))
short = ["Llama 8B", "Qwen 7B", "Gemma 9B", "Gemma 2B", "Mistral v0.3", "Mistral v0.2"]; n = 6
# ---- row 1: the models disagree
a = fig.add_subplot(gs[0, 0]); J = np.array([[np.nan if v is None else 100 * v for v in row] for row in D["pairwise_jaccard"]])
Jm = np.ma.array(J, mask=np.triu(np.ones_like(J, dtype=bool))); cmap = matplotlib.colormaps["Blues"].copy(); cmap.set_bad("white")
im = a.imshow(Jm, cmap=cmap, vmin=0, vmax=40)
for i in range(n):
    for j in range(i): a.text(j, i, f"{J[i, j]:.0f}", ha="center", va="center", fontsize=7.5, color="white" if J[i, j] > 24 else INK)
a.set_xticks(range(n)); a.set_xticklabels(short, rotation=45, ha="right", fontsize=7); a.set_yticks(range(n)); a.set_yticklabels(short, fontsize=7)
a.set_xlim(-0.5, n - 1.5); a.set_ylim(n - 0.5, 0.5); [a.spines[s].set_visible(False) for s in a.spines]; a.tick_params(length=0)
a.set_anchor("S")                                     # heatmap sits on the same baseline as panels b and c
cax = a.inset_axes([0.52, 0.80, 0.46, 0.06])           # color scale in the empty upper-right triangle
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 20, 40])
cb.set_label("Shared edges (%)", fontsize=7); cb.ax.tick_params(labelsize=6.5, length=2); cb.outline.set_visible(False)
cb.ax.xaxis.set_label_position("top")
title(a, "a", "Edges shared by two models")
b = fig.add_subplot(gs[0, 1]); ks = list(range(1, 7)); v = [D["edges_by_agreement"][str(k)] for k in ks]; tot = D["edges_total"]
b.bar(ks, v, color=[LGREY] + [BLUE] * 5, width=0.7); b.set_yscale("log"); b.set_ylim(10_000, 3_000_000)
b.set_yticks([10_000, 100_000, 1_000_000]); b.set_yticklabels(["10k", "100k", "1M"])
for k, x in zip(ks, v): b.text(k, x * 1.15, f"{100 * x / tot:.0f}%", ha="center", fontsize=7.5, color=INK)
b.set_xticks(ks); b.set_xlabel("Models reporting the edge"); b.set_ylabel("Edges (log scale)")
b.text(4.5, 1_300_000, f"kept (≥2 models):\n{sum(v[1:]):,} edges", ha="center", fontsize=7.5, color=BLUE)
title(b, "b", "Agreement on each edge")
c = fig.add_subplot(gs[0, 2]); share = [100 * o / p for o, p in zip(D["edges_only_this_model"], D["edges_per_model"])]
# one color per model; the two Gemma and the two Mistral versions share a hue (light = smaller or older)
MODEL_COL = ["#3A9E5F", "#8E6BBF", "#1F8A8A", "#7FC6C2", "#B5523B", "#E0A090"]
y = np.arange(n)[::-1]; c.barh(y, share, color=MODEL_COL, height=0.62)
for yy, s in zip(y, share): c.text(s + 1.5, yy, f"{s:.0f}%", va="center", fontsize=7.5, color=INK)
c.set_yticks(y); c.set_yticklabels(short, fontsize=7); c.set_xlim(0, 70); c.set_xlabel("Edges no other model reported (%)")
title(c, "c", "Found by one model only")
# ---- row 2: single models vs five-model panels
def jitter(k, w=0.18): return [((i % 5) - 2) * w / 2 for i in range(k)]
def strip(a, ys, yp, ylabel, ref=None, reflabel=None):
    bp = a.boxplot([ys, yp], positions=[0, 1], widths=0.62, patch_artist=True, showfliers=False, zorder=2,
                   medianprops=dict(color=INK, lw=1.6), whiskerprops=dict(color="#666", lw=1), capprops=dict(color="#666", lw=1),
                   boxprops=dict(lw=1))
    for patch, col in zip(bp["boxes"], (ORANGE, BLUE)): patch.set_facecolor(col); patch.set_alpha(0.25); patch.set_edgecolor(col)
    for x, vals, col in ((0, ys, ORANGE), (1, yp, BLUE)):             # each run as a short tick beside its box
        a.hlines(vals, x + 0.36, x + 0.50, color=col, lw=1.2, alpha=0.9, zorder=3)
    if ref is not None:
        a.axhline(ref, color=GREY, ls="--", lw=0.9, zorder=1); a.text(0.62, ref + 0.45, reflabel, va="bottom", ha="center", fontsize=7, color="#555")
    a.set_xticks([0, 1]); a.set_xticklabels(["Single\nmodels", "Five-model\npanels"]); a.set_xlim(-0.5, 1.62)
    a.set_ylabel(ylabel); a.grid(axis="y", color="#e6e6e6", lw=0.6); a.set_axisbelow(True)
d = fig.add_subplot(gs[1, 0]); strip(d, [100 * x for x in S["single"]["pairwise_jaccard"]], [100 * x for x in S["panel"]["pairwise_jaccard"]], "Top-100 overlap (%)")
d.set_ylim(0, 100); title(d, "d", "Same top 100?")
e = fig.add_subplot(gs[1, 1]); strip(e, S["single"]["overlap_with_published_top100"], S["panel"]["overlap_with_published_top100"], "Published top 100 recovered")
e.set_ylim(20, 100); title(e, "e", "Agreement with published")
pe = S["panel"]["overlap_with_published_top100"]
inse = e.inset_axes([0.81, 0.05, 0.18, 0.52])
bpe = inse.boxplot([pe], positions=[0], widths=0.6, patch_artist=True, showfliers=False,
                   medianprops=dict(color=INK, lw=1.4), whiskerprops=dict(color="#666", lw=0.9), capprops=dict(color="#666", lw=0.9))
bpe["boxes"][0].set_facecolor(BLUE); bpe["boxes"][0].set_alpha(0.25); bpe["boxes"][0].set_edgecolor(BLUE)
inse.hlines(pe, 0.38, 0.52, color=BLUE, lw=1.1, zorder=3)
inse.set_ylim(64, 96); inse.set_yticks([70, 80, 90]); inse.set_xlim(-0.5, 0.62); inse.set_xticks([]); inse.tick_params(labelsize=6.5, length=2)
inse.set_title("panels,\nzoomed", fontsize=6, pad=2, color="#555", linespacing=1.0)
for sp in ("top", "right"): inse.spines[sp].set_visible(True)
for sp in inse.spines.values(): sp.set_color("#999"); sp.set_linewidth(0.6)
f_ = fig.add_subplot(gs[1, 2]); strip(f_, [float(r["top100_precedent_D1toD4"]) for r in sing], [float(r["top100_precedent_D1toD4"]) for r in pan],
      "Precedent pairs in top 100", ref=float(pub["top100_precedent_D1toD4"]), reflabel="six models"); f_.set_ylim(0, 13); title(f_, "f", "Trial precedent")
# zoomed view of the five-model panels (their spread is too small to read on the shared axis)
pv = [float(r["top100_precedent_D1toD4"]) for r in pan]
ins = f_.inset_axes([0.62, 0.20, 0.36, 0.46])
bpz = ins.boxplot([pv], positions=[0], widths=0.6, patch_artist=True, showfliers=False,
                  medianprops=dict(color=INK, lw=1.4), whiskerprops=dict(color="#666", lw=0.9), capprops=dict(color="#666", lw=0.9))
bpz["boxes"][0].set_facecolor(BLUE); bpz["boxes"][0].set_alpha(0.25); bpz["boxes"][0].set_edgecolor(BLUE)
lo = 10.0                                                   # zoom on the quartiles; values below are marked at the edge
ins.hlines([v for v in pv if v >= lo], 0.38, 0.52, color=BLUE, lw=1.1, zorder=3)
for i, v in enumerate(pv):                                  # value below the zoomed range: labeled at the bottom edge
    if v < lo:
        ins.text(-0.06, lo + 0.03, f"{v:.1f} \u2193\nwithout {short[int(pan[i]['config'].split('_')[1])]}", fontsize=5.8, linespacing=1.0,
                 color=BLUE, ha="center", va="bottom")
ins.set_ylim(lo, 11.1); ins.set_yticks([10.0, 10.5, 11.0]); ins.set_xlim(-0.5, 0.62); ins.set_xticks([]); ins.tick_params(labelsize=6.5, length=2)
ins.set_title("panels, zoomed", fontsize=6.5, pad=2, color="#555")
for sp in ("top", "right"): ins.spines[sp].set_visible(True)
for sp in ins.spines.values(): sp.set_color("#999"); sp.set_linewidth(0.6)
# ---- names of the best and worst run beside their ticks (set LABEL_EXTREMES = False to remove)
LABEL_EXTREMES = True
def label_ext(ax, vals, names, x, col, dy=0.0):
    for k in (int(np.argmax(vals)), int(np.argmin(vals))):
        ax.text(x + 0.53, vals[k] + dy, names[k], fontsize=5.8, color=col, va="center", ha="left")
if LABEL_EXTREMES:
    sn = [short[int(r["config"].split("_")[1])] for r in sing]
    pn = ["without " + short[int(r["config"].split("_")[1])] for r in pan]
    label_ext(e, S["single"]["overlap_with_published_top100"], sn, 0, ORANGE)
    label_ext(f_, [float(r["top100_precedent_D1toD4"]) for r in sing], sn, 0, ORANGE)
    k = int(np.argmin(pe)); inse.text(0.0, pe[k] - 1.0, pn[k].replace("without ", "without\n"), fontsize=5.5, color=BLUE, va="top", ha="center", linespacing=1.0)
# ---- row 3: agreement threshold
kk = [int(r["min_agreement"]) for r in thr]
def line(a, ys, ylabel, log=False):
    a.plot(kk, ys, color=BLUE, lw=1.8, marker="o", ms=4.5, zorder=3); i = kk.index(2)
    a.scatter([2], [ys[i]], s=70, facecolor="none", edgecolor=INK, lw=1.2, zorder=4)
    a.set_xticks(kk); a.set_xlabel("Models that must agree (of six)"); a.set_ylabel(ylabel)
    if log: a.set_yscale("log")
    a.grid(axis="y", color="#e6e6e6", lw=0.6); a.set_axisbelow(True)
g = fig.add_subplot(gs[2, 0]); line(g, [int(r["consensus_edges"]) for r in thr], "Consensus edges", log=True); title(g, "g", "Network size")
h = fig.add_subplot(gs[2, 1]); line(h, [float(r["L2_odds_ratio"]) for r in thr], "Odds ratio, RAG vs bulk"); h.set_ylim(0, 26); title(h, "h", "Cross-route agreement")
i_ = fig.add_subplot(gs[2, 2]); line(i_, [int(r["pathway_genes_reached"]) for r in thr], "Pathway genes reached"); i_.set_ylim(20, 37); title(i_, "i", "Pathway reach")
# ---- titles and row headers
pa, pb = a.get_position(), b.get_position()
a.set_position([pa.x0, pb.y0, pa.width, pb.height])
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
rows = {0: [a, b, c], 1: [d, e, f_], 2: [g, h, i_]}
heads = {0: "The six models disagree (all mapped edges, before any consensus)",
         1: "Single models vs five-model panels (boxes: median and quartiles; ticks: individual runs)",
         2: "Agreement threshold, all six models (circled: published setting, at least two)"}
for r, axs in rows.items():
    top = max(x.get_position().y1 for x in axs) + 0.022
    for x in axs:
        lt = next((l, t) for (ax_, l, t) in TITLES if ax_ is x)
        x0 = x.get_tightbbox(rend).transformed(inv).x0
        fig.text(max(x0, 0.005), top, f"$\\bf{{{lt[0]}}}$  {lt[1]}", fontsize=9.5, color=INK, va="bottom")
    fig.text(0.005, top + 0.03, heads[r], fontsize=10, fontweight="bold", va="bottom")
fig.savefig(OUT + ".pdf", bbox_inches="tight"); fig.savefig(OUT + ".png", dpi=300, bbox_inches="tight"); print("ok", OUT)
