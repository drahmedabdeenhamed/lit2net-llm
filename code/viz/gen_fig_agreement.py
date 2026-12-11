#!/usr/bin/env python3
"""Figure (journal, Dec 10, 2026): model agreement and reliability. Row 1 (from the old Figure 6, panels a-c): the six
models disagree (outs_ablation/a1_disagreement.json). Row 2: agreement buys reliability: DrugProt precision by the
number of agreeing models (outs_v2/checks/drugprot_development_published.json, mapped names, all 13 classes) and the
share of links curated in PrimeKG (outs_v2/checks/primekg_agreement.json). Counts only.
Writes manuscript/figures/fig_agreement.pdf and .png. Run from hamed-litmine/:  python3 code/viz/gen_fig_agreement.py"""
import os as _os, sys as _sys
if _os.environ.get("PYTHONHASHSEED") != "0":   # set order can move plot elements; fix it so every run draws the same figure
    _os.execve(_sys.executable, [_sys.executable] + _sys.argv, dict(_os.environ, PYTHONHASHSEED="0"))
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
from math import sqrt
OUT = sys.argv[1] if len(sys.argv) > 1 else "manuscript/figures/fig_agreement"
D = json.load(open("outs_ablation/a1_disagreement.json"))
DP = json.load(open("outs_v2/checks/drugprot_development_published.json"))["all_relation_classes"]["mapped"]
PK = json.load(open("outs_v2/checks/primekg_agreement.json"))["consensus"]
TEAL = "#0F766E"
def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)
fig = plt.figure(figsize=(7.6, 6.4))
gs = fig.add_gridspec(2, 6, height_ratios=[1.05, 1], hspace=0.75, wspace=1.6, top=0.88, bottom=0.08, left=0.10, right=0.97)
TITLES = []
def title(a, letter, text): TITLES.append((a, letter, text))
short = ["Llama 8B", "Qwen 7B", "Gemma 9B", "Gemma 2B", "Mistral v0.3", "Mistral v0.2"]; n = 6
a = fig.add_subplot(gs[0, 0:2]); J = np.array([[np.nan if v is None else 100 * v for v in row] for row in D["pairwise_jaccard"]])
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
b = fig.add_subplot(gs[0, 2:4]); ks = list(range(1, 7)); v = [D["edges_by_agreement"][str(k)] for k in ks]; tot = D["edges_total"]
b.bar(ks, v, color=[LGREY] + [BLUE] * 5, width=0.7); b.set_yscale("log"); b.set_ylim(10_000, 3_000_000)
b.set_yticks([10_000, 100_000, 1_000_000]); b.set_yticklabels(["10k", "100k", "1M"])
for k, x in zip(ks, v): b.text(k, x * 1.15, f"{100 * x / tot:.0f}%", ha="center", fontsize=7.5, color=INK)
b.set_xticks(ks); b.set_xlabel("Models reporting the edge"); b.set_ylabel("Edges (log scale)")
b.text(4.5, 1_300_000, f"kept (≥2 models):\n{sum(v[1:]):,} edges", ha="center", fontsize=7.5, color=BLUE)
title(b, "b", "Agreement on each edge")
c = fig.add_subplot(gs[0, 4:6]); share = [100 * o / p for o, p in zip(D["edges_only_this_model"], D["edges_per_model"])]
# one color per model; the two Gemma and the two Mistral versions share a hue (light = smaller or older)
MODEL_COL = ["#3A9E5F", "#8E6BBF", "#1F8A8A", "#7FC6C2", "#B5523B", "#E0A090"]
y = np.arange(n)[::-1]; c.barh(y, share, color=MODEL_COL, height=0.62)
for yy, s in zip(y, share): c.text(s + 1.5, yy, f"{s:.0f}%", va="center", fontsize=7.5, color=INK)
c.set_yticks(y); c.set_yticklabels(short, fontsize=7); c.set_xlim(0, 70); c.set_xlabel("Edges no other model found (%)")
title(c, "c", "Found by one model only")
# ---- row 2: agreement buys reliability
d = fig.add_subplot(gs[1, 0:3]); ks = list(range(1, 7))
P = [DP[f"k={k}"] for k in ks]; prec = [x["precision_pct"] for x in P]
ci = [wilson(x["tp"], x["tp"] + x["fp"]) for x in P]
d.errorbar(ks, prec, yerr=[[p - l for p, (l, u) in zip(prec, ci)], [u - p for p, (l, u) in zip(prec, ci)]],
           fmt="o-", color=BLUE, ecolor=BLUE, elinewidth=1, capsize=2.5, ms=4.5, lw=1.4)
single = [DP[m]["precision_pct"] for m in DP if not m.startswith("k=")]
d.scatter([0.55] * len(single), single, s=14, color=GREY, zorder=3)
d.text(0.55, max(single) + 2.5, "single\nmodels", ha="center", fontsize=6.5, color=GREY, linespacing=1.0)
for k, p, x in zip(ks, prec, P):
    if k == 1: d.text(k + 0.12, p - 3.5, f"{p:.0f}%", fontsize=7, color=INK, ha="left")
    elif k == 6: d.text(k + 0.12, p - 0.5, f"{p:.0f}%", fontsize=7, color=INK, ha="left")
    else: d.text(k - 0.12, p + 1.0, f"{p:.0f}%", fontsize=7, color=INK, ha="right")
d.set_xticks([0.55] + ks); d.set_xticklabels([""] + [f"≥{k}" for k in ks]); d.set_xlim(0.2, 6.6); d.set_ylim(0, 55)
d.set_xlabel("Models agreeing on the link"); d.set_ylabel("Precision vs expert labels (%)")
title(d, "d", "DrugProt: precision rises with agreement")
e = fig.add_subplot(gs[1, 3:6]); km = [2, 3, 4, 5, 6]; B = PK["by_model_count"]
pct = [B[str(k)]["pct"] for k in km]; ci2 = [wilson(B[str(k)]["in_primekg"], B[str(k)]["testable"]) for k in km]
e.bar(km, pct, color=[TEAL] * 5, width=0.62, alpha=0.9)
e.errorbar(km, pct, yerr=[[p - l for p, (l, u) in zip(pct, ci2)], [u - p for p, (l, u) in zip(pct, ci2)]], fmt="none", ecolor=INK, elinewidth=0.8, capsize=2)
e.axhline(PK["chance_pct_median"], color=ORANGE, ls="--", lw=1.1)
e.text(1.55, 29, f"dashed line: at random ({PK['chance_pct_median']:.1f}%)", ha="left", fontsize=7, color=ORANGE)
for k, p, (l, u) in zip(km, pct, ci2): e.text(k, u + 0.7, f"{p:.1f}%", ha="center", fontsize=7, color=INK)
e.set_xticks(km); e.set_xlim(1.4, 6.6); e.set_ylim(0, 32); e.set_xlabel("Models reporting the link (exactly)"); e.set_ylabel("Links curated in PrimeKG (%)")
title(e, "e", "PrimeKG: curated share rises with agreement")
# ---- titles and row headers
pa, pb = a.get_position(), b.get_position()
a.set_position([pa.x0, pb.y0, pa.width, pb.height])
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
rows = {0: [a, b, c], 1: [d, e]}
heads = {0: "Model disagreement",
         1: "Model agreement"}
for r, axs in rows.items():
    top = max(x.get_position().y1 for x in axs) + 0.022
    for x in axs:
        lt = next((l, t) for (ax_, l, t) in TITLES if ax_ is x)
        x0 = x.get_tightbbox(rend).transformed(inv).x0
        fig.text(max(x0, 0.005), top, f"$\\bf{{{lt[0]}}}$  {lt[1]}", fontsize=9.5, color=INK, va="bottom")
    fig.text(0.005, top + 0.04, heads[r], fontsize=10, fontweight="bold", va="bottom")
fig.savefig(OUT + ".pdf", bbox_inches="tight"); fig.savefig(OUT + ".png", dpi=300, bbox_inches="tight"); print("ok", OUT)
