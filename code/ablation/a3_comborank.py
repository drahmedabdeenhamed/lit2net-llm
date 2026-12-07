#!/usr/bin/env python3
"""Ablation A3: ComboRank with one evidence dimension left out (and single dimensions alone).
Uses the published per-pair evidence scores (outs_v2/comborank/comborank_all_pairs.csv) and the same
rank aggregation as StatsTrace (code/statstrace/recipes.rank_all, expected_hits). Benchmark: trial precedent (TR > 0),
which is never a ranking input. Writes counts only; no drug names. Run from hamed-litmine/."""
import csv, itertools, math, os, sys
sys.path.insert(0, "code/statstrace")
import recipes as R
D4 = R.DIMS5[:4]; LAB = {"D1_pathway": "PC", "D2_bulkie": "LC", "D3_rag": "RS", "D4_crossval": "CC"}
_, col = R.cr_table(); truth = col["D5_nct"] > 0; T = int(truth.sum()); N = len(truth); ch = T / N
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return 100*(c-h), 100*(c+h)
rows = []
configs = [("all four", D4)] + [(f"without {LAB[d]}", [x for x in D4 if x != d]) for d in D4] \
        + [(f"{LAB[d]} only", [d]) for d in D4]
for name, dims in configs:
    if len(dims) == 1:
        from scipy.stats import rankdata
        rk = rankdata(-col[dims[0]], method="average"); meth = {"ComboRank": rk}
    else:
        meth = R.rank_all(dims)
    for m in (["ComboRank", "Borda", "Dowdall"] if name == "all four" else ["ComboRank"]):
        out = {}
        for K in (50, 100, 500):
            h = R.expected_hits(meth[m], truth, K); out[K] = h
        lo, hi = wilson(round(out[100]), 100)
        rows.append({"configuration": name, "method": m if len(dims) > 1 else "single dimension",
                     "dimensions": "+".join(LAB[d] for d in dims),
                     "hits_top50": f"{out[50]:.1f}", "hits_top100": f"{out[100]:.1f}", "prec_top100_pct": f"{out[100]:.1f}",
                     "ci95_top100": f"{lo:.1f}-{hi:.1f}", "times_chance_top100": f"{out[100]/100/ch:.0f}",
                     "hits_top500": f"{out[500]:.1f}"})
os.makedirs("outs_ablation", exist_ok=True)
with open("outs_ablation/a3_comborank_dimensions.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"pairs {N:,}; precedent {T}; chance {100*ch:.2f}%")
for r in rows: print(f"{r['configuration']:16s} {r['method']:16s} top50 {r['hits_top50']:>5s}  top100 {r['hits_top100']:>5s} ({r['ci95_top100']})  x{r['times_chance_top100']:>3s}  top500 {r['hits_top500']:>5s}")
