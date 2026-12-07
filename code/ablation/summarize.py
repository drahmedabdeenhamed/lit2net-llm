#!/usr/bin/env python3
"""Collect the A1 ablation measures from outs_ablation/<config>/ into outs_ablation/a1_panel_consensus.csv.
Counts only; no drug names. Precision uses the same rank aggregation (D1-D4, trial precedent held out) and
tie handling (expected hits) as StatsTrace. Run from hamed-litmine/."""
import csv, glob, json, math, os
import numpy as np
from scipy.stats import beta, rankdata
MODELS = ["Llama-3.1-8B", "Qwen-2.5-7B", "Gemma-2-9B", "Gemma-2B", "Mistral-7B v0.3", "Mistral-7B v0.2"]
def rra(cols):
    N = len(cols[0]); k = len(cols); R = np.column_stack([rankdata(-c, method="average") for c in cols]); F = np.sort(R / N, axis=1)
    rho = np.min(np.column_stack([beta.cdf(F[:, j], j + 1, k - j) for j in range(k)]), axis=1); return rankdata(rho, method="average")
def hits(rank, truth, K):
    K = min(K, len(rank)); o = np.argsort(rank, kind="stable"); r = rank[o]; t = truth[o]; v = r[K-1]; ins = r < v; g = r == v
    return float(t[ins].sum() + (K - ins.sum()) * t[g].sum() / g.sum())
def label(c):
    if c.startswith("k"): return f"all six, at least {c[1:]} agree", "threshold", int(c[1:])
    i = int(c.split("_")[1])
    return (f"{MODELS[i]} alone", "single model", 1) if c.startswith("single") else (f"all six except {MODELS[i]}", "five-model panel", 2)
rows = []
order = [f"k{i}" for i in range(1, 7)] + [f"single_{i}" for i in range(6)] + [f"drop_{i}" for i in range(6)]
for c in order:
    O = f"outs_ablation/{c}"
    cfg = dict(l.split("=", 1) for l in open(f"{O}/config.txt").read().split("\n") if "=" in l)
    ov = json.load(open(f"{O}/overlay/overlay_summary.json")); cb = json.load(open(f"{O}/combinations/combination_summary.json"))
    cv = json.load(open(f"{O}/crossvalidation/crossval_summary.json"))
    R = list(csv.DictReader(open(f"{O}/comborank/comborank_all_pairs.csv")))
    col = {d: np.array([float(r[d]) for r in R]) for d in ["D1_pathway", "D2_bulkie", "D3_rag", "D4_crossval", "D5_nct"]}
    truth = col["D5_nct"] > 0; N = len(R); T = int(truth.sum())
    h4 = hits(rra([col[d] for d in ["D1_pathway", "D2_bulkie", "D3_rag", "D4_crossval"]]), truth, 100)
    h2 = hits(rra([col[d] for d in ["D1_pathway", "D2_bulkie"]]), truth, 100)
    name, kind, k = label(c)
    rows.append({"config": c, "setting": name, "kind": kind, "min_agreement": k, "consensus_edges": int(cfg["edges"]),
                 "overlay_drugs": ov["n_unique_drugs"], "pathway_genes_reached": ov["n_pathway_genes_hit"], "branches_reached": ov["n_branches_hit"],
                 "complementary_pairs": cb["n_complementary_pairs"], "pairs_checked": cb["n_pairs_checked"], "precedent_pairs": T,
                 "L1_odds_ratio": cv["layer1"]["odds_ratio"], "L2_shared_pairs": cv["layer2"]["shared_pairs"],
                 "L2_odds_ratio": cv["layer2"]["odds_ratio"], "L2_p_value": cv["layer2"]["p_value"],
                 "top100_precedent_D1toD4": round(h4, 1), "chance_pct": round(100 * T / N, 3), "times_chance": round(h4 / 100 / (T / N), 1),
                 "top100_precedent_PC_LC": round(h2, 1)})
with open("outs_ablation/a1_panel_consensus.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    print(f"{r['config']:9s} edges {r['consensus_edges']:>9,}  genes {r['pathway_genes_reached']:>2}  drugs {r['overlay_drugs']:>5}  pairs {r['complementary_pairs']:>6,}  prec {r['precedent_pairs']:>3}  "
          f"L2 OR {r['L2_odds_ratio']:>6}  shared {r['L2_shared_pairs']:>3}  p {r['L2_p_value']:.1e}  top100 {r['top100_precedent_D1toD4']:>5}  x{r['times_chance']:>5}  PC+LC {r['top100_precedent_PC_LC']}")
