#!/usr/bin/env python3
"""Ablation A1, stability: how much the ranked list and the summary measures change with the choice of models.
For each configuration, rank pairs by ComboRank on D1-D4 (trial precedent held out, as in the paper) and take the
top 100. Compares single models with five-model panels: overlap of top-100 lists (Jaccard) between configurations of
the same kind, overlap with the published six-model list, and the spread of each summary measure.
Counts only; no drug names. Run from hamed-litmine/."""
import csv, itertools, json, statistics as st
import numpy as np
from scipy.stats import beta, rankdata
def top(cfg, K=100):
    R = list(csv.DictReader(open(f"outs_ablation/{cfg}/comborank/comborank_all_pairs.csv")))
    cols = [np.array([float(r[d]) for r in R]) for d in ["D1_pathway", "D2_bulkie", "D3_rag", "D4_crossval"]]
    N = len(R); k = 4; M = np.column_stack([rankdata(-c, method="average") for c in cols]); F = np.sort(M / N, axis=1)
    rho = np.min(np.column_stack([beta.cdf(F[:, j], j + 1, k - j) for j in range(k)]), axis=1)
    o = np.argsort(rho, kind="stable")[:K]
    return {frozenset((R[i]["drug_a"], R[i]["drug_b"])) for i in o}
J = lambda a, b: len(a & b) / len(a | b)
ref = top("k2"); singles = {i: top(f"single_{i}") for i in range(6)}; drops = {i: top(f"drop_{i}") for i in range(6)}
S = {}
for name, d in (("single", singles), ("panel", drops)):
    pj = [J(d[a], d[b]) for a, b in itertools.combinations(d, 2)]
    S[name] = {"pairwise_jaccard": pj, "pairwise_jaccard_median": st.median(pj), "pairwise_jaccard_min": min(pj), "pairwise_jaccard_max": max(pj),
               "overlap_with_published_top100": [len(d[i] & ref) for i in range(6)]}
A = list(csv.DictReader(open("outs_ablation/a1_panel_consensus.csv")))
for name, kind in (("single", "single model"), ("panel", "five-model panel")):
    rows = [r for r in A if r["kind"] == kind]
    for m in ("L2_odds_ratio", "top100_precedent_D1toD4", "complementary_pairs", "pathway_genes_reached", "consensus_edges"):
        v = [float(r[m]) for r in rows]
        S[name][m] = {"min": min(v), "max": max(v), "range": max(v) - min(v), "cv_pct": 100 * st.pstdev(v) / st.mean(v)}
json.dump(S, open("outs_ablation/a1_stability.json", "w"), indent=1)
for k, v in S.items():
    print(k, {kk: (round(vv, 3) if isinstance(vv, float) else vv) for kk, vv in v.items() if not isinstance(vv, (dict, list)) or kk.startswith("overlap")})
    for m in ("L2_odds_ratio", "top100_precedent_D1toD4", "complementary_pairs", "pathway_genes_reached", "consensus_edges"):
        print("   ", m, {a: round(b, 2) for a, b in v[m].items()})
