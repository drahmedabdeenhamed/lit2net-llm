"""Independent check of the trial-precedent vs other-pairs comparison (Results, Figure 4b).

Recomputes, directly from the pipeline CSVs (not from fig4v2_data.json):
  - fraction of branches shared by the two drugs, and distinct targets per pair
  - medians in each group and two-sided Mann-Whitney p-values
  - a permutation test on the difference in medians (fraction shared)
Run from hamed-litmine/:  python code/checks/check_precedent_vs_rest.py [outs_v2]
"""
import sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

O = (sys.argv[1] if len(sys.argv) > 1 else "outs_v2") + "/"
c = pd.read_csv(O + "combinations/combination_candidates.csv",
                usecols=["drug_a", "drug_b", "branches_a", "branches_b", "n_branches_union", "n_targets_union"])
v = pd.read_csv(O + "verifications/verified_combinations.csv", usecols=["drug_a", "drug_b"])
key = lambda a, b: "||".join(sorted([a, b]))
prec = {key(a, b) for a, b in zip(v.drug_a, v.drug_b)}
c["prec"] = [key(a, b) in prec for a, b in zip(c.drug_a, c.drug_b)]
c["frac"] = [len(set(a.split("|")) & set(b.split("|"))) / u
             for a, b, u in zip(c.branches_a, c.branches_b, c.n_branches_union)]
print(f"pairs {len(c):,}; with trial precedent {c.prec.sum()}")
for col, label in (("frac", "shared-branch fraction"), ("n_targets_union", "distinct targets")):
    a, b = c.loc[c.prec, col], c.loc[~c.prec, col]
    p = mannwhitneyu(a, b, alternative="two-sided").pvalue
    print(f"{label}: median {a.median():.3f} vs {b.median():.3f}; Mann-Whitney two-sided p = {p:.3g}")
rng = np.random.default_rng(0); x = c.frac.to_numpy(); m = c.prec.to_numpy(); k = int(m.sum())
obs = np.median(x[m]) - np.median(x[~m]); hits = 0; R = 2000
for _ in range(R):
    mask = np.zeros(len(x), bool); mask[rng.choice(len(x), k, replace=False)] = True
    hits += abs(np.median(x[mask]) - np.median(x[~mask])) >= abs(obs)
print(f"shared-branch fraction: median difference {obs:.4f}; permutation p = {hits/R:.2f} ({R} shuffles, seed 0)")
