#!/usr/bin/env python3
"""Arm and target shares over ALL complementary pairs, no top-N cutoff (Dec 9, 2026).

Same definitions as code/viz/derive_fig4_data.py (arms of the branches each drug reaches and the other does not;
each pair counted once per arm combination; EGFR among either drug's targets; most frequent cross-drug target pair),
but over every drug with MIN_MODEL_COUNT = 2 instead of the top 500. Drugs with identical branch and target sets are
grouped, so no pair list is needed. Counts only, no names.
Run from hamed-litmine/:  python3 code/checks/complementary_all_stats.py
Output: outs_v2/combinations_all/stats.json"""
import csv, collections, itertools, json, time
T = "outs_v2/overlay/overlay_triples.csv"; MIN_MC = 2
ARMS = ["Genomic/Nuclear", "EGFR/MAPK", "PKA/cAMP", "PI3K/AKT", "PLCβ/PKC", "Other"]
arm = {b["path"]: b["arm"] for b in csv.DictReader(open("outs/er_branches/er_branches_all.csv"))}
t0 = time.time(); br = collections.defaultdict(set); tg = collections.defaultdict(set)
for r in csv.DictReader(open(T, encoding="utf-8")):
    if int(r["model_count"]) >= MIN_MC: br[r["drug"]].add(r["branch"]); tg[r["drug"]].add(r["target"])
prof = collections.Counter((frozenset(br[d]), frozenset(tg[d])) for d in br)
P = list(prof.items())
M = collections.Counter(); AP = collections.Counter(); TP = collections.Counter(); egfr = n = checked = 0
maxu = maxt = 0
def add(pa, pb, w):
    global n, egfr, maxu, maxt
    (A, ta), (B, tb) = pa, pb
    if not (A - B) or not (B - A): return
    n += w
    ua = {arm[p] for p in A - B}; ub = {arm[p] for p in B - A}
    cells = {tuple(sorted((a, b), key=ARMS.index)) for a in ua for b in ub}
    for k in cells: M[k] += w
    for a in {a for k in cells for a in k}: AP[a] += w
    for k in {tuple(sorted((a, b))) for a in ta for b in tb if a != b}: TP[k] += w
    if "EGFR" in (ta | tb): egfr += w
    maxu = max(maxu, len(A | B)); maxt = max(maxt, len(ta | tb))
for i, (pa, ca) in enumerate(P):
    checked += ca * (ca - 1) // 2                     # same profile: identical branches, never complementary
    for pb, cb in P[i + 1:]:
        checked += ca * cb; add(pa, pb, ca * cb)
res = {"date": time.strftime("%F"), "n_drugs": len(br), "n_profiles": len(P), "n_pairs_checked": checked,
       "n_pairs": n, "egfr_pairs": egfr, "arm_pairs": dict(AP),
       "arm_matrix": {f"{a}||{b}": v for (a, b), v in M.items()}, "target_pairs": TP.most_common(10),
       "max_branch_union": maxu, "max_target_union": maxt}
json.dump(res, open("outs_v2/combinations_all/stats.json", "w"), indent=1, sort_keys=True)
print(len(br), len(P), checked, n, f"{time.time()-t0:.0f} s")
print("GenEgfr %.1f" % (100*M[("Genomic/Nuclear","EGFR/MAPK")]/n), "PI3K %.1f" % (100*AP["PI3K/AKT"]/n),
      "PLC %.2f" % (100*AP["PLCβ/PKC"]/n), "EGFR %.1f" % (100*egfr/n), TP.most_common(2), "top%% %.1f" % (100*TP.most_common(1)[0][1]/n), maxu, maxt)
