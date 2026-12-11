#!/usr/bin/env python3
"""Complementary drug pairs over ALL overlay drugs, no top-N cutoff (Dec 9, 2026).

Same rule as code/combination-candidates.ipynb (MIN_MODEL_COUNT = 2; a pair is complementary when each drug reaches
a branch the other does not), but without TOP_N_DRUGS = 500. Writes only drug_a, drug_b per pair, so the file stays
small enough for the DrugCombDB check (code/checks/drugcombdb_overlap.py --cand ... --tag all).
Run from hamed-litmine/:  python3 code/checks/complementary_all.py
Outputs (outs_v2/ is withheld from release): outs_v2/combinations_all/complementary_pairs_all.csv, summary.json"""
import csv, itertools, json, os, time, collections
T = "outs_v2/overlay/overlay_triples.csv"; OUT = "outs_v2/combinations_all"; MIN_MC = 2
t0 = time.time(); os.makedirs(OUT, exist_ok=True)
br = collections.defaultdict(set)
for r in csv.DictReader(open(T, encoding="utf-8")):
    if int(r["model_count"]) >= MIN_MC: br[r["drug"]].add(r["branch"])
drugs = sorted(br); B = {d: frozenset(br[d]) for d in drugs}
n = len(drugs); checked = comp = 0
with open(f"{OUT}/complementary_pairs_all.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["drug_a", "drug_b"])
    for a, b in itertools.combinations(drugs, 2):
        checked += 1
        if (B[a] - B[b]) and (B[b] - B[a]):
            comp += 1; w.writerow([a, b])
res = {"date": time.strftime("%F"), "min_model_count": MIN_MC, "top_n_drugs": None, "n_drugs": n,
       "n_pairs_checked": checked, "n_complementary_pairs": comp,
       "pct_complementary": round(100 * comp / checked, 2) if checked else None}
json.dump(res, open(f"{OUT}/summary.json", "w"), indent=1)
print(json.dumps(res), f"{time.time()-t0:.0f} s")
