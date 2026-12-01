#!/usr/bin/env python3
"""Step 0 of the drug-name cleanup: collect every drug name used from the pathway overlay onward.
Sources: pathway overlay drugs, clinical-trial drug names (same collection rule as
code/drug-comb-verifications.ipynb), and RAG consensus drugs.
Output: outs/cleanup/c0_names.csv (name, sources).  Run from hamed-litmine/."""
import csv, pickle, re, ast, collections
O = "outs/"
EXCL = {'versus','vs','vs.','compared to','compared with','alone','or','alternatively','instead of','prior to',
        'before','followed by','after','replaced by','replacing','not combined with','without','monotherapy','single agent'}
def split_entity(name):   # identical to the verification notebook
    parts = re.split(r'[/+,]|\band\b|\bwith\b|\bplus\b|\bor\b|&', name, flags=re.IGNORECASE)
    out = [p.strip().strip('()') for p in parts if len(p.strip().strip('()')) >= 2]
    return out or [name]
def lst(v):
    if isinstance(v, str):
        try: v = ast.literal_eval(v)
        except Exception: return []
    return v or []
src = collections.defaultdict(set)
for r in csv.DictReader(open(O + "overlay/overlay_drug_coverage.csv")): src[r["drug"].strip()].add("overlay")
for rec in pickle.load(open("data/processed-nct-2496.pkl", "rb")):
    if not rec: continue
    names = [str(x) for x in lst(rec.get("entities"))]
    for rel in lst(rec.get("relationships")):
        if not isinstance(rel, dict) or str(rel.get("relation", "")).strip().lower() in EXCL: continue
        for f in ("entity1", "entity2"):
            if rel.get(f): names += split_entity(str(rel[f]))
    for n in names:
        if n and len(n.strip()) >= 2: src[n.strip()].add("trials")
for r in csv.DictReader(open(O + "rag/rag_consensus_pairs.csv")): src[r["drug"].strip()].add("rag")
with open(O + "cleanup/c0_names.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["name", "sources"])
    for n in sorted(src): w.writerow([n, "|".join(sorted(src[n]))])
c = collections.Counter("|".join(sorted(s)) for s in src.values())
print(len(src), "unique names;", dict(c))
