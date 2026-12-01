#!/usr/bin/env python3
"""Step 1-2: noise list and ChEBI ontology.
For each name in outs/cleanup/c0_names.csv record: noise-list hit, class keyword hit, and the ChEBI match
(ID, name, kind: molecule = has an InChIKey; role = under ChEBI 'role' (CHEBI:50906); class = other
structure-less chemical entity). Output outs/cleanup/c1_chebi.csv.
Inputs: c0_names.csv, fda-noise-items.txt (CancerDrugCombo project), chebi.obo.gz (record release)."""
import csv, gzip, sys, collections
from cleanup_common import norm, compact, variants, CLASS_RE
RAW = sys.argv[1] if len(sys.argv) > 1 else "raw/"
terms, syn, syn2 = {}, collections.defaultdict(set), collections.defaultdict(set)
cur = None
for line in gzip.open(RAW + "chebi.obo.gz", "rt", encoding="utf-8"):
    line = line.rstrip("\n")
    if line == "[Term]": cur = {"is_a": [], "ik": None, "smi": "", "obs": False}; continue
    if line.startswith("[Typedef]"): cur = None; continue
    if cur is None or not line: 
        if cur is not None and "id" in cur: terms[cur["id"]] = cur
        cur = None if not line else cur; continue
    k, _, v = line.partition(": ")
    if k == "id": cur["id"] = v
    elif k == "name": cur["name"] = v
    elif k == "is_a": cur["is_a"].append(v.split(" ")[0])
    elif k == "synonym": cur.setdefault("syn", []).append(v.split('"')[1])
    elif k == "property_value" and "inchi_key_string" in v: cur["ik"] = v.split('"')[1]
    elif k == "property_value" and "smiles_string" in v: cur["smi"] = v.split('"')[1]
    elif k == "is_obsolete" and v == "true": cur["obs"] = True
anc_cache = {}
def ancestors(t):
    if t in anc_cache: return anc_cache[t]
    seen, st = set(), [t]
    while st:
        x = st.pop()
        for p in terms.get(x, {}).get("is_a", []):
            if p not in seen: seen.add(p); st.append(p)
    anc_cache[t] = seen; return seen
children = collections.Counter(p for t in terms.values() for p in t["is_a"])
for tid, t in terms.items():
    if t["obs"]: continue
    for s in [t.get("name", "")] + t.get("syn", []):
        if s: syn[norm(s)].add(tid); syn2[compact(s)].add(tid)
def kind(tid):
    t = terms[tid]
    if t["ik"]: return "molecule"
    if "CHEBI:50906" in ancestors(tid): return "role"
    return "class"
def pick(ids):   # prefer molecule, then exact-name, then lowest id
    return sorted(ids, key=lambda i: (kind(i) != "molecule", int(i.split(":")[1])))[0]
noise = {norm(x) for x in open(RAW + "fda-noise-items.txt", encoding="utf-8", errors="ignore") if x.strip()}
rows = list(csv.DictReader(open(RAW + "c0_names.csv")))
out = []
for r in rows:
    n = r["name"]; hit = None; used = ""
    for v in variants(n):
        ids = syn.get(norm(v)) or (syn2.get(compact(v)) if len(compact(v)) >= 5 else None)
        if ids: hit = pick(ids); used = v; break
    out.append({"name": n, "sources": r["sources"], "noise_list": int(norm(n) in noise),
                "class_keyword": int(bool(CLASS_RE.search(n))),
                "chebi_id": hit or "", "chebi_name": terms[hit]["name"] if hit else "",
                "chebi_kind": kind(hit) if hit else "", "chebi_inchikey": terms[hit]["ik"] or "" if hit else "",
                "chebi_matched_as": used, "chebi_smiles": terms[hit]["smi"] if hit else "",
                "chebi_n_children": children.get(hit, 0) if hit else ""})
with open(sys.argv[2] if len(sys.argv) > 2 else "c1_chebi.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
c = collections.Counter(o["chebi_kind"] or "no match" for o in out)
print(len(terms), "ChEBI terms;", len(out), "names;", dict(c),
      "| noise-list:", sum(o["noise_list"] for o in out), "| class keyword:", sum(o["class_keyword"] for o in out))
