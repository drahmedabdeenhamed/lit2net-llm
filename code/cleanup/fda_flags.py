#!/usr/bin/env python3
"""Flag each drug (structure) as FDA-approved or not, using the Drugs@FDA bulk file from openFDA
(data/reference/drugsfda.zip, downloaded 2026-11-11). A drug is flagged when any of its names (the
spellings mapped to it, its display name, or its ChEBI name) equals an active-ingredient or brand name of
an application with an approved ("AP") submission, after lowercasing, removing punctuation and common
salt words, and ignoring word order. The flag is descriptive only; nothing is filtered on it.
Run from hamed-litmine/ after the rerun:  python code/cleanup/fda_flags.py
Output: outs_v2/cleanup/drug_fda_flags.csv (structure_key, drug, fda_approved, matched_name)."""
import csv, collections, io, json, os, re, sys, zipfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cleanup_common import norm
csv.field_size_limit(10**9)
O = "outs_v2/cleanup"; REF = "data/reference"
SALT = re.compile(r"\b(hydrochloride|dihydrochloride|hcl|sodium|potassium|calcium|magnesium|mesylate|citrate|sulfate|"
                  r"acetate|tartrate|maleate|phosphate|besylate|tosylate|fumarate|succinate|bromide|chloride|malate|"
                  r"monohydrate|dihydrate|hydrate|anhydrous|disodium|hyclate|lactate|gluconate)\b")
key = lambda s: " ".join(sorted(SALT.sub(" ", norm(s)).split()))   # word order ignored ("insulin human" = "human insulin")
z = zipfile.ZipFile(os.path.join(REF, "drugsfda.zip")); data = json.load(z.open(z.namelist()[0]))
fda = set()
for a in data["results"]:
    if not any(s.get("submission_status") == "AP" for s in a.get("submissions", [])): continue
    for p in a.get("products", []):
        for ai in p.get("active_ingredients", []): fda.add(key(ai.get("name", "")))
        fda.add(key(p.get("brand_name", "")))
fda.discard("")
names = collections.defaultdict(set); disp = {}
for r in csv.DictReader(open(f"{O}/drug_dictionary_v2.csv", encoding="utf-8")):
    if r["canonical"]:
        names[r["structure_key"]].add(r["name"]); names[r["structure_key"]].add(r["canonical"]); disp[r["structure_key"]] = r["canonical"]
rows = []
for k, ns in names.items():
    hit = next((n for n in sorted(ns) if key(n) in fda), "")
    rows.append([k, disp[k], int(bool(hit)), hit])
with open(f"{O}/drug_fda_flags.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["structure_key", "drug", "fda_approved", "matched_name"]); w.writerows(sorted(rows, key=lambda r: r[1]))
print(f"{len(rows)} drugs; FDA-approved: {sum(r[2] for r in rows)}; Drugs@FDA names: {len(fda)}")
