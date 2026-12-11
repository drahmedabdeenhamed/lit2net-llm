#!/usr/bin/env python3
"""Are Lit2Net's candidate combinations already known? Overlap with DrugCombDB, Dec 9, 2026.

The candidate pairs are the complementary pairs of the published run (outs_v2/combinations/combination_candidates.csv).
DrugCombDB (data/reference/drugcombdb/, see SOURCE.txt) is compared against them only at the end; nothing here feeds
back into how pairs are made, so the check is not circular.

Questions, each over the pairs whose two drugs both occur in that source ("testable"):
  screen       ever tested together in a high-throughput screen (drugcombs_scored.csv)
  screen_er    tested in an ER+ breast cancer cell line (MCF7, T-47D, ZR-75-1)
  screen_syn   classified synergistic in at least one screen (Syner-Antag_voting.csv, majority of four scores)
  fda          a two-drug product in the FDA Orange Book (SynDrugComb_fda.xlsx, sheet 2drugs)
  literature   a combination curated from PubMed (SynDrugComb_textmining.xlsx, sheet 2drugs)
  external     a curated synergistic pair (SynDrugComb_external.xlsx, sheet ASDCD_synergism)
  reported     fda or literature or external
  antagonism   a DrugBank drug-drug interaction (sheet Drugbank_antagonism), reported separately: not a combination
The same counts are given for the non-complementary pairs of the same drugs, as a contrast.

Matching (no name guessing beyond the published rules):
  our drugs   display name -> structure key (outs_v2/cleanup/drug_display_names.tsv), else the published name rules
  screens     SMILES -> structure key with the published skeleton (RDKit largest fragment, neutralized, first
              InChIKey block, code/cleanup/drug_names.py), else the published name rules on the drug name
  curated     drug names through the published name rules (code/cleanup/drug_names.resolve)
  DrugBank    DrugBank ID -> ChEBI via UniChem (data/reference/primekg/src2src7.txt.gz) -> structure key
Needs RDKit (as the published name rules do). Prints counts only, never drug names.
Run from hamed-litmine/:   python3 code/checks/drugcombdb_overlap.py
Outputs: outs_v2/checks/drugcombdb_overlap.json, and drugcombdb_pairs.csv (one row per candidate pair with flags;
outs_v2/ is withheld from release)."""
import csv, collections, gzip, itertools, json, os, sys, time
sys.path.insert(0, "code/cleanup")
import openpyxl
from drug_names import resolve, _skeleton
D = "data/reference/drugcombdb"; OUT = "outs_v2/checks"; CAND = "outs_v2/combinations/combination_candidates.csv"
ER_LINES = {"MCF7", "T47D", "ZR751"}
SOURCES = ["screen", "screen_er", "screen_syn", "fda", "literature", "external", "reported", "antagonism"]

def name_key(n):
    if n is None: return None
    r = resolve(str(n).strip())
    return r["key"] if r["canonical"] else None

def pair(a, b):
    return frozenset((a, b)) if a and b and a != b else None

def our_pairs():
    disp = {}
    for l in open("outs_v2/cleanup/drug_display_names.tsv", encoding="utf-8"):
        p = l.rstrip("\n").split("\t")
        if len(p) >= 2: disp.setdefault(p[1], p[0])
    key = {}
    def k(n):
        if n not in key: key[n] = disp.get(n) or name_key(n)
        return key[n]
    comp, rows = set(), []
    for r in csv.DictReader(open(CAND, encoding="utf-8")):
        pk = pair(k(r["drug_a"]), k(r["drug_b"]))
        rows.append((r["drug_a"], r["drug_b"], pk))
        if pk: comp.add(pk)
    drugs = {d for p in comp for d in p}
    unmapped = sum(1 for v in key.values() if not v)
    return comp, rows, drugs, unmapped

def screens():
    info = {}
    for r in csv.DictReader(open(f"{D}/drug_chemical_info.csv", encoding="utf-8", errors="replace")):
        info[r["drugName"].strip().lower()] = _skeleton(r["smilesString"].strip(), None) or name_key(r["drugName"])
    cache = {}
    def k(n):
        n = n.strip().lower()
        if n not in cache: cache[n] = info.get(n) or name_key(n)
        return cache[n]
    tested, er, syn, drugs = set(), set(), set(), set()
    for r in csv.DictReader(open(f"{D}/drugcombs_scored.csv", encoding="utf-8", errors="replace")):
        p = pair(k(r["Drug1"]), k(r["Drug2"]))
        if not p: continue
        tested.add(p); drugs |= p
        if r["Cell line"].upper().replace("-", "").replace(" ", "") in ER_LINES: er.add(p)
    for r in csv.DictReader(open(f"{D}/Syner-Antag_voting.csv", encoding="utf-8", errors="replace")):
        if r["classification"].strip().lower() == "synergy":
            p = pair(k(r["Drug1"]), k(r["Drug2"]))
            if p: syn.add(p)
    names = len(cache); mapped = sum(1 for v in cache.values() if v)
    return {"screen": tested, "screen_er": er, "screen_syn": syn}, drugs, (mapped, names)

def sheet(f, sh, cols, header=True):
    rows = list(openpyxl.load_workbook(f"{D}/{f}", read_only=True)[sh].iter_rows(values_only=True))
    return [tuple(r[c] for c in cols) for r in (rows[1:] if header else rows)]

def curated():
    out, drugs, cov = {}, {}, {}
    for src, f, sh, hdr in (("fda", "SynDrugComb_fda.xlsx", "2drugs", True),
                            ("literature", "SynDrugComb_textmining.xlsx", "2drugs", True),
                            ("external", "SynDrugComb_external.xlsx", "ASDCD_synergism", False)):
        cols = (1, 2) if src == "fda" else (0, 1)
        names, ps = {}, set()
        for a, b in sheet(f, sh, cols, hdr):
            for n in (a, b):
                if n is not None and str(n).strip() not in names: names[str(n).strip()] = name_key(n)
            p = pair(names.get(str(a).strip()) if a else None, names.get(str(b).strip()) if b else None)
            if p: ps.add(p)
        out[src] = ps; drugs[src] = {d for p in ps for d in p}
        cov[src] = (sum(1 for v in names.values() if v), len(names))
    return out, drugs, cov

def antagonism():
    db2chebi = collections.defaultdict(set)
    with gzip.open("data/reference/primekg/src2src7.txt.gz", "rt") as f:
        next(f)
        for l in f:
            p = l.split()
            if len(p) == 2: db2chebi[p[0]].add(p[1])
    chebi2key = {}
    for r in csv.DictReader(open("outs_v2/cleanup/drug_dictionary_v2.csv", encoding="utf-8")):
        if r["chebi_id"] and r["structure_key"]: chebi2key[r["chebi_id"].replace("CHEBI:", "")] = r["structure_key"]
    def k(db):
        ks = {chebi2key[c.replace("CHEBI:", "")] for c in db2chebi.get(str(db).strip(), ()) if c.replace("CHEBI:", "") in chebi2key}
        return next(iter(ks)) if len(ks) == 1 else None
    ps, ids = set(), {}
    for a, b in sheet("SynDrugComb_external.xlsx", "Drugbank_antagonism", (0, 1)):
        for x in (a, b):
            if x and x not in ids: ids[x] = k(x)
        p = pair(ids.get(a), ids.get(b))
        if p: ps.add(p)
    return ps, {d for p in ps for d in p}, (sum(1 for v in ids.values() if v), len(ids))

def main():
    global CAND
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--cand", default=CAND, help="candidate pairs CSV with drug_a, drug_b columns")
    ap.add_argument("--tag", default="", help="suffix for output files, e.g. contract")
    a = ap.parse_args(); CAND = a.cand; sfx = f"_{a.tag}" if a.tag else ""
    t0 = time.time(); os.makedirs(OUT, exist_ok=True)
    comp, rows, ours, unmapped = our_pairs()
    noncomp = {frozenset(p) for p in itertools.combinations(sorted(ours), 2)} - comp
    sets, sdrugs, scov = screens()
    cur, cdrugs, ccov = curated()
    ant, adrugs, acov = antagonism()
    sets.update(cur); sets["antagonism"] = ant
    rep = cur["fda"] | cur["literature"] | cur["external"]; sets["reported"] = rep
    drugsets = {"screen": sdrugs, "screen_er": sdrugs, "screen_syn": sdrugs, **cdrugs,
                "reported": cdrugs["fda"] | cdrugs["literature"] | cdrugs["external"], "antagonism": adrugs}
    def tally(P):
        res = {"pairs": len(P)}
        for s in SOURCES:
            t = [p for p in P if p <= drugsets[s]]; n = sum(1 for p in t if p in sets[s])
            res[s] = {"testable": len(t), "in_source": n, "pct_of_testable": round(100 * n / len(t), 2) if t else None}
        return res
    res = {"date": time.strftime("%F"), "candidates": CAND, "drugs_in_candidates": len(ours),
           "candidate_names_unmapped": unmapped, "drugcombdb_release": "2019.05.31",
           "mapping": {"screen_names_mapped": scov, "fda_names_mapped": ccov["fda"],
                       "literature_names_mapped": ccov["literature"], "external_names_mapped": ccov["external"],
                       "drugbank_ids_mapped": acov},
           "complementary": tally(comp), "non_complementary_same_drugs": tally(noncomp),
           "novel": {"never_screened_nor_reported": sum(1 for p in comp if p not in sets["screen"] and p not in rep)}}
    json.dump(res, open(f"{OUT}/drugcombdb_overlap{sfx}.json", "w"), indent=1)
    with open(f"{OUT}/drugcombdb_pairs{sfx}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["drug_a", "drug_b"] + SOURCES)
        for a, b, p in rows: w.writerow([a, b] + [int(bool(p) and p in sets[s]) for s in SOURCES])
    print(json.dumps({k: v for k, v in res.items() if k not in ("candidates",)}, indent=1))
    print(f"wrote {OUT}/drugcombdb_overlap{sfx}.json and drugcombdb_pairs{sfx}.csv in {time.time()-t0:.0f} s")

if __name__ == "__main__":
    main()
