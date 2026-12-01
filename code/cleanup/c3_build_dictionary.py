#!/usr/bin/env python3
"""Steps 3b-6: classify every name, merge variants, add the Drugs@FDA flag, write the dictionary.
Inputs: c1_chebi.csv, c2_pubchem.csv (only with --pubchem), raw/drug-drugsfda-0001-of-0001.json (openFDA bulk download).
Rules (in order):
  paper-local label ("11d")     -> unresolved label
  ChEBI molecule / PubChem CID  -> compound   (a class-like name is accepted only if a specific
                                               identifier inside it, e.g. "(G15)", resolved)
  ChEBI structure-less, no subclasses (e.g. antibodies) -> biologic/substance
  noise list (only names ChEBI did not resolve as a drug) -> non-drug
  ChEBI role, or structure-less with subclasses        -> class
  class keyword, unresolved     -> class
  two or more resolvable drug names joined by - / + and -> combination
  anything else                 -> unresolved (manual review)
Canonical key for compounds: InChIKey of the parent structure (largest fragment, neutralized; RDKit),
so salts and charge forms merge (imatinib mesylate = imatinib). Biologics key on the ChEBI ID.
Output: drug_dictionary.csv and c3_summary.json."""
import csv, json, re, collections
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
from cleanup_common import norm, CLASS_RE
RDLogger.DisableLog("rdApp.*")
LOCAL = re.compile(r"^(compound|cpd|analog|analogue|derivative)\s*\w{0,4}$|^\d+[a-z]{0,2}$|^[ivx]+$", re.I)
chooser, unch = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()
def parent_key(smiles, fallback):
    m = Chem.MolFromSmiles(smiles) if smiles else None
    if m is None: return fallback
    try: return Chem.MolToInchiKey(unch.uncharge(chooser.choose(m))) or fallback
    except Exception: return fallback
c1 = {r["name"]: r for r in csv.DictReader(open("c1_chebi.csv"))}
import sys
USE_PUBCHEM = "--pubchem" in sys.argv   # default: ChEBI only (decision 2026-11-11)
c2 = {r["name"]: r for r in csv.DictReader(open("c2_pubchem.csv"))} if USE_PUBCHEM else {}
# ChEBI name/synonym -> molecule? (for combination detection), built from c1 hits only
known = {norm(r["chebi_matched_as"]) for r in c1.values() if r["chebi_kind"] == "molecule"} | \
        {norm(r["matched_as"]) for r in c2.values() if r["cid"]}
rows = []
for n, r in c1.items():
    p = c2.get(n, {}); kind = r["chebi_kind"]; used = r["chebi_matched_as"]
    rec = dict(name=n, sources=r["sources"], type="", key="", preferred_name="", chebi_id="", pubchem_cid="",
               chembl_id=p.get("chembl_id", ""), matched_as="", evidence="")
    cls_ok = lambda u: not (CLASS_RE.search(n) and (norm(u) == norm(n) or CLASS_RE.search(u)))
    if False:
        pass
    elif LOCAL.match(n.strip()):
        rec.update(type="unresolved label", evidence="paper-local label")
    elif kind == "molecule" and cls_ok(used) and not LOCAL.match(used.strip()):
        rec.update(type="compound", key=parent_key(r["chebi_smiles"], r["chebi_inchikey"]), preferred_name=r["chebi_name"],
                   chebi_id=r["chebi_id"], matched_as=used, evidence="ChEBI molecule")
    elif p.get("cid") and cls_ok(p["matched_as"]):
        rec.update(type="compound", key=parent_key(p["smiles"], p["inchikey"]), preferred_name=p["pubchem_title"],
                   pubchem_cid=p["cid"], matched_as=p["matched_as"], evidence="PubChem")
    elif kind == "class" and r["chebi_n_children"] == "0" and not CLASS_RE.search(n):
        rec.update(type="biologic/substance", key=r["chebi_id"], preferred_name=r["chebi_name"], chebi_id=r["chebi_id"],
                   matched_as=used, evidence="ChEBI structure-less entity")
    elif r["noise_list"] == "1":                 # noise list applies only to names ChEBI did not resolve as a drug
        rec.update(type="non-drug", evidence="noise list")
    elif kind in ("role", "class"):
        rec.update(type="class", chebi_id=r["chebi_id"], preferred_name=r["chebi_name"], matched_as=used,
                   evidence="ChEBI " + ("role" if kind == "role" else "class with subclasses"))
    elif CLASS_RE.search(n):
        rec.update(type="class", evidence="class keyword")
    else:
        parts = [x for x in re.split(r"\s*(?:[-/+]|\band\b|\bplus\b)\s*", n) if x]
        if len(parts) >= 2 and all(norm(x) in known for x in parts):
            rec.update(type="combination", evidence="parts: " + " | ".join(parts))
        else:
            rec.update(type="unresolved", evidence="no match")
    rows.append(rec)
# Drugs@FDA flag: application with an approved (AP) submission
SALT = re.compile(r"\b(hydrochloride|hcl|sodium|potassium|calcium|mesylate|citrate|sulfate|acetate|tartrate|maleate|"
                  r"phosphate|besylate|tosylate|fumarate|succinate|bromide|chloride|malate|dihydrochloride|monohydrate|hydrate)\b")
fda = set()
for a in json.load(open("raw/drug-drugsfda-0001-of-0001.json"))["results"]:
    if not any(s.get("submission_status") == "AP" for s in a.get("submissions", [])): continue
    for pr in a.get("products", []):
        for ai in pr.get("active_ingredients", []):
            k = norm(ai.get("name", "")); fda |= {k, norm(SALT.sub("", k))}
        fda.add(norm(pr.get("brand_name", "")))
fda.discard("")
fda_keys = {x["key"] for x in rows if x["key"] and any(norm(SALT.sub("", norm(v))) in fda or norm(v) in fda
            for v in (x["name"], x["preferred_name"], x["matched_as"]) if v)}
for x in rows: x["fda_approved"] = int(bool(x["key"]) and x["key"] in fda_keys)
# canonical name per key: the most frequent preferred name
grp = collections.defaultdict(list)
for x in rows:
    if x["key"]: grp[x["key"]].append(x)
for k, g in grp.items():
    nm = collections.Counter(x["preferred_name"] for x in g).most_common(1)[0][0]
    for x in g: x["canonical_name"] = nm; x["n_names_merged"] = len(g)
cols = ["name", "type", "canonical_name", "key", "n_names_merged", "fda_approved", "chebi_id", "pubchem_cid",
        "chembl_id", "matched_as", "evidence", "sources", "preferred_name"]
with open("drug_dictionary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader()
    for x in sorted(rows, key=lambda x: x["name"].lower()): w.writerow({c: x.get(c, "") for c in cols})
S = {"names": len(rows), "by_type": collections.Counter(x["type"] for x in rows),
     "distinct_drugs": len(grp), "groups_with_variants": sum(len(g) > 1 for g in grp.values()),
     "names_in_variant_groups": sum(len(g) for g in grp.values() if len(g) > 1),
     "fda_approved_drugs": len({x["key"] for x in rows if x["fda_approved"]})}
for src in ("overlay", "trials", "rag"):
    sub = [x for x in rows if src in x["sources"].split("|")]
    S[src] = {"names": len(sub), "by_type": collections.Counter(x["type"] for x in sub),
              "distinct_drugs": len({x["key"] for x in sub if x["key"]})}
json.dump(S, open("c3_summary.json", "w"), indent=1, default=dict); print(json.dumps(S, indent=1, default=dict))
