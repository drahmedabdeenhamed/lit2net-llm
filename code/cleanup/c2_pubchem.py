#!/usr/bin/env python3
"""Step 3a: PubChem lookup for names that ChEBI did not resolve.
Queries PubChem PUG-REST name->CID for each spelling variant (first hit wins), then fetches InChIKey,
SMILES, title and synonyms (for ChEMBL IDs) per CID. All responses are cached in c2_cache.jsonl so
reruns make no new calls. Rate-limited to 4 requests/second (PubChem allows 5).
Output: c2_pubchem.csv (name, cid, matched_as, pubchem_title, inchikey, smiles, chembl_id)."""
import csv, json, os, re, sys, time, threading, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
from cleanup_common import norm, variants, CLASS_RE
BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/"
CACHE = "c2_cache.jsonl"
cache = {}
if os.path.exists(CACHE):
    for l in open(CACHE):
        d = json.loads(l); cache[d["k"]] = d["v"]
lock = threading.Lock(); last = [0.0]
def get(url, data=None):
    k = url + ("|" + data if data else "")
    if k in cache: return cache[k]
    for attempt in range(5):
        with lock:
            wait = last[0] + 0.22 - time.time()
            if wait > 0: time.sleep(wait)
            last[0] = time.time()
        try:
            req = urllib.request.Request(url, data=data.encode() if data else None)
            with urllib.request.urlopen(req, timeout=60) as r: v = json.load(r)
        except urllib.error.HTTPError as e:
            if e.code == 404: v = None
            elif e.code in (503, 429, 500): time.sleep(2 * (attempt + 1)); continue
            else: v = {"error": e.code}
        except Exception: time.sleep(2 * (attempt + 1)); continue
        with lock:
            cache[k] = v; open(CACHE, "a").write(json.dumps({"k": k, "v": v}) + "\n")
        return v
    return {"error": "failed"}
LOCAL = re.compile(r"^(compound|cpd|analog|analogue|derivative)\s*\w{0,4}$|^\d+[a-z]{0,2}$|^[ivx]+$", re.I)
rows = list(csv.DictReader(open("c1_chebi.csv")))
todo = [r for r in rows if not r["chebi_kind"] and r["noise_list"] == "0" and not LOCAL.match(r["name"].strip())
        and (not CLASS_RE.search(r["name"]) or "(" in r["name"])]
print(len(todo), "names to query", flush=True)
def lookup(r):
    for v in variants(r["name"]):
        if CLASS_RE.search(v): continue          # never resolve a class-like spelling
        d = get(BASE + "compound/name/cids/JSON", "name=" + urllib.parse.quote(v))
        if d and "IdentifierList" in d: return r["name"], d["IdentifierList"]["CID"][0], v
    return r["name"], None, ""
with ThreadPoolExecutor(8) as ex: hits = list(ex.map(lookup, todo))
cids = sorted({c for _, c, _ in hits if c})
print(len(cids), "CIDs found", flush=True)
props, chembl = {}, {}
for i in range(0, len(cids), 100):
    ch = ",".join(map(str, cids[i:i+100]))
    d = get(BASE + "compound/cid/property/InChIKey,SMILES,Title/JSON", "cid=" + ch)
    for p in (d or {}).get("PropertyTable", {}).get("Properties", []): props[p["CID"]] = p
    d = get(BASE + "compound/cid/synonyms/JSON", "cid=" + ch)
    for s in (d or {}).get("InformationList", {}).get("Information", []):
        ids = [x for x in s.get("Synonym", []) if re.fullmatch(r"CHEMBL\d+", x)]
        if ids: chembl[s["CID"]] = ids[0]
with open("c2_pubchem.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["name", "cid", "matched_as", "pubchem_title", "inchikey", "smiles", "chembl_id"])
    for n, c, v in hits:
        p = props.get(c, {})
        w.writerow([n, c or "", v, p.get("Title", ""), p.get("InChIKey", ""), p.get("SMILES", ""), chembl.get(c, "")])
print("done", sum(1 for _, c, _ in hits if c), "of", len(hits), "resolved")
