#!/usr/bin/env python3
"""Retrieve PrimeKG and the UniChem DrugBank-to-ChEBI map (not redistributed here), as used in the paper.
Usage:  python3 code/fetch_primekg.py      -> data/reference/primekg/  (about 400 MB)
PrimeKG: Chandak, Huang & Zitnik, Sci Data 2023; Harvard Dataverse doi:10.7910/DVN/IXA7BM, version 2 (2022-05-02).
UniChem (EBI): DrugBank (source 2) to ChEBI (source 7). Downloaded for the paper on 2026-12-09.
Each file's MD5 is checked against the file used in the paper."""
import hashlib, os, sys, urllib.request
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D = os.path.join(ROOT, "data", "reference", "primekg")
os.makedirs(D, exist_ok=True)
FILES = [("edges.csv", "https://dataverse.harvard.edu/api/access/datafile/6180616", "5d4d211a22e88544b78fde2735e797bc"),
         ("nodes.tab", "https://dataverse.harvard.edu/api/access/datafile/6180617?format=original", "7f9ab4109c54049e819ecd14e15a6038"),
         ("src2src7.txt.gz", "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id2/src2src7.txt.gz",
          "d9f98d7dd80dbf9a2495f06e301e7ca6")]
bad = 0
for name, url, md5 in FILES:
    p = os.path.join(D, name); h = hashlib.md5()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})   # Dataverse refuses the default Python agent (403)
    with urllib.request.urlopen(req, timeout=600) as r, open(p, "wb") as f:
        for chunk in iter(lambda: r.read(1 << 20), b""): f.write(chunk); h.update(chunk)
    ok = h.hexdigest() == md5; bad += not ok
    print(f"{name}: MD5 {'matches the paper' if ok else 'DIFFERS from the paper (' + h.hexdigest() + '); UniChem updates its map over time'}")
sys.exit(bad)
