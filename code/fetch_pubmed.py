#!/usr/bin/env python3
"""Retrieve the PubMed records analysed in the paper (abstracts are not redistributed).
The corpus was downloaded on Dec 17, 2025 with this query (NCBI E-utilities / EDirect):
    (inhibitor*[Title/Abstract]) AND (receptor[Title/Abstract] OR kinase[Title/Abstract] OR enzyme[Title/Abstract])
Usage:  python3 code/fetch_pubmed.py [--email you@example.org] [--api-key KEY]
Writes data/inhibitor_query_12172025.medline (MEDLINE format, ~2.5 GB), fetched by PMID in batches of 200
from data/pubmed/pmids_inhibitor_query_12172025.txt.gz so the set matches the paper exactly.
A few records may since have been withdrawn or revised by PubMed."""
import argparse, gzip, os, time, urllib.parse, urllib.request
ap = argparse.ArgumentParser(); ap.add_argument("--email", default=""); ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY", ""))
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__)); data = os.path.join(here, "..", "data")
ids = [l.strip() for l in gzip.open(os.path.join(data, "pubmed", "pmids_inhibitor_query_12172025.txt.gz"), "rt") if l.strip()]
out = os.path.join(data, "inhibitor_query_12172025.medline")
done = sum(1 for l in open(out, encoding="utf-8", errors="replace") if l.startswith("PMID- ")) if os.path.exists(out) else 0
print(f"{len(ids):,} PMIDs; {done:,} already in {out}")
with open(out, "a", encoding="utf-8") as f:
    for i in range(done, len(ids), 200):
        q = {"db": "pubmed", "id": ",".join(ids[i:i+200]), "rettype": "medline", "retmode": "text"}
        if a.email: q["email"] = a.email
        if a.api_key: q["api_key"] = a.api_key
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(q)
        for attempt in range(5):
            try: f.write(urllib.request.urlopen(url, timeout=120).read().decode("utf-8")); break
            except Exception as e: print("retry", e); time.sleep(5 * (attempt + 1))
        time.sleep(0.12 if a.api_key else 0.35)
        if i % 20000 == 0: print(f"{i:,} / {len(ids):,}")
