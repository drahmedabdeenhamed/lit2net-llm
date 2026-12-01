"""Rerun the PubMed prior-work search for the Research in context panel.

Reproduces the four queries recorded in
manuscript/EVIDENCE_SEARCH_2026-11-12.md and saves counts plus
every PMID, year and title. PubMed keeps indexing older records, so a later
rerun can return slightly more hits for the same publication-date window;
the TSV from the original run is the fixed reference.

Usage: python code/evidence/prior_work_search.py [--out DIR]
"""
import argparse, csv, datetime, json, os, time, urllib.parse, urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
MINDATE, MAXDATE = "2018/01/01", "2026/11/12"
LLM = ('("large language model*"[tiab] OR "LLM"[tiab] OR "LLMs"[tiab] OR "GPT"[tiab] '
       'OR "ChatGPT"[tiab] OR "generative AI"[tiab])')
REPO = '("drug repurposing"[tiab] OR "drug repositioning"[tiab])'
BREAST = '("breast cancer"[tiab] OR "breast neoplasms"[MeSH])'
COMBO = '("drug combination*"[tiab] OR "combination therap*"[tiab] OR "combinatorial"[tiab])'
NET = '("network medicine"[tiab] OR "network-based"[tiab] OR "network pharmacology"[tiab])'
QUERIES = {
    "A": ("LLM AND repurposing", f"{LLM} AND {REPO}"),
    "B": ("A AND breast cancer", f"{LLM} AND {REPO} AND {BREAST}"),
    "C": ("A AND combinations", f"{LLM} AND {REPO} AND {COMBO}"),
    "D": ("network methods AND repurposing AND breast cancer", f"{NET} AND {REPO} AND {BREAST}"),
}

def get(endpoint, **params):
    url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(url, timeout=60) as r:
        data = json.load(r)
    time.sleep(0.4)  # stay under NCBI's 3 requests/second limit
    return data

def search(term):
    res = get("esearch.fcgi", db="pubmed", term=term, datetype="pdat",
              mindate=MINDATE, maxdate=MAXDATE, retmax=10000, sort="relevance",
              retmode="json")["esearchresult"]
    return int(res["count"]), res["idlist"]

def summaries(pmids):
    out = {}
    for i in range(0, len(pmids), 200):
        res = get("esummary.fcgi", db="pubmed", id=",".join(pmids[i:i + 200]),
                  retmode="json")["result"]
        for p in res.get("uids", []):
            out[p] = (res[p].get("pubdate", "")[:4], res[p].get("title", ""))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="manuscript/prior_work_search")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    today = datetime.date.today().isoformat()
    counts = []
    rows = []
    for key, (label, term) in QUERIES.items():
        n, ids = search(term)
        meta = summaries(ids) if ids else {}
        counts.append((key, label, n, term))
        for rank, p in enumerate(ids, 1):
            y, t = meta.get(p, ("", ""))
            rows.append((key, rank, p, y, t))
        print(f"{key}\t{n}\t{label}")
    with open(os.path.join(a.out, f"counts_{today}.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["query", "label", "count", "search_string"])
        w.writerows(counts)
    with open(os.path.join(a.out, f"pmids_{today}.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["query", "relevance_rank", "pmid", "year", "title"])
        w.writerows(rows)
    print(f"publication dates {MINDATE}-{MAXDATE}; run {today}; saved to {a.out}")

if __name__ == "__main__":
    main()
