#!/usr/bin/env python3
"""Agreement of Lit2Net drug-target links with curated biology (PrimeKG), Dec 9, 2026.

Question: what share of the consensus links are already known as drug-protein links in PrimeKG (DrugBank-derived:
target, enzyme, transporter, carrier)? A link missing from PrimeKG is not necessarily wrong: PrimeKG holds curated
links only and was last released in May 2022.

Matching (no name guessing):
  drugs    our ChEBI IDs (outs_v2/cleanup/drug_dictionary_v2.csv: every ChEBI entry mapped to the drug, so salt and
           stereo forms count) <-> DrugBank IDs via UniChem (data/reference/primekg/src2src7.txt.gz)
  targets  HGNC symbol = PrimeKG gene/protein name
Pools:
  consensus  mapped consensus links (outs_v2/networks/consensus_edges_v2_mc2.csv) whose target is an HGNC symbol
  pathway    links that reach the pathway and feed the ranking (outs_v2/overlay/overlay_drug_target_hits.csv)
A link is testable when its drug and its target both exist in PrimeKG's drug-protein links; agreement is reported
over testable links. Chance level: the same links with targets shuffled among them (degree kept), 20 times.
Run from hamed-litmine/:   python3 code/checks/primekg_agreement.py
Outputs: outs_v2/checks/primekg_agreement.json, primekg_links_<pool>.csv (one row per link, flag in_primekg)."""
import csv, gzip, json, os, random, re, statistics, time
R = "data/reference"; OUT = "outs_v2/checks"; SEED = 20261209
csv.field_size_limit(10**9)
def nk(s): return re.sub(r"\s+", " ", str(s).lower()).strip()

def primekg():
    node = {}
    for r in csv.DictReader(open(f"{R}/primekg/nodes.tab", encoding="utf-8")):
        if r["node_type"] in ("drug", "gene/protein"): node[r["node_index"]] = (r["node_type"], r["node_id"], r["node_name"])
    pairs = {}
    for r in csv.DictReader(open(f"{R}/primekg/edges.csv", encoding="utf-8")):
        if r["relation"] != "drug_protein": continue
        a, b = node.get(r["x_index"]), node.get(r["y_index"])
        if not a or not b: continue
        if a[0] != "drug": a, b = b, a
        if a[0] == "drug" and b[0] == "gene/protein": pairs.setdefault((a[1], b[2].upper()), set()).add(r["display_relation"])
    return pairs

def chebi_of_drugs():
    """our drug name (display and canonical, normalized) -> set of ChEBI IDs of every entry mapped to it"""
    disp = {}
    for l in open("outs_v2/cleanup/drug_display_names.tsv", encoding="utf-8"):
        p = l.rstrip("\n").split("\t")
        if len(p) >= 2: disp[p[0]] = p[1]
    out = {}
    for r in csv.DictReader(open("outs_v2/cleanup/drug_dictionary_v2.csv", encoding="utf-8")):
        c, ch = r["canonical"], r["chebi_id"]
        if not c or not ch: continue
        for k in {nk(c), nk(disp.get(r["structure_key"]) or c)}: out.setdefault(k, set()).add(ch)
    return out

def main():
    t0 = time.time(); os.makedirs(OUT, exist_ok=True)
    pk = primekg()
    db2chebi = {}
    with gzip.open(f"{R}/primekg/src2src7.txt.gz", "rt") as f:
        next(f)
        for l in f:
            p = l.split()
            if len(p) == 2: db2chebi.setdefault(p[0], set()).add(p[1])
    chebi2db = {}
    for db, cs in db2chebi.items():
        for c in cs: chebi2db.setdefault(c, set()).add(db)
    pk_drugs = {d for d, _ in pk}; pk_genes = {g for _, g in pk}
    ours = chebi_of_drugs()
    hgnc = {r["symbol"].upper() for r in csv.DictReader(open(f"{R}/hgnc_complete_set.txt", encoding="utf-8"), delimiter="\t")}
    print(f"PrimeKG drug-protein pairs: {len(pk):,} ({len(pk_drugs):,} drugs, {len(pk_genes):,} proteins); "
          f"UniChem DrugBank->ChEBI: {len(db2chebi):,} ({time.time()-t0:.0f}s)", flush=True)

    def dbids(name): return {db for c in ours.get(nk(name), ()) for db in chebi2db.get(c, ())} & pk_drugs
    pools = {}
    rows = [r for r in csv.DictReader(open("outs_v2/networks/consensus_edges_v2_mc2.csv", encoding="utf-8")) if r["target_key"].upper() in hgnc]
    pools["consensus"] = [(r["drug"], r["drug_key"], r["target_key"].upper(), int(r["model_count"]), int(r["total_frequency"])) for r in rows]
    rows = list(csv.DictReader(open("outs_v2/overlay/overlay_drug_target_hits.csv", encoding="utf-8")))
    pools["pathway"] = [(r["drug"], r["drug"], r["target"].upper(), int(r["model_count"]), int(r["total_frequency"])) for r in rows]

    S = {"primekg": "v2 (2022-05-02), drug_protein relations", "pairs": len(pk), "seed": SEED, "date": time.strftime("%F")}
    for P, links in pools.items():
        recs = []
        for disp_name, key, g, mc, fr in links:
            ids = dbids(key) | dbids(disp_name)
            test = bool(ids) and g in pk_genes
            hit = sorted({rel for d in ids for rel in pk.get((d, g), ())})
            recs.append({"drug": disp_name, "target": g, "model_count": mc, "total_frequency": fr, "drugbank": "|".join(sorted(ids)),
                         "testable": test, "in_primekg": bool(hit), "primekg_relation": "|".join(hit)})
        T = [r for r in recs if r["testable"]]; k = sum(r["in_primekg"] for r in T)
        rnd = random.Random(SEED); ch = []
        for _ in range(20):                                             # chance: shuffle targets among testable links
            gs = [r["target"] for r in T]; rnd.shuffle(gs)
            ch.append(sum(any((d, g) in pk for d in r["drugbank"].split("|") if d) for r, g in zip(T, gs)))
        def strata(f):
            g = {}
            for r in T: g.setdefault(f(r), []).append(r["in_primekg"])
            return {str(s): {"testable": len(v), "in_primekg": sum(v), "pct": round(100 * sum(v) / len(v), 1)} for s, v in sorted(g.items())}
        S[P] = {"links": len(recs), "drug_in_primekg": sum(bool(r["drugbank"]) for r in recs),
                "target_in_primekg": sum(r["target"] in pk_genes for r in recs), "testable": len(T), "in_primekg": k,
                "pct_of_testable": round(100 * k / len(T), 1) if T else None,
                "chance_pct_median": round(100 * statistics.median(ch) / len(T), 2) if T else None,
                "chance_pct_range": [round(100 * min(ch) / len(T), 2), round(100 * max(ch) / len(T), 2)] if T else None,
                "by_model_count": strata(lambda r: r["model_count"]),
                "by_total_frequency": strata(lambda r: "1-2" if r["total_frequency"] <= 2 else "3-9" if r["total_frequency"] <= 9
                                             else "10-99" if r["total_frequency"] <= 99 else "100+")}
        with open(f"{OUT}/primekg_links_{P}.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(recs[0])); w.writeheader(); w.writerows(recs)
        print(f"{P}: {len(recs):,} links, testable {len(T):,}, in PrimeKG {k:,} ({S[P]['pct_of_testable']}%), "
              f"chance {S[P]['chance_pct_median']}% ({time.time()-t0:.0f}s)", flush=True)
    json.dump(S, open(f"{OUT}/primekg_agreement.json", "w"), indent=1)
    print(json.dumps({P: {k_: v for k_, v in S[P].items()} for P in pools}, indent=1))

if __name__ == "__main__":
    main()
