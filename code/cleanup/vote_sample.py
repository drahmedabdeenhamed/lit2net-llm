#!/usr/bin/env python3
"""Validate a random sample of name mappings by cross-model majority voting
(protocol: Hamed & Rocha, STAR Protocols 2026, doi 10.1016/j.xpro.2026.104533).

Sample: 200 drug and 200 target mappings reached through a changed spelling (abbreviation in parentheses
removed, plural, spacing/hyphens, generic words removed, list split) that enter the pathway analysis,
drawn with a fixed seed from outs_v2/cleanup/vote_scope_*.csv (written by count_vote_scope.py).
Voters (NRP, OpenAI-compatible): gpt-oss = openai/gpt-oss-120b, glm-5 = Inferact/GLM-5.3-NVFP4,
kimi = moonshotai/Kimi-K2.7-Code; temperature 0; one fixed prompt (below). A mapping is correct when at
least 2 of 3 say "same"; non-unanimous and missing votes are listed for adjudication.
Credentials: NRP_API_KEY from the environment or from --env-file (never written anywhere).
Run from hamed-litmine/:   python code/cleanup/vote_sample.py --env-file /path/to/.env
Outputs: outs_v2/cleanup/vote_sample_{items,votes}.csv, vote_sample_summary.json, vote_models.json;
responses cached in vote_cache.jsonl (reruns resume).

--mode edges (added Dec 9, 2026): the same voters judge whether extracted drug-target links are stated in the
abstracts they came from (link precision). No extraction is rerun: each per-model network file
(outs/networks/<model>_drug_target_network.graphml) stores the PMIDs behind every edge, and the abstracts are read
from data/inhibitor_query_12172025.medline.
  --pool consensus   links of the consensus network as reported (760,743 edges, names as the models wrote them)
  --pool pathway     links that reach the pathway and feed the ranking (outs_v2/overlay/overlay_drug_target_hits.csv;
                     ChEBI/HGNC names, traced back to the written names with outs_v2/cleanup/*_dictionary_v2.csv)
N links are drawn with the fixed seed; for each, up to 3 abstracts (those cited by the most models first).
Judges: --judges (default glm-5, deepseek-v4-flash, gemma, qwen3-small: the NRP models answering on Dec 9, 2026;
gpt-oss and kimi were down). A (link, abstract) is supported when more than half of the judges say yes (ties are
undecided); a link is supported when at least one of its abstracts is. Each response records the full model name. Run from hamed-litmine/:
  python code/cleanup/vote_sample.py --mode edges --pool consensus --dry-run       (sample and abstracts only)
  python code/cleanup/vote_sample.py --mode edges --pool consensus --env-file /path/to/.env
Outputs: outs_v2/cleanup/edge_vote_{items,votes}_<pool>.csv, edge_vote_abstracts_<pool>.jsonl,
edge_vote_summary_<pool>.json; responses cached in edge_vote_cache_<pool>.jsonl."""
import argparse, csv, html, json, math, os, random, re, sys, time, urllib.request, urllib.error
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cleanup_common import norm
O = "outs_v2/cleanup"; SEED = 20261111; N = 200
MODELS = ["gpt-oss", "glm-5", "kimi"]
SYSTEM = ("You are a careful pharmacologist and molecular biologist. You judge whether two names refer to the "
          "same entity. Use only well-established knowledge; never guess. Reply with ONLY one JSON object.")
def prompt(kind, name, ref):
    what = "drug or chemical substance" if kind == "drug" else "human gene or its protein product"
    return (f'Name found in a biomedical abstract: "{name}"\n'
            f"Reference entry it was mapped to ({'ChEBI' if kind == 'drug' else 'HGNC'}): {ref}\n"
            f"Question: do the name and the reference entry refer to the same {what}? Salt forms, "
            "stereoisomers and spelling variants of one drug count as the same drug; different members of a "
            "gene family count as different genes.\n"
            'Return JSON: {"same": "yes" | "no" | "unsure", "reason": "<one sentence>"}')
def env_key(path):
    k = os.environ.get("NRP_API_KEY")
    if not k and path and os.path.exists(path):
        for l in open(path):
            m = re.match(r"\s*(?:export\s+)?NRP_API_KEY\s*=\s*['\"]?([^'\"\s]+)", l)
            if m: k = m.group(1)
    if not k: raise SystemExit("NRP_API_KEY not set (environment or --env-file)")
    return k
HOST = os.environ.get("NRP_HOST", "https://ellm.nrp-nautilus.io/v1").rstrip("/")
def call(key, path, body=None, timeout=180):
    req = urllib.request.Request(HOST + path, data=json.dumps(body).encode() if body else None,
                                 headers={"Authorization": f"Bearer {key}", "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r: return json.load(r)
def ask(key, model, user, system=SYSTEM, field="same", meta=None, max_tokens=2000):
    for attempt in range(4):
        try:
            d = call(key, "/chat/completions", {"model": model, "temperature": 0, "max_tokens": max_tokens,
                     "messages": [{"role": "system", "content": system}, {"role": "user", "content": user}]})
            if meta is not None: meta["served_by"] = d.get("model", "")        # the full model name behind the NRP alias
            msg = d["choices"][0]["message"]; txt = (msg.get("content") or msg.get("reasoning_content") or msg.get("reasoning") or "")
            m = re.search(r"\{.*\}", txt, re.S)
            v = json.loads(m.group(0)) if m else {}
            s = str(v.get(field, "")).lower()
            why = v.get("reason", "") if field == "same" else (v.get("reason", "") + (" | evidence: " + str(v["evidence"]) if v.get("evidence") else ""))
            return (s if s in ("yes", "no", "unsure") else "missing"), why, txt[:500]
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, KeyError) as e:
            err = str(e); time.sleep(5 * (attempt + 1))
    return "missing", "", "error: " + err
def wilson(k, n, z=1.96):
    if n == 0: return (0, 0)
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return (round(100*(c-h), 1), round(100*(c+h), 1))

# ================================================================ --mode edges: is each link stated in its abstract?
MODEL_NETS = ["Llama-3.1-8B-Instruct", "Qwen-Qwen2.5-7B-Instruct", "google-gemma-2-9b-it", "google_gemma-2b-it",
              "mistralai-Mistral-7B-Instruct-v0.3", "mistralai_Mistral-7B-Instruct-v0.2"]     # the six extraction models
MEDLINE = "data/inhibitor_query_12172025.medline"; MAX_ABS = 3
SYSTEM_EDGE = ("You are a careful pharmacologist and molecular biologist. You judge whether a PubMed abstract states "
               "a relationship between a given drug and a given molecular target. Use only the abstract; do not fill "
               "gaps with outside knowledge. Reply with ONLY one JSON object.")
def prompt_edge(drug, drug_written, target, target_written, pmid, title, abstract):
    return (f'Drug: "{drug}" (written in the extraction as: {drug_written})\n'
            f'Target: "{target}" (written in the extraction as: {target_written})\n'
            f"PubMed abstract (PMID {pmid}):\nTitle: {title}\n{abstract}\n\n"
            "Question: does this abstract state or report that this drug acts on this target, for example inhibits, "
            "activates, binds, blocks, or changes its activity or expression? Answer \"yes\" only if the abstract itself "
            "links this drug to this target. Answer \"no\" if it mentions both without linking them, links the drug to a "
            "different target, or links a different drug to this target. A drug class or a protein family counts only "
            "if the abstract links that class or family as written.\n"
            'Return JSON: {"supported": "yes" | "no" | "unsure", "evidence": "<the phrase from the abstract, or empty>", '
            '"reason": "<one sentence>"}')
def nk(s): return re.sub(r"\s+", " ", re.sub(r"[\x00-\x1f\x7f]", "", str(s).lower())).strip()
def graph_edges(path, wanted):
    """Stream one per-model network file; yield (source, target, [pmids]) for edges whose key test passes."""
    keyid = None; src = tgt = None
    for line in open(path, encoding="utf-8"):
        if keyid is None and 'attr.name="pmids"' in line: keyid = re.search(r'id="([^"]+)"', line).group(1)
        s = line.lstrip()
        if s.startswith("<edge "):
            m = re.search(r'source="([^"]*)" target="([^"]*)"', s); src, tgt = (m.group(1), m.group(2)) if m else (None, None)
        elif src is not None and keyid and f'<data key="{keyid}">' in s:
            a_, b_ = html.unescape(src), html.unescape(tgt)
            if wanted(a_, b_):
                p = re.search(r">(.*?)</data>", s); yield a_, b_, [x.strip() for x in re.split(r"[|,]", p.group(1) if p else "") if x.strip()]
            src = None
def read_abstracts(pmids):
    out, cur, field, rec = {}, None, None, {}
    def flush():
        if cur in pmids: out[cur] = {"title": " ".join(rec.get("TI", [])), "abstract": " ".join(rec.get("AB", [])),
                                     "date": " ".join(rec.get("DP", []))}
    for line in open(MEDLINE, encoding="utf-8", errors="replace"):
        if line.startswith("PMID- "):
            flush(); cur, rec, field = line[6:].strip(), {}, None
        elif cur in pmids:
            if line[:4].strip() and line[4:6] == "- ": field = line[:4].strip(); rec.setdefault(field, []).append(line[6:].strip())
            elif line.startswith("      ") and field: rec[field].append(line.strip())
    flush(); return out
def run_edges(a):
    J = [m.strip() for m in a.judges.split(",") if m.strip()]           # judge panel (NRP names)
    rnd = random.Random(a.seed); P = a.pool; base = f"{O}/edge_vote_%s_{P}{a.tag}"
    csv.field_size_limit(10**9)
    if a.recompute:                                                     # offline: every number below comes from the three
        rows = []                                                       # files this mode reads, with no model called
        items, ids = {}, []
        for r in csv.DictReader(open(base % "items" + ".csv", encoding="utf-8")):
            i = int(r["link"])
            it = items.setdefault(i, {"drug": r["drug"], "target": r["target"], "models": [""] * int(r["n_models"]),
                                      "drug_written": {r["drug_written"]}, "target_written": {r["target_written"]},
                                      "pmids": [], "n_pmids": int(r["n_pmids"])})
            if r["pmid"]: it["pmids"].append(r["pmid"])
        ids = sorted(items); items = [items[i] for i in ids]
        ab = {json.loads(l)["pmid"]: json.loads(l) for l in open(base % "abstracts" + ".jsonl", encoding="utf-8")}
        print(f"recompute ({P}): {len(items)} links, {sum(len(it['pmids']) for it in items)} (link, abstract) items, "
              f"{len(ab)} abstracts, read from {base % '{items,abstracts,cache}'}")
        return score_edges(a, J, P, base, items, ids, ab)
    hg = {r["symbol"]: r["name"] for r in csv.DictReader(open("data/reference/hgnc_complete_set.txt", encoding="utf-8"), delimiter="\t")}
    if P == "consensus":
        rows = [(r["drug"], r["target"], r["drug_key"], r["target_key"], r["models"])
                for r in csv.DictReader(open("outs/networks/consensus_edges_mc2_freq1.csv", encoding="utf-8"))]
        sample = rnd.sample(rows, min(a.n, len(rows)))
        want = {(nk(dk), nk(tk)): i for i, (_, _, dk, tk, _) in enumerate(sample)}
        def match(s, t): return want.get((nk(s), nk(t)))
        items = [{"drug": d, "target": t, "models": m.split("|"), "drug_written": set(), "target_written": set()} for d, t, _, _, m in sample]
    else:
        rows = list(csv.DictReader(open("outs_v2/overlay/overlay_drug_target_hits.csv", encoding="utf-8")))
        sample = rnd.sample(rows, min(a.n, len(rows)))
        disp = {}                                                        # structure key -> display name (as in the overlay)
        for l in open("outs_v2/cleanup/drug_display_names.tsv", encoding="utf-8"):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 2: disp[p[0]] = p[1]
        sd = {nk(r["drug"]) for r in sample}; st = {r["target"].upper() for r in sample}
        raw_d = {}                                                       # written name -> display name (sampled drugs only)
        for r in csv.DictReader(open("outs_v2/cleanup/drug_dictionary_v2.csv", encoding="utf-8")):
            c = r["canonical"]; dn = nk(disp.get(r["structure_key"]) or c) if c else ""
            if dn in sd: raw_d.setdefault(nk(r["name"]), set()).add(dn)
        raw_t = {}                                                       # written name -> HGNC symbols (sampled targets only)
        for r in csv.DictReader(open("outs_v2/cleanup/target_dictionary_v2.csv", encoding="utf-8")):
            gs = {g.upper() for g in r["hgnc_symbols"].split("|") if g} & st
            if gs: raw_t.setdefault(nk(r["name"]), set()).update(gs)
        idx = {(nk(r["drug"]), r["target"].upper()): i for i, r in enumerate(sample)}
        def match(s, t):
            for d in raw_d.get(nk(s), ()):
                for g in raw_t.get(nk(t), ()):
                    if (d, g) in idx: return idx[(d, g)]
        items = [{"drug": r["drug"], "target": f'{r["target"]} ({hg.get(r["target"].upper(), "")})', "models": [],
                  "drug_written": set(), "target_written": set()} for r in sample]
    cite = [dict() for _ in items]                                       # per link: pmid -> set of models citing it
    t0 = time.time()
    for m in MODEL_NETS:
        for s, t, pm in graph_edges(f"outs/networks/{m}_drug_target_network.graphml", lambda s, t: match(s, t) is not None):
            i = match(s, t); items[i]["drug_written"].add(s); items[i]["target_written"].add(t)
            if P == "pathway" and m not in items[i]["models"]: items[i]["models"].append(m)
            for p in pm: cite[i].setdefault(p, set()).add(m)
        print(f"  {m}: scanned ({time.time()-t0:.0f}s)", flush=True)
    chosen = []
    for i, it in enumerate(items):
        ps = list(cite[i]); rnd.shuffle(ps); ps.sort(key=lambda p: -len(cite[i][p]))
        it["pmids"] = ps[:MAX_ABS]; it["n_pmids"] = len(ps); chosen += it["pmids"]
    ab = read_abstracts(set(chosen)); print(f"  abstracts found: {len(ab)} of {len(set(chosen))} ({time.time()-t0:.0f}s)", flush=True)
    with open(base % "items" + ".csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["link", "drug", "target", "n_models", "n_pmids", "pmid", "models_citing_pmid", "in_medline", "drug_written", "target_written"])
        for i, it in enumerate(items):
            for p in it["pmids"] or [""]:
                w.writerow([i, it["drug"], it["target"], len(it["models"]), it["n_pmids"], p, len(cite[i].get(p, ())), p in ab,
                            "; ".join(sorted(it["drug_written"])), "; ".join(sorted(it["target_written"]))])
    with open(base % "abstracts" + ".jsonl", "w", encoding="utf-8") as f:
        for p in sorted(set(chosen)):
            if p in ab: f.write(json.dumps({"pmid": p, **ab[p]}) + "\n")
    nolink = sum(not it["pmids"] for it in items)
    print(f"sample ({P}): {len(items)} links of {len(rows):,}; {sum(len(it['pmids']) for it in items)} (link, abstract) items; "
          f"links with no PMID found: {nolink}")
    if a.dry_run: print("dry run: sample and abstracts written, no calls made"); return
    key = env_key(a.env_file); cfile = base % "cache" + ".jsonl"; cache = {}
    if os.path.exists(cfile):                                          # votes that did not come back (service error, or
        for l in open(cfile):                                          # a rerun retries them
            d = json.loads(l)
            if d["vote"] != "missing": cache[(d["model"], d["link"], d["pmid"])] = d
    import threading
    from concurrent.futures import ThreadPoolExecutor, as_completed
    todo = [(i, p, m) for i, it in enumerate(items) for p in it["pmids"] if p in ab for m in J if (m, i, p) not in cache]
    lock = threading.Lock(); done = [0]
    def one(t):
        i, p, m = t; it = items[i]
        u = prompt_edge(it["drug"], "; ".join(sorted(it["drug_written"])), it["target"], "; ".join(sorted(it["target_written"])),
                        p, ab[p]["title"], ab[p]["abstract"] or "(no abstract; title only)")
        meta = {}; v, why, raw = ask(key, m, u, SYSTEM_EDGE, "supported", meta, a.max_tokens)
        d = {"model": m, "served_by": meta.get("served_by", ""), "link": i, "pmid": p, "vote": v, "reason": why, "raw": raw}
        with lock:
            if v != "missing": cache[(m, i, p)] = d
            else: failed[0] += 1
            cf.write(json.dumps(d) + "\n"); cf.flush(); done[0] += 1
            if done[0] % 30 == 0: print(f"{done[0]}/{len(todo)} calls ({failed[0]} with no vote, retried on the next run)", flush=True)
    failed = [0]
    with open(cfile, "a") as cf, ThreadPoolExecutor(a.workers) as ex:
        for f in as_completed([ex.submit(one, t) for t in todo]): f.result()
    return score_edges(a, J, P, base, items, list(range(len(items))), ab, failed[0])

def score_edges(a, J, P, base, items, ids, ab, failed=0):
    """Verdicts and summary from the stored responses only; no model is called here."""
    cache = {}
    for l in open(base % "cache" + ".jsonl", encoding="utf-8"):
        d = json.loads(l)
        if d["vote"] != "missing": cache[(d["model"], d["link"], d["pmid"])] = d
    rows_out, link_v = [], []
    for i, it in zip(ids, items):
        per = []
        for p in it["pmids"]:
            if p not in ab: continue
            vs = [cache.get((m, i, p), {"vote": "missing"})["vote"] for m in J]; y, n_ = vs.count("yes"), vs.count("no")
            v = "supported" if y > len(J) / 2 else "not supported" if n_ > len(J) / 2 else "undecided"; per.append(v)   # majority of the panel
            rows_out.append([i, it["drug"], it["target"], p] + vs + [v, "unanimous" if len(set(vs)) == 1 else "adjudicate"])
        link_v.append("supported" if "supported" in per else "not supported" if per and all(x == "not supported" for x in per)
                      else "undecided" if per else "no abstract")
    with open(base % "votes" + ".csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["link", "drug", "target", "pmid"] + J + ["majority", "agreement"]); w.writerows(rows_out)
    judged = [v for v in link_v if v != "no abstract"]; k = judged.count("supported")
    S = {"pool": P, "seed": a.seed, "judges": J, "served_by": {m: sorted({d.get("served_by", "") for (mm, _, _), d in cache.items() if mm == m} - {""}) for m in J},
         "rule": "supported when more than half of the judges say yes; a link is supported when at least one of its abstracts is", "date": time.strftime("%F"), "links_sampled": len(items),
         "links_judged": len(judged), "supported": k, "not_supported": judged.count("not supported"), "undecided": judged.count("undecided"),
         "precision_pct": round(100 * k / len(judged), 1) if judged else None, "ci95_pct": wilson(k, len(judged)),
         "abstract_items": len(rows_out), "abstract_items_supported": sum(r[-2] == "supported" for r in rows_out),
         "abstract_items_to_adjudicate": sum(r[-1] == "adjudicate" for r in rows_out)}
    S["calls_failed_this_run"] = failed
    S["votes_missing"] = sum(1 for i, it in zip(ids, items) for p in it["pmids"] if p in ab for m in J if (m, i, p) not in cache)
    if failed: print(f"WARNING: {failed} calls failed (service errors); rerun the same command to retry them")
    json.dump(S, open(base % "summary" + ".json", "w"), indent=1); print(json.dumps(S, indent=1))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--env-file"); ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--workers", type=int, default=6, help="parallel requests to NRP")
    ap.add_argument("--seed", type=int, default=SEED, help="sample seed (20261111 = first sample)")
    ap.add_argument("--tag", default="", help="suffix for output files, e.g. _s2 for a second sample")
    ap.add_argument("--mode", choices=["names", "edges"], default="names", help="names: name mappings (default); edges: link precision")
    ap.add_argument("--pool", choices=["consensus", "pathway"], default="consensus", help="edges mode: which links to sample")
    ap.add_argument("--n", type=int, default=N, help="edges mode: number of links")
    ap.add_argument("--recompute", action="store_true",
                    help="edges mode: rebuild the verdicts and the summary from the stored responses, calling no model. "
                         "Needs only edge_vote_{items,abstracts,cache}_<pool>.csv/.jsonl, so the reported numbers can be "
                         "checked without network access, an API key, or the extraction outputs.")
    ap.add_argument("--max-tokens", type=int, default=4000, dest="max_tokens",
                    help="edges mode: reply budget; reasoning models need room to think before the JSON (2000 truncated 107 of them)")
    ap.add_argument("--judges", default="glm-5,deepseek-v4-flash,gemma,qwen3-small",
                    help="edges mode: comma-separated NRP model names (panel of Dec 9, 2026; add gpt-oss,kimi when available)")
    a = ap.parse_args(); SEED = a.seed; T = a.tag
    if a.mode == "edges": run_edges(a); raise SystemExit
    hg = {r["symbol"]: r["name"] for r in csv.DictReader(open(os.path.join(os.path.dirname(__file__),
          "../../data/reference/hgnc_complete_set.txt"), encoding="utf-8"), delimiter="\t")}
    def pool(fn, scope_col, ref):
        rows = [r for r in csv.DictReader(open(f"{O}/{fn}")) if r[scope_col] == "True" and r["direct"] == "False"]
        seen, out = set(), []
        for r in sorted(rows, key=lambda r: r["name"]):
            k = norm(r["name"])
            if k not in seen: seen.add(k); out.append((r["name"], ref(r)))
        return out
    drugs = pool("vote_scope_drugs.csv", "in_top500", lambda r: f'{r["chebi_entry_name"]} (used in this study as "{r["mapped_to"]}")')
    tgts = pool("vote_scope_targets.csv", "pathway_gene",
                lambda r: "; ".join(f"{g} ({hg.get(g, '')})" for g in r["mapped_to"].split("|")))
    rnd = random.Random(SEED)
    items = [("drug",) + x for x in rnd.sample(drugs, min(N, len(drugs)))] + [("target",) + x for x in rnd.sample(tgts, min(N, len(tgts)))]
    with open(f"{O}/vote_sample_items{T}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["kind", "name", "reference"]); w.writerows(items)
    print(f"sample: {sum(i[0]=='drug' for i in items)} drugs (of {len(drugs)}), {sum(i[0]=='target' for i in items)} targets (of {len(tgts)})")
    if a.dry_run: print("dry run: sample written, no calls made"); raise SystemExit
    key = env_key(a.env_file)
    try: json.dump(call(key, "/models"), open(f"{O}/vote_models{T}.json", "w"), indent=1)   # records what the aliases point to
    except Exception as e: print("could not list models:", e)
    cache = {}
    if os.path.exists(f"{O}/vote_cache{T}.jsonl"):
        for l in open(f"{O}/vote_cache{T}.jsonl"): d = json.loads(l); cache[(d["model"], d["kind"], d["name"])] = d
    import threading
    from concurrent.futures import ThreadPoolExecutor, as_completed
    todo = [(kind, name, ref, m) for kind, name, ref in items for m in MODELS if (m, kind, name) not in cache]
    lock = threading.Lock(); done = [0]
    def one(t):
        kind, name, ref, m = t
        v, why, raw = ask(key, m, prompt(kind, name, ref))
        d = {"model": m, "kind": kind, "name": name, "vote": v, "reason": why, "raw": raw}
        with lock:
            cache[(m, kind, name)] = d; cf.write(json.dumps(d) + "\n"); cf.flush(); done[0] += 1
            if done[0] % 30 == 0: print(f"{done[0]}/{len(todo)} calls", flush=True)
    with open(f"{O}/vote_cache{T}.jsonl", "a") as cf, ThreadPoolExecutor(a.workers) as ex:   # parallel; order does not
        for f in as_completed([ex.submit(one, t) for t in todo]): f.result()            # affect any vote (temp 0)
    rows, S = [], {"seed": SEED, "models": MODELS, "date": time.strftime("%F")}
    for kind, name, ref in items:
        vs = [cache[(m, kind, name)]["vote"] for m in MODELS]
        yes, no = vs.count("yes"), vs.count("no")
        verdict = "correct" if yes >= 2 else "incorrect" if no >= 2 else "undecided"
        rows.append([kind, name, ref] + vs + [verdict, "unanimous" if len(set(vs)) == 1 else "adjudicate"])
    with open(f"{O}/vote_sample_votes{T}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["kind", "name", "reference"] + MODELS + ["majority", "agreement"]); w.writerows(rows)
    for kind in ("drug", "target"):
        rs = [r for r in rows if r[0] == kind]; k = sum(r[6] == "correct" for r in rs)
        S[kind] = {"n": len(rs), "correct": k, "incorrect": sum(r[6] == "incorrect" for r in rs),
                   "undecided": sum(r[6] == "undecided" for r in rs), "to_adjudicate": sum(r[7] == "adjudicate" for r in rs),
                   "accuracy_pct": round(100 * k / len(rs), 1) if rs else None, "ci95_pct": wilson(k, len(rs))}
    json.dump(S, open(f"{O}/vote_sample_summary{T}.json", "w"), indent=1); print(json.dumps(S, indent=1))
