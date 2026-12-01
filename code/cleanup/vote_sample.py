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
responses cached in vote_cache.jsonl (reruns resume)."""
import argparse, csv, json, math, os, random, re, sys, time, urllib.request, urllib.error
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
def ask(key, model, user):
    for attempt in range(4):
        try:
            d = call(key, "/chat/completions", {"model": model, "temperature": 0, "max_tokens": 2000,
                     "messages": [{"role": "system", "content": SYSTEM}, {"role": "user", "content": user}]})
            msg = d["choices"][0]["message"]; txt = (msg.get("content") or msg.get("reasoning_content") or msg.get("reasoning") or "")
            m = re.search(r"\{.*\}", txt, re.S)
            v = json.loads(m.group(0)) if m else {}
            s = str(v.get("same", "")).lower()
            return (s if s in ("yes", "no", "unsure") else "missing"), v.get("reason", ""), txt[:500]
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, KeyError) as e:
            err = str(e); time.sleep(5 * (attempt + 1))
    return "missing", "", "error: " + err
def wilson(k, n, z=1.96):
    if n == 0: return (0, 0)
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return (round(100*(c-h), 1), round(100*(c+h), 1))
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--env-file"); ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--workers", type=int, default=6, help="parallel requests to NRP")
    ap.add_argument("--seed", type=int, default=SEED, help="sample seed (20261111 = first sample)")
    ap.add_argument("--tag", default="", help="suffix for output files, e.g. _s2 for a second sample")
    a = ap.parse_args(); SEED = a.seed; T = a.tag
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
