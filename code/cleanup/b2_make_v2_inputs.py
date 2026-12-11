#!/usr/bin/env python3
"""Build the cleaned (v2) inputs for the rerun.  Run from hamed-litmine/:
    python code/cleanup/b2_make_v2_inputs.py [--out outs_v2] [--sample N]
1. Consensus network v2 from the six per-model edge files (outs/networks/*_edges.csv):
   drug names -> canonical ChEBI drug (drug_names.py; names not kept as a drug are dropped);
   target names -> HGNC symbol (gene_names.py); targets that are not identified genes keep the v1
   normalized name (lowercase, whitespace collapsed), so they can never match a pathway gene by accident.
   Edges are re-aggregated after renaming (models united, frequencies summed) and kept if >= 2 models.
   Check: the same aggregation without renaming must reproduce the v1 consensus (760,743 edges).
2. Trial records v2 (data/processed-nct-2496.pkl): drug names collected exactly as in
   drug-comb-verifications.ipynb, then mapped to canonical drugs (combinations split into their parts).
3. Dictionaries of every drug and target name seen, with their resolution, plus a summary JSON.
--sample N uses only the first N rows of each model file (smoke test)."""
import argparse, collections, csv, json, os, pickle, re, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from drug_names import resolve, release, canonical, load_display, _DISPLAY
from gene_names import genes
csv.field_size_limit(10**9)
ap = argparse.ArgumentParser(); ap.add_argument("--out", default="outs_v2"); ap.add_argument("--sample", type=int, default=0)
A = ap.parse_args(); O = A.out; os.makedirs(O + "/networks", exist_ok=True); os.makedirs(O + "/inputs", exist_ok=True)
os.makedirs(O + "/cleanup", exist_ok=True)
MODELS = ["Llama-3.1-8B-Instruct", "Qwen-Qwen2.5-7B-Instruct", "google-gemma-2-9b-it", "google_gemma-2b-it",
          "mistralai-Mistral-7B-Instruct-v0.3", "mistralai_Mistral-7B-Instruct-v0.2"]
def norm_key(s):          # identical to consensus-network.ipynb
    s = s.lower(); s = re.sub(r"[\x00-\x1f\x7f]", "", s); return re.sub(r"\s+", " ", s).strip()
t0 = time.time()
# Pass 1: display name per drug structure = the most frequent spelling of that drug in the literature
# (lowercased, trailing "(abbreviation)" removed; ties alphabetical). ChEBI IDs remain the identity.
spell = collections.defaultdict(collections.Counter)
for m in MODELS:
    for i, r in enumerate(csv.DictReader(open(f"outs/networks/{m}_edges.csv", encoding="utf-8"))):
        if A.sample and i >= A.sample: break
        rr = resolve(r["drug"])
        if rr["canonical"]:
            sp = re.sub(r"\s*\([^()]*\)\s*$", "", r["drug"]).strip().lower() or r["drug"].lower()
            spell[rr["key"]][sp] += 1
    print(f"pass 1 {m} ({time.time()-t0:.0f}s)", flush=True)
DISP = O + "/cleanup/drug_display_names.tsv"
used = {}
for k in sorted(spell, key=lambda k: -sum(spell[k].values())):     # most-mentioned drugs choose first
    name = sorted(spell[k].items(), key=lambda x: (-x[1], x[0]))[0][0]
    if name in used:                                                # never let two structures share a name
        name = next((n for n, _ in sorted(spell[k].items(), key=lambda x: (-x[1], x[0])) if n not in used), k)
    used[name] = k
with open(DISP, "w", encoding="utf-8") as f:
    for name, k in used.items(): f.write(f"{k}\t{name}\n")
_DISPLAY.clear(); load_display(DISP)
v1 = collections.defaultdict(int); v2 = {}; dnames = collections.Counter(); tnames = collections.Counter()
for mi, m in enumerate(MODELS):
    bit = 1 << mi; seen1 = set(); seen2 = set()
    for i, r in enumerate(csv.DictReader(open(f"outs/networks/{m}_edges.csv", encoding="utf-8"))):
        if A.sample and i >= A.sample: break
        d, t, f = r["drug"], r["target"], int(float(r["frequency"] or 0))
        k1 = hash((norm_key(d), norm_key(t)))        # hashed to keep memory low (check only)
        if k1 not in seen1: seen1.add(k1); v1[k1] |= bit
        dnames[d] += 1; tnames[t] += 1
        cd = canonical(d)
        if not cd: continue
        gs = genes(t) or (norm_key(t),)
        for g in gs:
            k2 = (cd, g.lower()); e = v2.setdefault(k2, [0, 0, g])
            e[0] |= bit; e[1] += f
    print(f"{m}: done ({time.time()-t0:.0f}s)", flush=True)
mc = lambda b: bin(b).count("1")
n_v1 = sum(1 for b in v1.values() if mc(b) >= 2)
names = {i: m for i, m in enumerate(MODELS)}
with open(O + "/networks/consensus_edges_v2_mc2.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["drug", "target", "model_count", "total_frequency", "models", "interaction_types", "drug_key", "target_key"])
    n_v2 = 0
    for (d, tk), (b, fr, disp) in v2.items():
        if mc(b) < 2: continue
        n_v2 += 1
        w.writerow([d, disp, mc(b), fr, "|".join(names[i] for i in range(len(MODELS)) if b >> i & 1), "", d, tk])
# trials
EXCL = {'versus','vs','vs.','compared to','compared with','alone','or','alternatively','instead of','prior to','before',
        'followed by','after','replaced by','replacing','not combined with','without','monotherapy','single agent'}
def split_entity(name):   # identical to drug-comb-verifications.ipynb
    parts = re.split(r'[/+,]|\band\b|\bwith\b|\bplus\b|\bor\b|&', name, flags=re.IGNORECASE)
    out = [p.strip().strip('()') for p in parts if len(p.strip().strip('()')) >= 2]
    return out or [name]
# Trial records are not part of the current manuscript and are not released; without them this step is skipped and
# only the network's names go into the dictionaries (the network, its mapping and every later step are unchanged).
TRIALS = "data/processed-nct-2496.pkl"
nct = pickle.load(open(TRIALS, "rb")) if os.path.exists(TRIALS) else []; nct2 = []; trial_names = collections.Counter()
if not nct: print("trial records not found: skipped (not used in the current manuscript)")
for rec in nct:
    if rec is None: nct2.append(None); continue
    raw = [str(x) for x in (rec.get("entities") or []) if isinstance(rec.get("entities"), list)]
    for rel in rec.get("relationships") or []:
        if not isinstance(rel, dict) or str(rel.get("relation", "")).strip().lower() in EXCL: continue
        for fld in ("entity1", "entity2"):
            if rel.get(fld): raw += split_entity(str(rel[fld]))
    canon = []
    for n in raw:
        n = n.strip()
        if len(n) < 2: continue
        trial_names[n] += 1; r = resolve(n)
        if r["canonical"]: canon.append(canonical(n))
        elif r["type"] == "combination": canon += [canonical(p) or p for p in r["parts"]]
    nct2.append({"entities": list(dict.fromkeys(canon)), "relationships": []})
if nct: pickle.dump(nct2, open(O + "/inputs/processed-nct-2496_v2.pkl", "wb"))
# dictionaries
def dump(path, counter, fn, cols):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["name", "occurrences"] + cols)
        for n, c in counter.most_common(): w.writerow([n, c] + fn(n))
dump(O + "/cleanup/drug_dictionary_v2.csv", dnames + trial_names,
     lambda n: [resolve(n)["type"], canonical(n) or "", resolve(n)["chebi_id"] or "", resolve(n)["key"] or "",
                resolve(n)["evidence"], resolve(n).get("matched_as", ""), resolve(n).get("direct", "")],
     ["type", "canonical", "chebi_id", "structure_key", "evidence", "matched_as", "direct_match"])
dump(O + "/cleanup/target_dictionary_v2.csv", tnames, lambda n: ["|".join(genes(n))], ["hgnc_symbols"])
S = {"chebi_release": release(), "sample_rows_per_model": A.sample, "v1_consensus_edges_rebuilt": n_v1,
     "v2_consensus_edges": n_v2, "v2_drugs": len({d for d, _ in v2}),
     "drug_names": len(dnames), "drug_names_by_type": collections.Counter(resolve(n)["type"] for n in dnames),
     "drug_names_kept": sum(1 for n in dnames if resolve(n)["canonical"]),
     "distinct_drugs_kept": len({resolve(n)["key"] for n in dnames if resolve(n)["canonical"]}),
     "display_names_unique": len(set(_DISPLAY.values())) == len(_DISPLAY),
     "target_names": len(tnames), "target_names_mapped_to_genes": sum(1 for n in tnames if genes(n)),
     "trial_names": len(trial_names), "trial_names_by_type": collections.Counter(resolve(n)["type"] for n in trial_names),
     "trial_records_nonnull": sum(r is not None for r in nct2),
     "trial_records_with_2plus_drugs": sum(1 for r in nct2 if r and len(r["entities"]) >= 2)}
json.dump(S, open(O + "/cleanup/b2_summary.json", "w"), indent=1, default=dict)
print(json.dumps(S, indent=1, default=dict)); print(f"total {time.time()-t0:.0f}s")
