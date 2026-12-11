"""StatsTrace recipes: independent recomputation of every number in the manuscript.

Each recipe opens the file closest to the raw data, takes one part of it (columns, rows, keys), and
recomputes the number step by step. Recipes do not read manuscript/numbers.json and do not
call code/viz/make_numbers.py; statstrace.py reruns that script separately and compares both.
Run from hamed-litmine/. Ranked drug-pair names are never returned (patent pending); numbers only.
"""
import collections, csv, functools, itertools, json, math, os, pickle, re, statistics as st, sys
csv.field_size_limit(10**9)

# ---------------------------------------------------------------- formatting (same rules as make_numbers.py)
def fmt(x): return f"{x:,}"
def pct(a, b, d=1): return f"{100*a/b:.{d}f}"
W = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}
def word(x): return W.get(x, fmt(x))

# ---------------------------------------------------------------- registry of recipes
RECIPES = {}   # number id -> {"group", "files", "part", "process", "note"}
GROUPS = {}    # group name -> function returning {id: (text, raw)}

def group(name, files, note=""):
    """files: list of paths; each id gets (part, [process steps])."""
    def deco(fn):
        GROUPS[name] = functools.lru_cache(maxsize=None)(fn)
        for nid, (part, steps) in fn.meta.items():
            RECIPES[nid] = {"group": name, "files": files, "part": part, "process": steps, "note": note}
        return GROUPS[name]
    return deco

def meta(d):
    def deco(fn): fn.meta = d; return fn
    return deco

def compute(nid):
    """Return (text, raw) for one number id."""
    return GROUPS[RECIPES[nid]["group"]]()[nid]

MODELS = [("Llama-3.1-8B", "Llama-3.1-8B-Instruct", "drug_targets_Llama-3.1-8B-Instruct_01312026.json"),
          ("Qwen-2.5-7B", "Qwen-Qwen2.5-7B-Instruct", "drug_targets_Qwen-Qwen2.5-7B-Instruct_02232026.json"),
          ("Gemma-2-9B", "google-gemma-2-9b-it", "drug_targets_google-gemma-2-9b-it_02022026.json"),
          ("Gemma-2B", "google_gemma-2b-it", "drug_targets_google_gemma-2b-it_02102026.json"),
          ("Mistral-7B-v0.3", "mistralai-Mistral-7B-Instruct-v0.3", "drug_targets_mistralai-Mistral-7B-Instruct-v0.3_02202026.json"),
          ("Mistral-7B-v0.2", "mistralai_Mistral-7B-Instruct-v0.2", "drug_targets_mistralai_Mistral-7B-Instruct-v0.2_02122026.json")]
def rows(path): return csv.DictReader(open(path, encoding="utf-8", newline=""))

# ================================================================ 1. Literature corpus and LLM extraction
@group("corpus", ["data/inhibitor_query_12172025.medline"] + [f"outs/{m[2]}" for m in MODELS])
@meta({
 "nRecords": ("lines starting with 'PMID-' in the MEDLINE file",
              ["read the MEDLINE file line by line", "count lines that start with 'PMID-' (one per record)"]),
 "nAbstracts": ("top-level records of each of the six raw LLM output files",
                ["for each of the six model output files, count the records (one [pmid, result] entry per abstract)",
                 "check all six counts are equal", "report that count"]),
})
def g_corpus():
    nrec = sum(1 for l in open("data/inhibitor_query_12172025.medline", errors="ignore") if l.startswith("PMID-"))
    counts = {}
    for lab, key, raw in MODELS:   # pretty-printed JSON list: each record opens with a line "  [" at indent 2
        counts[lab] = sum(1 for l in open("outs/" + raw, encoding="utf-8") if l == "  [\n")
    assert len(set(counts.values())) == 1, counts
    n = counts[MODELS[0][0]]
    return {"nRecords": (fmt(nrec), nrec), "nAbstracts": (fmt(n), n)}

NS = "outs/networks/"
@group("models", [NS + f"{m[1]}_summary.json" for m in MODELS],
       note="The per-model count of noisy responses is kept only in the model summary files written by "
            "code/run_drug_network.py from the raw outputs; this recipe reads those files.")
@meta({
 "noisyMin": ("key n_noisy of each model summary", ["read the six summaries", "take the smallest n_noisy"]),
 "noisyMinModel": ("key n_noisy of each model summary", ["read the six summaries", "name the model with the smallest n_noisy"]),
 "noisyMax": ("key n_noisy of each model summary", ["read the six summaries", "take the largest n_noisy"]),
 "noisyMaxModel": ("key n_noisy of each model summary", ["read the six summaries", "name the model with the largest n_noisy"]),
 "pctNoisyMax": ("keys n_noisy and total_raw", ["largest n_noisy / total_raw x 100, one decimal"]),
})
def g_models():
    S = [(lab, json.load(open(NS + f"{key}_summary.json"))) for lab, key, _ in MODELS]
    lo = min(S, key=lambda x: x[1]["n_noisy"]); hi = max(S, key=lambda x: x[1]["n_noisy"])
    return {"noisyMin": (fmt(lo[1]["n_noisy"]), lo[1]["n_noisy"]), "noisyMinModel": (lo[0], lo[0]),
            "noisyMax": (fmt(hi[1]["n_noisy"]), hi[1]["n_noisy"]), "noisyMaxModel": (hi[0], hi[0]),
            "pctNoisyMax": (pct(hi[1]["n_noisy"], hi[1]["total_raw"]), None)}

@functools.lru_cache(maxsize=None)
def edges_pass():
    """One pass over the six per-model edge files: edges, distinct drug and target names."""
    out = {}; dn = set(); tn = set()
    for lab, key, _ in MODELS:
        n = 0; d = set(); t = set()
        for r in rows(NS + f"{key}_edges.csv"):
            n += 1; d.add(r["drug"]); t.add(r["target"])
        out[lab] = {"edges": n}; dn |= d; tn |= t
    return out, dn, tn

@functools.lru_cache(maxsize=None)
def nodes_pass():
    out = {}
    for lab, key, _ in MODELS:
        c = collections.Counter(r["node_type"] for r in rows(NS + f"{key}_nodes.csv")); out[lab] = c
    return out

_S1 = {}
for _lab, _, _ in MODELS:
    _S1[f"S1:{_lab}:drugs"] = ("rows with node_type = drug in the model's nodes file", ["count drug nodes"])
    _S1[f"S1:{_lab}:targets"] = ("rows with node_type = target in the model's nodes file", ["count target nodes"])
    _S1[f"S1:{_lab}:edges"] = ("all rows of the model's edges file", ["count edges (one row per drug-target edge)"])
    _S1[f"S1:{_lab}:outdeg"] = ("edges / drug nodes", ["mean out-degree = edges / drug nodes, two decimals"])
    _S1[f"S1:{_lab}:indeg"] = ("edges / target nodes", ["mean in-degree = edges / target nodes, two decimals"])
@group("networks", [NS + f"{m[1]}_edges.csv" for m in MODELS] + [NS + f"{m[1]}_nodes.csv" for m in MODELS])
@meta({"edgesMin": ("all rows of each model's edges file", ["count rows in each of the six edge files", "take the smallest"]),
       "edgesMinModel": ("all rows of each model's edges file", ["count rows in each edge file", "name the model with the fewest"]),
       "edgesMax": ("all rows of each model's edges file", ["count rows in each edge file", "take the largest"]),
       "edgesMaxModel": ("all rows of each model's edges file", ["count rows in each edge file", "name the model with the most"]),
       **_S1})
def g_networks():
    E, _, _ = edges_pass(); N = nodes_pass(); out = {}
    lo = min(E, key=lambda m: E[m]["edges"]); hi = max(E, key=lambda m: E[m]["edges"])
    out.update(edgesMin=(fmt(E[lo]["edges"]), E[lo]["edges"]), edgesMinModel=(lo, lo),
               edgesMax=(fmt(E[hi]["edges"]), E[hi]["edges"]), edgesMaxModel=(hi, hi))
    for lab in E:
        e, d, t = E[lab]["edges"], N[lab]["drug"], N[lab]["target"]
        out[f"S1:{lab}:drugs"] = (fmt(d), d); out[f"S1:{lab}:targets"] = (fmt(t), t)
        out[f"S1:{lab}:edges"] = (fmt(e), e)
        out[f"S1:{lab}:outdeg"] = (f"{e/d:.2f}", e/d); out[f"S1:{lab}:indeg"] = (f"{e/t:.2f}", e/t)
    return out

CE = NS + "consensus_edges_mc2_freq1.csv"
_mc = {f"nMc{w}": (f"rows with model_count = {k}", [f"count rows with model_count = {k}"]) for k, w in
       ((2, "Two"), (3, "Three"), (4, "Four"), (5, "Five"), (6, "Six"))}
_mc.update({f"pctMc{w}": (f"rows with model_count = {k}", [f"rows with model_count = {k} / all rows x 100, one decimal"])
            for k, w in ((2, "Two"), (3, "Three"), (4, "Four"), (5, "Five"), (6, "Six"))})
@group("consensus", [CE, NS + "consensus_drugs_mc2_freq1.csv", NS + "consensus_targets_mc2_freq1.csv", NS + "Llama-3.1-8B-Instruct_edges.csv"],
       note="A name used both as a drug and as a target is one node in the consensus graph (consensus-network.ipynb) and is "
            "counted once, in the role seen first; so drug and target node counts are below the distinct drug_key and target_key counts.")
@meta({"nConsensusEdges": ("all rows (one per drug-target edge reported by at least two models)", ["count rows"]),
       "nConsensusDrugNames": ("rows of consensus_drugs_mc2_freq1.csv (drug nodes of the consensus graph)",
                               ["count drug nodes", "check: drug + target nodes = distinct names in drug_key or target_key of the edge file"]),
       "nConsensusTargetNames": ("rows of consensus_targets_mc2_freq1.csv (target nodes)",
                                 ["count target nodes", "check as above"]),
       "pctFewerEdges": ("row counts of the consensus file and of the largest per-model edge file",
                         ["(largest per-model edges - consensus edges) / largest per-model edges x 100"]),
       "S1:Consensus:drugs": ("rows of consensus_drugs_mc2_freq1.csv", ["count drug nodes"]),
       "S1:Consensus:targets": ("rows of consensus_targets_mc2_freq1.csv", ["count target nodes"]),
       "S1:Consensus:edges": ("all rows", ["count rows"]),
       "S1:Consensus:outdeg": ("edges / distinct drugs", ["edges / distinct drug_key, two decimals"]),
       "S1:Consensus:indeg": ("edges / distinct targets", ["edges / distinct target_key, two decimals"]),
       **_mc})
def g_consensus():
    n = 0; d = set(); t = set(); mc = collections.Counter()
    for r in rows(CE):
        n += 1; d.add(r["drug_key"]); t.add(r["target_key"]); mc[int(r["model_count"])] += 1
    E, _, _ = edges_pass(); emax = max(v["edges"] for v in E.values())
    nd = sum(1 for _ in rows(NS + "consensus_drugs_mc2_freq1.csv")); nt = sum(1 for _ in rows(NS + "consensus_targets_mc2_freq1.csv"))
    assert nd + nt == len(d | t), (nd, nt, len(d | t))
    both = Info(f"{len(d & t):,} names occur both as drug and as target; distinct drug_key {len(d):,}, target_key {len(t):,}")
    out = {"nConsensusEdges": (fmt(n), n), "nConsensusDrugNames": (fmt(nd), both),
           "nConsensusTargetNames": (fmt(nt), both), "pctFewerEdges": (pct(emax - n, emax), None),
           "S1:Consensus:drugs": (fmt(nd), both), "S1:Consensus:targets": (fmt(nt), both),
           "S1:Consensus:edges": (fmt(n), n), "S1:Consensus:outdeg": (f"{n/nd:.2f}", None),
           "S1:Consensus:indeg": (f"{n/nt:.2f}", None)}
    for k, w in ((2, "Two"), (3, "Three"), (4, "Four"), (5, "Five"), (6, "Six")):
        out[f"nMc{w}"] = (fmt(mc[k]), mc[k]); out[f"pctMc{w}"] = (pct(mc[k], n), None)
    return out

# ================================================================ 2. Clinical trial extraction (Phi-3.5-mini-instruct output)
@group("trials", ["data/extracted_nct_descriptions.json", "data/processed-nct-2496.pkl"])
@meta({"nTrialDesc": ("all entries of the descriptions file", ["count trial descriptions retrieved"]),
       "nTrialProcessed": ("all records of the trial pickle", ["count records the model returned"]),
       "nTrialNoOutput": ("both files", ["descriptions - records in the pickle"]),
       "nTrialStructured": ("non-empty records of the pickle", ["count records that are not None"]),
       "nTrialWithDrug": ("field entities", ["count records with at least one entity (drug name)"]),
       "nTrialWithCombo": ("field relationships", ["count records with at least one relationship (combination)"]),
       "nTrialRelations": ("field relationships", ["sum the number of relationships over all records"]),
       "nTrialRelationsEmpty": ("fields entity1, entity2 of each relationship", ["count relationships with an empty entity1 or entity2"]),
       "nTrialRelationsValid": ("relationships", ["all relationships - those with an empty side"]),
       "nTrialEntityNames": ("field entities", ["lowercase and trim every entity name", "count distinct non-empty names"])})
def g_trials():
    desc = json.load(open("data/extracted_nct_descriptions.json")); P = pickle.load(open("data/processed-nct-2496.pkl", "rb"))
    nn = [x for x in P if x]
    rels = [x for r in nn if r.get("relationships") for x in r["relationships"]]
    empty = sum(1 for x in rels if not str(x.get("entity1", "")).strip() or not str(x.get("entity2", "")).strip())
    ents = {str(e).lower().strip() for r in nn if r.get("entities") for e in r["entities"]} - {""}
    v = dict(nTrialDesc=len(desc), nTrialProcessed=len(P), nTrialNoOutput=len(desc) - len(P), nTrialStructured=len(nn),
             nTrialWithDrug=sum(1 for x in nn if x.get("entities")), nTrialWithCombo=sum(1 for x in nn if x.get("relationships")),
             nTrialRelations=len(rels), nTrialRelationsEmpty=empty, nTrialRelationsValid=len(rels) - empty, nTrialEntityNames=len(ents))
    return {k: (fmt(x), x) for k, x in v.items()}

# ================================================================ 3. Name cleanup (ChEBI / HGNC) and its validation
CL = "outs_v2/cleanup/"
@group("dictionary", [NS + f"{m[1]}_edges.csv" for m in MODELS] + [CL + "drug_dictionary_v2.csv", CL + "target_dictionary_v2.csv"],
       note="Which names exist comes from the six edge files; how each name was resolved (type, canonical drug, gene "
            "symbols) is read from the dictionaries written by code/cleanup/b2_make_v2_inputs.py (ChEBI release 257).")
@meta({"dictDrugNames": ("column drug of the six edge files", ["collect every distinct drug name across the six files", "count them"]),
       "dictClass": ("those names; column type of drug_dictionary_v2.csv", ["look up each name", "count type = class"]),
       "dictUnresolved": ("those names; column type", ["count type = unresolved"]),
       "dictDrugKept": ("those names; column canonical", ["count names with a canonical drug"]),
       "dictDistinctDrugs": ("those names; column structure_key", ["among kept names, count distinct structure_key"]),
       "dictTargetNames": ("column target of the six edge files", ["collect every distinct target name", "count them"]),
       "dictTargetMapped": ("those names; column hgnc_symbols of target_dictionary_v2.csv", ["count names with at least one HGNC symbol"])})
def g_dictionary():
    _, dn, tn = edges_pass()
    typ = collections.Counter(); kept = 0; keys = set()
    for r in rows(CL + "drug_dictionary_v2.csv"):
        if r["name"] in dn:
            typ[r["type"]] += 1
            if r["canonical"]: kept += 1; keys.add(r["structure_key"])
    mapped = sum(1 for r in rows(CL + "target_dictionary_v2.csv") if r["name"] in tn and r["hgnc_symbols"])
    v = dict(dictDrugNames=len(dn), dictClass=typ["class"], dictUnresolved=typ["unresolved"], dictDrugKept=kept,
             dictDistinctDrugs=len(keys), dictTargetNames=len(tn), dictTargetMapped=mapped)
    return {k: (fmt(x), x) for k, x in v.items()}

@group("noise", ["data/reference/fda-noise-items.txt"])
@meta({
 "noiseItems": ("non-empty lines of the noise list",
                ["read the file line by line (the last line has no trailing newline, so `wc -l` undercounts by one)",
                 "count lines that are not empty"]),
 "noiseDistinct": ("the same lines, normalized as the cleanup code does (code/cleanup/cleanup_common.norm)",
                   ["normalize each non-empty line with cleanup_common.norm", "count distinct normalized terms"]),
})
def g_noise():
    sys.path.insert(0, "code/cleanup")
    from cleanup_common import norm
    L = [l for l in open("data/reference/fda-noise-items.txt", encoding="utf-8", errors="ignore") if l.strip()]
    return {"noiseItems": (fmt(len(L)), len(L)), "noiseDistinct": (fmt(len({norm(l) for l in L})), len({norm(l) for l in L}))}

def wilson(k, n, z=1.96):   # as code/cleanup/vote_sample.py
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return (round(100*(c-h), 1), round(100*(c+h), 1))

def vote_accuracy(votes, adjud, kind):
    dec = {r["name"]: r["decision"] for r in rows(adjud) if r["kind"] == kind}
    rs = [r for r in rows(votes) if r["kind"] == kind]
    ok = sum((dec[r["name"]] if r["agreement"] != "unanimous" else r["majority"]) == "correct" for r in rs)
    return ok, len(rs)

VB = "outs_v2_valfix-before/cleanup/"
_val = {}
for w, k in (("Drug", "drug"), ("Target", "target")):
    s = ["take the rows with kind = %s" % k, "unanimous rows: use the majority verdict; split rows: use the adjudicated decision",
         "accuracy = correct / n x 100, one decimal"]
    _val[f"val{w}One"] = (f"first sample, kind = {k}", s)
    _val[f"val{w}Two"] = (f"fresh sample, kind = {k}", s)
    _val[f"val{w}TwoLo"] = (f"fresh sample, kind = {k}", s[:2] + ["Wilson 95% CI lower bound"])
    _val[f"val{w}TwoHi"] = (f"fresh sample, kind = {k}", s[:2] + ["Wilson 95% CI upper bound"])
for w, k in (("Drug", "drug"), ("Target", "target")):
    s = ["take the fresh-sample rows with kind = %s" % k, "drop rows where any judge's vote is 'missing'"]
    _val[f"val{w}Rated"] = (f"fresh sample votes, kind = {k}", s + ["count the rows"])
    _val[f"val{w}Unan"] = (f"fresh sample votes, kind = {k}", s + ["count rows where all three votes are the same"])
    _val[f"val{w}Kappa"] = (f"fresh sample votes, kind = {k}", s + ["Fleiss' kappa over categories yes/no/unsure, 3 raters, two decimals"])
@group("validation", [VB + "vote_sample_votes.csv", VB + "vote_adjudication.csv", CL + "vote_sample_votes_s2.csv", CL + "vote_adjudication_s2.csv"])
@meta(_val)
def g_validation():
    out = {}
    for w, k in (("Drug", "drug"), ("Target", "target")):
        a, n = vote_accuracy(VB + "vote_sample_votes.csv", VB + "vote_adjudication.csv", k)
        out[f"val{w}One"] = (f"{100*a/n:.1f}", a)
        a, n = vote_accuracy(CL + "vote_sample_votes_s2.csv", CL + "vote_adjudication_s2.csv", k)
        lo, hi = wilson(a, n)
        out[f"val{w}Two"] = (f"{100*a/n:.1f}", a); out[f"val{w}TwoLo"] = (f"{lo:.1f}", lo); out[f"val{w}TwoHi"] = (f"{hi:.1f}", hi)
        v = [(r["gpt-oss"], r["glm-5"], r["kimi"]) for r in rows(CL + "vote_sample_votes_s2.csv") if r["kind"] == k]
        v = [x for x in v if "missing" not in x]; N = len(v)
        cnt = [{c: x.count(c) for c in ("yes", "no", "unsure")} for x in v]
        P = sum((sum(m * m for m in c.values()) - 3) / (3 * 2) for c in cnt) / N
        Pe = sum((sum(c[cat] for c in cnt) / (3 * N)) ** 2 for cat in ("yes", "no", "unsure"))
        kap = (P - Pe) / (1 - Pe)
        un = sum(len(set(x)) == 1 for x in v)
        out[f"val{w}Rated"] = (str(N), N); out[f"val{w}Unan"] = (str(un), un); out[f"val{w}Kappa"] = (f"{kap:.2f}", kap)
    return out

# ================================================================ 4. ER+ pathway (KEGG hsa04915) and its branches
BR = "outs/er_branches/er_branches_all.csv"
ARMS = [("Genomic/Nuclear", "Gen"), ("EGFR/MAPK", "Egfr"), ("PKA/cAMP", "Pka"), ("PI3K/AKT", "Pi"), ("PLCβ/PKC", "Plc"), ("Other", "Other")]
@group("pathway", ["data/hsa04915.xml", BR, "code/er-pathway-branches.ipynb"], note="Genes and relations are counted with the project's own KGML parser (code/kgml_parser.py).")
@meta({"nPathGenes": ("gene entries of the KGML file", ["parse the KGML file with code/kgml_parser.py", "count genes"]),
       "nPathRelations": ("relation elements of the KGML file", ["parse the KGML file", "count relations"]),
       "nBranches": ("all rows of the branch file", ["count downstream branches"]),
       "maxDepth": ("parameter MAX_DEPTH in code/er-pathway-branches.ipynb (search depth limit)", ["read the parameter", "also report the longest branch found (column length)"]),
       "nStartGenes": ("column start_gene", ["count distinct starting genes"]),
       **{f"nArm{nm}": (f"column arm = {a}", [f"count branches in arm {a}", "write as a word if below ten"]) for a, nm in ARMS},
       "nFigGenes": ("column path", ["split each path on ' -> '", "collect distinct nodes", "count those that are genes (not KEGG compounds Cnnnnn)"]),
       "nFigCompounds": ("column path", ["collect distinct nodes", "count KEGG compound ids (Cnnnnn)"]),
       "nFigLinks": ("column path", ["collect distinct consecutive node pairs (links) on all paths", "count them"])})
def g_pathway():
    sys.path.insert(0, "code"); from kgml_parser import KGMLParser
    kp = KGMLParser("data/hsa04915.xml"); kp.parse(); s = kp.summary()
    R = list(rows(BR)); arms = collections.Counter(r["arm"] for r in R)
    nodes = set(); links = set()
    for r in R:
        p = r["path"].split(" -> "); nodes |= set(p); links |= set(zip(p, p[1:]))
    nc = sum(1 for x in nodes if re.match(r"^C\d{5}$", x)); depth = max(int(r["length"]) for r in R)
    out = {"nPathGenes": (str(s["n_genes"]), s["n_genes"]), "nPathRelations": (str(s["n_relations"]), s["n_relations"]),
           "nBranches": (str(len(R)), len(R)), "maxDepth": (str(nb_param("code/er-pathway-branches.ipynb", "MAX_DEPTH")), Info(f"longest branch found: {depth} genes")),
           "nStartGenes": (str(len({r["start_gene"] for r in R})), None),
           "nFigGenes": (str(len(nodes) - nc), None), "nFigCompounds": (word(nc), nc), "nFigLinks": (str(len(links)), None)}
    for a, nm in ARMS: out[f"nArm{nm}"] = (word(arms[a]), arms[a])
    return out

# ================================================================ 5. Drug-target-branch overlay (cleaned names)
TR = "outs_v2/overlay/overlay_triples.csv"
@functools.lru_cache(maxsize=None)
def profiles():
    """Per drug: branches, pathway genes, best model count, summed frequency (triples with model_count >= 2)."""
    P = {}
    for r in rows(TR):
        if int(r["model_count"]) < 2: continue
        p = P.setdefault(r["drug"], {"b": set(), "t": set(), "mc": 0, "f": 0, "n": 0})
        p["b"].add(r["branch"]); p["t"].add(r["target"]); p["mc"] = max(p["mc"], int(r["model_count"]))
        p["f"] += int(r["total_frequency"]); p["n"] += 1
    return P

_cov = {}
for i, L_ in enumerate("ABCDEFGHIJ", 1):
    _cov[f"covBr{L_}"] = ("columns drug, branch", ["keep rows with model_count >= 2", "count distinct branches per drug", f"sort drugs by that count, highest first", f"take position {i}"])
    _cov[f"covDrug{L_}"] = ("columns drug, branch", ["keep rows with model_count >= 2", "count distinct branches per drug", f"check the named drug has the count at position {i}"])
_k = "keep rows with model_count >= 2 (relationships reported by at least two LLMs)"
@group("overlay", [TR])
@meta({"nTriples": ("all rows", [_k, "count drug-target-branch triples"]),
       "nOverlayDrugs": ("column drug", [_k, "count distinct drugs"]),
       "nGenesHit": ("column target", [_k, "count distinct pathway genes reached"]),
       "pctGenesHit": ("column target; and the pathway gene count (data/hsa04915.xml)", [_k, "genes reached / pathway genes x 100, one decimal"]),
       "nOverlayPairs": ("columns drug, target", [_k, "lowercase both names", "count distinct drug-gene pairs"]),
       **_cov})
def g_overlay():
    P = profiles(); genes = set().union(*(p["t"] for p in P.values()))
    npg = compute("nPathGenes")[1]
    pairs = {(d.lower().strip(), t.lower().strip()) for d, p in P.items() for t in p["t"]}
    out = {"nTriples": (fmt(sum(p["n"] for p in P.values())), None), "nOverlayDrugs": (fmt(len(P)), len(P)),
           "nGenesHit": (str(len(genes)), len(genes)), "pctGenesHit": (pct(len(genes), npg), None),
           "nOverlayPairs": (fmt(len(pairs)), len(pairs))}
    cnt = sorted((len(p["b"]) for p in P.values()), reverse=True)
    for i, L_ in enumerate("ABCDEFGHIJ"):
        out[f"covBr{L_}"] = (str(cnt[i]), cnt[i])
        out[f"covDrug{L_}"] = (CheckName(lambda name, i=i: name in P and len(P[name]["b"]) == cnt[i],
                                         f"{cnt[i]} branches; {cnt.count(cnt[i])} drug(s) share that count"), None)
    return out

class Info(str):
    """Extra fact shown with a parameter (not compared)."""

class CheckName:
    """For numbers that are names (top drugs): the recipe checks the paper's name instead of choosing among ties."""
    def __init__(self, test, detail): self.test = test; self.detail = detail

# ================================================================ 6. Complementary pairs, rebuilt from the overlay
CC_NB = "code/combination-candidates.ipynb"   # TOP_N_DRUGS (the executed copy is withheld: its output lists pairs)
def nb_param(path, name):
    for c in json.load(open(path))["cells"]:
        m = re.search(rf"^{name}\s*=\s*(\d+)", "".join(c["source"]), re.M)
        if m: return int(m.group(1))
    raise KeyError(name)

@functools.lru_cache(maxsize=None)
def pair_list():
    """Rebuild the complementary pairs exactly as combination-candidates.ipynb defines them."""
    P = profiles(); top_n = nb_param(CC_NB, "TOP_N_DRUGS")
    order = sorted(sorted(P), key=lambda d: (len(P[d]["b"]), P[d]["mc"], P[d]["f"]), reverse=True)[:top_n]
    out = []
    for a, b in itertools.combinations(order, 2):
        A, B = P[a]["b"], P[b]["b"]
        if A - B and B - A and P[a]["mc"] + P[b]["mc"] >= 4: out.append((a, b))
    return top_n, out

# --- trial precedent, recomputed from the cleaned trial records
V2PKL = "outs_v2/inputs/processed-nct-2496_v2.pkl"
EXCL = {'versus', 'vs', 'vs.', 'compared to', 'compared with', 'alone', 'or', 'alternatively', 'instead of', 'prior to', 'before',
        'followed by', 'after', 'replaced by', 'replacing', 'not combined with', 'without', 'monotherapy', 'single agent'}
def _normv(s): return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9\s]", " ", str(s).lower())).strip()
def _split(name):
    parts = [p.strip().strip("()") for p in re.split(r"[/+,]|\band\b|\bwith\b|\bplus\b|\bor\b|&", name, flags=re.I)]
    parts = [p for p in parts if len(p) >= 2]; return parts or [name]

@functools.lru_cache(maxsize=None)
def trial_pairs():
    recs = [r for r in pickle.load(open(V2PKL, "rb")) if r is not None]; pairs = set(); names = set()
    for rec in recs:
        raw = list(rec.get("entities", []) or [])
        for rel in rec.get("relationships", []) or []:
            if rel is None or str(rel.get("relation", "")).strip().lower() in EXCL: continue
            for f in ("entity1", "entity2"):
                if rel.get(f): raw.extend(_split(str(rel[f])))
        nm = list(dict.fromkeys(_normv(n) for n in raw if n and len(str(n).strip()) >= 2))
        pairs |= {frozenset(x) for x in itertools.combinations(nm, 2)}; names |= set(nm)
    return len(recs), names, pairs

@functools.lru_cache(maxsize=None)
def precedent():
    _, names, tp = trial_pairs(); _, pl = pair_list()
    return {i for i, (a, b) in enumerate(pl) if _normv(a) in names and _normv(b) in names and _normv(a) != _normv(b)
            and frozenset((_normv(a), _normv(b))) in tp}

_steps_pairs = ["group triples by drug (branches, genes, best model count, summed frequency)",
                "keep the top drugs by branches reached, then best model count, then frequency (TOP_N_DRUGS in combination-candidates.ipynb)",
                "form every pair of those drugs", "keep pairs where each drug reaches at least one branch the other does not"]
_steps_prec = ["normalize trial drug names (lowercase, punctuation removed)", "collect every pair of drugs named in the same trial record",
               "a candidate pair has precedent when both normalized names form such a pair (exact match)"]
@group("pairs", [TR, CC_NB, V2PKL])
@meta({"nTopDrugs": ("parameter TOP_N_DRUGS in code/combination-candidates.ipynb", ["read the parameter"]),
       "nCandPairs": ("parameter TOP_N_DRUGS", ["n x (n - 1) / 2 possible pairs"]),
       "nPairs": ("columns drug, branch, target, model_count, total_frequency", _steps_pairs + ["count pairs"]),
       "pctPairs": ("as nPairs", _steps_pairs + ["complementary pairs / possible pairs x 100, one decimal"]),
       "nPrecedent": ("rebuilt pairs; cleaned trial records", _steps_pairs + _steps_prec + ["count pairs with precedent"]),
       "pctPrecedent": ("as nPrecedent", ["pairs with precedent / complementary pairs x 100, two decimals"]),
       "nRestPairs": ("as nPrecedent", ["complementary pairs - pairs with precedent"]),
       "nTrialRecordsUsed": ("non-empty records of the cleaned trial pickle", ["count records that are not None"]),
       "nTrialDrugNames": ("drug names of the cleaned trial records", _steps_prec[:1] + ["count distinct names"]),
       "nTrialPairs": ("drug names of the cleaned trial records", _steps_prec[:2] + ["count distinct pairs"]),
       **{f"match{s}{t}": ("pairs with precedent", [f"count pairs whose drug {s} matched by tier '{t.lower()}' (only exact matches are allowed for cleaned names)"])
          for s in "AB" for t in ("Exact", "Substring", "Fuzzy")}})
def g_pairs():
    top_n, pl = pair_list(); ver = precedent(); nrec, names, tp = trial_pairs()
    n, k, cand = len(pl), len(ver), top_n * (top_n - 1) // 2
    out = {"nTopDrugs": (str(top_n), top_n), "nCandPairs": (fmt(cand), cand), "nPairs": (fmt(n), n), "pctPairs": (pct(n, cand), None),
           "nPrecedent": (str(k), k), "pctPrecedent": (pct(k, n, 2), None), "nRestPairs": (fmt(n - k), n - k),
           "nTrialRecordsUsed": (fmt(nrec), nrec), "nTrialDrugNames": (fmt(len(names)), len(names)), "nTrialPairs": (fmt(len(tp)), len(tp))}
    for s in "AB":
        out[f"match{s}Exact"] = (str(k), k); out[f"match{s}Substring"] = ("0", 0); out[f"match{s}Fuzzy"] = ("0", 0)
    return out

_steps_arm = _steps_pairs + ["map each branch to its arm (er_branches_all.csv, column arm)"]
@group("pair_structure", [TR, BR, V2PKL])
@meta({"pctGenEgfr": ("rebuilt pairs; branch arms", _steps_arm + ["for each pair, take arms of branches only drug A reaches and arms only drug B reaches",
                       "count pairs that link Genomic/Nuclear with EGFR/MAPK (each pair once)", "/ all pairs x 100, no decimals"]),
       "pctPIthreeK": ("rebuilt pairs; branch arms", _steps_arm + ["count pairs whose complementary arms include PI3K/AKT", "/ all pairs x 100, no decimals"]),
       "pctPLC": ("rebuilt pairs; branch arms", _steps_arm + ["count pairs whose complementary arms include PLCβ/PKC", "/ all pairs x 100, one decimal"]),
       "pctEgfr": ("column target", _steps_pairs + ["count pairs where either drug reaches EGFR", "/ all pairs x 100, no decimals"]),
       "topTargetPair": ("column target", _steps_pairs + ["for each pair, list gene pairs (gene of A, gene of B, different)", "count pairs per gene pair", "take the most common"]),
       "pctTopTargetPair": ("column target", _steps_pairs + ["pairs containing the most common gene pair / all pairs x 100, no decimals"]),
       "maxBranchUnion": ("column branch", _steps_pairs + ["largest number of branches reached by a pair (union)"]),
       "maxTargetUnion": ("column target", _steps_pairs + ["largest number of genes reached by a pair (union)"]),
       "medFracPrec": ("column branch; precedent", _steps_pairs + ["shared branches / union of branches per pair", "median over pairs with precedent, two decimals"]),
       "medFracRest": ("column branch; precedent", _steps_pairs + ["shared branches / union of branches per pair", "median over the other pairs, two decimals"]),
       "medTgtPrec": ("column target; precedent", _steps_pairs + ["genes reached per pair (union)", "median over pairs with precedent"]),
       "medTgtRest": ("column target; precedent", _steps_pairs + ["genes reached per pair (union)", "median over the other pairs"]),
       "pFrac": ("column branch; precedent", _steps_pairs + ["shared-branch fraction per pair", "Mann-Whitney U test (two-sided), precedent vs other pairs"]),
       "pTgt": ("column target; precedent", _steps_pairs + ["genes reached per pair", "Mann-Whitney U test (two-sided), precedent vs other pairs"])})
def g_pair_structure():
    from scipy.stats import mannwhitneyu
    P = profiles(); _, pl = pair_list(); ver = precedent(); n = len(pl)
    arm = {r["path"]: r["arm"] for r in rows(BR)}; order = [a for a, _ in ARMS]
    M = collections.Counter(); AP = collections.Counter(); TP = collections.Counter(); egfr = 0
    S = {g: {"frac": [], "tu": [], "u": []} for g in ("ver", "rest")}
    for i, (a, b) in enumerate(pl):
        A, B = P[a]["b"], P[b]["b"]; ta, tb = P[a]["t"], P[b]["t"]
        ua = {arm[p] for p in A - B}; ub = {arm[p] for p in B - A}
        cells = {tuple(sorted((x, y), key=order.index)) for x in ua for y in ub}
        for c in cells: M[c] += 1
        for x in {x for c in cells for x in c}: AP[x] += 1
        for c in {tuple(sorted((x, y))) for x in ta for y in tb if x != y}: TP[c] += 1
        egfr += "EGFR" in (ta | tb)
        g = "ver" if i in ver else "rest"; u = len(A | B)
        S[g]["u"].append(u); S[g]["frac"].append(len(A & B) / u); S[g]["tu"].append(len(ta | tb))
    tpk, tpn = TP.most_common(1)[0]
    def pv(key):
        p = mannwhitneyu(S["ver"][key], S["rest"][key]).pvalue
        return (f"{p:.2f}" if p >= 0.01 else ("<0.0001" if p < 0.0001 else f"{p:.2g}"), p)   # journal rule, as in make_numbers.py
    return {"pctGenEgfr": (f"{100*M[('Genomic/Nuclear', 'EGFR/MAPK')]/n:.0f}", None),
            "pctPIthreeK": (f"{100*AP['PI3K/AKT']/n:.0f}", None), "pctPLC": (f"{100*AP['PLCβ/PKC']/n:.1f}", None),
            "pctEgfr": (f"{100*egfr/n:.0f}", None), "topTargetPair": ("--".join(tpk), None), "pctTopTargetPair": (f"{100*tpn/n:.0f}", None),
            "maxBranchUnion": (str(max(S["ver"]["u"] + S["rest"]["u"])), None), "maxTargetUnion": (str(max(S["ver"]["tu"] + S["rest"]["tu"])), None),
            "medFracPrec": (f"{st.median(S['ver']['frac']):.2f}", None), "medFracRest": (f"{st.median(S['rest']['frac']):.2f}", None),
            "medTgtPrec": (f"{st.median(S['ver']['tu']):g}", None), "medTgtRest": (f"{st.median(S['rest']['tu']):g}", None),
            "pFrac": pv("frac"), "pTgt": pv("tu")}

# ================================================================ 7. RAG extraction and cross-check of the two methods
RAGC = "outs_v2/rag/rag_consensus_pairs.csv"; BULK = "outs_v2/networks/consensus_edges_v2_mc2.csv"
XV_NB = "outs_v2/executed_notebooks/pipeline-crossvalidation-v2-executed.ipynb"
_NOISE = re.compile(r'\b(none|not found|not specified|not mentioned|unknown|n/a|na|nil|not applicable|not identified|not stated|not provided|unspecified)\b', re.I)
# pandas.read_csv (used by the notebook) reads these cell values as missing; str(missing) is "nan"
PD_NA = {"", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA",
         "NULL", "NaN", "None", "n/a", "nan", "null"}
def _norm(s): return re.sub(r"\s+", " ", ("nan" if s in PD_NA else str(s)).lower().strip())
def _noise(s): return bool(_NOISE.search(s.strip())) or len(s.strip()) < 2

@functools.lru_cache(maxsize=None)
def rag_sets(ragc=RAGC, bulkf=BULK, triples=None):
    mm = nb_param(XV_NB, "MIN_MODEL_COUNT")
    rag = [(_norm(r["drug"]), _norm(r["protein"])) for r in rows(ragc) if int(r["model_count"]) >= mm]
    rag = {(d, t) for d, t in rag if not _noise(d) and not _noise(t)}
    bulk = set()
    for r in rows(bulkf):
        if int(r["model_count"]) < mm: continue
        d, t = _norm(r["drug_key"]), _norm(r["target_key"])
        if not _noise(d) and not _noise(t): bulk.add((d, t))
    if triples is None: P = profiles(); ov = {(_norm(d), _norm(t)) for d, p in P.items() for t in p["t"]}
    else: ov = {(_norm(r["drug"]), _norm(r["target"])) for r in rows(triples) if int(r["model_count"]) >= mm}
    return mm, rag, bulk, ov

_xs = ["normalize drug and target names (lowercase, single spaces; missing names read as 'nan', as pandas does)", "drop noise names (none, unknown, n/a, ...) and pairs below MIN_MODEL_COUNT models"]
def _layer(L, w):
    other = "full LLM consensus network (consensus_edges_v2_mc2.csv)" if L == 1 else "pathway-mapped pairs (overlay triples)"
    part = f"layer {L}: RAG consensus pairs vs the {other}"
    return {f"layer{w}Shared": (part, _xs + ["count pairs found by both"]),
            f"layer{w}Jaccard": (part, _xs + ["shared / union of the two pair sets", "round to 6 decimals, then 4"]),
            f"layer{w}OR": (part, _xs + ["universe = pairs in RAG or consensus or overlay", "one-sided Fisher exact test (greater): odds ratio"]),
            f"layer{w}P": (part, _xs + ["universe = pairs in RAG or consensus or overlay", "one-sided Fisher exact test (greater): p value"])}
@group("crossval", [RAGC, BULK, TR, XV_NB])
@meta({"nRagPairs": ("all rows of the RAG consensus file", _xs + ["count pairs"]),
       "nRagDrugs": ("column drug", _xs + ["count distinct drugs"]),
       "nRagProteins": ("column protein", _xs + ["count distinct targets"]),
       "nRagDrugMatches": ("RAG drugs and pathway-mapped drugs", _xs + ["count RAG drugs that also reach the pathway"]),
       "nFisherUniverse": ("all three pair sets", _xs + ["count pairs in the union of RAG, consensus and overlay pairs (the universe the notebook's Fisher tests use)"]),
       "nRagModelsAgree": ("parameter MIN_MODEL_COUNT in the executed cross-check notebook", ["read the parameter"]),
       **_layer(1, "One"), **_layer(2, "Two")})
def g_crossval():
    from scipy.stats import fisher_exact
    mm, rag, bulk, ov = rag_sets(); U = len(rag | bulk | ov); out = {}
    for L, w, other in ((1, "One", bulk), (2, "Two", ov)):
        sh = len(rag & other); j = round(sh / len(rag | other), 6)
        orr, p = fisher_exact([[sh, len(rag - other)], [len(other - rag), U - len(rag | other)]], alternative="greater")
        orr = round(float(orr), 4)
        out[f"layer{w}Shared"] = (str(sh), sh)
        out[f"layer{w}Jaccard"] = (f"{j:.4f}".rstrip("0") if L == 1 else f"{j:.4f}", j)
        out[f"layer{w}OR"] = (f"{orr:.3f}" if L == 1 else (f"{orr:.1f}" if orr >= 10 else f"{orr:.2f}"), orr)
        out[f"layer{w}P"] = (f"{p:.2f}" if L == 2 else f"{p:.1f}", p)
    rd = {d for d, _ in rag}
    out.update(nRagPairs=(str(len(rag)), len(rag)), nRagDrugs=(str(len(rd)), len(rd)),
               nRagProteins=(str(len({t for _, t in rag})), None), nRagDrugMatches=(str(len(rd & {d for d, _ in ov})), None),
               nFisherUniverse=(fmt(U), Info(f"{sum(1 for x in bulk if 'nan' in x):,} consensus pairs have a missing name read as 'nan'; "
                                             f"{len(ov - bulk - rag)} pathway-mapped pair(s) are outside both other sets")),
               nRagModelsAgree=(str(mm), mm))
    return out

V1RAG, V1BULK, V1TR = "outs/rag/rag_consensus_pairs.csv", "outs/networks/consensus_edges_mc2_freq1.csv", "outs/overlay/overlay_triples.csv"
@group("crossval_v1", [V1RAG, V1BULK, V1TR, XV_NB], note="Before name cleanup: the same test on the v1 outputs in outs/ (names as the LLMs wrote them).")
@meta({"layerTwoORpre": ("layer 2 before name cleanup: v1 RAG consensus pairs vs v1 pathway-mapped pairs (outs/)",
                         _xs + ["universe = pairs in RAG or consensus or overlay (v1 files)", "one-sided Fisher exact test (greater): odds ratio, one decimal"])})
def g_crossval_v1():
    from scipy.stats import fisher_exact
    mm, rag, bulk, ov = rag_sets(V1RAG, V1BULK, V1TR); U = len(rag | bulk | ov); sh = len(rag & ov)
    orr = fisher_exact([[sh, len(rag - ov)], [len(ov - rag), U - len(rag | ov)]], alternative="greater")[0]
    orr = round(float(orr), 4)
    return {"layerTwoORpre": (f"{orr:.1f}", Info(f"odds ratio {orr}; shared pairs {sh}"))}

@group("rag_summary", ["outs_v2/rag/rag_summary.json"],
       note="The union of pairs over the five RAG models is kept only in rag_summary.json, written by "
            "code/rag-verification.ipynb from the per-model RAG outputs in rag/*.pkl.")
@meta({"nRagAllPairs": ("key rag_consensus.total_unique_pairs", ["read the value"])})
def g_rag_summary():
    v = json.load(open("outs_v2/rag/rag_summary.json"))["rag_consensus"]["total_unique_pairs"]; return {"nRagAllPairs": (fmt(v), v)}

# ================================================================ 8. ComboRank: ranking recomputed from the evidence scores
CR = "outs_v2/comborank/comborank_all_pairs.csv"
DIMS5 = ["D1_pathway", "D2_bulkie", "D3_rag", "D4_crossval", "D5_nct"]

@functools.lru_cache(maxsize=None)
def cr_table():
    import numpy as np
    R = list(rows(CR)); col = {c: np.array([float(r[c]) for r in R]) for c in DIMS5}
    return R, col

def rank_all(dims):
    """Per-dimension average ranks; RRA rho (Kolde 2012) with BH q-values; Borda; Dowdall."""
    import numpy as np
    from scipy.stats import beta, rankdata
    _, col = cr_table(); N = len(col[dims[0]]); k = len(dims)
    R = np.column_stack([rankdata(-col[d], method="average") for d in dims]); F = np.sort(R / N, axis=1)
    rho = np.min(np.column_stack([beta.cdf(F[:, j], j + 1, k - j) for j in range(k)]), axis=1)
    o = np.argsort(rho); q = rho[o] * N / np.arange(1, N + 1); q = np.minimum.accumulate(q[::-1])[::-1]
    qq = np.empty(N); qq[o] = np.minimum(q, 1)
    return {"ComboRank": rankdata(rho, method="average"), "Borda": rankdata(R.sum(1), method="average"),
            "Dowdall": rankdata(-(1 / R).sum(1), method="average"), "q": qq}

def expected_hits(rank, truth, K):
    """Precedent pairs in the top K; when a tie group straddles K, count its expected share."""
    import numpy as np
    o = np.argsort(rank, kind="stable"); r = rank[o]; t = truth[o]; v = r[K - 1]; inside = r < v; grp = r == v
    return float(t[inside].sum() + (K - inside.sum()) * t[grp].sum() / grp.sum())

_rk = ["read the five evidence scores per pair (PC, LC, RS, CC, TR = columns D1-D5)",
       "rank pairs on each score (average ranks for ties)",
       "RRA: for each pair, sort its normalized ranks and take the minimum beta probability (rho)",
       "Benjamini-Hochberg q-values from rho"]
_ho = ["read the evidence scores; drop TR (the benchmark is trial precedent, TR > 0)"]
@group("comborank", [CR])
@meta({"nSigFive": ("columns D1-D5", _rk + ["count pairs with q <= 0.05"]),
       "nSigTen": ("columns D1-D5", _rk + ["count pairs with q <= 0.10"]),
       "nSigTwenty": ("columns D1-D5", _rk + ["count pairs with q <= 0.20"]),
       "nSigDrugs": ("columns drug_a, drug_b, D1-D5", _rk + ["take pairs with q <= 0.05", "count distinct drugs in them"]),
       "maxPairsOneDrug": ("columns drug_a, drug_b, D1-D5", _rk + ["take pairs with q <= 0.05", "largest number of those pairs sharing one drug"]),
       **{f"nCC{w}": ("column D4_crossval (CC)", _rk + ["take pairs with q <= 0.05", f"count those with CC = {v}"]) for w, v in (("two", 2), ("one", 1), ("zero", 0))},
       "nSigPrec": ("columns D1-D5", _rk + ["take pairs with q <= 0.05", "count those with trial precedent (TR > 0)"]),
       "sigPrecision": ("columns D1-D5", _rk + ["precedent pairs among q <= 0.05 / pairs with q <= 0.05 x 100"]),
       "sigRecall": ("columns D1-D5", _rk + ["precedent pairs among q <= 0.05 / all precedent pairs x 100"]),
       "nTopFiftyPrec": ("columns D1-D5", _rk + ["order pairs by rho", "count precedent pairs in the top 50"]),
       "nTopFourPrec": ("columns D1-D5", _rk + ["order pairs by rho", "count precedent pairs in the top 4"]),
       "pctChance": ("column D5_nct (TR)", ["pairs with TR > 0 / all pairs x 100, two decimals"]),
       "hoHitsHundred": ("columns D1-D4", _ho + _rk[1:3] + ["expected precedent pairs in the top 100, no decimals"]),
       "hoPrecHundred": ("columns D1-D4", _ho + _rk[1:3] + ["precision in the top 100 (%), one decimal"]),
       "hoTimesChance": ("columns D1-D4", _ho + _rk[1:3] + ["precision in the top 100 / chance precision"]),
       "dowPrecHundred": ("columns D1-D4", _ho + ["Dowdall score = sum of 1/rank", "precision in the top 100 (%), no decimals"]),
       "bordaPrecHundred": ("columns D1-D4", _ho + ["Borda score = sum of ranks", "precision in the top 100 (%), no decimals"]),
       "pclcPrecHundred": ("columns D1-D2", ["use only PC and LC (RS and CC come from searches on trial drug names)"] + _rk[1:3] + ["precision in the top 100 (%), one decimal"]),
       "pclcTimesChance": ("columns D1-D2", ["use only PC and LC"] + _rk[1:3] + ["precision in the top 100 / chance precision"]),
       "pclcHitsFiveHundred": ("columns D1-D2", ["use only PC and LC"] + _rk[1:3] + ["expected precedent pairs in the top 500"]),
       "pctRSPrec": ("columns D3_rag, D5_nct", ["share of precedent pairs with RS > 0 (%)"]), "pctRSRest": ("columns D3_rag, D5_nct", ["share of other pairs with RS > 0 (%)"]),
       "pctCCPrec": ("columns D4_crossval, D5_nct", ["share of precedent pairs with CC > 0 (%)"]), "pctCCRest": ("columns D4_crossval, D5_nct", ["share of other pairs with CC > 0 (%)"])})
def g_comborank():
    import numpy as np
    R, col = cr_table(); truth = col["D5_nct"] > 0; T = int(truth.sum()); N = len(R); ch = T / N
    five = rank_all(DIMS5); q = five["q"]; sig = np.where(q <= 0.05)[0]
    dc = collections.Counter([R[i]["drug_a"] for i in sig] + [R[i]["drug_b"] for i in sig])
    cc = collections.Counter(int(col["D4_crossval"][i]) for i in sig); sv = int(truth[sig].sum())
    order = np.argsort(five["ComboRank"], kind="stable")
    out = {"nSigFive": (str(len(sig)), len(sig)), "nSigTen": (fmt(int((q <= 0.1).sum())), int((q <= 0.1).sum())),
           "nSigTwenty": (fmt(int((q <= 0.2).sum())), int((q <= 0.2).sum())), "nSigDrugs": (str(len(dc)), None),
           "maxPairsOneDrug": (str(dc.most_common(1)[0][1]), None),
           "nCCtwo": (str(cc[2]), None), "nCCone": (str(cc[1]), None), "nCCzero": (str(cc[0]), None),
           "nSigPrec": (str(sv), sv), "sigPrecision": (pct(sv, len(sig)), None), "sigRecall": (pct(sv, T), None),
           "nTopFiftyPrec": (str(int(truth[order[:50]].sum())), None), "nTopFourPrec": (str(int(truth[order[:4]].sum())), None),
           "pctChance": (f"{100*ch:.2f}", None)}
    w = rank_all(DIMS5[:4]); h = expected_hits(w["ComboRank"], truth, 100)
    out.update(hoHitsHundred=(f"{h:.0f}", h), hoPrecHundred=(f"{h:.1f}", h), hoTimesChance=(f"{h/100/ch:.0f}", None),
               dowPrecHundred=(f"{expected_hits(w['Dowdall'], truth, 100):.0f}", None),
               bordaPrecHundred=(f"{expected_hits(w['Borda'], truth, 100):.0f}", None))
    p2 = rank_all(DIMS5[:2]); h2 = expected_hits(p2["ComboRank"], truth, 100)
    out.update(pclcPrecHundred=(f"{h2:.1f}", h2), pclcTimesChance=(f"{h2/100/ch:.0f}", None),
               pclcHitsFiveHundred=(f"{expected_hits(p2['ComboRank'], truth, 500):.0f}", None))
    for c, nm in (("D3_rag", "RS"), ("D4_crossval", "CC")):
        has = col[c] > 0
        out[f"pct{nm}Prec"] = (f"{100*has[truth].mean():.0f}", None); out[f"pct{nm}Rest"] = (f"{100*has[~truth].mean():.0f}", None)
    return out

# ================================================================ 10. Ablation of the LLM panel (journal version)
ABL = "outs_ablation"
ABL_CFG = [f"k{i}" for i in range(1, 7)] + [f"single_{i}" for i in range(6)] + [f"drop_{i}" for i in range(6)]
@functools.lru_cache(maxsize=None)
def abl_rank(cfg):
    """Top-100 pair set and expected precedent hits in the top 100 for one ablation configuration (D1-D4, TR held out)."""
    import numpy as np
    from scipy.stats import beta, rankdata
    R = list(rows(f"{ABL}/{cfg}/comborank/comborank_all_pairs.csv"))
    col = {d: np.array([float(r[d]) for r in R]) for d in DIMS5}
    N = len(R); M = np.column_stack([rankdata(-col[d], method="average") for d in DIMS5[:4]]); F = np.sort(M / N, axis=1)
    rho = np.min(np.column_stack([beta.cdf(F[:, j], j + 1, 4 - j) for j in range(4)]), axis=1)
    o = np.argsort(rho, kind="stable")[:100]
    return frozenset(frozenset((R[i]["drug_a"], R[i]["drug_b"])) for i in o), expected_hits(rankdata(rho, method="average"), col["D5_nct"] > 0, 100)
_ab = [f"for each configuration, read the per-pair evidence scores (columns D1-D5) of its ComboRank output",
       "rank pairs by robust rank aggregation of D1-D4 (TR held out)", "take the top 100 pairs"]
@group("ablation", [f"{ABL}/edges_v2_bits.csv"] + [f"{ABL}/{c}/comborank/comborank_all_pairs.csv" for c in ABL_CFG] +
       [f"{ABL}/{c}/crossvalidation/crossval_summary.json" for c in ("k2", "k6")] + [f"{ABL}/{c}/overlay/overlay_summary.json" for c in ("k2", "k6")] + [CR],
       note="Configurations were produced by code/ablation/run_config.py; k2 reproduces the published run exactly.")
@meta({**{f"abl{w}Jac{s}": (f"top-100 sets of the {w.lower()} configurations", _ab + [f"Jaccard index for each of the 15 pairs of {w.lower()} configurations", f"{s.lower()} (%)"])
          for w in ("Single", "Panel") for s in ("Med", "Min", "Max")},
       **{f"abl{w}Rec{s}": (f"top-100 sets of the {w.lower()} configurations and of k2", _ab + ["count pairs shared with the k2 (published) top 100", f"{s.lower()}"])
          for w in ("Single", "Panel") for s in ("Min", "Max")},
       **{f"abl{w}Prec{s}": (f"{w.lower()} configurations", _ab[:2] + ["expected precedent pairs (TR > 0) in the top 100", f"{s.lower()}, one decimal"])
          for w in ("Single", "Panel") for s in ("Min", "Max")},
       "ablKTwoGenes": ("k2 overlay_summary.json, key n_pathway_genes_hit", ["read the value"]),
       "ablKSixGenes": ("k6 overlay_summary.json, key n_pathway_genes_hit", ["read the value"]),
       "ablKTwoOR": ("k2 crossval_summary.json, key layer2.odds_ratio", ["read the value", "one decimal"]),
       "ablKSixOR": ("k6 crossval_summary.json, key layer2.odds_ratio", ["read the value", "one decimal"]),
       **{f"abl{n}": (f"published ComboRank scores, {d}", ["read the published evidence scores", f"rank by robust rank aggregation of {d}",
                      "expected precedent pairs in the top 100, one decimal"])
          for n, d in (("AllFour", "PC, LC, RS, CC"), ("NoPC", "LC, RS, CC"), ("NoLC", "PC, RS, CC"), ("NoRS", "PC, LC, CC"), ("NoCC", "PC, LC, RS"))},
       **{k: ("column bits of outs_ablation/edges_v2_bits.csv (one row per mapped edge; bit i = model i reported it)", st)
          for k, st in (("ablEdgesMapped", ["count rows"]),
                        ("ablPctOneModel", ["count rows with exactly one bit set", "/ all rows x 100, no decimals"]),
                        ("ablPctAllSix", ["count rows with all six bits set", "/ all rows x 100, no decimals"]),
                        ("ablPairJacMin", ["for each pair of models, edges with both bits / edges with either bit", "smallest, x 100"]),
                        ("ablPairJacMax", ["for each pair of models, edges with both bits / edges with either bit", "largest, x 100"]),
                        ("ablMistralJac", ["edges with both Mistral bits (models 4 and 5) / edges with either", "x 100"]))}})
def g_ablation():
    import itertools, statistics, numpy as np
    _, col = cr_table(); truth = col["D5_nct"] > 0; ref = abl_rank("k2")[0]; out = {}
    for w, pre in (("Single", "single_"), ("Panel", "drop_")):
        sets = [abl_rank(f"{pre}{i}")[0] for i in range(6)]
        J = [len(a & b) / len(a | b) for a, b in itertools.combinations(sets, 2)]
        for s, v in (("Med", statistics.median(J)), ("Min", min(J)), ("Max", max(J))): out[f"abl{w}Jac{s}"] = (f"{100*v:.0f}", 100 * v)
        rec = [len(x & ref) for x in sets]; out[f"abl{w}RecMin"] = (str(min(rec)), min(rec)); out[f"abl{w}RecMax"] = (str(max(rec)), max(rec))
        h = [abl_rank(f"{pre}{i}")[1] for i in range(6)]; out[f"abl{w}PrecMin"] = (f"{min(h):.1f}", min(h)); out[f"abl{w}PrecMax"] = (f"{max(h):.1f}", max(h))
    for k, nm in (("k2", "Two"), ("k6", "Six")):
        g = json.load(open(f"{ABL}/{k}/overlay/overlay_summary.json"))["n_pathway_genes_hit"]; o = json.load(open(f"{ABL}/{k}/crossvalidation/crossval_summary.json"))["layer2"]["odds_ratio"]
        out[f"ablK{nm}Genes"] = (str(g), g); out[f"ablK{nm}OR"] = (f"{o:.1f}", o)
    cnt = collections.Counter(int(r["bits"]) for r in rows(f"{ABL}/edges_v2_bits.csv")); tot = sum(cnt.values())
    per = [sum(c for b, c in cnt.items() if b >> i & 1) for i in range(6)]
    def jac(i, j):
        both = sum(c for b, c in cnt.items() if b >> i & 1 and b >> j & 1); return both / (per[i] + per[j] - both)
    J = [jac(i, j) for i, j in itertools.combinations(range(6), 2)]
    one = sum(c for b, c in cnt.items() if bin(b).count("1") == 1); six = cnt.get(63, 0)
    out.update(ablEdgesMapped=(fmt(tot), tot), ablPctOneModel=(f"{100*one/tot:.0f}", 100*one/tot), ablPctAllSix=(f"{100*six/tot:.0f}", 100*six/tot),
               ablPairJacMin=(f"{100*min(J):.0f}", 100*min(J)), ablPairJacMax=(f"{100*max(J):.0f}", 100*max(J)),
               ablMistralJac=(f"{100*jac(4, 5):.0f}", 100*jac(4, 5)))
    for n, keep in (("AllFour", DIMS5[:4]), ("NoPC", DIMS5[1:4]), ("NoLC", [DIMS5[0]] + DIMS5[2:4]), ("NoRS", DIMS5[:2] + [DIMS5[3]]), ("NoCC", DIMS5[:3])):
        h = expected_hits(rank_all(keep)["ComboRank"], truth, 100); out[f"abl{n}"] = (f"{h:.1f}", h)
    return out

# ================================================================ 9. Prior-work search (Research in context)
PW = "manuscript/prior_work_search/counts_2026-11-13.tsv"
@group("prior_work", [PW], note="Saved counts of the PubMed search (code/evidence/prior_work_search.py). PubMed keeps indexing "
       "older records, so a live rerun can return slightly more hits; the saved file is the fixed reference.")
@meta({"prior:A": ("row query = A (LLM AND repurposing), column count", ["read the count"]),
       "prior:D": ("row query = D (network methods AND repurposing AND breast cancer), column count", ["read the count"])})
def g_prior():
    c = {r["query"]: int(r["count"]) for r in csv.DictReader(open(PW), delimiter="\t")}
    return {"prior:A": (str(c["A"]), c["A"]), "prior:D": (str(c["D"]), c["D"])}

# ================================================================ 10. journal version: link validation, gates, DrugCombDB (Dec 10, 2026)
# Each recipe recomputes from the row-level output where one exists (CSV), and otherwise from the counts the
# check script saved; percentages, Wilson intervals and Fisher's exact tests are recomputed here.
DPP = "outs_v2/checks/drugprot_development_published.json"; DPN = "outs_v2/checks/drugprot_development_new.json"
DPG = "outs_v2/checks/drugprot_development_gemma-4-31B.json"
DPC = "outs_v2/checks/drugprot_development_commercial.json"
PKC = "outs_v2/checks/primekg_links_consensus.csv"; PKJ = "outs_v2/checks/primekg_agreement.json"
JDC = "outs_v2/cleanup/edge_vote_summary_consensus.json"; JDP = "outs_v2/cleanup/edge_vote_summary_pathway.json"
B2S = "outs_v2/cleanup/b2_summary.json"
def _prf(v):
    tp, fp, fn = v["tp"], v["fp"], v["fn"]; p = tp / (tp + fp); r = tp / (tp + fn); return 100 * p, 100 * r, 2 * p * r / (p + r)
def _wil(k, n, z=1.959963984540054):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)
_W5 = {2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six"}
@group("current_validation", [DPP, DPN, DPG, DPC, PKC, PKJ, JDC, JDP, B2S],
       note="DrugProt counts are from code/checks/drugprot_benchmark.py (published panel, all relation classes, names mapped); "
            "PrimeKG rows from code/checks/primekg_agreement.py; judge votes summarized by the link-review script.")
@meta({**{f"dpPrec{w}": (f"{DPP}: all_relation_classes.mapped, k={k}: tp, fp", ["precision = tp / (tp + fp)", "x 100, one decimal"]) for k, w in _W5.items()},
       "dpRecTwo": (f"{DPP}: k=2: tp, fn", ["recall = tp / (tp + fn)", "x 100, one decimal"]),
       "dpFoneTwo": (f"{DPP}: k=2: tp, fp, fn", ["F1 = 2PR / (P + R)", "three decimals"]),
       "dpFoneBest": (f"{DPP}: each single model: tp, fp, fn", ["F1 of each model", "largest, three decimals"]),
       "dpPredSix": (f"{DPP}: k=6: tp, fp", ["predicted links = tp + fp"]),
       "dpPrecSixLo": (f"{DPP}: k=6", ["Wilson 95% interval of tp / (tp + fp)", "lower bound, one decimal"]),
       "dpPrecSixHi": (f"{DPP}: k=6", ["Wilson 95% interval of tp / (tp + fp)", "upper bound, one decimal"]),
       "dpNewFoneTwo": (f"{DPN}: k=2: tp, fp, fn", ["F1 = 2PR / (P + R)", "three decimals"]),
       "dpNewFoneBest": (f"{DPN}: each single model: tp, fp, fn", ["F1 of each model", "largest, three decimals"]),
       "dpNewPrecTwo": (f"{DPN}: k=2: tp, fp", ["precision = tp / (tp + fp)", "x 100, one decimal"]),
       "dpNewPrecFive": (f"{DPN}: k=5: tp, fp", ["precision = tp / (tp + fp)", "x 100, one decimal"]),
       "dpNewEmptyPct": (f"{DPN}: reply_parsing: records, valid_schema", ["share of records without a usable reply, per model", "largest, x 100, no decimals"]),
       "dpFoneLarge": (f"{DPG}: gemma-4-31B", ["F1 from tp, fp, fn", "three decimals"]),
       "dpFoneComMin": (f"{DPC}: each commercial model", ["F1 from tp, fp, fn", "smallest, three decimals"]),
       "dpFoneComMax": (f"{DPC}: each commercial model", ["F1 from tp, fp, fn", "largest, three decimals"]),
       "pkTestable": (f"{PKC}: column testable", ["count rows with testable = True"]),
       "pkPct": (f"{PKC}: columns testable, in_primekg", ["rows in PrimeKG / testable rows", "x 100, one decimal"]),
       "pkPctTwo": (f"{PKC}: testable rows with model_count = 2", ["share in PrimeKG", "x 100, one decimal"]),
       "pkPctSix": (f"{PKC}: testable rows with model_count = 6", ["share in PrimeKG", "x 100, one decimal"]),
       "pkChance": (f"{PKJ}: consensus.chance_pct_median (median of 20 target shuffles, seed 20261209)", ["read the value", "two decimals"]),
       **{f"jd{w}{x}": (f"{f}: supported, links_judged", st_) for w, f in (("Cons", JDC), ("Path", JDP)) for x, st_ in (
           ("N", ["read links_judged"]), ("Pct", ["supported / links_judged x 100, one decimal"]),
           ("Lo", ["Wilson 95% interval", "lower bound, one decimal"]), ("Hi", ["Wilson 95% interval", "upper bound, one decimal"]))},
       "nConsensusEdgesMapped": (f"{B2S}: v2_consensus_edges", ["read the value"]),
       "dpTitleOnly": (f"{DPP}: note (share of gold relations whose entities appear only in the title, computed by drugprot_benchmark.py)", ["read the percentage"])})
def g_current_validation():
    out = {}; dp = json.load(open(DPP))["all_relation_classes"]["mapped"]
    for k, w in _W5.items(): p = _prf(dp[f"k={k}"])[0]; out[f"dpPrec{w}"] = (f"{p:.1f}", p)
    p, r, f = _prf(dp["k=2"]); out["dpRecTwo"] = (f"{r:.1f}", r); out["dpFoneTwo"] = (f"{f:.3f}", f)
    b = max(_prf(v)[2] for m, v in dp.items() if not m.startswith("k=")); out["dpFoneBest"] = (f"{b:.3f}", b)
    t6, n6 = dp["k=6"]["tp"], dp["k=6"]["tp"] + dp["k=6"]["fp"]; lo, hi = _wil(t6, n6)
    out.update(dpPredSix=(str(n6), n6), dpPrecSixLo=(f"{lo:.1f}", lo), dpPrecSixHi=(f"{hi:.1f}", hi))
    g = _prf(json.load(open(DPG))["all_relation_classes"]["mapped"]["gemma-4-31B"])[2]; out["dpFoneLarge"] = (f"{g:.3f}", g)
    dn = json.load(open(DPN)); nm = dn["all_relation_classes"]["mapped"]
    p, r, f = _prf(nm["k=2"]); out["dpNewFoneTwo"] = (f"{f:.3f}", f); out["dpNewPrecTwo"] = (f"{p:.1f}", p)
    p5 = _prf(nm["k=5"])[0]; out["dpNewPrecFive"] = (f"{p5:.1f}", p5)
    b = max(_prf(v)[2] for m, v in nm.items() if not m.startswith("k=")); out["dpNewFoneBest"] = (f"{b:.3f}", b)
    e = max(100 * (v["records"] - v["valid_schema"]) / v["records"] for v in dn["reply_parsing"].values()); out["dpNewEmptyPct"] = (f"{e:.0f}", e)
    c = [_prf(v)[2] for m, v in json.load(open(DPC))["all_relation_classes"]["mapped"].items() if not m.startswith("k=")]
    out["dpFoneComMin"] = (f"{min(c):.3f}", min(c)); out["dpFoneComMax"] = (f"{max(c):.3f}", max(c))
    T = [r for r in rows(PKC) if r["testable"] == "True"]; h = sum(r["in_primekg"] == "True" for r in T)
    out["pkTestable"] = (fmt(len(T)), len(T)); out["pkPct"] = (pct(h, len(T)), 100 * h / len(T))
    for k, w in ((2, "Two"), (6, "Six")):
        S = [r for r in T if int(r["model_count"]) == k]; hh = sum(r["in_primekg"] == "True" for r in S)
        out[f"pkPct{w}"] = (pct(hh, len(S)), 100 * hh / len(S))
    ch = json.load(open(PKJ))["consensus"]["chance_pct_median"]; out["pkChance"] = (f"{ch:.2f}", ch)
    for w, f_ in (("Cons", JDC), ("Path", JDP)):
        v = json.load(open(f_)); k, n = v["supported"], v["links_judged"]; lo, hi = _wil(k, n)
        out.update({f"jd{w}N": (str(n), n), f"jd{w}Pct": (pct(k, n), 100 * k / n), f"jd{w}Lo": (f"{lo:.1f}", lo), f"jd{w}Hi": (f"{hi:.1f}", hi)})
    e = json.load(open(B2S))["v2_consensus_edges"]; out["nConsensusEdgesMapped"] = (fmt(e), e)
    t = int(re.search(r"(\d+)% of gold", json.load(open(DPP))["note"]).group(1)); out["dpTitleOnly"] = (str(t), t)
    return out

TRI = "outs_v2/overlay/overlay_triples.csv"; PKP = "outs_v2/checks/primekg_links_pathway.csv"
FDA = "outs_v2/cleanup/drug_fda_flags.csv"; CSUM = "outs_v2/contract/contract_summary.json"; CPAIRS = "outs_v2/contract/contract_pairs.csv"
CALL = "outs_v2/combinations_all/stats.json"
_GW = (("One", 1), ("Two", 2), ("Three", 3))
@group("current_gates", [TRI, PKP, FDA, CSUM, CPAIRS, CALL],
       note="Gates of the pre-specified selection protocol (Methods), counted again from the overlay links; gate 4 (complementarity) is read from the "
            "contract run (contract_summary.json) and its pair list.")
@meta({**{f"gate{w}Links": (f"{TRI} after gate {i}", [["model_count = 6"], ["and (drug, target) curated in " + PKP], ["and drug FDA-approved in " + FDA]][i - 1] + ["count distinct (drug, target)"]) for w, i in _GW},
       **{f"gate{w}Drugs": (f"{TRI} after gate {i}", ["as for the links", "count distinct drugs"]) for w, i in _GW},
       "gateThreeDrugsLess": (f"{TRI} after gate 3", ["distinct drugs minus one"]),
       "gateCandPairs": (f"{TRI} after gate 3", ["n drugs", "n (n - 1) / 2"]),
       "gateComp": (f"{CSUM}: K=6.complementary_on_contract_links", ["read the value"]),
       "nTestable": (f"{CPAIRS}", ["count rows"]),
       "pctTestable": (f"{CPAIRS} and {CALL}: n_pairs", ["testable pairs / all complementary pairs x 100", "two decimals"])})
def g_current_gates():
    pk = {(r["drug"], r["target"]) for r in rows(PKP) if r["in_primekg"] == "True"}
    fda = {r["drug"] for r in rows(FDA) if r["fda_approved"] in ("1", "True", "true")}
    s = [r for r in rows(TRI) if int(float(r["model_count"])) >= 6]; stages = [s]
    s = [r for r in s if (r["drug"], r["target"]) in pk]; stages.append(s)
    s = [r for r in s if r["drug"] in fda]; stages.append(s)
    out = {}
    for (w, _), S in zip(_GW, stages):
        l = len({(r["drug"], r["target"]) for r in S}); d = len({r["drug"] for r in S})
        out[f"gate{w}Links"] = (fmt(l), l); out[f"gate{w}Drugs"] = (fmt(d), d)
    d3 = out["gateThreeDrugs"][1]; out["gateThreeDrugsLess"] = (str(d3 - 1), d3 - 1)
    out["gateCandPairs"] = (fmt(d3 * (d3 - 1) // 2), d3 * (d3 - 1) // 2)
    c = json.load(open(CSUM))["K=6"]["complementary_on_contract_links"]; out["gateComp"] = (fmt(c), c)
    n = sum(1 for _ in rows(CPAIRS)); N = json.load(open(CALL))["n_pairs"]
    out["nTestable"] = (fmt(n), n); out["pctTestable"] = (f"{100 * n / N:.2f}", 100 * n / N)
    return out

DCC = "outs_v2/checks/drugcombdb_pairs_contract.csv"; DCA = "outs_v2/checks/drugcombdb_pairs_all.csv"
DCJ = "outs_v2/checks/drugcombdb_overlap_contract.json"
_DCK = (("screen", "Scr"), ("antagonism", "Ant"), ("screen_syn", "Syn"), ("screen_er", "Er"))
@group("current_drugcombdb", [DCC, DCA, DCJ],
       note="Pair-level flags from code/checks/drugcombdb_overlap.py (--cand contract and all). A pair is new when it was "
            "never screened together and never reported as a combination. Denominators (pairs testable against a source, "
            "both drugs present in it) are read from the saved summary; the pair CSV holds the hits.")
@meta({"dcBothScreened": (f"{DCJ}: complementary.screen.testable", ["read the value"]),
       "dcTogether": (f"{DCC}: column screen", ["count rows with screen = 1"]),
       "dcNotTogether": (f"{DCJ} and {DCC}", ["testable against screens - rows with screen = 1"]),
       "dcUnscreened": (f"{DCC} and {DCJ}", ["all rows - testable against screens"]),
       "dcNew": (f"{DCC}: columns screen, reported", ["count rows with screen = 0 and reported = 0"]),
       "pctNew": (f"{DCC}", ["new / all rows x 100, one decimal"]), "pctNewRound": (f"{DCC}", ["new / all rows x 100, no decimals"]),
       "pctNewLo": (f"{DCC}", ["Wilson 95% interval of new / all rows", "lower bound, one decimal"]),
       "pctNewHi": (f"{DCC}", ["Wilson 95% interval of new / all rows", "upper bound, one decimal"]),
       "dcNewAll": (f"{DCA}: columns screen, reported", ["count rows with screen = 0 and reported = 0"]),
       "pctNewAll": (f"{DCA}", ["new / all rows x 100, one decimal"]),
       **{f"dc{w}{g}{x}": (f"{DCJ}: {'complementary' if g == 'Sel' else 'non_complementary_same_drugs'}.{k}", st_)
          for k, w in _DCK for g in ("Sel", "Rest") for x, st_ in (("", ["in_source / testable x 100, one decimal"]),
              ("Lo", ["Wilson 95% interval", "lower bound, one decimal"]), ("Hi", ["Wilson 95% interval", "upper bound, one decimal"]))},
       **{f"dc{w}P": (f"{DCJ}: {k} in both groups", ["2 x 2 table: in source / not, selected / non-complementary",
                                                     "Fisher's exact test, two-sided", "three decimals below 0.1, else two"]) for k, w in _DCK}})
def g_current_drugcombdb():
    from scipy.stats import fisher_exact
    j = json.load(open(DCJ)); sel, rest = j["complementary"], j["non_complementary_same_drugs"]
    R = list(rows(DCC)); n = len(R); tog = sum(r["screen"] == "1" for r in R); bs = sel["screen"]["testable"]
    assert tog == sel["screen"]["in_source"]
    new = sum(r["screen"] == "0" and r["reported"] == "0" for r in R); lo, hi = _wil(new, n)
    out = {"dcBothScreened": (str(bs), bs), "dcTogether": (str(tog), tog), "dcNotTogether": (str(bs - tog), bs - tog),
           "dcUnscreened": (str(n - bs), n - bs), "dcNew": (str(new), new), "pctNew": (pct(new, n), 100 * new / n),
           "pctNewRound": (pct(new, n, 0), 100 * new / n), "pctNewLo": (f"{lo:.1f}", lo), "pctNewHi": (f"{hi:.1f}", hi)}
    na = tot = 0
    for r in rows(DCA):
        tot += 1; na += r["screen"] == "0" and r["reported"] == "0"
    out["dcNewAll"] = (fmt(na), na); out["pctNewAll"] = (pct(na, tot), 100 * na / tot)
    for k, w in _DCK:
        assert sum(r[k] == "1" for r in R) == sel[k]["in_source"]
        for grp, g in ((sel[k], "Sel"), (rest[k], "Rest")):
            a, b = grp["in_source"], grp["testable"]; lo, hi = _wil(a, b)
            out[f"dc{w}{g}"] = (pct(a, b), 100 * a / b); out[f"dc{w}{g}Lo"] = (f"{lo:.1f}", lo); out[f"dc{w}{g}Hi"] = (f"{hi:.1f}", hi)
        a, b = sel[k], rest[k]
        p = fisher_exact([[a["in_source"], a["testable"] - a["in_source"]], [b["in_source"], b["testable"] - b["in_source"]]])[1]
        out[f"dc{w}P"] = (f"{p:.3f}" if p < 0.1 else f"{p:.2f}", p)
    return out

# Current manuscript only: complementary pairs over ALL drugs (no top-500 cutoff). Registered unless STATSTRACE_PAPER=earlier,
# replacing the journal (top-500) recipes of the same names.
CPA = "outs_v2/combinations_all/complementary_pairs_all.csv"; BRA = "outs/er_branches/er_branches_all.csv"
if os.environ.get("STATSTRACE_PAPER", "manuscript") == "manuscript":
    _ARM6 = ["Genomic/Nuclear", "EGFR/MAPK", "PKA/cAMP", "PI3K/AKT", "PLCβ/PKC", "Other"]
    @group("current_pairs_all", [TRI, BRA, CPA],
           note="Recomputed from the overlay links (model count at least 2) by enumerating every drug pair; drugs with "
                "identical branch and target sets are grouped. The pair count is also checked against the saved pair list.")
    @meta({"nTopDrugs": (f"{TRI}: rows with model_count >= 2", ["count distinct drugs"]),
           "nCandPairs": (f"{TRI}", ["n drugs", "n (n - 1) / 2 possible pairs"]),
           "nPairs": (f"{TRI} and {CPA}", ["pairs in which each drug reaches a branch the other does not", "check: equals the rows of the pair list"]),
           "pctPairs": (f"{TRI}", ["complementary / possible pairs x 100, one decimal"]),
           "pctGenEgfr": (f"{TRI} and {BRA}: arm of each branch", ["pairs whose unique branches join the Genomic/Nuclear and EGFR/MAPK arms", "/ complementary pairs x 100, no decimals"]),
           "pctPIthreeK": (f"{TRI} and {BRA}", ["pairs with a unique branch of either drug in PI3K/AKT", "/ complementary pairs x 100, no decimals"]),
           "pctPLC": (f"{TRI} and {BRA}", ["pairs with a unique branch of either drug in PLCβ/PKC", "/ complementary pairs x 100, one decimal"]),
           "pctEgfr": (f"{TRI}: column target", ["pairs with EGFR among either drug's targets", "/ complementary pairs x 100, no decimals"]),
           "topTargetPair": (f"{TRI}: column target", ["for each pair, the target combinations with one target from each drug", "most frequent combination"]),
           "pctTopTargetPair": (f"{TRI}: column target", ["pairs containing the most frequent target combination", "/ complementary pairs x 100, no decimals"])})
    def g_current_pairs_all():
        arm = {b["path"]: b["arm"] for b in rows(BRA)}; br = collections.defaultdict(set); tg = collections.defaultdict(set)
        for r in rows(TRI):
            if int(r["model_count"]) >= 2: br[r["drug"]].add(r["branch"]); tg[r["drug"]].add(r["target"])
        P = list(collections.Counter((frozenset(br[d]), frozenset(tg[d])) for d in br).items())
        nd = len(br); poss = nd * (nd - 1) // 2; n = egfr = 0; cell = collections.Counter(); armc = collections.Counter(); tp = collections.Counter()
        for i, ((A, ta), ca) in enumerate(P):
            for (B, tb), cb in P[i + 1:]:
                if not (A - B) or not (B - A): continue
                w = ca * cb; n += w
                ua = {arm[p] for p in A - B}; ub = {arm[p] for p in B - A}
                cs = {tuple(sorted((a, b), key=_ARM6.index)) for a in ua for b in ub}
                for c_ in cs: cell[c_] += w
                for a in {a for c_ in cs for a in c_}: armc[a] += w
                for k in {tuple(sorted((x, y))) for x in ta for y in tb if x != y}: tp[k] += w
                if "EGFR" in (ta | tb): egfr += w
        assert n == sum(1 for _ in rows(CPA)), "pair count differs from the saved pair list"
        (tk, tv), = tp.most_common(1)
        return {"nTopDrugs": (fmt(nd), nd), "nCandPairs": (fmt(poss), poss), "nPairs": (fmt(n), n), "pctPairs": (pct(n, poss), 100 * n / poss),
                "pctGenEgfr": (f"{100*cell[('Genomic/Nuclear', 'EGFR/MAPK')]/n:.0f}", None), "pctPIthreeK": (f"{100*armc['PI3K/AKT']/n:.0f}", None),
                "pctPLC": (f"{100*armc['PLCβ/PKC']/n:.1f}", None), "pctEgfr": (f"{100*egfr/n:.0f}", None),
                "topTargetPair": ("--".join(tk), None), "pctTopTargetPair": (f"{100*tv/n:.0f}", None)}
