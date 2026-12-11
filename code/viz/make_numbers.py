#!/usr/bin/env python3
"""Write every data-derived number cited in the manuscript text to LaTeX macros.

Reads the same pipeline outputs used by the figure and table scripts and writes
  manuscript/numbers.tex   (\\newcommand macros used in main.tex)
  manuscript/numbers.json  (raw values, for before/after comparison)
Run from hamed-litmine/:  python code/viz/make_numbers.py [--check-v1]
Files listed in WITHHELD_FILES.txt may be absent (public release): numbers that need them keep their committed
values and are reported as "requires withheld files (available on request)".
--check-v1 compares against the numbers typed in the v1 manuscript (2026-11-11).
"""
import csv, json, os, sys, statistics as st
from collections import Counter

B = "outs/"                                   # unchanged inputs
O = os.environ.get("OUTS", "outs") + "/"     # outs (v1) or outs_v2 (cleaned names)
DEST = os.environ.get("NUMBERS_OUT", "manuscript/numbers")   # .tex/.json written here
def J(p): return json.load(open(O + p))
def fmt(x):  return f"{x:,}"
def pct(a, b, d=1): return f"{100*a/b:.{d}f}"

N = {}  # macro name -> (formatted string, raw value)
def put(name, txt, raw=None): N[name] = (str(txt), raw if raw is not None else txt)

# Withheld files (WITHHELD_FILES.txt: drug-pair names, available on request). A block that needs a missing
# withheld file is skipped; its macros keep the values in the committed numbers.tex / numbers.json.
WITHHELD = [l.strip() for l in open("WITHHELD_FILES.txt") if l.strip() and not l.startswith("#")] if os.path.exists("WITHHELD_FILES.txt") else []
COMMITTED = "manuscript/numbers"
SKIPPED = []
def is_withheld(p):
    import fnmatch
    return any(p == w or (w.endswith("/") and p.startswith(w)) or ("*" in w and fnmatch.fnmatch(p, w)) for w in WITHHELD)
def missing(*paths): return [p for p in paths if is_withheld(p) and not os.path.exists(p)]
def keep(names, files):
    """Keep the committed values of macros whose inputs are withheld; report them."""
    import re as _re
    tex = dict(_re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}", open(COMMITTED + ".tex").read()))
    raw = json.load(open(COMMITTED + ".json"))
    for m in names: N[m] = (tex[m], raw[m])
    SKIPPED.append((names, files))

# --- Pathway mapping (overlay) ---------------------------------------------
ov = J("overlay/overlay_summary.json"); er = json.load(open(B + "er_branches/er_pathway_summary.json"))
put("nTriples", fmt(ov["n_triples"]), ov["n_triples"])
put("nOverlayDrugs", fmt(ov["n_unique_drugs"]), ov["n_unique_drugs"])
put("nGenesHit", ov["n_pathway_genes_hit"])
put("pctGenesHit", pct(ov["n_pathway_genes_hit"], er["n_genes"]))
cv = J("crossvalidation/crossval_summary.json")
put("nOverlayPairs", fmt(cv["overlay_pairs"]), cv["overlay_pairs"])
cov = sorted(csv.DictReader(open(O + "overlay/overlay_drug_coverage.csv")),
             key=lambda r: -int(r["n_branches_hit"]))
for i, r in enumerate(cov[:10], 1):          # names are checked by hand in the text
    L_ = "ABCDEFGHIJ"[i-1]; put(f"covDrug{L_}", r["drug"]); put(f"covBr{L_}", int(r["n_branches_hit"]))

# --- Complementary pairs: ALL drugs, no top-N cutoff (code/checks/complementary_all_stats.py) ---
f4 = J("combinations/fig4v2_data.json")   # still used below for the trial-precedent statistics
ca = json.load(open("outs_v2/combinations_all/stats.json"))
n, k = ca["n_pairs"], f4["n_precedent"]
put("nTopDrugs", fmt(ca["n_drugs"]), ca["n_drugs"]); put("nCandPairs", fmt(ca["n_pairs_checked"]), ca["n_pairs_checked"])
put("nPairs", fmt(n), n); put("pctPairs", pct(n, ca["n_pairs_checked"]))
put("nPrecedent", k); put("pctPrecedent", pct(k, f4["n_pairs"], 2))
put("nRestPairs", fmt(f4["n_pairs"]-k), f4["n_pairs"]-k)
am = ca["arm_matrix"]
put("pctGenEgfr", f"{100*am['Genomic/Nuclear||EGFR/MAPK']/n:.0f}")
ap = ca["arm_pairs"]
put("pctPIthreeK", f"{100*ap['PI3K/AKT']/n:.0f}"); put("pctPLC", f"{100*ap['PLCβ/PKC']/n:.1f}")
put("pctEgfr", f"{100*ca['egfr_pairs']/n:.0f}")
tp = ca["target_pairs"][0]; put("topTargetPair", "--".join(tp[0])); put("pctTopTargetPair", f"{100*tp[1]/n:.0f}")
allu = f4["stats"]["ver"]["union"] + f4["stats"]["rest"]["union"]; allt = f4["stats"]["ver"]["tu"] + f4["stats"]["rest"]["tu"]
put("maxBranchUnion", max(allu)); put("maxTargetUnion", max(allt))
s = f4["stats"]
put("medFracPrec", f"{st.median(s['ver']['frac']):.2f}"); put("medFracRest", f"{st.median(s['rest']['frac']):.2f}")
put("medTgtPrec", f"{st.median(s['ver']['tu']):g}");     put("medTgtRest", f"{st.median(s['rest']['tu']):g}")

# --- Trial verification ---------------------------------------------------
vs = J("verifications/verification_summary.json")
put("nTrialDrugNames", fmt(vs["unique_nct_drug_names"]), vs["unique_nct_drug_names"])
put("nTrialPairs", fmt(vs["unique_nct_pairs"]), vs["unique_nct_pairs"])
put("nTrialRecordsUsed", fmt(vs["nct_records_used"]), vs["nct_records_used"])
for side in "ab":
    for t in ("exact", "substring", "fuzzy"):
        put(f"match{side.upper()}{t.capitalize()}", vs[f"match_tier_{side}"].get(t, 0))

# --- RAG and cross-check --------------------------------------------------
rg = J("rag/rag_summary.json")
put("nRagAllPairs", fmt(rg["rag_consensus"]["total_unique_pairs"]), rg["rag_consensus"]["total_unique_pairs"])
put("nRagPairs", cv["rag_pairs"]); put("nRagDrugs", cv["rag_drugs"]); put("nRagProteins", cv["rag_proteins"])
for L in ("1", "2"):
    l = cv["layer" + L]; w = "One" if L == "1" else "Two"
    put(f"layer{w}Shared", l["shared_pairs"]); put(f"layer{w}Jaccard", f"{l['jaccard_pairs']:.4f}".rstrip("0") if L=="1" else f"{l['jaccard_pairs']:.4f}")
    put(f"layer{w}OR", f"{l['odds_ratio']:.3f}" if L == "1" else (f"{l['odds_ratio']:.1f}" if l['odds_ratio'] >= 10 else f"{l['odds_ratio']:.2f}")); put(f"layer{w}P", f"{l['p_value']:.2f}" if L=="2" else f"{l['p_value']:.1f}")
put("nRagDrugMatches", rg["cross_validation"]["drug_level_matches"])

# --- ComboRank (full ranking, TR included) --------------------------------
_crf = missing(O + "comborank/comborank_summary.json", O + "comborank/comborank_sig_fdr0p05.csv", O + "comborank/comborank_all_pairs.csv")
if not _crf:
    cr = J("comborank/comborank_summary.json")["significant"]
    put("nSigFive", cr["fdr_0.05"]); put("nSigTen", cr["fdr_0.1"]); put("nSigTwenty", fmt(cr["fdr_0.2"]), cr["fdr_0.2"])
    sig = list(csv.DictReader(open(O + "comborank/comborank_sig_fdr0p05.csv")))
    dc = Counter([r["drug_a"] for r in sig] + [r["drug_b"] for r in sig])
    put("nSigDrugs", len(dc)); put("maxPairsOneDrug", dc.most_common(1)[0][1])
    cc = Counter(int(float(r["D4_crossval"])) for r in sig)
    put("nCCtwo", cc.get(2, 0)); put("nCCone", cc.get(1, 0)); put("nCCzero", cc.get(0, 0))
    sv = sum(r["verified"] == "True" for r in sig)
    put("nSigPrec", sv); put("sigPrecision", pct(sv, len(sig))); put("sigRecall", pct(sv, k))
    allp = list(csv.DictReader(open(O + "comborank/comborank_all_pairs.csv")))
    top = sorted(allp, key=lambda r: float(r["comborank_rank"]))
    put("nTopFiftyPrec", sum(r["verified"] == "True" for r in top[:50]))
    put("nTopFourPrec", sum(r["verified"] == "True" for r in top[:4]))
    put("nTopFiftyClass", "computed after cleanup")  # placeholder, not used in text yet
else:
    allp = None
    keep(['nSigFive', 'nSigTen', 'nSigTwenty', 'nSigDrugs', 'maxPairsOneDrug', 'nCCtwo', 'nCCone', 'nCCzero', 'nSigPrec', 'sigPrecision', 'sigRecall', 'nTopFiftyPrec', 'nTopFourPrec', 'nTopFiftyClass'], _crf)

# --- Held-out test (TR removed) -------------------------------------------
f5 = J("comborank/fig5_data.json"); ch = f5["chance_precision"]
put("pctChance", f"{100*ch:.2f}")
h = f5["tests"]["without_TR"]["methods"]["ComboRank"]["hits_at"]["100"]
put("hoHitsHundred", f"{h:.0f}"); put("hoPrecHundred", f"{h:.1f}"); put("hoTimesChance", f"{h/100/ch:.0f}")
h2 = f5["tests"]["PC_LC_only"]["methods"]["ComboRank"]["hits_at"]["100"]
put("pclcPrecHundred", f"{h2:.1f}"); put("pclcTimesChance", f"{h2/100/ch:.0f}")

# --- cleaned-name analysis only (outs_v2): name validation, held-out details ----------
CL = O + "cleanup/"
if os.path.exists(CL + "b2_summary.json"):
    b2 = json.load(open(CL + "b2_summary.json")); bt = b2["drug_names_by_type"]
    put("dictDrugNames", fmt(b2["drug_names"]), b2["drug_names"]); put("dictDrugKept", fmt(b2["drug_names_kept"]), b2["drug_names_kept"])
    put("dictDistinctDrugs", fmt(b2["distinct_drugs_kept"]), b2["distinct_drugs_kept"])
    put("dictClass", fmt(bt["class"]), bt["class"]); put("dictUnresolved", fmt(bt["unresolved"]), bt["unresolved"])
    put("dictTargetNames", fmt(b2["target_names"]), b2["target_names"]); put("dictTargetMapped", fmt(b2["target_names_mapped_to_genes"]), b2["target_names_mapped_to_genes"])
    first = json.load(open(os.environ.get("VALIDATION_FIRST", "outs_v2_valfix-before/cleanup/vote_final_summary.json")))
    second = json.load(open(CL + "vote_final_summary_s2.json"))
    put("valDrugOne", f"{first['drug']['accuracy_pct']:.1f}"); put("valTargetOne", f"{first['target']['accuracy_pct']:.1f}")
    for k, w in (("drug", "Drug"), ("target", "Target")):
        put(f"val{w}Two", f"{second[k]['accuracy_pct']:.1f}")
        put(f"val{w}TwoLo", f"{second[k]['ci95_pct'][0]:.1f}"); put(f"val{w}TwoHi", f"{second[k]['ci95_pct'][1]:.1f}")
    # judge agreement on the fresh sample: unanimity and Fleiss' kappa over yes/no/unsure (rows with a missing vote excluded)
    import csv as _csv
    _vr = list(_csv.DictReader(open(CL + "vote_sample_votes_s2.csv")))
    for k, w in (("drug", "Drug"), ("target", "Target")):
        v = [[r["gpt-oss"], r["glm-5"], r["kimi"]] for r in _vr if r["kind"] == k]
        v = [x for x in v if "missing" not in x]; n = len(v); cats = ("yes", "no", "unsure")
        Pi = [(sum(x.count(c) ** 2 for c in cats) - 3) / 6 for x in v]; pj = [sum(x.count(c) for x in v) / (3 * n) for c in cats]
        kap = (sum(Pi) / n - sum(p * p for p in pj)) / (1 - sum(p * p for p in pj))
        un = sum(len(set(x)) == 1 for x in v)
        put(f"val{w}Unan", un); put(f"val{w}Rated", n); put(f"val{w}Kappa", f"{kap:.2f}", kap)
    m = f5["tests"]["without_TR"]["methods"]
    put("dowPrecHundred", f"{m['Dowdall']['hits_at']['100']:.0f}"); put("bordaPrecHundred", f"{m['Borda']['hits_at']['100']:.0f}")
    put("pclcHitsFiveHundred", f"{f5['tests']['PC_LC_only']['methods']['ComboRank']['hits_at']['500']:.0f}")
    if allp is not None:
        tr = [float(r["D5_nct"]) > 0 for r in allp]
        for col, w in (("D3_rag", "RS"), ("D4_crossval", "CC")):
            has = [float(r[col]) > 0 for r in allp]
            a = sum(h for h, t in zip(has, tr) if t) / sum(tr); b = sum(h for h, t in zip(has, tr) if not t) / (len(tr) - sum(tr))
            put(f"pct{w}Prec", f"{100*a:.0f}"); put(f"pct{w}Rest", f"{100*b:.0f}")
    else:
        keep(["pctRSPrec", "pctRSRest", "pctCCPrec", "pctCCRest"], _crf)
    put("nRagModelsAgree", 2)

# --- Extraction, consensus, pathway structure (unchanged inputs in outs/ and data/) ---------
import pickle, re
from scipy.stats import mannwhitneyu
W = {1:"one",2:"two",3:"three",4:"four",5:"five",6:"six",7:"seven",8:"eight",9:"nine"}
def word(x): return W.get(x, fmt(x))
f2 = json.load(open(B + "networks/fig2_data.json"))
t2 = f2["trials"]
put("nTrialDesc", fmt(t2["descriptions"]), t2["descriptions"])
put("nTrialProcessed", fmt(t2["processed"]), t2["processed"])
put("nTrialNoOutput", fmt(t2["descriptions"]-t2["processed"]), t2["descriptions"]-t2["processed"])
put("nTrialStructured", fmt(t2["structured"]), t2["structured"])
put("nTrialWithDrug", fmt(t2["with_drug"]), t2["with_drug"])
put("nTrialWithCombo", fmt(t2["with_combination"]), t2["with_combination"])
nct = pickle.load(open("data/processed-nct-2496.pkl", "rb"))
rels = sum(len(r["relationships"]) for r in nct if r and r.get("relationships"))
ents = {str(e).lower().strip() for r in nct if r and r.get("entities") for e in r["entities"]} - {""}
put("nTrialRelations", fmt(rels), rels); put("nTrialEntityNames", fmt(len(ents)), len(ents))
allrels = [x for r in nct if r and r.get("relationships") for x in r["relationships"]]
empty = sum(1 for x in allrels if not str(x.get("entity1", "")).strip() or not str(x.get("entity2", "")).strip())
put("nTrialRelationsValid", fmt(rels - empty), rels - empty); put("nTrialRelationsEmpty", empty)
nrec = sum(1 for l in open("data/inhibitor_query_12172025.medline", errors="ignore") if l.startswith("PMID-"))
put("nRecords", fmt(nrec), nrec)
put("nAbstracts", fmt(f2["abstracts"]), f2["abstracts"])
mods = f2["models"]
lo = min(mods, key=lambda m: m["noisy"]); hi = max(mods, key=lambda m: m["noisy"])
put("noisyMin", fmt(lo["noisy"]), lo["noisy"]); put("noisyMinModel", lo["label"])
put("noisyMax", fmt(hi["noisy"]), hi["noisy"]); put("noisyMaxModel", hi["label"]); put("pctNoisyMax", pct(hi["noisy"], f2["abstracts"]))
emin = min(mods, key=lambda m: m["edges"]); emax = max(mods, key=lambda m: m["edges"])
put("edgesMin", fmt(emin["edges"]), emin["edges"]); put("edgesMinModel", emin["label"])
put("edgesMax", fmt(emax["edges"]), emax["edges"]); put("edgesMaxModel", emax["label"])
ce = f2["consensus_edges"]; put("nConsensusEdges", fmt(ce), ce)
put("pctFewerEdges", pct(emax["edges"]-ce, emax["edges"]))
mc = {int(k): v for k, v in f2["model_count"].items()}; assert sum(mc.values()) == ce
for k, nm in ((2,"Two"),(3,"Three"),(4,"Four"),(5,"Five"),(6,"Six")):
    put(f"nMc{nm}", fmt(mc[k]), mc[k]); put(f"pctMc{nm}", pct(mc[k], ce))
cs = json.load(open(B + "networks/consensus_summary_mc2_freq1.json")); assert cs["n_edges"] == ce
put("nConsensusDrugNames", fmt(cs["n_drug_nodes"]), cs["n_drug_nodes"])
put("nConsensusTargetNames", fmt(cs["n_target_nodes"]), cs["n_target_nodes"])
put("nPathGenes", er["n_genes"]); put("nPathRelations", er["n_relations"]); put("maxDepth", er["max_depth"])
put("nBranches", er["total_branches"])
for arm, nm in (("Genomic/Nuclear","Gen"),("EGFR/MAPK","Egfr"),("PKA/cAMP","Pka"),("PI3K/AKT","Pi"),("PLCβ/PKC","Plc"),("Other","Other")):
    put(f"nArm{nm}", word(er["arms"][arm]), er["arms"][arm])
br = list(csv.DictReader(open(B + "er_branches/er_branches_all.csv"))); assert len(br) == er["total_branches"]
sg = len({r["start_gene"] for r in br}); put("nStartGenes", sg)
f3 = J("overlay/fig3_data.json")
ncomp = sum(1 for n_ in f3["nodes"] if re.match(r"^C\d{5}$", n_["id"]))
put("nFigGenes", len(f3["nodes"]) - ncomp); put("nFigCompounds", word(ncomp), ncomp); put("nFigLinks", len(f3["edges"]))
s4 = f4["stats"]
for key, nm in (("frac","Frac"),("tu","Tgt")):
    pv = mannwhitneyu(s4["ver"][key], s4["rest"][key]).pvalue
    put(f"p{nm}", f"{pv:.2f}" if pv >= 0.01 else ("<0.0001" if pv < 0.0001 else f"{pv:.2g}"), pv)  # journal style: two significant figures unless p<0.0001

# Fisher universe (layer tests): the union of RAG, consensus and overlay pairs, read as the sum of the
# layer-2 contingency table printed by the executed cross-check notebook (the table the odds ratio was computed from)
_nb = json.load(open(O + "executed_notebooks/pipeline-crossvalidation-v2-executed.ipynb"))
_tabs = [m.group(1) for c in _nb["cells"] for o in c.get("outputs", [])
         for m in __import__("re").finditer(r"Contingency table\s*:\s*(\[\[.*?\]\])", "".join(o.get("text", [])), __import__("re").S)]
fu = sum(sum(r) for r in json.loads(_tabs[-1])); assert fu == sum(sum(r) for r in json.loads(_tabs[0]))
put("nFisherUniverse", fmt(fu), fu)

# Layer-2 odds ratio before name cleanup (v1 outputs in outs/), for the before/after comparison in the Discussion
v1cv = json.load(open(B + "crossvalidation/crossval_summary.json"))
put("layerTwoORpre", f"{v1cv['layer2']['odds_ratio']:.1f}", v1cv["layer2"]["odds_ratio"])


# --- journal version: link validation, selection gates and DrugCombDB check (added 2026-12-10) -----------------
# Each value is read from the output written by its own script; percentages and intervals are recomputed here.
import math as _m
def wilson(k, n, z=1.959963984540054):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * _m.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)
def p3(x): return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"
_CURRENT = ["outs_v2/checks/drugprot_development_published.json", "outs_v2/checks/drugprot_development_gemma-4-31B.json",
        "outs_v2/checks/drugprot_development_commercial.json", "outs_v2/checks/primekg_agreement.json",
        "outs_v2/cleanup/edge_vote_summary_consensus.json", "outs_v2/cleanup/edge_vote_summary_pathway.json",
        "outs_v2/cleanup/b2_summary.json", "outs_v2/contract/contract_summary.json",
        "outs_v2/checks/drugcombdb_overlap_contract.json", "outs_v2/checks/drugcombdb_overlap_all.json"]
if not missing(*_CURRENT):
    # DrugProt (code/checks/drugprot_benchmark.py): published panel, all relation classes, after name mapping
    dp = json.load(open(_CURRENT[0]))["all_relation_classes"]["mapped"]
    W1 = {2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six"}
    for k, w in W1.items(): put("dpPrec" + w, f"{dp[f'k={k}']['precision_pct']:.1f}", dp[f"k={k}"]["precision_pct"])
    put("dpRecTwo", f"{dp['k=2']['recall_pct']:.1f}", dp["k=2"]["recall_pct"]); put("dpFoneTwo", f"{dp['k=2']['f1']:.3f}", dp["k=2"]["f1"])
    _single = {m: v["f1"] for m, v in dp.items() if not m.startswith("k=")}
    put("dpFoneBest", f"{max(_single.values()):.3f}", max(_single.values()))
    _t6, _n6 = dp["k=6"]["tp"], dp["k=6"]["tp"] + dp["k=6"]["fp"]; _lo, _hi = wilson(_t6, _n6)
    put("dpPredSix", _n6); put("dpPrecSixLo", f"{_lo:.1f}", _lo); put("dpPrecSixHi", f"{_hi:.1f}", _hi)
    _g = json.load(open(_CURRENT[1]))["all_relation_classes"]["mapped"]["gemma-4-31B"]["f1"]; put("dpFoneLarge", f"{_g:.3f}", _g)
    _c = [v["f1"] for m, v in json.load(open(_CURRENT[2]))["all_relation_classes"]["mapped"].items() if not m.startswith("k=")]
    put("dpFoneComMin", f"{min(_c):.3f}", min(_c)); put("dpFoneComMax", f"{max(_c):.3f}", max(_c))
    # DrugProt, newer open panel (drugprot_benchmark.py --panel new)
    _dn = json.load(open("outs_v2/checks/drugprot_development_new.json")); _nm = _dn["all_relation_classes"]["mapped"]
    put("dpNewFoneTwo", f"{_nm['k=2']['f1']:.3f}", _nm["k=2"]["f1"])
    _b = max(v["f1"] for k_, v in _nm.items() if not k_.startswith("k=")); put("dpNewFoneBest", f"{_b:.3f}", _b)
    put("dpNewPrecTwo", f"{_nm['k=2']['precision_pct']:.1f}", _nm["k=2"]["precision_pct"])
    put("dpNewPrecFive", f"{_nm['k=5']['precision_pct']:.1f}", _nm["k=5"]["precision_pct"])
    _e = max(100 * (r["records"] - r["valid_schema"]) / r["records"] for r in _dn["reply_parsing"].values())
    put("dpNewEmptyPct", f"{_e:.0f}", _e)
    # PrimeKG v2 (code/checks/primekg_agreement.py)
    pk = json.load(open(_CURRENT[3]))["consensus"]
    put("pkTestable", fmt(pk["testable"]), pk["testable"]); put("pkPct", pct(pk["in_primekg"], pk["testable"]), pk["in_primekg"] / pk["testable"])
    put("pkChance", f"{pk['chance_pct_median']:.2f}", pk["chance_pct_median"])
    for k, w in ((2, "Two"), (6, "Six")):
        b = pk["by_model_count"][str(k)]; put("pkPct" + w, pct(b["in_primekg"], b["testable"]), b["in_primekg"] / b["testable"])
    # Source-abstract review by four judge LLMs (outs_v2/cleanup/edge_vote_summary_*.json)
    for f_, w in ((_CURRENT[4], "Cons"), (_CURRENT[5], "Path")):
        v = json.load(open(f_)); lo, hi = wilson(v["supported"], v["links_judged"])
        put("jd" + w + "N", v["links_judged"]); put("jd" + w + "Pct", pct(v["supported"], v["links_judged"]))
        put("jd" + w + "Lo", f"{lo:.1f}", lo); put("jd" + w + "Hi", f"{hi:.1f}", hi)
    # Consensus edges after name mapping
    _b2 = json.load(open(_CURRENT[6])); put("nConsensusEdgesMapped", fmt(_b2["v2_consensus_edges"]), _b2["v2_consensus_edges"])
    # Selection gates (same counting as code/viz/gen_fig_gates.py)
    sys.path.insert(0, "code/viz"); from gen_fig_gates import counts as _gates
    g = _gates(); _nall = ca["n_pairs"]
    for a, w in (("1", "One"), ("2", "Two"), ("3", "Three")):
        put(f"gate{w}Links", fmt(g["l" + a]), g["l" + a]); put(f"gate{w}Drugs", fmt(g["d" + a]), g["d" + a])
    put("gateCandPairs", fmt(g["pairs"]), g["pairs"]); put("gateThreeDrugsLess", g["d3"] - 1); assert g["pairs"] == g["d3"] * (g["d3"] - 1) // 2; put("gateComp", fmt(g["comp"]), g["comp"])
    put("nTestable", fmt(g["final"]), g["final"]); put("pctTestable", f"{100 * g['final'] / _nall:.2f}", g["final"] / _nall)
    # DrugCombDB (code/checks/drugcombdb_overlap.py --cand contract / all)
    dc = json.load(open(_CURRENT[8])); da = json.load(open(_CURRENT[9]))
    sel, rest = dc["complementary"], dc["non_complementary_same_drugs"]; assert sel["pairs"] == g["final"]
    put("dcBothScreened", sel["screen"]["testable"]); put("dcTogether", sel["screen"]["in_source"])
    put("dcNotTogether", sel["screen"]["testable"] - sel["screen"]["in_source"])
    put("dcUnscreened", sel["pairs"] - sel["screen"]["testable"])
    _nw = dc["novel"]["never_screened_nor_reported"]; lo, hi = wilson(_nw, sel["pairs"])
    put("dcNew", _nw); put("pctNew", pct(_nw, sel["pairs"])); put("pctNewRound", pct(_nw, sel["pairs"], 0))
    put("pctNewLo", f"{lo:.1f}", lo); put("pctNewHi", f"{hi:.1f}", hi)
    _na = da["novel"]["never_screened_nor_reported"]; assert da["complementary"]["pairs"] == _nall
    put("dcNewAll", fmt(_na), _na); put("pctNewAll", pct(_na, _nall))
    from scipy.stats import fisher_exact
    for key, w in (("screen", "Scr"), ("antagonism", "Ant"), ("screen_syn", "Syn"), ("screen_er", "Er")):
        a, b = sel[key], rest[key]
        for grp, gw in ((a, "Sel"), (b, "Rest")):
            lo, hi = wilson(grp["in_source"], grp["testable"])
            put(f"dc{w}{gw}", pct(grp["in_source"], grp["testable"])); put(f"dc{w}{gw}Lo", f"{lo:.1f}", lo); put(f"dc{w}{gw}Hi", f"{hi:.1f}", hi)
        _p = fisher_exact([[a["in_source"], a["testable"] - a["in_source"]], [b["in_source"], b["testable"] - b["in_source"]]])[1]
        put(f"dc{w}P", p3(_p), _p)
else:
    keep([m for m in json.load(open(COMMITTED + ".json")) if m[:2] in ("dp", "pk", "jd", "dc") or m.startswith("gate") or m in ("nTestable", "pctTestable", "pctNew", "pctNewRound", "pctNewLo", "pctNewHi", "pctNewAll", "nConsensusEdgesMapped")], _CURRENT)

# --- write ----------------------------------------------------------------
with open(DEST + ".tex", "w") as f:
    f.write("% Generated by code/viz/make_numbers.py -- do not edit by hand.\n")
    for m, (t, _) in sorted(N.items()):
        f.write(f"\\newcommand{{\\{m}}}{{{t}}}\n")
json.dump({m: r for m, (_, r) in N.items()}, open(DEST + ".json", "w"), indent=1)
print(f"{len(N)} macros written")
for names, files in SKIPPED:
    print(f"requires withheld files (available on request): {', '.join(files)}")
    print(f"  kept the committed values of: {', '.join(names)}")

if "--check-v1" in sys.argv:   # values as typed in the v1 manuscript text
    V1 = dict(nTriples="947,085", nOverlayDrugs="7,607", nGenesHit="35", pctGenesHit="55.6", nOverlayPairs="8,335",
              covBrA="359", covBrB="352", covBrC="349", covBrD="348", covBrE="348", covBrF="347", covBrI="347",
              nCandPairs="124,750", nPairs="76,617", pctPairs="61.4", nPrecedent="72", pctPrecedent="0.09",
              nRestPairs="76,545", pctGenEgfr="99", pctPIthreeK="5", pctPLC="0.2", pctEgfr="76", topTargetPair="EGFR--MAPK1",
              pctTopTargetPair="31", maxBranchUnion="368", maxTargetUnion="13", medFracPrec="0.76", medFracRest="0.71",
              medTgtPrec="4.5", medTgtRest="3", nTrialDrugNames="2,187", nTrialPairs="4,457",
              matchAExact="42", matchASubstring="27", matchAFuzzy="3", matchBExact="48", matchBSubstring="21", matchBFuzzy="3",
              nRagAllPairs="5,702", nRagPairs="733", nRagDrugs="431", nRagProteins="278",
              layerOneShared="393", layerOneJaccard="0.0005", layerOneOR="0.006", layerOneP="1.0",
              layerTwoShared="11", layerTwoJaccard="0.0012", layerTwoOR="1.37", layerTwoP="0.19", nRagDrugMatches="144",
              nSigFive="166", nSigTen="315", nSigTwenty="1,034", nSigDrugs="82", maxPairsOneDrug="59",
              nCCtwo="6", nCCone="125", nCCzero="35", nSigPrec="31", sigPrecision="18.7", sigRecall="43.1",
              nTopFiftyPrec="20", nTopFourPrec="4", pctChance="0.09", hoHitsHundred="8", hoPrecHundred="8.0",
              hoTimesChance="85", pclcPrecHundred="0.8", pclcTimesChance="9")
    bad = [(m, v, N[m][0]) for m, v in V1.items() if N[m][0] != v]
    for m, v, got in bad: print(f"MISMATCH {m}: text={v} data={got}")
    print("v1 check:", "all match" if not bad else f"{len(bad)} mismatches of {len(V1)}")
