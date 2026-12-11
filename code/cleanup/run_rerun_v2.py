#!/usr/bin/env python3
"""Run the full v2 rerun (cleaned drug and target names) into outs_v2/, leaving outs/ untouched.
Run from hamed-litmine/:   python code/cleanup/run_rerun_v2.py [--from STEP] [--only STEP] [--dry-run]
Steps (each reads the previous step's outputs):
  inputs        code/cleanup/b2_make_v2_inputs.py   (consensus v2, trial records v2, dictionaries)
  overlay       code/pathway-overlay.ipynb          (exact gene matching: MATCH_CONTAINS = False)
  combinations  code/combination-candidates.ipynb
  verification  code/drug-comb-verifications.ipynb  (exact matching of canonical names only)
  rag           code/rag-verification.ipynb         (RAG names mapped with the same dictionaries)
  crossval      code/pipeline-crossvalidation.ipynb
  comborank     code/comborank.ipynb
Extra step, run only when named with --only (it never changes the steps above):
  contract      the pre-specified selection protocol (Methods), applied as the last filter, with no top-N
                drug cutoff (Lit2Net does not rank). Two runs of the same combination notebook:
                  A  on the links that pass the contract: reported by all six models (K = 6), curated in PrimeKG,
                     FDA-approved drugs; gives the pairs complementary on those links;
                  B  on every link of the drugs that pass (the main run's rule, at least two models); gives what the
                     main run, without its cutoff, says about those same pairs. Complementarity depends only on the
                     two drugs, so B equals the all-drugs main run for these pairs, without building all 2.4 million
                     pairs (about 100 GB with branch paths).
                A pair is testable when it is in A and in B. If K = 6 gives no pairs, K = 4 is used, as the contract
                fixes in advance. Outputs in outs_v2/contract/ (withheld): contract_pairs.csv in shuffled order
                (no rank) and contract_summary.json (counts only).
  python code/cleanup/run_rerun_v2.py --only contract
Notebooks are not edited: each is copied, its parameter cell values replaced, any patch below applied,
and the executed copy saved to outs_v2/executed_notebooks/. A log goes to outs_v2/rerun_log.txt.

Other diseases (same notebooks, same patches; only the pathway changes):
  python code/cleanup/run_rerun_v2.py --disease                  # menu of the folders in diseases/
  python code/cleanup/run_rerun_v2.py --disease <name>           # run one disease
Each folder diseases/<name>/ holds the KEGG pathway file (.xml) and disease.json (see diseases/README.md).
er_positive runs the published ER+ pipeline above, unchanged. Any other disease reuses the shared consensus
network (outs_v2/networks) and writes everything to outs_v2/<name>/ (withheld). Steps:
  branches      code/er-pathway-branches.ipynb      (branches of the disease pathway)
  overlay, combinations                             (as above, on the disease pathway)
  verification  only if disease.json names a trial set (benchmark, never a ranking input)
  rag, crossval only if disease.json names a RAG folder
  comborank     ranking inputs: D1-D2, plus D3-D4 when RAG ran; D5 (trials) is never a ranking input"""
import argparse, copy, json, os, re, subprocess, sys, time
import nbformat
from nbclient import NotebookClient
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "../.."))
V2 = "../outs_v2"                                  # notebooks run with cwd = code/
P = {
 "overlay": ("pathway-overlay", dict(CONSENSUS_CSV=f"{V2}/networks/consensus_edges_v2_mc2.csv",
             OUT_DIR=f"{V2}/overlay", MATCH_CONTAINS=False)),
 "combinations": ("combination-candidates", dict(TRIPLES_CSV=f"{V2}/overlay/overlay_triples.csv",
             COVERAGE_CSV=f"{V2}/overlay/overlay_drug_coverage.csv", OUT_DIR=f"{V2}/combinations")),
 "verification": ("drug-comb-verifications", dict(CANDIDATES_CSV=f"{V2}/combinations/combination_candidates.csv",
             NCT_PICKLE=f"{V2}/inputs/processed-nct-2496_v2.pkl", OUT_DIR=f"{V2}/verifications")),
 "rag": ("rag-verification", dict(OVERLAY_HITS_CSV=f"{V2}/overlay/overlay_drug_target_hits.csv", OUT_DIR=f"{V2}/rag")),
 "crossval": ("pipeline-crossvalidation", dict(RAG_CONSENSUS_CSV=f"{V2}/rag/rag_consensus_pairs.csv",
             BULKIE_CONSENSUS_CSV=f"{V2}/networks/consensus_edges_v2_mc2.csv",
             OVERLAY_HITS_CSV=f"{V2}/overlay/overlay_drug_target_hits.csv",
             OVERLAY_TRIPLES_CSV=f"{V2}/overlay/overlay_triples.csv", OUT_DIR=f"{V2}/crossvalidation")),
 "comborank": ("comborank", dict(COMBINATIONS_CSV=f"{V2}/combinations/combination_candidates.csv",
             OVERLAY_HITS_CSV=f"{V2}/overlay/overlay_drug_target_hits.csv",
             RAG_CONSENSUS_CSV=f"{V2}/rag/rag_consensus_pairs.csv",
             CROSSVAL_L2_CSV=f"{V2}/crossvalidation/crossval_L2_rag_vs_overlay.csv",
             VERIFICATION_CSV=f"{V2}/verifications/verification_results.csv", OUT_DIR=f"{V2}/comborank")),
}
ORDER = ["inputs"] + list(P)
ALL_DRUGS = 10 ** 9                                # larger than any drug count: no top-N cutoff
EXTRA = {}
# Patches: (cell must contain, code inserted at the start of that cell's function or after the cell)
EXACT = '''
    # v2 patch: names on both sides are canonical ChEBI names, so only exact matches count
    # (substring/fuzzy tiers would link e.g. "tamoxifen" to "4-hydroxytamoxifen").
    return [candidate_norm] if candidate_norm in set(nct_names) else []
'''
RAG_MAP = '''# ── v2 patch: map RAG drug and protein names with the same dictionaries as the rest of the rerun ──
import sys; sys.path.insert(0, "cleanup")
from drug_names import canonical, load_display
from gene_names import genes
load_display("../outs_v2/cleanup/drug_display_names.tsv")   # same drug names as the rest of the rerun
_mapped = {}
for _m, _pairs in model_pairs.items():
    _s = set()
    for _d, _p in _pairs:
        _cd = canonical(_d); _gs = genes(_p)
        if _cd and _gs:
            for _g in _gs: _s.add((_cd, _g.lower()))
    _mapped[_m] = _s
    print(f"{_m}: {len(_pairs)} pairs -> {len(_s)} after name mapping")
model_pairs = _mapped
'''
def set_params(nb, params):
    for c in nb.cells:
        if c.cell_type == "code" and all(re.search(rf"^{k}\s*=", c.source, re.M) for k in params):
            for k, v in params.items():
                c.source = re.sub(rf"^({k}\s*=\s*)[^#\n]*", lambda m: m.group(1) + repr(v) + "   ", c.source, count=1, flags=re.M)
            return
    raise SystemExit(f"parameter cell with {list(params)} not found")
SKIP_HEATMAP = ('# v2 patch: exploratory branch-pair heatmap skipped (not used in the manuscript; its nested loop over\n'
                '# every branch of every pair takes hours). Outputs used downstream are unaffected.\n'
                'print("heatmap skipped")')
def patch_comborank(nb):
    # v2 patch: matplotlib >= 3.9 renamed boxplot(labels=) to tick_labels=; plotting only, results unaffected
    for c in nb.cells:
        if "boxplot(" in c.source: c.source = c.source.replace("labels=['Unverified'", "tick_labels=['Unverified'")
def patch(step, nb):
    if step == "comborank": patch_comborank(nb)
    if step in ("combinations", "contract"):
        c = next(c for c in nb.cells if "branch_pair_counts" in c.source)
        c.source = SKIP_HEATMAP
    if step == "verification":
        c = next(c for c in nb.cells if "def find_nct_name" in c.source)
        c.source = re.sub(r'(""".*?"""\n)', lambda m: m.group(1) + EXACT, c.source, count=1, flags=re.S)
        assert "v2 patch" in c.source
    if step == "rag":
        i = next(i for i, c in enumerate(nb.cells) if c.cell_type == "code" and "model_pairs" in c.source and "raw_data" in c.source)
        nb.cells.insert(i + 1, nbformat.v4.new_code_cell(RAG_MAP))
def prepare(step, params=None):
    name, p0 = P[step] if step in P else EXTRA.get(step, ("combination-candidates", {}))
    params = params or p0
    nb = nbformat.read(os.path.join(ROOT, "code", name + ".ipynb"), as_version=4)
    set_params(nb, params); patch(step, nb); return name, nb
def run(step, log, dry=False):
    t = time.time()
    if dry:
        if step == "inputs": return
        name, nb = prepare(step); d = os.path.join(ROOT, "outs_v2/patched_notebooks"); os.makedirs(d, exist_ok=True)
        nbformat.write(nb, os.path.join(d, name + (f"-{step}" if step in EXTRA else "") + "-v2.ipynb")); print(f"{step:13s} prepared (not run) -> {d}"); return
    if step == "contract":
        run_contract(log); return
    if step == "inputs":
        r = subprocess.run([sys.executable, "code/cleanup/b2_make_v2_inputs.py", "--out", "outs_v2"], cwd=ROOT)
        if r.returncode: raise SystemExit("inputs failed")
    else:
        name, nb = prepare(step)
        try:
            NotebookClient(nb, timeout=None, kernel_name="python3", resources={"metadata": {"path": os.path.join(ROOT, "code")}}).execute()
        finally:
            os.makedirs(os.path.join(ROOT, "outs_v2/executed_notebooks"), exist_ok=True)
            tag = f"-{step}" if step in EXTRA else ""      # an extra step never overwrites the main run's record
            nbformat.write(nb, os.path.join(ROOT, "outs_v2/executed_notebooks", name + tag + "-v2-executed.ipynb"))
    msg = f"{time.strftime('%F %T')}  {step:13s} ok  {time.time()-t:.0f}s"
    print(msg, flush=True); log.write(msg + "\n"); log.flush()
# ================================================================ testable-combination contract (last filter)
def run_contract(log, ks=(6, 4)):
    """Pre-specified selection protocol (Methods): K = 6, PrimeKG-curated links, FDA-approved drugs, same complementarity rule, no cutoff;
    K = 4 only if K = 6 gives no pairs. Prints counts only, never drug names."""
    import csv, random
    O = os.path.join(ROOT, "outs_v2/contract"); os.makedirs(O, exist_ok=True)
    fda = {r["drug"] for r in csv.DictReader(open(os.path.join(ROOT, "outs_v2/cleanup/drug_fda_flags.csv"), encoding="utf-8"))
           if r["fda_approved"] in ("1", "True", "true")}
    pk = {(r["drug"], r["target"]) for r in csv.DictReader(open(os.path.join(ROOT, "outs_v2/checks/primekg_links_pathway.csv"),
          encoding="utf-8")) if r["in_primekg"] == "True"}
    trip = list(csv.DictReader(open(os.path.join(ROOT, "outs_v2/overlay/overlay_triples.csv"), encoding="utf-8")))
    summ = {"contract": "pre-specified selection protocol (Methods)", "date": time.strftime("%F"),
            "pathway_links": len({(r["drug"], r["target"]) for r in trip}), "drugs_with_pathway_links": len({r["drug"] for r in trip})}
    def combos(rows, tag, k):
        tf = os.path.join(O, f"triples_{tag}.csv")
        with open(tf, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(trip[0])); w.writeheader(); w.writerows(rows)
        name, nb = prepare("contract", dict(TRIPLES_CSV=f"../outs_v2/contract/triples_{tag}.csv",
                           COVERAGE_CSV=f"{V2}/overlay/overlay_drug_coverage.csv", OUT_DIR=f"../outs_v2/contract/{tag}",
                           MIN_MODEL_COUNT=k, TOP_N_DRUGS=ALL_DRUGS))
        NotebookClient(nb, timeout=None, kernel_name="python3", resources={"metadata": {"path": os.path.join(ROOT, "code")}}).execute()
        nbformat.write(nb, os.path.join(O, f"combination-candidates-{tag}-executed.ipynb"))
        c = os.path.join(O, tag, "combination_candidates.csv")
        return list(csv.DictReader(open(c, encoding="utf-8"))) if os.path.exists(c) else []
    for k in ks:
        keep = [r for r in trip if int(float(r["model_count"])) >= k and (r["drug"], r["target"]) in pk and r["drug"] in fda]
        drugs = {r["drug"] for r in keep}
        rows_a = combos(keep, f"k{k}_A", k)                                        # complementary on contract links
        rows_b = combos([r for r in trip if r["drug"] in drugs], f"k{k}_B", 2)     # main-run rule, same drugs
        b = {frozenset((r["drug_a"], r["drug_b"])) for r in rows_b}
        passed = [r for r in rows_a if frozenset((r["drug_a"], r["drug_b"])) in b]
        summ[f"K={k}"] = {"links_pass": len({(r["drug"], r["target"]) for r in keep}), "drugs_pass": len(drugs),
                          "complementary_on_contract_links": len(rows_a),
                          "also_complementary_in_main_run_rule": len(passed)}
        if passed:
            random.Random(20261209).shuffle(passed)            # no order: the contract does not rank
            cols = ["drug_a", "drug_b", "branches_a", "branches_b", "targets_a", "targets_b"]
            with open(os.path.join(O, "contract_pairs.csv"), "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(passed)
            summ["K_used"] = k; summ["fallback_used"] = k != ks[0]; summ["testable_pairs"] = len(passed); break
    else:
        summ["K_used"] = None; summ["testable_pairs"] = 0
    json.dump(summ, open(os.path.join(O, "contract_summary.json"), "w"), indent=1)
    msg = f"{time.strftime('%F %T')}  contract      ok  K={summ['K_used']}  testable pairs {summ['testable_pairs']}"
    print(json.dumps(summ, indent=1)); print(msg, flush=True); log.write(msg + "\n"); log.flush()
    print("Before sharing anything from outs_v2/contract/: python3 code/statstrace/scan_pairs.py")
# ================================================================ other diseases: same pipeline, different pathway
DISEASES = os.path.join(ROOT, "diseases")
D_ORDER = ["branches", "overlay", "combinations", "verification", "rag", "crossval", "comborank"]
ALL_DIMS = ["D1_pathway", "D2_bulkie", "D3_rag", "D4_crossval", "D5_nct"]
def disease_info(name):
    """Read diseases/<name>/disease.json and check its files. Returns (config, list of problems)."""
    d = os.path.join(DISEASES, name); f = os.path.join(d, "disease.json")
    if not os.path.isfile(f): return None, [f"no disease.json in diseases/{name}"]
    cfg = json.load(open(f)); bad = []
    if not cfg.get("kgml"): bad.append("no pathway yet")
    elif not os.path.isfile(os.path.join(d, cfg["kgml"])): bad.append(f"pathway file {cfg['kgml']} not found")
    for k in ("trials", "rag_dir"):
        if cfg.get(k) and not os.path.exists(os.path.join(d, cfg[k])): bad.append(f"{k} {cfg[k]} not found")
    return cfg, bad
def menu():
    names = sorted(n for n in os.listdir(DISEASES) if os.path.isfile(os.path.join(DISEASES, n, "disease.json")))
    print("Lit2Net discovery: pick a disease")
    for i, n in enumerate(names, 1):
        cfg, bad = disease_info(n)
        has = [k for k in ("trials", "rag_dir") if cfg.get(k)]
        extra = f"  [with {', '.join(has)}]" if has and not bad else ""
        print(f"  {i}. {n:15s} {cfg.get('label', '') if cfg else ''}" + (f"  ({'; '.join(bad)})" if bad else extra))
    c = input("number: ").strip()
    if not c.isdigit() or not 1 <= int(c) <= len(names): raise SystemExit("no disease chosen")
    return names[int(c) - 1]
def disease_steps(name, cfg):
    """Notebook parameters for each step of a non-ER+ disease; steps without their inputs are left out."""
    O = f"../outs_v2/{name}"; D = f"../diseases/{name}"
    S = {"branches": ("er-pathway-branches", dict(KGML_FILE=f"{D}/{cfg['kgml']}", OUT_DIR=f"{O}/branches"))}
    for step in ("overlay", "combinations", "verification", "rag", "crossval", "comborank"):
        nb, params = P[step]
        S[step] = (nb, {k: (v.replace(V2 + "/", O + "/") if isinstance(v, str) and k != "BULKIE_CONSENSUS_CSV"
                                       and k != "CONSENSUS_CSV" else v) for k, v in params.items()})
    S["overlay"][1].update(KGML_FILE=f"{D}/{cfg['kgml']}", BRANCHES_JSON=f"{O}/branches/er_branches_all.json")
    if cfg.get("trials"): S["verification"][1]["NCT_PICKLE"] = f"{D}/{cfg['trials']}"
    else: del S["verification"]
    if cfg.get("rag_dir"): S["rag"][1]["RAG_DIR"] = f"{D}/{cfg['rag_dir']}"
    else: del S["rag"], S["crossval"]
    return S
def patch_disease(step, nb, name, cfg, rank_dims):
    label, pid = cfg.get("label", name), os.path.splitext(cfg["kgml"])[0]
    if step in ("branches", "overlay", "combinations"):   # labels only: titles, printed headings, summary field
        for c in nb.cells:
            c.source = (c.source.replace("ER+ Pathway (hsa04915)", f"{label} ({pid})")
                        .replace("'hsa04915 Estrogen signaling pathway'", repr(f"{pid} ({label})")).replace("ER+ ", label + " "))
    if step == "branches":
        for c in nb.cells:
            if c.source.lstrip().startswith("# ── Signaling arm definitions"):   # arms are chart labels only
                c.source = re.sub(r"ARMS = \{.*?\n\}\n", "ARMS = " + repr({k: set(v) for k, v in cfg.get("arms", {}).items()}) + "\n",
                                  c.source, count=1, flags=re.S)
                assert "ARMS = {" in c.source
    if step == "comborank":
        for c in nb.cells:
            c.source = (c.source
                .replace("rag = pd.read_csv(RAG_CONSENSUS_CSV)", "rag = pd.read_csv(RAG_CONSENSUS_CSV) if os.path.exists(RAG_CONSENSUS_CSV) "
                         "else pd.DataFrame({'drug': pd.Series(dtype=str), 'model_count': pd.Series(dtype=int)})   # disease run: no RAG")
                .replace("verif = pd.read_csv(VERIFICATION_CSV)", "verif = pd.read_csv(VERIFICATION_CSV) if os.path.exists(VERIFICATION_CSV) "
                         "else pd.DataFrame({c: pd.Series(dtype=str) for c in ('drug_a', 'drug_b', 'nct_record_count')})   # disease run: no trial set")
                .replace("DIM_COLS = ['D1_pathway', 'D2_bulkie', 'D3_rag', 'D4_crossval', 'D5_nct']",
                         f"ALL_DIMS = {ALL_DIMS!r}\nDIM_COLS = {rank_dims!r}   # disease run: ranking inputs (D5 trials never ranked)")
                .replace("for dim in DIM_COLS:\n    combos[f'{dim}_rank']", "for dim in ALL_DIMS:\n    combos[f'{dim}_rank']")
                .replace("with open(os.path.join(OUT_DIR, 'comborank_summary.json'), 'w') as f:",
                         f"summary['disease'] = {name!r}; summary['ranking_inputs'] = DIM_COLS\n"
                         "summary['note'] = ('Disease run: reduced ranking (' + ', '.join(DIM_COLS) + '); the published ER+ ranking also uses '\n"
                         "                   'D3-D4 from the RAG route. Trial records (D5) are a benchmark only.') if len(DIM_COLS) < 4 else "
                         "'Disease run: trial records (D5) are a benchmark only.'\n"
                         "with open(os.path.join(OUT_DIR, 'comborank_summary.json'), 'w') as f:"))
        src = "\n".join(c.source for c in nb.cells)
        assert "disease run: no RAG" in src and "disease run: ranking inputs" in src and "for dim in ALL_DIMS" in src and "summary['disease']" in src
def run_disease(name, start=None, only=None, dry=False):
    cfg, bad = disease_info(name)
    if bad: raise SystemExit(f"{name}: " + "; ".join(bad))
    S = disease_steps(name, cfg)
    rank_dims = ALL_DIMS[:4] if "rag" in S else ALL_DIMS[:2]
    steps = [s for s in D_ORDER if s in S]
    if only: steps = [only] if only in S else []
    elif start: steps = steps[steps.index(start):] if start in steps else []
    if not steps: raise SystemExit(f"step not available for {name} (available: {', '.join(s for s in D_ORDER if s in S)})")
    O = os.path.join(ROOT, "outs_v2", name); os.makedirs(os.path.join(O, "executed_notebooks"), exist_ok=True)
    print(f"{name}: {cfg.get('label', '')}  pathway {cfg['kgml']}  steps: {' -> '.join(steps)}  ranking: {', '.join(rank_dims)}")
    with open(os.path.join(O, "run_log.txt"), "a") as log:
        for step in steps:
            t = time.time(); nbname, params = S[step]
            nb = nbformat.read(os.path.join(ROOT, "code", nbname + ".ipynb"), as_version=4)
            set_params(nb, params); patch(step, nb); patch_disease(step, nb, name, cfg, rank_dims)
            out = os.path.join(O, "executed_notebooks", nbname + ("-patched.ipynb" if dry else "-executed.ipynb"))
            if dry: nbformat.write(nb, out); print(f"{step:13s} prepared (not run) -> {out}"); continue
            try:
                NotebookClient(nb, timeout=None, kernel_name="python3", resources={"metadata": {"path": os.path.join(ROOT, "code")}}).execute()
            finally:
                nbformat.write(nb, out)
            msg = f"{time.strftime('%F %T')}  {name} {step:13s} ok  {time.time()-t:.0f}s"; print(msg, flush=True); log.write(msg + "\n"); log.flush()
    if dry: raise SystemExit("dry run: nothing executed")
    print(f"Done. Results in outs_v2/{name}/ (withheld). Candidate pairs: outs_v2/{name}/combinations/. "
          f"Scan any file you plan to share with: python3 code/statstrace/scan_pairs.py")
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--from", dest="start", default=None, choices=sorted(set(ORDER + D_ORDER)))
    ap.add_argument("--only", choices=sorted(set(ORDER + D_ORDER + list(EXTRA) + ["contract"])))
    ap.add_argument("--disease", nargs="?", const="", default=None, help="run one disease folder in diseases/; no name shows the menu")
    ap.add_argument("--dry-run", action="store_true", help="write the patched notebooks, execute nothing"); a = ap.parse_args()
    if a.disease is not None:
        name = a.disease or menu()
        if name != "er_positive": run_disease(name, a.start, a.only, a.dry_run); raise SystemExit(0)
    a.start = a.start or "inputs"
    if a.start not in ORDER or (a.only and a.only not in ORDER + list(EXTRA) + ["contract"]):
        raise SystemExit("step not part of the ER+ pipeline")
    steps = [a.only] if a.only else ORDER[ORDER.index(a.start):]
    os.makedirs(os.path.join(ROOT, "outs_v2"), exist_ok=True)
    with open(os.path.join(ROOT, "outs_v2/rerun_log.txt"), "a") as log:
        for s in steps: run(s, log, a.dry_run)
    if a.dry_run: raise SystemExit("dry run: nothing executed")
    print("All steps done. Next: python code/viz/make_numbers.py with OUTS=outs_v2 (see RERUN_V2_README.md)")
