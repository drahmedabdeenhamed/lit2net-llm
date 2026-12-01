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
Notebooks are not edited: each is copied, its parameter cell values replaced, any patch below applied,
and the executed copy saved to outs_v2/executed_notebooks/. A log goes to outs_v2/rerun_log.txt."""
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
    if step == "combinations":
        c = next(c for c in nb.cells if "branch_pair_counts" in c.source)
        c.source = SKIP_HEATMAP
    if step == "verification":
        c = next(c for c in nb.cells if "def find_nct_name" in c.source)
        c.source = re.sub(r'(""".*?"""\n)', lambda m: m.group(1) + EXACT, c.source, count=1, flags=re.S)
        assert "v2 patch" in c.source
    if step == "rag":
        i = next(i for i, c in enumerate(nb.cells) if c.cell_type == "code" and "model_pairs" in c.source and "raw_data" in c.source)
        nb.cells.insert(i + 1, nbformat.v4.new_code_cell(RAG_MAP))
def prepare(step):
    name, params = P[step]
    nb = nbformat.read(os.path.join(ROOT, "code", name + ".ipynb"), as_version=4)
    set_params(nb, params); patch(step, nb); return name, nb
def run(step, log, dry=False):
    t = time.time()
    if dry:
        if step == "inputs": return
        name, nb = prepare(step); d = os.path.join(ROOT, "outs_v2/patched_notebooks"); os.makedirs(d, exist_ok=True)
        nbformat.write(nb, os.path.join(d, name + "-v2.ipynb")); print(f"{step:13s} prepared (not run) -> {d}"); return
    if step == "inputs":
        r = subprocess.run([sys.executable, "code/cleanup/b2_make_v2_inputs.py", "--out", "outs_v2"], cwd=ROOT)
        if r.returncode: raise SystemExit("inputs failed")
    else:
        name, nb = prepare(step)
        try:
            NotebookClient(nb, timeout=None, kernel_name="python3", resources={"metadata": {"path": os.path.join(ROOT, "code")}}).execute()
        finally:
            os.makedirs(os.path.join(ROOT, "outs_v2/executed_notebooks"), exist_ok=True)
            nbformat.write(nb, os.path.join(ROOT, "outs_v2/executed_notebooks", name + "-v2-executed.ipynb"))
    msg = f"{time.strftime('%F %T')}  {step:13s} ok  {time.time()-t:.0f}s"
    print(msg, flush=True); log.write(msg + "\n"); log.flush()
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--from", dest="start", default="inputs", choices=ORDER)
    ap.add_argument("--only", choices=ORDER)
    ap.add_argument("--dry-run", action="store_true", help="write the patched notebooks, execute nothing"); a = ap.parse_args()
    steps = [a.only] if a.only else ORDER[ORDER.index(a.start):]
    os.makedirs(os.path.join(ROOT, "outs_v2"), exist_ok=True)
    with open(os.path.join(ROOT, "outs_v2/rerun_log.txt"), "a") as log:
        for s in steps: run(s, log, a.dry_run)
    if a.dry_run: raise SystemExit("dry run: nothing executed")
    print("All steps done. Next: python code/viz/make_numbers.py with OUTS=outs_v2 (see RERUN_V2_README.md)")
