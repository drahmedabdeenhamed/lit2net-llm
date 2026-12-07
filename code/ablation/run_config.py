#!/usr/bin/env python3
"""Ablation A1: rerun the published pipeline (overlay -> ComboRank) on a consensus network built from a chosen
model subset and agreement threshold. Nothing in outs/ or outs_v2/ is written.
  python3 code/ablation/run_config.py CONFIG [STEP ...]      (run from hamed-litmine/)
CONFIG: k1..k6 (all six models, at least k agree) | single_<i> (model i alone) | drop_<i> (five models, k = 2)
STEP: consensus overlay combinations verification rag crossval comborank (default: all, in order).
Notebooks are the published ones with the same patches as code/cleanup/run_rerun_v2.py, plus two ablation changes:
the bulk-network filters in pathway-overlay, combination-candidates, drug-comb-verifications and pipeline-crossvalidation use >= 1 (the consensus file is already
filtered by this script); the RAG consensus keeps its published threshold (2 of 5)."""
import csv, os, re, shutil, sys, time
sys.path.insert(0, "code/cleanup")
import nbformat
from nbclient import NotebookClient
import run_rerun_v2 as RR
MODELS = ["Llama-3.1-8B-Instruct", "Qwen-Qwen2.5-7B-Instruct", "google-gemma-2-9b-it", "google_gemma-2b-it",
          "mistralai-Mistral-7B-Instruct-v0.3", "mistralai_Mistral-7B-Instruct-v0.2"]
def config(name):
    if name.startswith("k"): return list(range(6)), int(name[1:])
    if name.startswith("single_"): return [int(name.split("_")[1])], 1
    if name.startswith("drop_"): i = int(name.split("_")[1]); return [j for j in range(6) if j != i], 2
    raise SystemExit("unknown config " + name)
cfg = sys.argv[1]; steps = sys.argv[2:] or ["consensus"] + list(RR.P)
subset, k = config(cfg); O = f"outs_ablation/{cfg}"; V = f"../{O}"
for d in ("networks", "inputs", "executed_notebooks"): os.makedirs(f"{O}/{d}", exist_ok=True)
log = open(f"{O}/run_log.txt", "a")
def done(step, t): m = f"{time.strftime('%F %T')}  {cfg} {step:13s} ok {time.time()-t:.0f}s"; print(m, flush=True); log.write(m + "\n"); log.flush()
for step in steps:
    t = time.time()
    if step == "consensus":
        mask = sum(1 << i for i in subset); n = 0
        with open("outs_ablation/edges_v2_bits.csv", encoding="utf-8") as fi, \
             open(f"{O}/networks/consensus_edges_v2_mc2.csv", "w", newline="", encoding="utf-8") as fo:
            w = csv.writer(fo); w.writerow(["drug", "target", "model_count", "total_frequency", "models", "interaction_types", "drug_key", "target_key"])
            for r in csv.DictReader(fi):
                b = int(r["bits"]) & mask; c = bin(b).count("1")
                if c < k: continue
                n += 1; w.writerow([r["drug"], r["target"], c, sum(int(r[f"freq_{i}"]) for i in subset), "|".join(MODELS[i] for i in range(6) if b >> i & 1), "", r["drug_key"], r["target_key"]])
        shutil.copy("outs_v2/inputs/processed-nct-2496_v2.pkl", f"{O}/inputs/")
        open(f"{O}/config.txt", "w").write(f"models={[MODELS[i] for i in subset]}\nmin_agreement={k}\nedges={n}\n")
        done(step, t); continue
    name, params = RR.P[step]
    params = {kk: (v.replace("../outs_v2", V) if isinstance(v, str) else v) for kk, v in params.items()}
    nb = nbformat.read(os.path.join("code", name + ".ipynb"), as_version=4)
    RR.set_params(nb, params); RR.patch(step, nb)
    if step in ("overlay", "combinations", "verification"): RR.set_params(nb, {"MIN_MODEL_COUNT": 1})   # consensus file already filtered
    if step == "crossval":
        for c in nb.cells:
            c.source = c.source.replace("bulkie_raw['model_count'] >= MIN_MODEL_COUNT", "bulkie_raw['model_count'] >= 1") \
                               .replace("overlay_raw['model_count'] >= MIN_MODEL_COUNT", "overlay_raw['model_count'] >= 1")
    try:
        NotebookClient(nb, timeout=None, kernel_name="python3", resources={"metadata": {"path": "code"}}).execute()
    finally:
        nbformat.write(nb, f"{O}/executed_notebooks/{name}-executed.ipynb")
    done(step, t)
# Free disk: the three largest intermediates (about 1.8 GB each) are not needed once ComboRank has run.
if "comborank" in steps:
    for p in ("verifications/unverified_combinations.csv", "verifications/verification_results.csv", "combinations/combination_candidates.csv"):
        if os.path.exists(f"{O}/{p}"): os.remove(f"{O}/{p}")
