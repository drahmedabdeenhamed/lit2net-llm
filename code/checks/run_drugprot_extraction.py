#!/usr/bin/env python3
"""Run the published extraction notebook over the DrugProt gold abstracts, once per model, without opening Jupyter.

The notebook is not rewritten: code/pubmed-general-notebook-for-every-model.ipynb is copied, three values are
replaced (the model, the input MEDLINE file, the output file), and the copy is executed, the same way
code/cleanup/run_rerun_v2.py and code/ablation/run_config.py run the other published notebooks. Prompt P4, the
parsing and the concurrency are whatever the notebook does today, so this benchmarks the published system.

vLLM serves one model at a time, so the model is taken from the server unless --model says otherwise: start vLLM
with one of the six extraction models, run this, then start the next and run it again.

  python3 code/checks/run_drugprot_extraction.py --split development            (model from the server)
  python3 code/checks/run_drugprot_extraction.py --split development --model mistralai/Mistral-7B-Instruct-v0.2
  python3 code/checks/run_drugprot_extraction.py --split development --dry-run  (write the patched notebook only)

Output: outs_drugprot/drug_targets_<tag>_<split>.json, read by code/checks/drugprot_benchmark.py --score.
<tag> defaults to the model id with "/" replaced by "-"; pass --tag to match a published file name exactly
(the six are Llama-3.1-8B-Instruct, Qwen-Qwen2.5-7B-Instruct, google-gemma-2-9b-it, google_gemma-2b-it,
mistralai-Mistral-7B-Instruct-v0.3, mistralai_Mistral-7B-Instruct-v0.2)."""
import argparse, json, os, re, sys, time, urllib.request
import nbformat
from nbclient import NotebookClient
ROOT = os.path.abspath("."); NB = "code/pubmed-general-notebook-for-every-model.ipynb"
OUT = "outs_drugprot"; HOST = os.environ.get("VLLM_HOST", "http://127.0.0.1:8000")

def served():
    try:
        with urllib.request.urlopen(HOST + "/v1/models", timeout=10) as r:
            d = json.load(r)["data"]
    except Exception as e:
        sys.exit(f"cannot ask {HOST} which model it serves ({e}); start vLLM, or pass --model")
    if not d: sys.exit(f"{HOST} serves no model")
    if len(d) > 1: print(f"note: {HOST} serves {len(d)} models, using the first")
    return d[0]["id"]

def patch(nb, model, src, dest):
    """Set the model, the input file and the output file. Every other cell is left as published."""
    hits = {"model": 0, "input": 0, "output": 0}
    for c in nb.cells:
        if c.cell_type != "code": continue
        s, n = re.subn(r'^vllm_model\s*=\s*".*?"', f'vllm_model = "{model}"', c.source, flags=re.M)
        hits["model"] += n
        s, n = re.subn(r'read_pubmed_file\(\s*".*?"\s*\)', f'read_pubmed_file("{src}")', s); hits["input"] += n
        s, n = re.subn(r'open\(\s*"\.\./outs/drug_targets_.*?"\s*,\s*"w"\s*\)', f'open("{dest}", "w")', s)
        hits["output"] += n
        c.source = s
    for k, v in hits.items():
        if v != 1: sys.exit(f"expected exactly one {k} line in {NB}, found {v}; the notebook has changed")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", choices=["training", "development"], default="development")
    ap.add_argument("--model", help="model id to put in the notebook (default: ask the vLLM server)")
    ap.add_argument("--tag", help="output file tag (default: the model id with / replaced by -)")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    if not os.path.exists(NB): sys.exit(f"run from hamed-litmine/: {NB} not found")
    src = f"data/reference/drugprot/drugprot_{a.split}.medline"
    if not os.path.exists(src): sys.exit(f"missing {src}; run code/checks/drugprot_benchmark.py --prepare --split {a.split}")
    model = a.model or served(); tag = a.tag or model.replace("/", "-")
    os.makedirs(f"{OUT}/executed_notebooks", exist_ok=True)
    dest = f"{OUT}/drug_targets_{tag}_{a.split}.json"
    if os.path.exists(dest): sys.exit(f"{dest} exists already; delete it or pass another --tag")
    nb = nbformat.read(NB, as_version=4); patch(nb, model, "../" + src, "../" + dest)
    ex = f"{OUT}/executed_notebooks/drugprot_{tag}_{a.split}.ipynb"
    if a.dry_run:
        nbformat.write(nb, ex); print(f"dry run: patched notebook written to {ex}, nothing executed")
        print(f"  model={model}  input={src}  output={dest}"); return
    print(f"{a.split}: model {model} -> {dest}", flush=True); t = time.time()
    try:
        NotebookClient(nb, timeout=None, kernel_name="python3",
                       resources={"metadata": {"path": os.path.join(ROOT, "code")}}).execute()
    finally:
        nbformat.write(nb, ex)
    n = len(json.load(open(dest))) if os.path.exists(dest) else 0
    msg = f"{time.strftime('%F %T')}  drugprot {a.split} {tag}: {n} records in {time.time()-t:.0f}s"
    print(msg, flush=True)
    with open(f"{OUT}/run_log.txt", "a") as f: f.write(msg + "\n")

if __name__ == "__main__":
    main()
