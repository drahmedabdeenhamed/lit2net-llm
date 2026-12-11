#!/usr/bin/env python3
"""Run the six published extraction models over a gold corpus with Ollama, one after another, unattended.

Why Ollama for the benchmark: the six models are pinned tags on this machine, so anyone can rerun them. Models
served behind an API alias can change underneath the name without the output showing it. The weights here are
Ollama's quantized builds of the same models, not the fp16 weights of the published run, and the paper says so.

Each model is run by code/checks/run_extraction.py, which takes prompt P4 and the JSON parsing from the published
notebook. This script only chooses the models and the order. A model whose output already exists is skipped, and a
model interrupted part way resumes from its cache, so the run can be stopped and restarted freely.

Before the first long run, pin the context size, or Ollama may truncate the prompt silently:
  python3 code/checks/run_ollama_panel.py --write-modelfiles      writes code/checks/ollama/*.Modelfile
  then, for each:  ollama create <name>-lit2net -f code/checks/ollama/<name>.Modelfile
  and run with --pinned to use the created models.
Check what a tag uses with:  ollama show gemma2:9b

  python3 code/checks/run_ollama_panel.py --split development [--panel published|new] [--limit N] [--workers N]
      [--max-tokens N] [--pinned] [--dry-run]

--panel published (default) runs the six published extraction models. --panel new runs six current-generation open
models chosen on Dec 9, 2026, before any results, as a separate comparison panel for the ablation and supplement
(never mixed into the published one): Gemma 4 E2B and 12B, Qwen3.5 9B, Ministral 3 8B, Mistral Small 3.2 24B,
gpt-oss 20B. Several of them are thinking models; use --max-tokens 8000 and test with --limit 20 first."""
import argparse, json, os, subprocess, sys, time
HOST = "http://localhost:11434/v1"
RUN = "code/checks/run_extraction.py"
MODELS = [                                  # (ollama tag, output tag = the published model name)
    ("gemma2:2b", "google_gemma-2b-it"),
    ("qwen2.5:7b", "Qwen-Qwen2.5-7B-Instruct"),
    ("mistral:7b-instruct-v0.2-q4_K_M", "mistralai_Mistral-7B-Instruct-v0.2"),
    ("mistral:7b-instruct-v0.3-q4_K_M", "mistralai-Mistral-7B-Instruct-v0.3"),
    ("llama3.1:8b", "Llama-3.1-8B-Instruct"),
    ("gemma2:9b", "google-gemma-2-9b-it"),
]                                           # smallest first, so a problem shows up early
NEW = [                                     # chosen Dec 9, 2026, before any results; report all six
    ("gemma4:e2b", "gemma4-e2b"),
    ("ministral-3:8b", "ministral-3-8b"),
    ("qwen3.5:9b", "qwen3.5-9b"),
    ("gemma4:12b", "gemma4-12b"),
    ("gpt-oss:20b", "gpt-oss-20b"),
    ("mistral-small3.2", "mistral-small3.2-24b"),
]                                           # smallest first
PANELS = {"published": MODELS, "new": NEW}
NUM_CTX = 8192
OUT = "outs_drugprot"; MF = "code/checks/ollama"

def modelfiles(models=MODELS):
    os.makedirs(MF, exist_ok=True)
    for tag, name in models:
        p = f"{MF}/{name}.Modelfile"
        open(p, "w").write(f"FROM {tag}\nPARAMETER num_ctx {NUM_CTX}\n")
        print(f"{p}\n  ollama create {name}-lit2net -f {p}")
    print(f"\nThen rerun with --pinned to use the created models.")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", default="development")
    ap.add_argument("--panel", choices=sorted(PANELS), default="published", help="which model list to run")
    ap.add_argument("--limit", type=int, help="first N abstracts only")
    ap.add_argument("--workers", type=int, default=1, help="one at a time suits a single local GPU")
    ap.add_argument("--max-tokens", type=int, dest="max_tokens",
                    help="reply budget passed to run_extraction.py; unset keeps its published 2048")
    ap.add_argument("--timeout", type=int, help="seconds per reply, passed to run_extraction.py (its default is 180); "
                    "thinking models may need 600")
    ap.add_argument("--pinned", action="store_true", help="use the <name>-lit2net models created from the Modelfiles")
    ap.add_argument("--write-modelfiles", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    models = PANELS[a.panel]
    if a.write_modelfiles: modelfiles(models); return
    if not os.path.exists(RUN): sys.exit(f"run from hamed-litmine/: {RUN} not found")
    src = f"data/reference/drugprot/drugprot_{a.split}.medline"
    if not os.path.exists(src): sys.exit(f"missing {src}; run code/checks/drugprot_benchmark.py --prepare --split {a.split}")
    os.makedirs(OUT, exist_ok=True); log = open(f"{OUT}/ollama_panel_log.txt", "a")
    for i, (tag, name) in enumerate(models, 1):
        model = f"{name}-lit2net" if a.pinned else tag
        out = f"{OUT}/drug_targets_{name}_{a.split}.json"
        if os.path.exists(out):
            print(f"[{i}/{len(models)}] {name}: done already ({out})"); continue
        cmd = [sys.executable, RUN, "--input", src, "--model", model, "--tag", name, "--out", out,
               "--host", HOST, "--workers", str(a.workers), "--temperature", "0"]
        if a.limit: cmd += ["--limit", str(a.limit)]
        if a.max_tokens: cmd += ["--max-tokens", str(a.max_tokens)]
        if a.timeout: cmd += ["--timeout", str(a.timeout)]
        print(f"\n[{i}/{len(models)}] {name}  ({model})\n  " + " ".join(cmd), flush=True)
        if a.dry_run: continue
        t = time.time(); r = subprocess.run(cmd)
        n = len(json.load(open(out))) if os.path.exists(out) else 0
        msg = (f"{time.strftime('%F %T')}  {name:36s} {'ok' if r.returncode == 0 else 'FAILED'}  "
               f"{n} records  {(time.time()-t)/60:.0f} min")
        print(msg, flush=True); log.write(msg + "\n"); log.flush()
        if r.returncode != 0: print("  stopping; fix the error and rerun, finished models are skipped"); return
    print(f"\nAll models done. Score with:\n  python3 code/checks/drugprot_benchmark.py --score --split {a.split} --panel {a.panel}")

if __name__ == "__main__":
    main()
