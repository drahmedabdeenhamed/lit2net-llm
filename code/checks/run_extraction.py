#!/usr/bin/env python3
"""Run the published extraction over a MEDLINE file against any OpenAI-compatible endpoint (NRP, Ollama).

The notebook code/pubmed-general-notebook-for-every-model.ipynb was written for vLLM on a GPU machine
(http://127.0.0.1:8000) that is no longer available. This script keeps that notebook's prompt and parsing and
replaces only the transport and the driver loop:

  prompt P4 and the JSON parsing are loaded FROM THE NOTEBOOK at run time (build_llm_prompt, extract_json_block),
  never retyped here, and the SHA-256 of the prompt template is written beside the output so a reader can check
  that the benchmarked prompt is the published one.

Everything else follows the notebook: the abstract is sent without the title, a record whose prompt exceeds 8000
characters is skipped, max_tokens is 2048, and the output is a JSON list of [pmid, parsed] in the same shape as
outs/drug_targets_<model>_<date>.json. Temperature is left unset by default, as in the notebook; --temperature 0
makes a run repeatable and should be stated if used.

Endpoint: --host (default $NRP_HOST or https://ellm.nrp-nautilus.io/v1). A key is read from --env-file or the
environment when the endpoint needs one; Ollama (http://localhost:11434/v1) needs none.
Interrupted runs resume: every answer is cached next to the output, so rerunning the same command continues.

  python3 code/checks/run_extraction.py --input data/reference/drugprot/drugprot_development.medline \
      --model gemma --tag gemma-4-31B --out outs_drugprot/drug_targets_gemma-4-31B_development.json --env-file .env
  python3 code/checks/run_extraction.py --input ... --host http://localhost:11434/v1 --model gemma2:9b --tag gemma-2-9b --out ...

--cli claude (or codex) sends each prompt through the Claude Code command line (subscription login, no API key) instead of an
HTTP endpoint, as close to a bare model call as the CLI allows: no system prompt (--system-prompt ""), no tools
(--tools ""), customizations, MCP servers and slash commands off, no saved session, run from an empty folder.
The prompt and the parsing are the published ones, as above. Temperature and max_tokens cannot be set through the
CLI and are recorded as not applied; --effort sets the thinking effort and is recorded.
  python3 code/checks/run_extraction.py --input ... --cli claude --model claude-opus-5-5 --effort medium \
      --tag claude-opus-5-5 --out outs_drugprot/drug_targets_claude-opus-5-5_development.json --workers 4
--cli codex runs `codex exec` as bare as it allows: your Codex config and rules not loaded, read-only sandbox, run
from an empty folder, no saved session. Codex has no switch to remove its agent instructions or its tools, so its
models answer through the Codex agent; state this when reporting. The final message is read from -o.
"""
import argparse, hashlib, json, os, re, shlex, subprocess, sys, tempfile, threading, time, types, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
NB = "code/pubmed-general-notebook-for-every-model.ipynb"
MAX_PROMPT, MAX_TOKENS = 8000, 2048            # as published

def from_notebook():
    """build_llm_prompt and extract_json_block, taken from the published notebook itself (read as plain JSON,
    so this script needs nothing beyond the standard library)."""
    sys.modules.setdefault("aiohttp", types.ModuleType("aiohttp"))   # imported by that cell, not used here
    ns = {}
    for c in json.load(open(NB, encoding="utf-8"))["cells"]:
        if c.get("cell_type") != "code": continue
        src = c["source"] if isinstance(c["source"], str) else "".join(c["source"])
        if "def build_llm_prompt" in src or "def extract_json_block" in src: exec(src, ns)
    for f in ("build_llm_prompt", "extract_json_block"):
        if f not in ns: sys.exit(f"{f} not found in {NB}")
    return ns["build_llm_prompt"], ns["extract_json_block"]

def read_medline(path):
    """MEDLINE records as Bio.Medline yields them (fields joined, continuation lines appended). Bio is used when
    it is installed, so the published reader is preferred; otherwise this reader does the same for these files."""
    try:
        from Bio import Medline
        return list(Medline.parse(open(path, encoding="utf-8")))
    except ImportError:
        pass
    out, rec, field = [], {}, None
    for line in open(path, encoding="utf-8", errors="replace"):
        line = line.rstrip("\n")
        if not line.strip():
            if rec: out.append(rec); rec, field = {}, None
            continue
        if len(line) > 5 and line[4:6] == "- ":
            field = line[:4].strip(); v = line[6:]
            rec[field] = (rec[field] + " " + v) if field in rec else v
        elif field and line.startswith("      "):
            rec[field] += " " + line.strip()
    if rec: out.append(rec)
    return out

def key_for(host, env_file):
    if "localhost" in host or "127.0.0.1" in host: return None
    k = os.environ.get("NRP_API_KEY")
    if not k and env_file and os.path.exists(env_file):
        for l in open(env_file):
            m = re.match(r"\s*(?:export\s+)?NRP_API_KEY\s*=\s*['\"]?([^'\"\s]+)", l)
            if m: k = m.group(1)
    return k

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="MEDLINE file")
    ap.add_argument("--model", required=True, help="model name at the endpoint")
    ap.add_argument("--tag", required=True, help="name for this model in the output file")
    ap.add_argument("--out", required=True, help="output JSON, the shape the notebook writes")
    ap.add_argument("--host", default=os.environ.get("NRP_HOST", "https://ellm.nrp-nautilus.io/v1"))
    ap.add_argument("--env-file"); ap.add_argument("--limit", type=int, help="first N records only")
    ap.add_argument("--workers", type=int, default=4, help="concurrent requests (the notebook used 4)")
    ap.add_argument("--temperature", type=float, help="unset by default, as in the notebook")
    ap.add_argument("--timeout", type=int, default=180)
    ap.add_argument("--retry-unparsed", action="store_true",
                    help="ask again for records whose cached reply was not the expected JSON (empty or cut off), "
                         "keeping the rest; use with a larger --max-tokens")
    ap.add_argument("--max-tokens", type=int, default=MAX_TOKENS, dest="max_tokens",
                    help="reply budget; 2048 as published. Reasoning models can spend it before answering, "
                         "which shows up as an empty or truncated reply; raising it must be stated in the paper.")
    ap.add_argument("--cli", choices=["claude", "codex"], help="send prompts through this command line tool instead of --host")
    ap.add_argument("--effort", choices=["low", "medium", "high", "xhigh", "max"],
                    help="with --cli: reasoning effort, fixed for the whole run and recorded "
                         "(codex: passed as -c model_reasoning_effort)")
    a = ap.parse_args()
    if a.cli: a.host = f"cli:{a.cli}"
    if not os.path.exists(NB): sys.exit(f"run from hamed-litmine/: {NB} not found")
    build_prompt, parse = from_notebook()
    tmpl = build_prompt("", ""); sha = hashlib.sha256(tmpl.encode()).hexdigest()
    recs = [r for r in read_medline(a.input) if "AB" in r]
    if a.limit: recs = recs[:a.limit]
    key = None if a.cli else key_for(a.host, a.env_file)
    if not a.cli and key is None and "localhost" not in a.host and "127.0.0.1" not in a.host:
        sys.exit("no NRP_API_KEY (environment or --env-file)")
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    cache_path = a.out + ".cache.jsonl"; cache = {}
    if os.path.exists(cache_path):
        for l in open(cache_path, encoding="utf-8"):
            d = json.loads(l)
            if not d.get("ok"): continue
            r = d["response"]
            if a.retry_unparsed and not (isinstance(r, dict) and "relationships" in r): continue  # ask this one again
            cache[d["pmid"]] = r
    todo = [r for r in recs if r["PMID"] not in cache and len(build_prompt(r["PMID"], r["AB"])) <= MAX_PROMPT]
    skipped = sum(1 for r in recs if len(build_prompt(r["PMID"], r["AB"])) > MAX_PROMPT)
    print(f"{a.tag} on {a.host}: {len(recs)} records, {len(cache)} cached, {len(todo)} to do, "
          f"{skipped} over the {MAX_PROMPT}-character prompt limit (skipped, as published)", flush=True)

    empty = tempfile.mkdtemp(prefix="lit2net_cli_")          # no CLAUDE.md or project files can be read from here
    cli_version = None
    if a.cli == "claude":
        cli_version = subprocess.run(["claude", "--version"], capture_output=True, text=True).stdout.strip()
        cli_cmd = ["claude", "-p", "--model", a.model, "--system-prompt", "", "--tools", "",
                   "--safe-mode", "--strict-mcp-config", "--disable-slash-commands", "--no-session-persistence",
                   "--permission-prompts", "none", "--output-format", "json"] + (["--effort", a.effort] if a.effort else [])

    if a.cli == "codex":
        cli_version = subprocess.run(["codex", "--version"], capture_output=True, text=True).stdout.strip()
        cli_cmd = ["codex", "exec", "-m", a.model, "--ephemeral", "--ignore-user-config", "--ignore-rules",
                   "--skip-git-repo-check", "-s", "read-only", "-C", empty, "--color", "never"] + \
                  (["-c", f'model_reasoning_effort="{a.effort}"'] if a.effort else [])

    def ask_cli(rec):
        prompt = build_prompt(rec["PMID"], rec["AB"]); err = None
        for attempt in range(4):
            try:
                if a.cli == "codex":                       # the last message goes to its own file, read back here
                    last = os.path.join(empty, f"last_{rec['PMID']}_{threading.get_ident()}.txt")
                    r = subprocess.run(cli_cmd + ["-o", last, "-"], input=prompt, capture_output=True, text=True,
                                       timeout=a.timeout, cwd=empty)
                    content = open(last, encoding="utf-8").read() if os.path.exists(last) else ""
                    if os.path.exists(last): os.remove(last)
                    if r.returncode != 0 or not content.strip():
                        err = (r.stderr or r.stdout or f"exit {r.returncode}")[-200:]
                        time.sleep(10 * (attempt + 1)); continue
                else:
                    r = subprocess.run(cli_cmd, input=prompt, capture_output=True, text=True, timeout=a.timeout, cwd=empty)
                    d = json.loads(r.stdout) if r.stdout.strip() else {}
                    if r.returncode != 0 or d.get("is_error") or "result" not in d:
                        err = (d.get("result") or r.stderr or r.stdout or f"exit {r.returncode}")[:200]
                        time.sleep(10 * (attempt + 1)); continue
                    content = d["result"] or ""
                j = parse(content)
                return (j if j is not None else content), None
            except Exception as e:
                err = f"{type(e).__name__}: {e}"[:200]; time.sleep(10 * (attempt + 1))
        return None, err

    def ask(rec):
        if a.cli: return ask_cli(rec)
        body = {"model": a.model, "messages": [{"role": "user", "content": build_prompt(rec["PMID"], rec["AB"])}],
                "max_tokens": a.max_tokens}
        if a.temperature is not None: body["temperature"] = a.temperature
        h = {"Content-Type": "application/json"} | ({"Authorization": f"Bearer {key}"} if key else {})
        for attempt in range(4):
            try:
                req = urllib.request.Request(a.host.rstrip("/") + "/chat/completions", data=json.dumps(body).encode(), headers=h)
                with urllib.request.urlopen(req, timeout=a.timeout) as r: d = json.load(r)
                if "choices" not in d: return None, json.dumps(d)[:300]
                m = d["choices"][0]["message"]
                content = m.get("content") or m.get("reasoning_content") or ""
                j = parse(content)
                return (j if j is not None else content), None
            except Exception as e:
                err = f"{type(e).__name__}: {e}"[:200]; time.sleep(5 * (attempt + 1))
        return None, err

    lock = threading.Lock(); done = [0]; failed = [0]; t0 = time.time()
    with open(cache_path, "a", encoding="utf-8") as cf, ThreadPoolExecutor(a.workers) as ex:
        def one(rec):
            resp, err = ask(rec)
            with lock:
                ok = err is None
                cf.write(json.dumps({"pmid": rec["PMID"], "ok": ok, "response": resp, "error": err}) + "\n"); cf.flush()
                if ok: cache[rec["PMID"]] = resp
                else: failed[0] += 1
                done[0] += 1
                if done[0] % 50 == 0:
                    r = done[0] / max(time.time() - t0, 1)
                    print(f"  {done[0]}/{len(todo)}  {failed[0]} failed  {r:.1f}/s  "
                          f"eta {(len(todo)-done[0])/max(r,1e-9)/60:.0f} min", flush=True)
        for f in as_completed([ex.submit(one, r) for r in todo]): f.result()
    results = [[r["PMID"], cache[r["PMID"]]] for r in recs if r["PMID"] in cache]
    json.dump(results, open(a.out, "w", encoding="utf-8"), indent=2)
    meta = {"tag": a.tag, "model": a.model, "host": a.host, "input": a.input, "records": len(recs),
            "answered": len(results), "skipped_long_prompt": skipped, "failed": failed[0],
            "temperature": None if a.cli else a.temperature, "max_tokens": None if a.cli else a.max_tokens,
            "workers": a.workers, "cli": a.cli, "cli_version": cli_version, "effort": a.effort,
            "cli_command": shlex.join(cli_cmd) if a.cli else None,
            "prompt_template_sha256": sha, "prompt_source": NB, "date": time.strftime("%F %T"),
            "seconds": round(time.time() - t0)}
    json.dump(meta, open(a.out.replace(".json", "") + ".meta.json", "w"), indent=1)
    print(json.dumps(meta, indent=1))
    if failed[0]: print(f"WARNING: {failed[0]} records had no answer; rerun the same command to retry them")

if __name__ == "__main__":
    main()
