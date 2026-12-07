#!/usr/bin/env python3
"""TRIPOD-LLM checklist for the journal manuscript (Gallifant et al., Nat Med 2025;31:60-69).

For each checklist item it reports where the manuscript covers it (section and line, found by
pattern search in manuscript/main.tex and supplementary.tex), facts computed from the data
and code, statements only the authors can make (tripod_author.json), or why the item does not apply.
Items with no source are printed as GAP. Writes manuscript/tables/tripod_llm_checklist.tex.

Run from hamed-litmine/:  python3 code/statstrace/statstrace.py --tripod
Item wording is paraphrased and the numbering follows the published checklist (Table 2 and the
abstract checklist); check both against the published paper before submission.
"""
import csv, glob, json, os, re
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN, SUPP = "manuscript/main.tex", "manuscript/supplementary.tex"
OUT = "manuscript/tables/tripod_llm_checklist.tex"
MEDLINE = "data/inhibitor_query_12172025.medline"
CACHE = os.path.join(HERE, "tripod_cache.json")
VOTES = [("first sample", "outs_v2_valfix-before/cleanup/vote_sample_votes.csv"),
         ("second sample", "outs_v2/cleanup/vote_sample_votes_s2.csv")]
SIX = ["Llama-3.1-8B-Instruct", "Qwen2.5-7B-Instruct", "gemma-2-9b-it", "gemma-2b-it",
       "Mistral-7B-Instruct-v0.2", "Mistral-7B-Instruct-v0.3"]

# Our study: design M (LLM methods) and E (evaluation); tasks IR (extraction) and C (judge votes).
DESIGN, TASKS = {"M", "E"}, {"IR", "C"}
A = "All"

# ---------------------------------------------------------------- manuscript search
def load(path):
    lines = open(path, encoding="utf-8").read().split("\n")
    heads, cur = [], "Front matter"
    for i, l in enumerate(lines):
        m = re.match(r"\\(sub)?section\*\{(.+)\}\s*$", l)
        if m: cur = re.sub(r"\\[a-zA-Z]+\{\}", "", m.group(2)) if not m.group(1) else cur.split(":")[0] + ": " + m.group(2)
        if "\\begin{abstract}" in l: cur = "Abstract"
        if "\\title{" in l: heads.append("Title"); continue
        heads.append(cur)
    return lines, heads
DOCS = {}
def doc(which):
    if which not in DOCS: DOCS[which] = load(MAIN if which == "main" else SUPP)
    return DOCS[which]

def tidy(h):
    h = re.sub(r"\\[a-zA-Z]+\{\}", "", h); h = h.replace("--", "-").replace("$", "")
    return re.sub(r"\\[a-zA-Z]+\^?\{?\+?\}?", "", h)

def find(pat, scope="main"):
    """First line matching pat. scope: main | supp | Title | Abstract | <section prefix>."""
    which = "supp" if scope == "supp" else "main"
    lines, heads = doc(which)
    for i, (l, h) in enumerate(zip(lines, heads)):
        if l.lstrip().startswith("%"): continue
        if scope not in ("main", "supp") and not h.startswith(scope): continue
        if re.search(pat, l):
            where = ("Supplementary: " if which == "supp" else "") + tidy(h)
            return f"{where} (line {i+1})"
    return None

# ---------------------------------------------------------------- facts from data and code
def corpus_years():
    st = os.stat(MEDLINE); key = f"{st.st_size}:{int(st.st_mtime)}"
    c = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    if c.get("medline_key") == key: return c["years"]
    ys, has_ab, dp = [], False, None
    def flush():
        if has_ab and dp: ys.append(dp)
    with open(MEDLINE, encoding="utf-8", errors="replace") as f:
        for l in f:
            if l.startswith("PMID-"): flush(); has_ab, dp = False, None
            elif l.startswith("AB  -"): has_ab = True
            elif l.startswith("DP  -"):
                m = re.search(r"(\d{4})", l); dp = int(m.group(1)) if m else None
    flush()
    ys.sort(); n = len(ys)
    r = {"n": n, "min": ys[0], "max": ys[-1], "p01": ys[n // 100], "median": ys[n // 2]}
    c.update(medline_key=key, years=r); json.dump(c, open(CACHE, "w"), indent=1)
    return r

def corpus_dates():
    r = corpus_years()
    return (f"publication years of the {r['n']:,} MEDLINE records with an abstract: {r['min']} to {r['max']} "
            f"(1st percentile {r['p01']}, median {r['median']})")

def nb_text(path):
    nb = json.load(open(path)); src, out = [], []
    for cell in nb["cells"]:
        src.append("".join(cell.get("source", [])))
        for o in cell.get("outputs", []):
            out.append("".join(o.get("text", [])) + "".join(o.get("data", {}).get("text/plain", [])))
    return "\n".join(src), "\n".join(out)

def inference_settings():
    s = []
    src, _ = nb_text("code/pubmed-general-notebook-for-every-model.ipynb")
    mt = re.search(r'"max_tokens"\s*:\s*(\d+)', src)
    s.append(f"bulk extraction (vLLM): max_tokens {mt.group(1) if mt else '?'}, "
             + ("temperature set in code" if re.search(r'"temperature"', src) else "sampling parameters not set, so vLLM defaults apply"))
    vl = open("docs/running-a-vllm-model.txt").read() if os.path.exists("docs/running-a-vllm-model.txt") else ""
    tp = re.search(r"--tensor-parallel-size\s+(\d+)", vl)
    if tp: s.append(f"vLLM tensor parallel size {tp.group(1)}")
    src, _ = nb_text("code/er+_drug-protein-interaction.ipynb")
    s.append("RAG extraction (Ollama): " + ("temperature set in code" if "temperature" in src else "sampling options not set, so Ollama defaults apply"))
    src, _ = nb_text("code/nct-prompt-engineering-combo-extraction.ipynb")
    t = re.search(r"temperature\s*=\s*([\d.]+)", src)
    s.append(f"trial extraction (Phi-3.5-mini-instruct): temperature {t.group(1) if t else '?'}")
    vs = open("code/cleanup/vote_sample.py").read()
    t = re.search(r'"?temperature"?\s*[:=]\s*([\d.]+)', vs); m = re.search(r'"?max_tokens"?\s*[:=]\s*(\d+)', vs)
    s.append(f"judges: temperature {t.group(1) if t else '?'}, max_tokens {m.group(1) if m else '?'}")
    return "; ".join(s)

def gpu():
    _, out = nb_text("code/er+_drug-protein-interaction.ipynb")
    m = re.search(r"(Tesla [A-Z0-9-]+[A-Za-z0-9-]*)", out)
    return f"GPU recorded in RAG notebook output: {m.group(1)}" if m else None

def run_dates():
    ds = []
    for f in glob.glob("outs/drug_targets_*_*.json"):
        if not any(m.lower() in f.lower() for m in SIX): continue
        m = re.search(r"_(\d{2})(\d{2})(\d{4})\.json$", f)
        if m: ds.append(f"{m.group(3)}-{m.group(1)}-{m.group(2)}")
    rag = sorted(os.path.getmtime(f) for f in glob.glob("rag/*.pkl"))
    import datetime as dt
    d = lambda t: dt.date.fromtimestamp(t).isoformat()
    s = f"bulk outputs dated {min(ds)} to {max(ds)} ({len(ds)} models)" if ds else ""
    if rag: s += f"; RAG outputs {d(rag[0])} to {d(rag[-1])}"
    return s

def fleiss(rows, cats=("yes", "no", "unsure")):
    n = 3; N = len(rows)
    if not N: return None
    P = [(sum(r.count(c) ** 2 for c in cats) - n) / (n * (n - 1)) for r in rows]
    pj = [sum(r.count(c) for r in rows) / (N * n) for c in cats]
    Pbar, Pe = sum(P) / N, sum(p * p for p in pj)
    return (Pbar - Pe) / (1 - Pe)

def judge_agreement():
    out = []
    for label, path in VOTES:
        if not os.path.exists(path): continue
        rows = list(csv.DictReader(open(path)))
        parts = []
        for kind in ("drug", "target"):
            v = [[r["gpt-oss"], r["glm-5"], r["kimi"]] for r in rows if r["kind"] == kind]
            full = [x for x in v if "missing" not in x]
            un = sum(1 for x in full if len(set(x)) == 1)
            k = fleiss(full)
            parts.append(f"{kind}s {un}/{len(full)} unanimous, Fleiss kappa {k:.2f} ({len(v)-len(full)} with a missing vote excluded)")
        out.append(f"{label}: " + "; ".join(parts))
    return " | ".join(out)

def author(key):
    a = json.load(open(os.path.join(HERE, "tripod_author.json")))
    return a.get(key)

# ---------------------------------------------------------------- checklist
# (item, section, paraphrase, designs, tasks, sources)
# sources: ("loc", pattern, scope) | ("fact", fn) | ("author", key) | ("na", reason) | ("propose_na", reason)
L = lambda p, s="main": ("loc", p, s)
ITEMS = [
 ("1", "Title", "Study identified as developing, tuning or evaluating an LLM; task, population, outcome", A, A, [L(r"large language models", "Title")]),
 ("2", "Abstract", "See abstract items 2a-2l", A, A, [("note", "see items 2a-2l")]),
 ("3a", "Introduction", "Context, use case and rationale, with existing approaches", A, A, [L(r".", "Introduction")]),
 ("3b", "Introduction", "Target population, intended use and intended users", "E H", A, [L(r"expert review|experimental testing")]),
 ("4", "Introduction", "Objectives, including development, tuning or evaluation stages", A, A, [L(r"Here we present", "Introduction")]),
 ("5a", "Methods: data", "Data sources for each stage and rationale", A, A, [L(r"Literature corpus"), L(r"Clinical trial corpus"), L(r"10,000 ER")]),
 ("5b", "Methods: data", "Data points and their distribution", A, A, [L(r"\\nRecords\{\} MEDLINE"), L(r"tab:evidence|table1_evidence")]),
 ("5c", "Methods: data", "Dates of the oldest and newest text used", A, A, [L(r"(oldest|newest|published (between|from)|publication years?)", "Methods"), ("fact", corpus_dates), ("fact", run_dates)]),
 ("5d", "Methods: data", "Preprocessing and quality checks", A, A, [L(r"8,000 characters"), L(r"Entity validation: drug names")]),
 ("5e", "Methods: data", "Missing or imbalanced data; reasons for exclusions", A, A, [L(r"Only records with an abstract"), L(r"unmapped names|set aside")]),
 ("6a", "Methods: analytical", "LLM name, version and last training date", A, A, [L(r"Llama-3\.1-8B-Instruct"), L(r"training (cut-?off|date)|knowledge cut-?off")]),
 ("6b", "Methods: analytical", "LLM development: architecture, training, tuning, alignment", "M D", A, [("propose_na", "pretrained models used as released; no training, fine-tuning or alignment")]),
 ("6c", "Methods: analytical", "Text generation: prompting, output consistency, inference settings", "M D E", A, [L(r"temperature 0"), L(r"Prompt design"), ("fact", inference_settings)]),
 ("6d", "Methods: analytical", "Initial and post-processed LLM output", A, A, [L(r"strict JSON"), L(r"Consensus network\.")]),
 ("6e", "Methods: analytical", "Classification rules and thresholds", A, "C OF", [L(r"unanimous votes were final"), L(r"at least two of the six")]),
 ("7a", "Methods: LLM output", "Output quality against a gold standard, with error types", A, "QA IR DG SS MT", [L(r"Entity validation: accuracy"), L(r"Validated mapping to curated references", "Results")]),
 ("7b", "Methods: LLM output", "Relevance of metrics to use; link to human evaluation", "E H", A, [L(r"trial precedent is the benchmark")]),
 ("7c", "Methods: LLM output", "Outcome definition and computation; inference dates for closed-source LLMs", "E H", A, [L(r"had trial precedent when"), ("note", "all models open-weight; no closed-source inference dates")]),
 ("7d", "Methods: LLM output", "Assessors, instructions and inter-assessor agreement", A, A, [L(r"three LLMs not used for extraction"), L(r"(kappa|inter-?(rater|assessor|annotator) agreement)"), ("fact", judge_agreement)]),
 ("7e", "Methods: LLM output", "Comparison with other LLMs, humans or benchmarks", A, A, [L(r"Borda"), L(r"each model alone")]),
 ("8a", "Methods: annotation", "Labeling method and guidelines", A, A, [L(r"judged with prompt P6"), L(r"P6: Validation of Name Mapping", "supp")]),
 ("8b", "Methods: annotation", "Number of annotators, share double-annotated, agreement", A, A, [L(r"200 drug and 200 target"), ("fact", judge_agreement)]),
 ("8c", "Methods: annotation", "Annotator background or labeling-model characteristics", A, A, [L(r"gpt-oss-120b")]),
 ("9a", "Methods: prompting", "Prompt design, curation and selection", A, A, [L(r"Prompt design\."), L(r"prompt templates", "supp")]),
 ("9b", "Methods: prompting", "Data used to develop prompts", A, A, [("author", "prompt_development_data")]),
 ("10", "Methods: summarization", "Preprocessing before summarization", A, "SS", []),
 ("11", "Methods: instruction tuning", "Instructions, data and evaluators for tuning or alignment", "M D", A, [("propose_na", "no instruction tuning or alignment was done")]),
 ("12", "Methods: compute", "Compute used (hardware, time, cost)", "M D E", A, [L(r"(GPU|Google Cloud|Explorer cluster|V100)"), ("author", "compute_bulk"), ("author", "compute_rag_trial"), ("fact", gpu)]),
 ("13", "Ethics", "Ethics approval and consent or waiver", A, A, [("author", "ethics")]),
 ("14a", "Open science", "Funding and funder role", A, A, [L(r"supported in part by|funded by")]),
 ("14b", "Open science", "Conflicts of interest", A, A, [L(r".", "Competing interests")]),
 ("14c", "Open science", "Protocol access", "H", A, []),
 ("14d", "Open science", "Registration", "H", A, []),
 ("14e", "Open science", "Data availability", A, A, [L(r".", "Data availability")]),
 ("14f", "Open science", "Code availability", A, A, [L(r".", "Code availability")]),
 ("15", "Public involvement", "Patient and public involvement", "H", A, []),
 ("16a", "Results: data", "Flow of data and counts", "E H", A, [L(r"fig:workflow", "Results")]),
 ("16b", "Results: data", "Characteristics overall and per source", "E H", A, [L(r"tab:evidence", "Results")]),
 ("16c", "Results: data", "Development versus evaluation data compared", "E H", A, [("propose_na", "no development/evaluation split of patient data; no clinical variables")]),
 ("16d", "Results: data", "Counts per analysis", "E H", A, [L(r"tab:pathway|tab:pairs|tab:ranking", "Results")]),
 ("17", "Results: performance", "Performance on pre-specified metrics or human evaluation", A, A, [L(r"precision", "Results"), L(r"91\.0|\\pctDrugCorrect|correct", "Results")]),
 ("18", "Results: updating", "LLM updating and resulting performance", A, A, [("propose_na", "models were not updated during the study")]),
 ("19a", "Discussion", "Interpretation against objectives and prior work", A, A, [L(r".", "Discussion")]),
 ("19b", "Discussion", "Limitations and their effect on bias and generalizability", A, A, [L(r"limitations|limits", "Discussion")]),
 ("19c", "Discussion", "Known data challenges", "E H", A, [L(r"noise|non-drug terms|copyright")]),
 ("19d", "Discussion", "Intended use and human oversight", "E H", A, [L(r"expert review", "Discussion"), L(r"expert review")]),
 ("19e", "Discussion", "Handling poor-quality or unavailable input", "E H", A, [L(r"8,000 characters|set aside|not mapped")]),
 ("19f", "Discussion", "User interaction requirements and expertise needed", "E H", A, [L(r"(expertise|expert) (is|are)? ?(needed|required)|requires? (domain )?expert")]),
 ("19g", "Discussion", "Next steps for applicability and generalizability", A, A, [L(r"other diseases|future|experimental testing|would need", "Discussion")]),
 ("2a", "Abstract", "LLM study, task, population, outcome", A, A, [L(r"large language model", "Abstract")]),
 ("2b", "Abstract", "Context, use case, rationale", "E H", A, [L(r"Network medicine needs", "Abstract")]),
 ("2c", "Abstract", "Objectives", A, A, [L(r"We present Lit2Net", "Abstract")]),
 ("2d", "Abstract", "Key elements of the setting", A, A, [L(r"PubMed abstracts", "Abstract")]),
 ("2e", "Abstract", "Data used and any selective use", "M D E", A, [L(r"\\nAbstracts\{\}", "Abstract")]),
 ("2f", "Abstract", "Names and versions of the LLMs", A, A, [L(r"Llama|Qwen|Gemma|Mistral", "Abstract")]),
 ("2g", "Abstract", "LLM-building steps (tuning, alignment)", "M D", A, [("propose_na", "no LLM was built or tuned")]),
 ("2h", "Abstract", "Tasks the LLMs performed, inputs and outputs", A, A, [L(r"drug--target relationships", "Abstract")]),
 ("2i", "Abstract", "Evaluation data, endpoint, measures", A, A, [L(r"trial precedent|validated", "Abstract")]),
 ("2j", "Abstract", "Main results", A, A, [L(r"odds ratio|\\nConsensusEdges", "Abstract")]),
 ("2k", "Abstract", "Broader implications", A, A, [L(r"transfer|other diseases|prioriti", "Abstract")]),
 ("2l", "Abstract", "Registration number", "H", A, []),
]

def applies(d, t):
    ok = lambda codes, ours: codes == A or bool(set(codes.split()) & ours)
    return ok(d, DESIGN), ok(t, TASKS)

def evaluate():
    res = []
    for item, sec, text, d, t, srcs in ITEMS:
        ad, at = applies(d, t)
        if not (ad and at):
            why = f"design codes {d}" if not ad else f"task codes {t}"
            res.append((item, sec, text, "N/A", [f"not applicable ({why}; this study is M/E, tasks IR/C)"])); continue
        found, missing, status = [], [], None
        for s in srcs:
            if s[0] == "loc":
                w = find(s[1], s[2]); (found if w else missing).append(w or s[1])
            elif s[0] == "fact":
                try: v = s[1]()
                except Exception as e: v = None; missing.append(f"{s[1].__name__} failed: {e}")
                if v: found.append("computed: " + (json.dumps(v) if isinstance(v, dict) else v))
            elif s[0] == "author":
                v = author(s[1]); (found.append("author statement: " + v) if v else missing.append(f"author statement '{s[1]}'"))
            elif s[0] == "note": found.append(s[1])
            elif s[0] == "propose_na":
                if item in (author("na_confirmed") or []): status = "N/A"; found.append("not applicable: " + s[1] + " (author confirmed)")
                else: status = "N/A*"; found.append("proposed not applicable: " + s[1])
        locs = [f for f in found if not f.startswith(("computed", "author", "proposed"))]
        if status is None:
            if not found: status = "GAP"
            elif missing and not locs: status = "PARTIAL"
            elif missing: status = "PARTIAL"
            elif any("not recorded" in f for f in found): status = "PARTIAL"
            else: status = "OK"
        why = (author("gap_reasons") or {}).get(item)
        if why: found.append(why)
        res.append((item, sec, text, status, found + ([f"not found: {', '.join(missing)}"] if missing and status != "N/A*" else [])))
    return res

# ---------------------------------------------------------------- output
def tex_esc(s):
    s = s.replace("\\", "/").replace("&", "\\&").replace("%", "\\%").replace("_", "\\_").replace("#", "\\#")
    s = s.replace("{", "").replace("}", "").replace("$", "").replace("^", "").replace("~", " ")
    return s.replace("|", ";")

def write_tex(res):
    lab = {"OK": "Reported", "PARTIAL": "Partly reported", "GAP": "Not reported", "N/A": "Not applicable", "N/A*": "Not applicable"}
    o = [r"% Generated by code/statstrace/tripod.py; do not edit by hand.",
         r"{\footnotesize", r"\begin{longtable}{@{}p{0.06\linewidth}p{0.30\linewidth}p{0.13\linewidth}p{0.47\linewidth}@{}}",
         r"\caption{TRIPOD-LLM checklist (Gallifant et al., 2025). Study design: LLM methods (M) and evaluation (E); LLM tasks: information retrieval (IR) and classification (C). Locations refer to the main manuscript unless marked Supplementary.}\label{tab:tripod}\\",
         r"\toprule Item & Checklist item (paraphrased) & Status & Where reported, or reason \\ \midrule \endfirsthead",
         r"\toprule Item & Checklist item (paraphrased) & Status & Where reported, or reason \\ \midrule \endhead",
         r"\bottomrule \endfoot"]
    last = None
    for item, sec, text, st, ev in res:
        top = sec.split(":")[0]
        if top != last: o.append(r"\multicolumn{4}{@{}l}{\textbf{" + tex_esc(top) + r"}}\\"); last = top
        ev = [e for e in ev if not e.startswith("not found")] + (["not stated in the manuscript"] if st in ("PARTIAL", "GAP") and any(e.startswith("not found") for e in ev) and item not in (author("gap_reasons") or {}) else [])
        seen, ev2 = set(), []
        for e in ev:  # source line numbers are for the console only; the table names sections
            e = re.sub(r" \(line \d+\)$", "", e)
            if e not in seen: seen.add(e); ev2.append(e)
        o.append(f"{item} & {tex_esc(text)} & {lab[st]} & {tex_esc('; '.join(ev2))} \\\\")
    o += [r"\end{longtable}", "}"]
    open(OUT, "w").write("\n".join(o) + "\n")

def main():
    if not os.path.exists(MAIN):
        print(f"TRIPOD-LLM checklist: requires the manuscript source ({MAIN}), which is not in the public repository"); return 0
    res = evaluate(); write_tex(res)
    c = Counter(r[3] for r in res)
    print(f"TRIPOD-LLM: {len(res)} items  " + "  ".join(f"{k} {v}" for k, v in sorted(c.items())))
    for item, sec, text, st, ev in res:
        if st in ("GAP", "PARTIAL", "N/A*"):
            print(f"  {st:8s}{item:5s}{text}\n          " + "\n          ".join(ev))
    print(f"wrote {OUT}")
    return 0

if __name__ == "__main__":
    import sys; os.chdir(os.path.dirname(os.path.dirname(HERE))); sys.exit(main())
