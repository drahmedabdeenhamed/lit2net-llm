#!/usr/bin/env python3
"""Build code/statstrace/registry.json: one record per number in the manuscript.

For each number: its value as printed, every place it appears (section, paragraph, line), and how StatsTrace
recomputes it (file, part, process) or why it is not recomputed (parameter, manual step, not covered).
Also lists the tables with the scripts that build them.
Run from hamed-litmine/:  python3 code/statstrace/build_registry.py
"""
import datetime, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import recipes

# Which paper: STATSTRACE_PAPER=manuscript (default: the current manuscript, in manuscript/) or earlier (the earlier version)
PAPER = os.environ.get("STATSTRACE_PAPER", "manuscript")
os.environ["STATSTRACE_PAPER"] = PAPER
if PAPER == "manuscript":
    TEX, NUMS, OUT, TDIR = "manuscript/main.tex", "manuscript/numbers.tex", "code/statstrace/registry.json", "manuscript/tables"
else:
    TEX, NUMS, OUT, TDIR = ("manuscript/main.tex", "manuscript/numbers.tex",
                            "code/statstrace/registry.json", "manuscript/tables")
V = "code/viz/"

# ------------------------------------------------------------------ tables and figures (name -> how it is built)
_S1IN = ", ".join([f"outs/networks/{m[1]}_summary.json" for m in recipes.MODELS] + ["outs/networks/consensus_summary_mc2_freq1.json"])
SHADOW = {"tableS1_topology": "manuscript/tables/tableS1_topology.tex"}   # scripts with a fixed output path: run in a temporary copy
TABLE_FILES = {   # LaTeX file -> (generator command, input data, figure whose data it shows)
 "tableS1_topology":   (f"python3 {V}gen_tableS1.py", _S1IN, None),
 "table1_evidence":    (f"python3 {V}gen_table1.py outs/networks/fig2_data.json {{out}}", "outs/networks/fig2_data.json", "Figure 2"),
 "table2_pathway":     (f"python3 {V}gen_table2.py outs_v2/overlay/fig3_data.json {{out}}", "outs_v2/overlay/fig3_data.json", "Figure 3"),
 "table3_pairs":       (f"python3 {V}gen_table3.py outs_v2/combinations/fig4v2_data.json {{out}}", "outs_v2/combinations/fig4v2_data.json", "Figure 4"),
 "table4_ranking":     (f"python3 {V}gen_table4.py outs_v2/comborank/fig5_data.json {{out}}", "outs_v2/comborank/fig5_data.json", "Figure 5"),
 "tableS3_rag":        (f"OUTS=outs_v2 python3 {V}gen_tableS3.py {{out}}", "outs_v2/rag/rag_summary.json, outs_v2/crossvalidation/crossval_summary.json, outs_v2/combinations/combination_summary.json", None),
 "tableS4_arms":       (f"python3 {V}gen_tableS4.py outs/er_branches/er_branches_all.csv outs/er_branches/er_pathway_summary.json {{out}}", "outs/er_branches/er_branches_all.csv, outs/er_branches/er_pathway_summary.json", None),
 "tableS4_validation": (f"python3 {V}gen_tableS4_validation.py {{out}}", "outs_v2_valfix-before/cleanup/vote_*, outs_v2/cleanup/vote_*_s2", None),
}
if PAPER == "manuscript":   # main tables of the current version (trials and ranking removed; pairs over all drugs)
    TABLE_FILES.update({
     "table1_evidence": (f"python3 {V}gen_table1.py outs/networks/fig2_data.json {{out}}", "outs/networks/fig2_data.json", "Figure 5"),
     "table3_pairs":    (f"python3 {V}gen_table3.py outs_v2/combinations_all/stats.json {{out}}", "outs_v2/combinations_all/stats.json", "Figure 3")})
    TABLE_FILES["table2_pathway"] = TABLE_FILES["table2_pathway"][:2] + ("Figure 2",)
# ------------------------------------------------------------------ typed-in numbers: (regex around the number, kind, recipe id or reason)
# kinds: data (recomputed by the recipe), parameter (a setting of the method), manual (a reading or search step),
#        label (not a quantity: model names, versions, dates, seeds, grant numbers, numbering)
TYPED = [
 (r"Of 90 articles", "data", "prior:A"), (r"\(21 articles", "data", "prior:D"),
 (r"reviewed the 25 most relevant", "manual", "articles chosen by reading; not a data count"),
 (r"returned 31 unique articles", "manual", "Scopus (LeapSpace) search; query not retained (disclosed in the text)"),
 (r"corpus \(595,122 records\)", "data", "nRecords"),
 (r"Of the 2,261 trial records", "data", "nTrialStructured"), (r"output, 1,652 named", "data", "nTrialWithDrug"),
 (r"drug and 1,559 described", "data", "nTrialWithCombo"),
 (r"the 500 drugs with the broa", "data", "nTopDrugs"),
 (r"p<0\.001", "data", "layerTwoP<0.001"),
 (r"longer than 8,000 characters", "parameter", "prompt length limit of the extraction run"),
 (r"release 257", "parameter", "ChEBI release used for name mapping"),
 (r"samples of 200 drug and 200 target", "parameter", "validation sample size"),
 (r"corpus of 10,000 ER|The 10,000-abstract|\(10,000 records is", "parameter", "size of the separate RAG corpus (PubMed export limit); no StatsTrace recipe"),
 (r"640-item list", "parameter", "length of the non-drug noise list; no StatsTrace recipe"),
 (r"batches of 500 records", "parameter", "batch size of the extraction run"),
 (r"top 100, 500 and 1,000|top (100|500)\b|Top 1,000", "parameter", "evaluation cut-off"),
 (r"95\\?% CI|95\\%", "label", "confidence level"),
 (r"(temperature|K=)\s*\d|\$K=4\$|j=1,?|j\+1", "parameter", "method setting"),
 (r"seed \d{8}", "label", "random seed"),
 (r"0--2\)", "parameter", "range of the CC score"), (r"MC\$\\geq\$2", "parameter", "minimum number of agreeing models"),
 (r"\(2 to 32 billion", "label", "model sizes"), (r"compound 4", "label", "example label quoted from a paper"),
 (r"\$= 2\$", "parameter", "minimum number of agreeing models (MIN_MODEL_COUNT)"),
]
if PAPER == "manuscript":   # typed-in numbers of the journal version (Dec 10, 2026)
    TYPED += [
     (r"found 90 articles", "data", "prior:A"),
     (r"list of 641 non-drug", "data", "noiseItems"), (r"\(585 distinct", "data", "noiseDistinct"),
     (r"about 7\\?% of gold", "data", "dpTitleOnly"),
     (r"premise is threefold|\(\d\) (agreement|these links|a selection)", "label", "numbering of the premises"),
     (r"[Gg]ate~?\d,?|gates \d--\d|DrugsLess / 2", "label", "gate numbering; pairs counted once"),
     (r"\$k=\d\$", "parameter", "gate agreement threshold (6, with 4 as the pre-specified fallback)"),
     (r"\\!1", "label", "at least one graph"),
     (r"release 2019\.05\.31", "label", "database release"),
     (r"contains 750 abstracts|split, 750 abstracts", "parameter", "size of the DrugProt development split"),
     (r"4-bit|temperature 0,?|8,192-token", "parameter", "settings of the local benchmark run"),
     (r"(Haiku|Sonnet|Opus) 5\.5|CLI [\d.]+;?|GPT-6", "label", "model and tool versions"),
     (r"only 13 relation", "label", "number of relation types defined by DrugProt"),
     (r"from 20 target|median of 20 target", "parameter", "number of shuffling runs"),
     (r"sampled 200 consensus|and 200 pathway", "parameter", "review sample size"),
     (r"within 0--100", "label", "range of a percentage"),
     (r"from 0 \(chance level\)|to 1 \(perfect agreement", "label", "range of Fleiss' kappa"),
     (r"set of 10,000 ER", "parameter", "size of the separate RAG corpus (PubMed export limit); no StatsTrace recipe"),
     (r"ChEBI release 257,?", "parameter", "ChEBI release used for name mapping")]
LABEL_RE = re.compile(
 r"(Llama|Qwen|Gemma|Mistral|Phi|gpt-oss|GLM|Kimi|Aya|claude|Python|SciPy|pandas|NetworkX|RDKit|doi|awards?|NY 13902|TX 79905|"
 r"Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec|step|Step|Variant|Section|layer~|\(\d\)~|\[\d|\{\d\}|\\\\arabic|billion|"
 r"Shot|November|INCLUDE|EXCLUDE|^\s*\d\.|setcounter|SetAlgo|Beta|seed|-\d+[bB]\b|\d[bB]-)")

# Typed-in numbers that appear only in the journal version (manuscript/main.tex, Methods)
EXTRA_TYPED = [
 {"value": "641", "line": 241, "where": "Methods (manuscript/main.tex)", "paragraph": 0,
  "context": "terms on a list of 641 non-drug terms from our earlier work", "kind": "data", "recipe": "noiseItems"},
 {"value": "585", "line": 241, "where": "Methods (manuscript/main.tex)", "paragraph": 0,
  "context": "(585 distinct after normalization; for example, radiotherapy)", "kind": "data", "recipe": "noiseDistinct"},
]
# Ablation numbers of the journal version (manuscript/numbers_ablation.tex), each recomputed by a recipe of the same name
if os.path.exists("manuscript/numbers_ablation.json"):
    EXTRA_TYPED += [{"value": v, "line": 0, "where": "manuscript (numbers_ablation.tex, ablation)", "paragraph": 0, "context": "\\" + k,
                     "kind": "data", "recipe": k} for k, v in json.load(open("manuscript/numbers_ablation.json")).items()]

def clean(l):
    l = re.sub(r"(?<!\\)%.*", "", l)
    return l

def locate(lines):
    """Per line: (where, paragraph). Sections from \\section*/\\subsection*; figures and tables by order."""
    out = {}; sec = ""; sub = ""; para = 0; prev_blank = True; env = None; nfig = 0; ntab = 0; supp = False
    for i, l in enumerate(lines, 1):
        s = l.strip()
        m = re.match(r"\\(section|subsection|subsubsection)\*?\{(.*?)\}", s)
        if m:
            if m.group(1) == "section": sec, sub = m.group(2), ""
            else: sub = m.group(2)
            para = 0; prev_blank = True; out[i] = (sec + (" / " + sub if sub else ""), 0); continue
        if "\\renewcommand{\\thetable}{S" in s: supp = True; ntab = 0
        if s.startswith("\\begin{figure"): nfig += 1; env = f"Figure {nfig} legend"
        if s.startswith("\\begin{table"): ntab += 1; env = f"Table {'S' if supp else ''}{ntab}"
        if s.startswith("\\begin{abstract}"): env = None; sec = "Summary"; para = 0
        if env: out[i] = (env, 0)
        else:
            if s and prev_blank and not s.startswith("\\") or (s and prev_blank and s.startswith(("\\nAbstracts", "\\textbf", "Of ", "In "))): para += 1
            out[i] = (sec + (" / " + sub if sub else ""), para)
        if s.startswith(("\\end{figure", "\\end{table")): env = None
        prev_blank = not s
    return out

def main():
    lines = open(TEX).read().split("\n")
    vals = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}", open(NUMS).read()))
    start = next(i for i, l in enumerate(lines, 1) if "\\begin{document}" in l)
    loc = locate(lines); used = {}
    def subst(t): return re.sub(r"\\(\w+)\{\}", lambda m: vals.get(m.group(1), m.group(0)), t)
    for i, l in enumerate(lines, 1):
        if i <= start: continue
        for m in re.finditer(r"\\(\w+)\{\}", clean(l)):
            if m.group(1) in vals:
                full = subst(clean(l)[:m.start()] + "\x00" + clean(l)[m.end():]); k = full.index("\x00")
                ctx = full[max(0, k - 90): k + 60].replace("\x00", vals[m.group(1)]).strip()
                used.setdefault(m.group(1), []).append({"line": i, "where": loc[i][0], "paragraph": loc[i][1], "context": ctx})
    numbers = []
    for mac, v in sorted(vals.items()):
        r = recipes.RECIPES.get(mac)
        numbers.append({"id": mac, "type": "macro", "value": v, "locations": used.get(mac, []), "in_manuscript": mac in used,
                        "status": "recipe" if r else "no recipe", "recipe": r and {k: r[k] for k in ("files", "part", "process", "note")},
                        "paper_script": f"OUTS=outs_v2 NUMBERS_OUT={NUMS[:-4]} python3 code/viz/make_numbers.py (writes {NUMS})"})
    # typed-in numbers
    typed = []; unclassified = []
    s1_cols = ["drugs", "targets", "edges", "outdeg", "indeg"]; s1_models = {m[0]: m[0] for m in recipes.MODELS}
    for i, l in enumerate(lines, 1):
        if i <= start: continue
        c = clean(l)
        c2 = re.sub(r"\\(cite|ref|label|includegraphics|input|href|url|setcounter)\*?(\[[^]]*\])?\{[^}]*\}", "", c)
        c2 = re.sub(r"\\(\w+)\{\}", r"\\\1", c2); c2 = re.sub(r"\\textbf\{([^{}]*)\}", r"\1", c2)
        row = re.match(r"\s*\{?\s*([A-Za-z][\w.\-]*(?: \(MC\$\\geq\$2\))?)\s*\}?\s*&", c2)
        for m in re.finditer(r"(?<![\w.\\-])\d[\d,]*(\.\d+)?(?![\w])", c2):
            num = m.group().rstrip(","); ctx = subst(re.sub(r"\\(\w+)(?![\w{])", r"\\\1{}", c2[max(0, m.start() - 60): m.end() + 50]))
            rec = {"value": num, "line": i, "where": loc[i][0], "paragraph": loc[i][1], "context": ctx.strip()}
            if row and "&" in c2 and loc[i][0].startswith("Table S1"):        # inline Supplementary Table S1
                cells = [x.strip(" {}\\") for x in c2.split("&")]
                lab = "Consensus" if cells[0].startswith("Consensus") else cells[0]
                if num in cells[1:]:
                    rec.update(kind="data", recipe=f"S1:{lab}:{s1_cols[cells[1:].index(num)]}"); typed.append(rec); continue
            w0 = max(0, m.start() - 45); win = c2[w0: m.end() + 45]
            hit = next(((k, r) for rx, k, r in TYPED for mm in re.finditer(rx, win)
                        if mm.start() <= m.start() - w0 and mm.end() >= m.end() - w0), None)
            if hit: rec.update(kind=hit[0], **({"recipe": hit[1]} if hit[0] == "data" else {"reason": hit[1]})); typed.append(rec); continue
            if LABEL_RE.search(c2[max(0, m.start() - 20): m.end() + 12]) or loc[i][0] in ("Workflow algorithm", "Acknowledgments") \
               or loc[i][0].startswith(("Prompt templates", "P1", "P2", "P3", "P4", "P5", "P6")) or i < start + 20:
                continue
            unclassified.append(rec)
    # cells of Supplementary Table S1 (generated table file); each has its own recipe
    s1f = "manuscript/tables/tableS1_topology.tex"
    if os.path.exists(s1f):
        for i, l in enumerate(open(s1f).read().split("\n"), 1):
            c2 = re.sub(r"\\textbf\{([^{}]*)\}", r"\1", l)
            if "&" not in c2 or "Model" in c2: continue
            cells = [x.strip(" {}\\") for x in c2.split("&")]
            lab = "Consensus" if cells[0].startswith("Consensus") else cells[0]
            for j, v in enumerate(cells[1:6]):
                typed.append({"value": v, "line": i, "where": "Table S1", "paragraph": 0, "file": s1f, "context": c2.strip()[:120],
                              "kind": "data", "recipe": f"S1:{lab}:{s1_cols[j]}"})
    tables = []; tl = []
    for i, l in enumerate(lines, 1):
        m = re.search(r"\\input\{tables/(\w+)\}", clean(l))
        if m: tl.append(m.group(1))
    main_t = [t for t in tl if not t.startswith("tableS")]; supp_t = [t for t in tl if t.startswith("tableS")]
    for k, t in enumerate(main_t, 1): tables.append({"name": f"Table {k}", "file": f"{TDIR}/{t}.tex"})
    for k, t in enumerate(supp_t, 1): tables.append({"name": f"Table S{k}", "file": f"{TDIR}/{t}.tex"})
    for t in tables:
        b = os.path.basename(t["file"])[:-4]; cmd, inp, fig = TABLE_FILES[b]; t.update(command=cmd, input=inp)
        if b in SHADOW: t["shadow_out"] = SHADOW[b]
    reg = {"generated": datetime.date.today().isoformat(), "manuscript": TEX, "numbers_file": NUMS,
           "numbers": numbers, "typed_numbers": typed + EXTRA_TYPED, "unclassified_numbers": unclassified, "tables": tables,
           "out_of_scope": "The LLM extraction itself (six models x the PubMed corpus, and the trial and RAG models) is not rerun; "
                           "reproduction starts from the saved model outputs in outs/ and data/."}
    json.dump(reg, open(OUT, "w"), indent=1, ensure_ascii=False)
    print(f"registry: {len(numbers)} macros, {len(typed)} typed-in numbers, {len(unclassified)} unclassified, "
          f"{len(tables)} tables -> {OUT}")
    return reg

if __name__ == "__main__":
    main()
