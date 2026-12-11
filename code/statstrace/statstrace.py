#!/usr/bin/env python3
"""StatsTrace: reproduce any number in the manuscript from the data.

Give it a number as printed, a macro name or a table. It says where the number appears, which file
and which part of it the number comes from, the steps used to recompute it, and the recomputed value
(MATCH or MISMATCH against the paper). It also reruns the paper's own script and compares that too.

Run from hamed-litmine/:
  python3 code/statstrace/statstrace.py "81,207"        a number as printed
  python3 code/statstrace/statstrace.py nPairs          a macro name
  python3 code/statstrace/statstrace.py "Table 4"       a table (also "Table S2")
  python3 code/statstrace/statstrace.py "Figure 3"      the numbers in a figure legend
  python3 code/statstrace/statstrace.py --all           every number and table
  python3 code/statstrace/statstrace.py --paper earlier ...  the earlier version (default: the current manuscript)
  python3 code/statstrace/statstrace.py --tripod        TRIPOD-LLM checklist (manuscript/tables/tripod_llm_checklist.tex)
Options: --no-script  skip rerunning the paper's own scripts (faster)
Figures are not drawn or re-derived; only the numbers in their legends are checked.
Not rerun: the LLM extraction itself; reproduction starts from the saved model outputs.
Ranked drug-pair names are never printed (patent pending). Files listed in WITHHELD_FILES.txt may be absent;
numbers that need them are reported as "requires withheld files (available on request)".
"""
import json, os, re, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
os.chdir(ROOT); sys.path.insert(0, HERE)
for _x in sys.argv[1:]:          # --paper earlier | --paper=earlier (default: the current manuscript)
    if _x.startswith("--paper="): os.environ["STATSTRACE_PAPER"] = _x.split("=", 1)[1]
if "--paper" in sys.argv:
    _i = sys.argv.index("--paper"); os.environ["STATSTRACE_PAPER"] = sys.argv[_i + 1]; del sys.argv[_i:_i + 2]
import recipes, build_registry as BR

PY = sys.executable
REG = BR.OUT
# Files withheld from the public release (drug-pair names); see WITHHELD_FILES.txt
WITHHELD = [l.strip() for l in open("WITHHELD_FILES.txt") if l.strip() and not l.startswith("#")] if os.path.exists("WITHHELD_FILES.txt") else []
WMSG = "requires withheld files (available on request)"
def withheld(files):
    """Withheld files that a step needs and that are not present."""
    import fnmatch
    def w(p): return any(p == x or (x.endswith("/") and p.startswith(x)) or ("*" in x and fnmatch.fnmatch(p, x)) for x in WITHHELD)
    return [f for f in files if w(f) and not os.path.exists(f)]
def needs(rid):
    """Input files a recipe needs that are absent: withheld ones, and (in the public repository) any missing output."""
    import glob
    fs = recipes.RECIPES[rid.split("<")[0]]["files"]
    return withheld(fs) or [f for f in fs if not glob.glob(f)]

def registry():
    src = [BR.TEX, BR.NUMS, os.path.join(HERE, "recipes.py"), os.path.join(HERE, "build_registry.py")]
    if not os.path.exists(BR.TEX) and os.path.exists(REG):   # public repository: no manuscript source; use the saved registry
        return json.load(open(REG))
    if not os.path.exists(REG) or os.path.getmtime(REG) < max(os.path.getmtime(p) for p in src):
        print("(manuscript or recipes changed: registry rebuilt)")
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()): BR.main()
    return json.load(open(REG))

# ------------------------------------------------------------------ comparison
def num(s):
    s = str(s).replace(",", "").replace("%", "").replace("<", "").strip()
    try: return float(s)
    except ValueError: return None

def compare(paper, got):
    if got == WMSG: return WMSG
    if isinstance(got, recipes.CheckName): return "MATCH" if got.test(paper) else "MISMATCH"
    if str(got) == str(paper): return "MATCH"
    a, b = num(paper), num(got)
    if a is not None and a == b: return "MATCH (format differs: paper prints %s, recipe %s)" % (paper, got)
    return "MISMATCH"

def shown(got):
    return f"check: {got.detail}" if isinstance(got, recipes.CheckName) else got

_MASK = None
def mask(text):
    """Replace drug names with [drug] in table diffs."""
    global _MASK
    if _MASK is None:
        import csv
        names = sorted({r["drug"] for r in csv.DictReader(open("outs_v2/overlay/overlay_drug_coverage.csv"))}, key=len, reverse=True)
        _MASK = re.compile("|".join(re.escape(n) for n in names if len(n) > 3), re.I)
    return _MASK.sub("[drug]", text)

# ------------------------------------------------------------------ the paper's own scripts, run on a temporary copy
_SCRIPT = {}
def paper_script_numbers():
    """Rerun code/viz/make_numbers.py (OUTS=outs_v2) into a temporary folder; return its macros."""
    if "n" not in _SCRIPT:
        d = tempfile.mkdtemp(prefix="statstrace_")
        env = dict(os.environ, OUTS="outs_v2", NUMBERS_OUT=os.path.join(d, "numbers"))   # same script for both papers
        r = subprocess.run([PY, "code/viz/make_numbers.py"], env=env, capture_output=True, text=True)
        _SCRIPT["n"] = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}", open(os.path.join(d, "numbers.tex")).read())) \
            if r.returncode == 0 else {"__error__": r.stderr.strip().splitlines()[-1]}
        for l in r.stdout.splitlines():      # macros make_numbers.py could not compute (withheld inputs)
            if l.strip().startswith("kept the committed values of:"):
                for m in l.split(":", 1)[1].split(","): _SCRIPT["n"][m.strip()] = WMSG
    return _SCRIPT["n"]

def run_table(t):
    ins = [x.strip() for x in t["input"].split(",")]
    w = withheld(ins)
    if w: return "WITHHELD", [f"{WMSG}: {', '.join(w)}"]
    d = tempfile.mkdtemp(prefix="statstrace_")
    if t.get("shadow_out"):      # script with a fixed output path: run it in a temporary folder that links to its inputs only
        for p in ins:
            os.makedirs(os.path.join(d, os.path.dirname(p)), exist_ok=True); os.symlink(os.path.join(ROOT, p), os.path.join(d, p))
        out = os.path.join(d, t["shadow_out"]); os.makedirs(os.path.dirname(out), exist_ok=True); assert not os.path.lexists(out)
        cmd = t["command"].replace("python3 code/", f"{PY} {ROOT}/code/")
        r = subprocess.run(cmd, shell=True, cwd=d, capture_output=True, text=True)
    else:
        out = os.path.join(d, os.path.basename(t["file"]))
        r = subprocess.run(t["command"].format(out=out), shell=True, capture_output=True, text=True)
    if r.returncode: return "NOT RUN", [r.stderr.strip().splitlines()[-1]]
    if not os.path.exists(t["file"]):   # public repository: the paper's tables are not included; compare by eye
        return "REGENERATED", [f"the paper's table is not in this repository; regenerated table: {out}"]
    a = open(t["file"]).read().splitlines(); b = open(out).read().splitlines()
    if a == b: return "MATCH", []
    import difflib
    return "MISMATCH", [mask(l) for l in difflib.unified_diff(a, b, "paper", "regenerated", lineterm="", n=0)][:20]

# ------------------------------------------------------------------ reporting one number
def where(loc): return f"{loc['where']}" + (f", paragraph {loc['paragraph']}" if loc.get("paragraph") else "") + f", line {loc['line']}"

def recipe_block(rid, paper, show=True, use_script=True, macro=None):
    """Recompute one number; print file, part, process, result. Return the verdict."""
    thresh = None
    if rid.endswith("<0.001"): rid, thresh = rid[:-6], 0.001
    R = recipes.RECIPES[rid]
    w = needs(rid)
    if w:
        if show:
            print("File:     " + "\n          ".join(R["files"]))
            print(f"Part:     {R['part']}")
            print("Process:"); [print(f"  {i}. {st}") for i, st in enumerate(R["process"], 1)]
            print(f"Result:   {WMSG}: {', '.join(w)}")
        return "WITHHELD"
    try:
        txt, raw = recipes.compute(rid)
    except Exception as e:
        if show: print(f"Result:   ERROR {type(e).__name__}: {e}")
        return "ERROR"
    if thresh is not None:
        v = "MATCH" if raw < thresh else "MISMATCH"; txt = f"p = {raw:.2e} (< 0.001: {'yes' if raw < thresh else 'no'})"
    else: v = compare(paper, txt)
    sv = None
    if use_script and macro:
        s = paper_script_numbers()
        sv = s.get(macro, "error: " + s.get("__error__", "not written"))
    if show:
        print("File:     " + "\n          ".join(R["files"]))
        print(f"Part:     {R['part']}")
        print("Process:"); [print(f"  {i}. {st}") for i, st in enumerate(R["process"], 1)]
        print(f"Result:   {shown(txt)}   paper: {paper}   {v}")
        if isinstance(raw, recipes.Info): print(f"Also:     {raw}")
        if sv is not None: print(f"Paper's own script (OUTS=outs_v2 python3 code/viz/make_numbers.py): {sv}   {compare(paper, sv)}")
        if R["note"]: print(f"Note:     {R['note']}")
    if sv is not None and sv != WMSG and not compare(paper, sv).startswith("MATCH"): v = "MISMATCH (paper's script)"
    return v

def report_macro(n, use_script=True):
    print(f"Paper:    {n['value']}   (macro \\{n['id']})")
    if not n["in_manuscript"]: print("          defined in numbers.tex but not used in the manuscript")
    for loc in n["locations"]: print(f"          {where(loc)}" + (f": \"...{loc['context']}...\"" if loc.get("context") else ""))   # no text in the public copy
    if not n["recipe"]: print("Result:   no recipe (placeholder macro)"); return "NO RECIPE"
    return recipe_block(n["id"], n["value"], use_script=use_script, macro=n["id"])

def report_typed(t, use_script=True):
    if t.get("file"): print(f"Paper:    {t['value']}   (cell of {t['where']}, {t['file']}, line {t['line']})")
    else: print(f"Paper:    {t['value']}   (typed into the text, not a macro)")
    print(f"          {where(t) if not t.get('file') else t['where']}" + (f": \"...{t['context']}...\"" if t.get("context") else ""))
    if t["kind"] != "data":
        print(f"Kind:     {t['kind']}: {t['reason']}"); print("Result:   not recomputed (not a data count)"); return t["kind"].upper()
    rid = t["recipe"]
    if rid in recipes.GROUPS or rid.split("<")[0] in recipes.RECIPES:
        mac = rid if not rid.startswith(("S1:", "prior:")) and "<" not in rid else None
        if mac and ("\\newcommand{\\" + mac + "}") in open(BR.NUMS).read(): print(f"Same number as macro \\{mac}; consider using the macro.")
        return recipe_block(rid, t["value"], use_script=use_script, macro=mac)
    return "NO RECIPE"

# ------------------------------------------------------------------ tables and figure legends
def report_table(reg, name, use_script=True):
    t = next((x for x in reg["tables"] if x["name"].lower() == name.lower()), None)
    if not t: print(f"{name}: not in the manuscript"); return
    print(f"== {t['name']}  ({t['file']})")
    print(f"Built by: {t['command'].format(out=t['file'])}")
    print(f"Input:    {t['input']}")
    v, lines = run_table(t); print(f"Regenerated from the input and compared line by line: {v}")
    for l in lines: print("  " + l)
    cells = [x for x in reg["typed_numbers"] if x["where"] == t["name"] and x["kind"] == "data"]
    if cells:
        print("Each cell recomputed from the data (recipe, paper, recomputed):")
        for c in cells:
            if needs(c["recipe"]): print(f"  WITHHELD {c['recipe']:28s} paper {c['value']:>10s}   {WMSG}"); continue
            txt, raw = recipes.compute(c["recipe"])
            print(f"  {compare(c['value'], txt):8s} {c['recipe']:28s} paper {c['value']:>10s}   recomputed {txt}")
        print("Files:    " + "\n          ".join(sorted({f for c in cells for f in recipes.RECIPES[c['recipe']]['files']})))
        notes = {recipes.RECIPES[c["recipe"]]["note"] for c in cells} - {""}
        for n in notes: print(f"Note:     {n}")
        print("For the part and process of one cell: python3 code/statstrace/statstrace.py <recipe>")

def report_figure(reg, name):
    """Figures are not drawn or re-derived; the numbers printed in the legend are recomputed."""
    leg = [n for n in reg["numbers"] if any(l["where"] == f"{name} legend" for l in n["locations"])]
    print(f"== {name} legend (figures are not drawn or re-derived; the numbers in the legend are checked)")
    if not leg: print("  no data-derived numbers in this legend"); return
    for n in leg:
        if needs(n["id"]): print(f"  {'WITHHELD':8s} \\{n['id']:20s} paper {n['value']:>10s}   {WMSG}"); continue
        txt, _ = recipes.compute(n["id"]); print(f"  {compare(n['value'], txt):8s} \\{n['id']:20s} paper {n['value']:>10s}   recomputed {shown(txt)}")
    print(f"  For file, part and process of one of them: python3 code/statstrace/statstrace.py <macro name>")

# ------------------------------------------------------------------ query dispatch
def find(reg, q):
    q0 = re.sub(r"^\$?[pP]\s*[<=]\s*", "", q.strip().lstrip("\\")).rstrip("$"); key = q0.replace(",", "").replace("%", "").strip()
    macs = [n for n in reg["numbers"] if n["id"] == q0]
    if macs: return macs, []
    typed = [t for t in reg["typed_numbers"] if t.get("recipe") == q0]
    if typed or q0 in recipes.RECIPES: return [], typed or [{"value": recipes.compute(q0)[0], "line": 0, "where": "(recipe id)", "context": "", "kind": "data", "recipe": q0}]
    macs = [n for n in reg["numbers"] if n["value"] == q0 or (key and n["value"].replace(",", "") == key)]
    typed = [t for t in reg["typed_numbers"] if t["value"] == q0 or t["value"].replace(",", "") == key]
    return macs, typed

def run_all(reg, use_script):
    t0 = time.time(); counts = {}; bad = []; wh = []
    def tally(v, label):
        k = "MATCH" if v == "MATCH" else ("FORMAT" if v.startswith("MATCH (format") else v.split(" ")[0])
        counts[k] = counts.get(k, 0) + 1
        if k == "WITHHELD": wh.append(label)
        elif k not in ("MATCH", "PARAMETER", "LABEL", "MANUAL"): bad.append((k, label, v))
    print("== Numbers in the text (macros)")
    for n in reg["numbers"]:
        if not n["in_manuscript"] or not n["recipe"]: continue
        loc = n["locations"][0]
        if needs(n["id"]):
            print(f"  WITHHELD \\{n['id']:22s} paper {n['value']:>10s}  {WMSG}  [{loc['where']}, line {loc['line']}]")
            tally("WITHHELD", f"\\{n['id']}: " + ", ".join(needs(n["id"]))); continue
        txt, raw = recipes.compute(n["id"]); v = compare(n["value"], txt)
        if use_script:
            sv = paper_script_numbers().get(n["id"], "missing")
            if sv != WMSG and not compare(n["value"], sv).startswith("MATCH"): v = f"MISMATCH (paper's script gives {sv})"
        print(f"  {v.split(' (')[0]:8s} \\{n['id']:22s} paper {n['value']:>10s}  recomputed {str(shown(txt))[:40]:>10s}  [{loc['where']}, line {loc['line']}]")
        tally(v, f"\\{n['id']} ({where(loc)}): paper {n['value']}, recomputed {shown(txt)}")
    print("== Numbers typed into the text")
    for t in reg["typed_numbers"]:
        if t["kind"] != "data": tally(t["kind"].upper(), ""); continue
        rid = t["recipe"]; thr = rid.endswith("<0.001")
        if needs(rid): print(f"  WITHHELD {rid:28s} paper {t['value']:>10s}  {WMSG}"); tally("WITHHELD", rid); continue
        txt, raw = recipes.compute(rid[:-6] if thr else rid)
        v = ("MATCH" if raw < 0.001 else "MISMATCH") if thr else compare(t["value"], txt)
        if thr: txt = f"p={raw:.1e}"
        print(f"  {v.split(' (')[0]:8s} {rid:28s} paper {t['value']:>10s}  recomputed {str(txt):>10s}  [{t['where']}, line {t['line']}]")
        tally(v, f"{rid} ({where(t)}): paper {t['value']}, recomputed {txt}")
    print("== Tables (regenerated from their input and compared line by line)")
    for t in reg["tables"]:
        v, lines = run_table(t); print(f"  {v:8s} {t['name']:9s} {t['file']}" + (f"  {lines[0]}" if v == "WITHHELD" else ""))
        tally(v, f"{t['name']}: " + "; ".join(lines[:3]))
    unused = [n["id"] for n in reg["numbers"] if not n["in_manuscript"]]
    print("\n== Summary")
    print(f"  MATCH {counts.get('MATCH', 0)}  |  format differs only {counts.get('FORMAT', 0)}  |  MISMATCH {counts.get('MISMATCH', 0)}  |  "
          f"not run or error {counts.get('NOT', 0) + counts.get('ERROR', 0)}")
    if wh: print(f"  {WMSG}: {len(wh)} (" + ", ".join(sorted({f for x in wh for f in re.findall(r'outs\S+?(?=,|$)', x)})) + ")")
    print(f"  not recomputed: {counts.get('PARAMETER', 0)} parameters, {counts.get('MANUAL', 0)} manual steps, {counts.get('LABEL', 0)} labels")
    print(f"  macros defined in numbers.tex but not used in the manuscript: {len(unused)} (still recomputable by name)")
    if reg["unclassified_numbers"]:
        print(f"  typed-in numbers StatsTrace does not know yet: {len(reg['unclassified_numbers'])}")
        for u in reg["unclassified_numbers"]: print(f"    {u['value']} ({where(u)})")
    for k, label, v in bad: print(f"  {k}: {label}" + (f" -> {v}" if k == "FORMAT" else ""))
    print(f"  {reg['out_of_scope']}")
    print(f"  time {time.time()-t0:.0f}s")

def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; use_script = "--no-script" not in sys.argv
    reg = registry()
    if "--tripod" in sys.argv:
        import tripod; return tripod.main()
    if "--all" in sys.argv: return run_all(reg, use_script)
    if not a: print(__doc__); return
    q = " ".join(a).strip()
    m = re.match(r"^(table|tab\.?)\s*(s?\d+)$", q, re.I)
    if m: return report_table(reg, "Table " + m.group(2).upper(), use_script)
    m = re.match(r"^(figure|fig\.?)\s*(\d+)$", q, re.I)
    if m: return report_figure(reg, "Figure " + m.group(2))
    print(f"Query:    {q}")
    macs, typed = find(reg, q)
    if not macs and not typed:
        print("Not found: no number with this value or name in the manuscript, its macros, or Table S1."); return
    for i, n in enumerate(macs):
        if i or typed: print("-" * 60)
        report_macro(n, use_script)
    for i, t in enumerate(typed):
        if macs or i: print("-" * 60)
        report_typed(t, use_script)
    print("Scope:    " + reg["out_of_scope"])

if __name__ == "__main__":
    main()
