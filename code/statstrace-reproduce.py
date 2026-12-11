#!/usr/bin/env python3
"""Reproduce the Lit2Net manuscript: numbers, tables and figures (StatsTrace plus the figure scripts).

Runs the existing tools only, in order, and reports MATCH or MISMATCH for each item:
  1. numbers and tables: StatsTrace (code/statstrace/statstrace.py --all), which recomputes every
     reported number from the analysis outputs with its own recipes, reruns code/viz/make_numbers.py, and
     regenerates Tables 1-3 from the analysis outputs, to be compared with the paper by eye;
  2. figures: each figure script in code/viz/ draws its figure again from the analysis outputs, into the
     results folder, to be compared with the paper by eye.
The regenerated numbers (numbers.tex), tables (.tex) and figures (.png, .pdf) and a log of the run are saved
in a folder the user chooses, so they can be opened next to the paper. Nothing in the repository is overwritten.
No drug-pair names are printed.
Run from hamed-litmine/:  python3 code/statstrace-reproduce.py --out ~/Desktop/lit2net_reproduced
(without --out, the script asks for a folder; Enter uses hamed-litmine/statstrace-reproduced/, which git ignores)
"""
import argparse, datetime, glob, os, platform, re, shutil, subprocess, sys, tempfile, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT)
PY = sys.executable; V = "code/viz/"

def rule(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)

class Tee:
    """Print to the screen and to the log file at once."""
    def __init__(self, *f): self.f = f
    def write(self, s): [x.write(s) for x in self.f]
    def flush(self): [x.flush() for x in self.f]

def stream(cmd, env=None):
    """Run a command, show its output live, and return it."""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1, env=env)
    out = []
    for line in p.stdout: print("  " + line, end="", flush=True); out.append(line)
    p.wait(); return p.returncode, "".join(out)

def choose_folder():
    """The folder for the reproduced files: --out, or asked for. A new dated subfolder is made inside it."""
    ap = argparse.ArgumentParser(description="Reproduce the numbers, tables and figures of the Lit2Net manuscript.")
    ap.add_argument("--out", help="folder for the reproduced files (made if missing)")
    a = ap.parse_args()
    base = a.out or input("Folder for the reproduced files [statstrace-reproduced/]: ").strip() or os.path.join(ROOT, "statstrace-reproduced")
    base = os.path.abspath(os.path.expanduser(base))
    if os.path.commonpath([base, os.path.join(ROOT, "manuscript")]) == os.path.join(ROOT, "manuscript"):
        sys.exit("Please choose a folder outside manuscript/, so the paper's own files are never touched.")
    out = os.path.join(base, f"lit2net_reproduced_{datetime.datetime.now():%Y-%m-%d_%H%M%S}")
    for sub in ("numbers", "tables", "figures"): os.makedirs(os.path.join(out, sub))
    return out

def main():
    OUT = choose_folder(); t0 = time.time()
    log = open(os.path.join(OUT, "reproduce_log.txt"), "w"); sys.stdout = Tee(sys.__stdout__, log)
    W = tempfile.mkdtemp(prefix="reproduce_work_")   # working copies; the results are copied into OUT
    rule("Lit2Net: reproducing numbers, tables and figures")
    import matplotlib, numpy, PIL
    print(f"  date      {datetime.datetime.now():%Y-%m-%d %H:%M}")
    print(f"  python    {platform.python_version()}  ({platform.system()} {platform.machine()})")
    print(f"  packages  numpy {numpy.__version__}, matplotlib {matplotlib.__version__}, pillow {PIL.__version__}")
    print(f"  code      {ROOT}")
    print(f"  results   {OUT}")

    # 1. numbers and tables (StatsTrace)
    rule("1/2  Numbers and tables: StatsTrace --all")
    rc, out = stream([PY, "code/statstrace/statstrace.py", "--all"], env=dict(os.environ, TMPDIR=W))
    m = re.search(r"MATCH (\d+)\s+\|\s+format differs only (\d+)\s+\|\s+MISMATCH (\d+)\s+\|\s+not run or error (\d+)", out)
    tabs = re.findall(r"^\s+(MATCH|MISMATCH|NOT RUN|WITHHELD|REGENERATED)\s+Table (\S+)", out, re.M)
    n_ok, n_fmt, n_bad, n_err = map(int, m.groups()) if m else (0, 0, 0, 1)
    t_ok = sum(s in ("MATCH", "REGENERATED") for s, _ in tabs)
    for f in glob.glob(f"{W}/statstrace_*/numbers.tex"): shutil.copy(f, f"{OUT}/numbers/numbers.tex")
    for f in glob.glob(f"{W}/statstrace_*/**/table*.tex", recursive=True): shutil.copy(f, f"{OUT}/tables/")

    # 2. figures
    rule("2/2  Figures: each script draws its figure again from the analysis outputs")
    T = os.path.join(OUT, "figures"); shadow = os.path.join(W, "shadow")
    os.makedirs(os.path.join(shadow, "manuscript", "figures")); os.symlink(os.path.join(ROOT, "outs_v2"), os.path.join(shadow, "outs_v2"))
    figs = [  # (label, command, cwd, redrawn image)
     ("Figure 1  Lit2Net workflow",       [PY, V + "gen_fig1_redesign.py", "--out", T], ROOT, f"{T}/fig1_redesign.png"),
     ("Figure 2  Estrogen pathway overlay", [PY, V + "gen_fig3_pathway_v3.py", "outs_v2/overlay/fig3_data.json", f"{T}/fig3_pathway"], ROOT, f"{T}/fig3_pathway.png"),
     ("Figure 3  Complementary pairs",    [PY, os.path.join(ROOT, V + "gen_fig4_pairs_v2.py")], shadow, f"{shadow}/manuscript/figures/fig4_pairs_v2.png"),
     ("Figure 4  Selection gates",        [PY, V + "gen_fig_gates_v2.py", "--out", T], ROOT, f"{T}/fig_gates_v2.png"),
     ("Figure 5  Model agreement",        [PY, V + "gen_fig_agreement.py", f"{T}/fig_agreement"], ROOT, f"{T}/fig_agreement.png")]
    f_ok = 0
    for label, cmd, cwd, new in figs:
        r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
        if r.returncode or not os.path.exists(new):
            print(f"  NOT RUN   {label}: {(r.stderr.strip().splitlines() or ['no output'])[-1]}"); continue
        for ext in (".png", ".pdf"):   # keep the redrawn figure in the results folder
            src = new[:-4] + ext
            if os.path.dirname(src) != T and os.path.exists(src): shutil.copy(src, T)
        f_ok += 1
        print(f"  REDRAWN   {label:36s} figures/{os.path.basename(new)}", flush=True)

    rule("Summary")
    print(f"  Numbers   {n_ok} reproduced, {n_bad} mismatched, {n_err} not run   (StatsTrace recipes and make_numbers.py)")
    print(f"  Tables    {t_ok} of {len(tabs)} regenerated from the analysis outputs (in tables/, to compare with the paper)")
    print(f"  Figures   {f_ok} of {len(figs)} redrawn from the analysis outputs (in figures/, to compare with the paper)")
    print(f"  Time      {time.time() - t0:.0f} s")
    print("  Not rerun: the LLM extraction itself; reproduction starts from the saved model outputs.")
    print(f"  Saved     {OUT}")
    print(f"            numbers/numbers.tex, tables/ ({len(os.listdir(OUT + '/tables'))} files), figures/ ({len(os.listdir(T))} files), reproduce_log.txt")
    return 0 if (n_bad == n_err == 0 and t_ok == len(tabs) and f_ok == len(figs)) else 1

if __name__ == "__main__":
    sys.exit(main())
