"""Supplementary Table S4 (journal): validation of the name mapping by cross-model majority vote.
Reads the vote caches and final summaries of the two samples and writes LaTeX.
  first sample (seed 20261111, rules before correction): outs_v2_valfix-before/cleanup/
  fresh sample (seed 20261112, corrected rules):        outs_v2/cleanup/ (files with suffix _s2)
Usage: python code/viz/gen_tableS4_validation.py [output.tex]"""
import collections, json, sys
OUT = sys.argv[1] if len(sys.argv) > 1 else "tableS4_validation.tex"
S = [("First sample", "outs_v2_valfix-before/cleanup/vote_cache.jsonl", "outs_v2_valfix-before/cleanup/vote_final_summary.json"),
     ("Fresh sample", "outs_v2/cleanup/vote_cache_s2.jsonl", "outs_v2/cleanup/vote_final_summary_s2.json")]
rows = []
for label, cache, summ in S:
    by = collections.defaultdict(dict)
    for l in open(cache):
        r = json.loads(l); by[(r["kind"], r["name"])][r["model"]] = r["vote"]
    fin = json.load(open(summ))
    for kind, word in (("drug", "Drugs"), ("target", "Targets")):
        ks = [k for k in by if k[0] == kind]
        uy = sum(set(by[k].values()) == {"yes"} for k in ks)
        un = sum(len(set(by[k].values())) == 1 and set(by[k].values()) != {"yes"} for k in ks)   # all no (or all unsure/missing)
        sp = len(ks) - uy - un; f = fin[kind]
        assert f["n"] == len(ks) and f["adjudicated"] == sp
        rows.append([label, word, len(ks), uy, un, sp, f["correct"], f"{f['accuracy_pct']:.1f} ({f['ci95_pct'][0]:.1f}--{f['ci95_pct'][1]:.1f})"])
L = [r"\begin{table}[H]", r"\centering", r"\small",
 r"\caption{Validation of the name mapping. Random samples of drug and target names that had been mapped through a changed spelling (for example, an abbreviation in parentheses removed) were judged by three LLMs not used for extraction (gpt-oss-120b, GLM-5.3, Kimi-K2.7; National Research Platform; temperature 0; prompt P6), following our published protocol~\cite{hamed2026protocol}. Unanimous votes were accepted; votes that were not unanimous, including those with a missing answer, were adjudicated by Claude (Anthropic; claude-opus-5-5). The first sample (seed 20261111) used the initial mapping rules; the rules were then corrected for the error types found, and a fresh sample (seed 20261112) was drawn. Accuracy is the share judged correct, with Wilson 95\% confidence intervals.}",
 r"\label{tab:validation}", r"\setlength{\tabcolsep}{5pt}",
 r"\begin{tabular}{llrrrrrr}", r"\toprule",
 r"\textbf{Sample} & \textbf{Names} & \textbf{n} & \multicolumn{2}{c}{\textbf{Unanimous}} & \textbf{Split} & \textbf{Correct} & \textbf{Accuracy, \% (95\% CI)} \\",
 r" & & & correct & incorrect & (adjudicated) & & \\", r"\midrule"]
for r in rows: L.append(" & ".join(str(x) for x in r) + r" \\")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
open(OUT, "w").write("\n".join(L) + "\n"); print("wrote", OUT)
