"""Supplementary Table S6 (journal): DrugProt benchmark of link extraction (development split).
Reads the scores written by code/checks/drugprot_benchmark.py --score --split development --panel NAME
(all relation classes, names mapped to ChEBI and HGNC) and writes the LaTeX table. Precision and recall are
recomputed from the true-positive, false-positive and false-negative counts. Usage (from hamed-litmine/):
  python3 code/viz/gen_tableS6_drugprot.py [manuscript/tables/tableS6_drugprot.tex]"""
import json, sys
OUT = sys.argv[1] if len(sys.argv) > 1 else "manuscript/tables/tableS6_drugprot.tex"
J = lambda p: json.load(open(f"outs_v2/checks/drugprot_development_{p}.json"))
NAME = {"Llama-3.1-8B-Instruct": "Llama-3.1-8B", "Qwen-Qwen2.5-7B-Instruct": "Qwen-2.5-7B", "google-gemma-2-9b-it": "Gemma-2-9B",
        "google_gemma-2b-it": "Gemma-2B", "mistralai-Mistral-7B-Instruct-v0.3": "Mistral-7B v0.3",
        "mistralai_Mistral-7B-Instruct-v0.2": "Mistral-7B v0.2", "gemma-4-31B": "Gemma-4-31B",
        "claude-haiku-5-5": "Claude Haiku 5.5", "claude-sonnet-5-5": "Claude Sonnet 5.5", "claude-opus-5-5": "Claude Opus 5.5",
        "gpt-6-luna": "GPT-6 Luna", "gpt-6.2-sol": "GPT-6.2 Sol", "gemma4-12b": "Gemma-4-12B", "gemma4-e2b": "Gemma-4-E2B",
        "gpt-oss-20b": "gpt-oss-20b", "ministral-3-8b": "Ministral-3-8B", "mistral-small3.2-24b": "Mistral-Small-3.2-24B",
        "qwen3.5-9b": "Qwen-3.5-9B"}
WORD = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}
def prf(v):
    tp, fp, fn = v["tp"], v["fp"], v["fn"]; p = tp / (tp + fp) if tp + fp else 0; r = tp / (tp + fn)
    return 100 * p, 100 * r, (2 * p * r / (p + r) if p + r else 0), tp + fp
def row(label, v, extra=""):
    p, r, f, n = prf(v); return rf"{label} & {n:,} & {p:.1f} & {r:.1f} & {f:.3f}{extra} \\"
L = []; A = L.append
pub, new, com, g31 = J("published"), J("new"), J("commercial"), J("gemma-4-31B")
N = new["reply_parsing"]
A(r"\begin{table}[H]"); A(r"\centering")
A(r"\caption{DrugProt benchmark of link extraction (development split, " + str(pub["gold_abstracts_with_relation"]) +
  r" abstracts with at least one expert-labeled relation; all relation classes; names mapped to ChEBI and HGNC; zero-shot, prompt P4). "
  r"Links are the reported (drug, gene) pairs; consensus rows count a link when at least the given number of models in the panel report it. "
  r"(a)~The six published extraction models. (b)~Reference models read the same abstracts: a larger open model and five commercial models. "
  r"(c)~A second panel of six newer open models, run with the same prompt and settings; usable replies are the share of the "
  r"750 abstracts with a parsable answer. Empty replies from Gemma-4-12B and Qwen-3.5-9B were counted as misses, so their scores "
  r"and the consensus of this panel are lower bounds.}")
A(r"\label{tab:drugprot}"); A(r"\small")
A(r"\begin{tabular}{lrrrrr}"); A(r"\toprule")
A(r"\textbf{Models} & \textbf{Links} & \textbf{Precision (\%)} & \textbf{Recall (\%)} & \textbf{F1} & \\"); A(r"\midrule")
def panel(title, d, usable=False):
    A(rf"\multicolumn{{6}}{{l}}{{\textbf{{{title}}}}} \\")
    m = d["all_relation_classes"]["mapped"]
    for k in range(2, 7):
        if f"k={k}" in m: A(row(rf"\quad Consensus, $\geq${k} models" if k < 6 else r"\quad Consensus, all six", m[f"k={k}"]) .replace(r" \\", r" & \\"))
    for x in d["models"]:
        ex = f" & {100 * N[x]['valid_schema'] / 750:.0f}" if usable else " & "
        A(row(r"\quad " + NAME[x], m[x], ex))
panel("(a) Published panel", pub)
A(r"\midrule")
A(r"\multicolumn{6}{l}{\textbf{(b) Reference models}} \\")
A(row(r"\quad " + NAME["gemma-4-31B"], g31["all_relation_classes"]["mapped"]["gemma-4-31B"], " & "))
for x in com["models"]: A(row(r"\quad " + NAME[x], com["all_relation_classes"]["mapped"][x], " & "))
A(r"\midrule")
A(r"\multicolumn{5}{l}{\textbf{(c) Newer open panel}} & \textbf{Usable (\%)} \\")
m = new["all_relation_classes"]["mapped"]
for k in range(2, 7): A(row(rf"\quad Consensus, $\geq${k} models" if k < 6 else r"\quad Consensus, all six", m[f"k={k}"], " & "))
for x in new["models"]: A(row(r"\quad " + NAME[x], m[x], f" & {100 * N[x]['valid_schema'] / 750:.0f}"))
A(r"\bottomrule"); A(r"\end{tabular}"); A(r"\end{table}")
open(OUT, "w").write("\n".join(L) + "\n"); print("wrote", OUT)
