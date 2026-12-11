"""Table 1 (journal): LLM-driven evidence extraction.
Same data and rounding as gen_table1.py, without the clinical-trial part (trials removed from the current version,
Dec 10, 2026). Reads outs/networks/fig2_data.json and writes the LaTeX table.
Usage (from hamed-litmine/): python3 code/viz/gen_table1.py [data.json] [manuscript/tables/table1_evidence.tex]"""
import json, sys
D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "outs/networks/fig2_data.json"))
OUT = sys.argv[2] if len(sys.argv) > 2 else "manuscript/tables/table1_evidence.tex"
c = lambda n: f"{n:,}"
WORDS = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}
T = D["abstracts"]; k0 = D["min_model_count"]
mc = D["model_count"]; ks = sorted(mc, key=int); v = [mc[k] for k in ks]; tot = sum(v)
cum = [(int(k), sum(v[i:])) for i, k in enumerate(ks)]
assert tot == D["consensus_edges"]
L = []; A = L.append
A(r"\begin{table}[H]")
A(r"\centering")
A(r"\caption{LLM-driven evidence extraction.")
A(rf"(a)~Literature extraction by each of the six LLMs over {c(T)} abstracts: usable, empty, and noisy responses, the usable share, and the drug--target edges in each model's network. The consensus network keeps edges reported by at least {WORDS.get(k0, k0)} models.")
A(rf"(b)~Consensus edges retained as the number of agreeing models rises; percentages are of all {c(tot)} consensus edges.}}")
A(r"\label{tab:evidence}")
A(r"\small")
A(r"\textbf{(a) Literature extraction by model}\\[3pt]")
A(r"\begin{tabular}{lrrrrr}")
A(r"\toprule")
A(r"\textbf{Model} & \textbf{Usable} & \textbf{Empty} & \textbf{Noisy} & \textbf{Usable (\%)} & \textbf{Edges} \\")
A(r"\midrule")
for m in D["models"]:
    assert m["usable"] + m["empty"] + m["noisy"] == T
    A(rf"{m['label']} & {c(m['usable'])} & {c(m['empty'])} & {c(m['noisy'])} & {100*m['usable']/T:.0f} & {c(m['edges'])} \\")
A(r"\midrule")
A(rf"Consensus ($\geq${k0} models) & & & & & {c(D['consensus_edges'])} \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\par\vspace{10pt}")
A(r"\textbf{(b) Edges retained as agreement rises}\\[3pt]")
A(r"\begin{tabular}{lrr}")
A(r"\toprule")
A(r"\textbf{Models agreeing} & \textbf{Edges} & \textbf{\%} \\")
A(r"\midrule")
for k, n in cum:
    A(rf"$\geq${k} & {c(n)} & {100*n/tot:.1f} \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{table}")
open(OUT, "w").write("\n".join(L) + "\n")
print("wrote", OUT)
