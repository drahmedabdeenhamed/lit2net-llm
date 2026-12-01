"""Table 1 (journal): LLM-driven evidence extraction, the values shown in Figure 2.
Reads the same figure data as Figure 2 (outs/networks/fig2_data.json, from derive_fig2_data.py)
and writes the LaTeX table, so the table and the figure always show the same numbers.
Percentages are rounded exactly as in Figure 2.
Layout: (a) literature extraction by model, full width; (b) edges by model agreement and
(c) trial extraction, side by side below.
Usage: python gen_table1.py [path/to/fig2_data.json] [output.tex]"""
import json,sys
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/networks/fig2_data.json"))
OUT=sys.argv[2] if len(sys.argv)>2 else "table1_evidence.tex"
c=lambda n:f"{n:,}"
WORDS={2:"two",3:"three",4:"four",5:"five",6:"six"}
t=D["trials"]; T=D["abstracts"]; k0=D["min_model_count"]
trial_rows=[("Retrieved",t["descriptions"]),("Processed by Phi-3.5-mini",t["processed"]),("Structured",t["structured"]),
            (r"$\geq$1 drug",t["with_drug"]),(r"$\geq$1 combination",t["with_combination"])]
mc=D["model_count"]; ks=sorted(mc,key=int); v=[mc[k] for k in ks]; tot=sum(v)
cum=[(int(k),sum(v[i:])) for i,k in enumerate(ks)]
assert tot==D["consensus_edges"]
L=[]; A=L.append
A(r"\begin{table}[H]")
A(r"\centering")
A(r"\caption{LLM-driven evidence extraction (the values shown in Figure~\ref{fig:evidence-construction}).")
A(rf"(a)~Literature extraction by each of the six LLMs over {c(T)} abstracts: usable, empty, and noisy responses, the usable share, and the drug--target edges in each model's network. The consensus network keeps edges reported by at least {WORDS.get(k0,k0)} models.")
A(rf"(b)~Consensus edges retained as the number of agreeing models rises; percentages are of all {c(tot)} consensus edges.")
A(r"(c)~Clinical trial extraction with Phi-3.5-mini-instruct (majority of three prompts); percentages are of descriptions retrieved.}")
A(r"\label{tab:evidence}")
A(r"\small")
# (a) full width
A(r"\textbf{(a) Literature extraction by model}\\[3pt]")
A(r"\begin{tabular}{lrrrrr}")
A(r"\toprule")
A(r"\textbf{Model} & \textbf{Usable} & \textbf{Empty} & \textbf{Noisy} & \textbf{Usable (\%)} & \textbf{Edges} \\")
A(r"\midrule")
for m in D["models"]:
    assert m["usable"]+m["empty"]+m["noisy"]==T
    A(rf"{m['label']} & {c(m['usable'])} & {c(m['empty'])} & {c(m['noisy'])} & {100*m['usable']/T:.0f} & {c(m['edges'])} \\")
A(r"\midrule")
A(rf"Consensus ($\geq${k0} models) & & & & & {c(D['consensus_edges'])} \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\par\vspace{10pt}")
# (b) agreement and (c) trials side by side
A(r"\begin{minipage}[t]{0.47\linewidth}\centering")
A(r"\textbf{(b) Edges retained as agreement rises}\\[3pt]")
A(r"\begin{tabular}{lrr}")
A(r"\toprule")
A(r"\textbf{Models agreeing} & \textbf{Edges} & \textbf{\%} \\")
A(r"\midrule")
for k,n in cum:
    A(rf"$\geq${k} & {c(n)} & {100*n/tot:.1f} \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{minipage}\hfill")
A(r"\begin{minipage}[t]{0.47\linewidth}\centering")
A(r"\textbf{(c) Clinical trial extraction}\\[3pt]")
A(r"\begin{tabular}{lrr}")
A(r"\toprule")
A(r" & \textbf{Trials} & \textbf{\%} \\")
A(r"\midrule")
for i,(lab,n) in enumerate(trial_rows):
    pct="" if i==0 else f"{100*n/trial_rows[0][1]:.0f}"
    A(rf"{lab} & {c(n)} & {pct} \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{minipage}")
A(r"\end{table}")
open(OUT,"w").write("\n".join(L)+"\n")
print("wrote",OUT)
