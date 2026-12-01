"""Table 4 (journal): does the ranking find combinations already tested in clinical
trials? The values shown in Figure 5.
Reads the same figure data as Figure 5 (outs/comborank/fig5_data.json, from derive_fig5_data.py)
and writes the LaTeX table, so the table and the figure always show the same numbers.
Precision and best F1 are rounded as in Figure 5. No drug names appear.
Usage: python gen_table4.py [path/to/fig5_data.json] [output.tex]"""
import json,sys,numpy as np
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/comborank/fig5_data.json"))
OUT=sys.argv[2] if len(sys.argv)>2 else "table4_ranking.tex"
K=np.array(D["K"],float); T=D["n_precedent"]; N=D["n_pairs"]; c=lambda n:f"{n:,}"
CUTS=[100,500,1000]; ORDER=["ComboRank","Dowdall","Borda"]
TESTS=[("without_TR","Without TR (PC, LC, RS, CC)"),("PC_LC_only","PC and LC only")]
L=[]; A=L.append
A(r"\begin{table}[H]")
A(r"\centering")
A(rf"\caption{{Does the ranking find combinations already tested in clinical trials? (the values shown in Figure~\ref{{fig:rag-comborank-validation}}). All {c(N)} pairs were re-ranked without the trial-record (TR) dimension, the benchmark: with pathway coverage (PC), LLM consensus (LC), RAG support (RS), and cross-check (CC); or with PC and LC only, which use no trial-derived evidence. Precision is the percentage of the top-ranked pairs with trial precedent (chance {100*D['chance_precision']:.2f}\%); recall is the percentage of the {T} pairs with trial precedent found among them; best F1 is given with the cutoff at which it is reached.}}")
A(r"\label{tab:ranking}")
A(r"\small")
A(r"\begin{tabular}{l"+"r"*3+"r"*3+"r}")
A(r"\toprule")
A(r" & \multicolumn{3}{c}{\textbf{Precision (\%)}} & \multicolumn{3}{c}{\textbf{Recall (\%)}} & \\")
A(r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}")
A(r"\textbf{Method} & "+" & ".join(f"Top {c(k)}" for k in CUTS)*1+" & "+" & ".join(f"Top {c(k)}" for k in CUTS)+r" & \textbf{Best F1} \\")
for key,title in TESTS:
    A(r"\midrule")
    A(rf"\multicolumn{{8}}{{l}}{{\textit{{{title}}}}} \\")
    t=D["tests"][key]["methods"]
    for m in ORDER:
        h=np.array(t[m]["hits"]); f1=2*h/(K+T); j=int(np.argmax(f1))
        prec=[f"{100*t[m]['hits_at'][str(k)]/k:.1f}" for k in CUTS]
        rec=[f"{100*t[m]['hits_at'][str(k)]/T:.0f}" for k in CUTS]
        A(rf"\quad {m} & "+" & ".join(prec)+" & "+" & ".join(rec)+rf" & {f1[j]:.2f} (top {c(int(K[j]))}) \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{table}")
open(OUT,"w").write("\n".join(L)+"\n"); print("wrote",OUT)
