"""Table 3 (journal): complementary drug pairs, the values shown in Figure 4.
Reads the same figure data as Figure 4 (outs/combinations/fig4v2_data.json, from
derive_fig4_data.py) and writes the LaTeX table, so the table and the figure always show the same
numbers. Values are rounded exactly as in Figure 4. No drug names appear.
Layout: (a) top target combinations, horizontal; (b) signaling arms joined.
Usage: python gen_table3.py [path/to/fig4v2_data.json] [output.tex]"""
import json,sys,numpy as np
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/combinations/fig4v2_data.json"))
OUT=sys.argv[2] if len(sys.argv)>2 else "table3_pairs.tex"
N=D["n_pairs"]; c=lambda n:f"{n:,}"
ARMS=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
LAB=["Genomic","EGFR/MAPK","PKA/cAMP","PI3K/AKT",r"PLC$\beta$/PKC","Other"]
M=np.zeros((6,6))
for k,v in D["arm_matrix"].items():
    a,b=k.split("||"); i,j=ARMS.index(a),ARMS.index(b); M[max(i,j),min(i,j)]=100*v/N
fmt=lambda v:"$<$0.1" if 0<v<0.1 else ("0" if v==0 else (f"{v:.0f}" if v>=10 else f"{v:.1f}"))  # as in Figure 4a
tp=D["target_pairs"][:10]
L=[]; A=L.append
A(r"\begin{table}[H]")
A(r"\centering")
A(rf"\caption{{Complementary drug pairs across the estrogen signaling pathway (the values shown in Figure~\ref{{fig:combination-discovery}}).")
A(rf"(a)~The ten target combinations seen most often across complementary pairs, one target from each drug, as a percentage of pairs; EGFR is a target in {100*D['egfr_pairs']/N:.0f}\% of pairs.")
A(rf"(b)~Percentage of the {c(N)} complementary pairs in which the branches unique to each drug fall in the given pair of signaling arms; a pair can contribute to more than one cell, and diagonal cells (bold) count pairs in which both drugs have unique branches in the same arm.}}")
A(r"\label{tab:pairs}")
A(r"\small")
A(r"\textbf{(a) Top target combinations}\\[3pt]")
A(r"\setlength{\tabcolsep}{4pt}")
A(r"\begin{tabular}{l"+"c"*len(tp)+"}")
A(r"\toprule")
A(r"\textbf{Targets} & "+" & ".join(rf"\shortstack{{{t1}\\+ {t2}}}" for (t1,t2),_ in tp)+r" \\")
A(r"\midrule")
A(r"\textbf{\% of pairs} & "+" & ".join(f"{100*n/N:.1f}" for _,n in tp)+r" \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\par\vspace{10pt}")
A(r"\setlength{\tabcolsep}{6pt}")
A(r"\textbf{(b) Signaling arms joined (\% of pairs)}\\[3pt]")
A(r"\begin{tabular}{l"+"c"*6+"}")
A(r"\toprule")
A(r" & "+" & ".join(rf"\textbf{{{l}}}" for l in LAB)+r" \\")
A(r"\midrule")
for i in range(6):
    A(rf"\textbf{{{LAB[i]}}} & "+" & ".join((rf"{{\boldmath\textbf{{{fmt(M[i,j])}}}}}" if j==i else fmt(M[i,j])) if j<=i else "" for j in range(6))+r" \\")  # diagonal in bold
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{table}")
open(OUT,"w").write("\n".join(L)+"\n"); print("wrote",OUT)
