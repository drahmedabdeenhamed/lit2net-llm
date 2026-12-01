"""Table 2 (journal): estrogen signaling pathway overlay, the values shown in Figure 3.
Reads the same figure data as Figure 3 (outs/overlay/fig3_data.json, from derive_fig3_data.py)
and writes the LaTeX table, so the table and the figure always show the same numbers.
Layout: (a) the twelve most-targeted pathway genes, laid out horizontally (Figure 3c);
(b) branches reached in each signaling arm by the ten broadest drugs (Figure 3b).
Usage: python gen_table2.py [path/to/fig3_data.json] [output.tex]"""
import json,sys
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/overlay/fig3_data.json"))
OUT=sys.argv[2] if len(sys.argv)>2 else "table2_pathway.tex"
c=lambda n:f"{n:,}"
ARMS=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
TEXARM={"PLCβ/PKC":r"PLC$\beta$/PKC"}
tot=D["arm_totals"]; assert sum(tot.values())==D["total_branches"]
genes=[n for n in D["nodes"] if not n["id"].startswith("C0")]   # KEGG compounds have C-numbers
LABEL={"P3R3URF-PIK3R3":"PIK3R3","100653049":"KRT"}             # same display names as Figure 3
top=sorted([(n["n_drugs"],LABEL.get(n["id"],n["id"])) for n in genes if n["n_drugs"]>0],key=lambda x:(-x[0],x[1]))[:12]
ND=len(D["drug_labels"]); FDA=D.get("drug_fda")
NW={10:"ten",11:"eleven",12:"twelve",13:"thirteen",14:"fourteen"}.get(ND,str(ND))
DRUGS_TXT="the ten drugs with the broadest coverage" if ND==10 else f"the {NW} drugs with the broadest coverage (the ten broadest and those tied with the tenth)"
L=[]; A=L.append
A(r"\begin{table}[H]")
A(r"\centering")
A(r"\caption{Estrogen signaling pathway overlay (the values shown in Figure~\ref{fig:pathway-overlay}).")
A(r"(a)~The twelve pathway genes targeted by the most drugs (Figure~\ref{fig:pathway-overlay}c).")
A(r"(b)~Branches reached in each signaling arm by "+DRUGS_TXT+r" (Figure~\ref{fig:pathway-overlay}b); numbers in parentheses give the branches in each arm, and drugs tied on total are listed alphabetically"+(r"; *~FDA-approved (Drugs@FDA)." if FDA else ".")+"}")
A(r"\label{tab:pathway}")
A(r"\small")
A(r"\textbf{(a) Most-targeted pathway genes}\\[3pt]")
A(r"\setlength{\tabcolsep}{4pt}")
A(r"\begin{tabular}{l"+"c"*len(top)+"}")
A(r"\toprule")
A(r"\textbf{Gene} & "+" & ".join(g for _,g in top)+r" \\")
A(r"\textbf{Drugs} & "+" & ".join(c(n) for n,_ in top)+r" \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\par\vspace{10pt}")
A(r"\setlength{\tabcolsep}{6pt}")
A(r"\textbf{(b) Branches reached per arm, "+("ten broadest drugs" if ND==10 else "broadest drugs")+r"}\\[3pt]")
A(r"\begin{tabular}{l"+"r"*len(ARMS)+"r}")
A(r"\toprule")
A(r"\textbf{Drug} & "+" & ".join(rf"\textbf{{{TEXARM.get(a,a)}}}" for a in ARMS)+r" & \textbf{Total} \\")
A(r" & "+" & ".join(f"({tot[a]})" for a in ARMS)+rf" & ({c(D['total_branches'])}) \\")
A(r"\midrule")
for k,lab in D["drug_labels"].items():
    v=[D["drug_arm"][k].get(a,0) for a in ARMS]
    if FDA and FDA.get(k): lab+="*"
    A(lab+" & "+" & ".join(str(x) if x else "--" for x in v)+f" & {sum(v)} \\\\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{table}")
open(OUT,"w").write("\n".join(L)+"\n"); print("wrote",OUT)
