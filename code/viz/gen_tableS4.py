"""Supplementary Table S4 (journal): structure of the downstream estrogen signaling
pathway by signaling arm, written directly from the branch enumeration.
Inputs: outs/er_branches/er_branches_all.csv (one row per branch: path, arm)
        outs/er_branches/er_pathway_summary.json (genes and relations in the KEGG graph)
Output: manuscript/tables/tableS4_arms.tex
Genes are counted on the branches (KEGG compounds, C-numbers, are excluded); a gene can lie on
branches of more than one arm, so arm gene counts do not add up to the total.
Usage (from hamed-litmine/): python code/viz/gen_tableS4.py"""
import csv,json,collections,sys
B=sys.argv[1] if len(sys.argv)>1 else "outs/er_branches/er_branches_all.csv"
SUM=sys.argv[2] if len(sys.argv)>2 else "outs/er_branches/er_pathway_summary.json"
OUT=sys.argv[3] if len(sys.argv)>3 else "manuscript/tables/tableS4_arms.tex"
ARMS=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
TEXARM={"PLCβ/PKC":r"PLC$\beta$/PKC"}
R=list(csv.DictReader(open(B))); S=json.load(open(SUM))
n=collections.Counter(); genes=collections.defaultdict(set); start=collections.defaultdict(set)
for r in R:
    p=r["path"].split(" -> "); a=r["arm"]; n[a]+=1
    start[a].add(p[0]); genes[a]|={x for x in p if not x.startswith("C0")}
assert set(n)<=set(ARMS) and sum(n.values())==S["total_branches"]==len(R)
for a in ARMS: assert n[a]==S["arms"][a], a
allg=set().union(*genes.values()); allstart=set().union(*start.values())
L=[]; A=L.append
A(r"\begin{table}[H]")
A(r"\centering")
A(rf"\caption{{Structure of the downstream estrogen signaling pathway (KEGG \texttt{{hsa04915}}) by signaling arm. Branches are the {S['total_branches']} downstream paths enumerated from the pathway graph ({S['n_genes']} genes, {S['n_relations']} relations; Methods), each assigned to one arm. Genes are those lying on the arm's branches, and starting genes those at which its branches begin; a gene can lie on branches of more than one arm, so arm counts do not add up to the total.}}")
A(r"\label{tab:pathway-arms}")
A(r"\begin{tabular}{lrrr}")
A(r"\toprule")
A(r"\textbf{Arm} & \textbf{Branches} & \textbf{Genes} & \textbf{Starting genes} \\")
A(r"\midrule")
for a in ARMS: A(f"{TEXARM.get(a,a)} & {n[a]} & {len(genes[a])} & {len(start[a])} \\\\")
A(r"\midrule")
A(rf"\textbf{{All arms}} & \textbf{{{len(R)}}} & \textbf{{{len(allg)}}} & \textbf{{{len(allstart)}}} \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{table}")
open(OUT,"w").write("\n".join(L)+"\n"); print("wrote",OUT); print("\n".join(L))
