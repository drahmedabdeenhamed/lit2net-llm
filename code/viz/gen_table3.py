"""Table 3 (journal): complementary drug pairs across the estrogen signaling pathway, over all
drugs with pathway links (no top-500 cutoff). Same values and rounding as Figure 4 (gen_fig4_pairs_v2.py).
Reads outs_v2/combinations_all/stats.json (code/checks/complementary_all_stats.py). Counts only, no pair names.
Usage (from hamed-litmine/): python3 code/viz/gen_table3.py [stats.json] [manuscript/tables/table3_pairs.tex]"""
import json, sys
D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "outs_v2/combinations_all/stats.json"))
OUT = sys.argv[2] if len(sys.argv) > 2 else "manuscript/tables/table3_pairs.tex"
N = D["n_pairs"]
ARMS = ["Genomic/Nuclear", "EGFR/MAPK", "PKA/cAMP", "PI3K/AKT", "PLCβ/PKC", "Other"]
LAB = ["Genomic", "EGFR/MAPK", "PKA/cAMP", "PI3K/AKT", r"PLC$\beta$/PKC", "Other"]
M = [[0.0] * 6 for _ in range(6)]
for k, v in D["arm_matrix"].items():
    a, b = k.split("||"); i, j = ARMS.index(a), ARMS.index(b); M[max(i, j)][min(i, j)] = 100 * v / N
f = lambda v: "$<$0.1" if 0 < v < 0.1 else ("0" if v == 0 else f"{v:.0f}" if v >= 10 else f"{v:.1f}")
tp = D["target_pairs"][:10]
L = []; A = L.append
A(r"\begin{table}[H]")
A(r"\centering")
A(r"\caption{Complementary drug pairs across the estrogen signaling pathway (the values shown in Figure~\ref{fig:combination-discovery}), over all \nTopDrugs{} drugs with pathway links (\nPairs{} complementary pairs).")
A(r"(a)~The ten target combinations seen most often across complementary pairs, one target from each drug, as a percentage of pairs; EGFR is a target in \pctEgfr{}\% of pairs.")
A(r"(b)~Percentage of the \nPairs{} complementary pairs in which the branches unique to each drug fall in the given pair of signaling arms; a pair can contribute to more than one cell, and diagonal cells (bold) count pairs in which both drugs have unique branches in the same arm.}")
A(r"\label{tab:pairs}")
A(r"\small")
A(r"\textbf{(a) Top target combinations}\\[3pt]")
A(r"\setlength{\tabcolsep}{4pt}")
A(r"\begin{tabular}{l" + "c" * len(tp) + "}")
A(r"\toprule")
A(r"\textbf{Targets} & " + " & ".join(rf"\shortstack{{{u}\\+ {v}}}" for (u, v), _ in tp) + r" \\")
A(r"\midrule")
A(r"\textbf{\% of pairs} & " + " & ".join(f"{100*c/N:.1f}" for _, c in tp) + r" \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\par\vspace{10pt}")
A(r"\setlength{\tabcolsep}{6pt}")
A(r"\textbf{(b) Signaling arms joined (\% of pairs)}\\[3pt]")
A(r"\begin{tabular}{lcccccc}")
A(r"\toprule")
A(r" & " + " & ".join(rf"\textbf{{{x}}}" for x in LAB) + r" \\")
A(r"\midrule")
for i in range(6):
    cells = [f(M[i][j]) if j < i else ("{\\boldmath\\textbf{" + f(M[i][j]) + "}}" if j == i else "") for j in range(6)]
    A(rf"\textbf{{{LAB[i]}}} & " + " & ".join(cells) + r" \\")
A(r"\bottomrule")
A(r"\end{tabular}")
A(r"\end{table}")
open(OUT, "w").write("\n".join(L) + "\n")
print("wrote", OUT)
