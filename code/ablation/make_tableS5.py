#!/usr/bin/env python3
"""Supplementary Table S5 (journal): ComboRank with one evidence dimension left out, single dimensions, Borda and
Dowdall. From outs_ablation/a3_comborank_dimensions.csv. Writes manuscript/tables/tableS5_ablation.tex."""
import csv
R = list(csv.DictReader(open("outs_ablation/a3_comborank_dimensions.csv")))
name = {"all four": "All four (published)", "without PC": "Without PC", "without LC": "Without LC", "without RS": "Without RS",
        "without CC": "Without CC", "PC only": "PC only", "LC only": "LC only", "RS only": "RS only", "CC only": "CC only"}
def row(r, label): return f"{label} & {r['dimensions'].replace('+', ', ')} & {r['hits_top50']} & {r['hits_top100']} ({r['ci95_top100'].replace('-', '--')}) & {r['hits_top500']} \\\\"
L = []
for r in R:
    if r["method"] == "ComboRank": L.append(row(r, "ComboRank: " + (name[r["configuration"]][0].lower() + name[r["configuration"]][1:])))
for r in R:
    if r["method"] == "single dimension": L.append(row(r, name[r["configuration"]]))
for r in R:
    if r["method"] in ("Borda", "Dowdall"): L.append(row(r, r["method"] + ": all four"))
tex = r"""\begin{table}[H]
\centering
\small
\caption{ComboRank with one evidence dimension left out. Pairs were ranked on the published evidence scores of the \nPairs{} complementary pairs by robust rank aggregation of the dimensions listed (PC, pathway coverage; LC, LLM consensus; RS, RAG support; CC, cross-method agreement); trial records (TR) were never a ranking input and served as the benchmark. Values are the expected number of pairs with trial precedent among the top 50, 100 and 500 (ties at the cut-off counted by their expected share), with a Wilson 95\% confidence interval for the top 100 (computed on the rounded count). A single dimension ranks pairs by that score alone.}
\label{tab:ablation-dims}
\begin{tabular}{llrrr}
\toprule
\textbf{Ranking} & \textbf{Dimensions} & \textbf{Top 50} & \textbf{Top 100 (95\% CI)} & \textbf{Top 500} \\
\midrule
""" + "\n".join(L) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
open("manuscript/tables/tableS5_ablation.tex", "w").write(tex); print(tex)
