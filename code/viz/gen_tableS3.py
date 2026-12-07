"""Supplementary Table S3 (journal): RAG target identification and ComboRank inputs.
Reads the RAG and cross-check summaries of a run (default outs_v2, the cleaned-name analysis) and writes LaTeX.
Usage: OUTS=outs_v2 python code/viz/gen_tableS3.py [output.tex]"""
import json, os, sys
O = os.environ.get("OUTS", "outs_v2") + "/"
OUT = sys.argv[1] if len(sys.argv) > 1 else "tableS3_rag.tex"
R = json.load(open(O + "rag/rag_summary.json")); C = json.load(open(O + "crossvalidation/crossval_summary.json"))
N = json.load(open(O + "combinations/combination_summary.json"))["n_complementary_pairs"]
c = lambda n: f"{n:,}"
NAME = {"mistral-7b": "Mistral-7B", "gemma3:27b": "Gemma-3-27B", "aya-expanse:32b": "Aya-Expanse-32B", "Phi4": "Phi-4", "qwen2.5:32b": "Qwen-2.5-32B"}
st = sorted(R["per_model_stats"], key=lambda m: -m["unique_pairs"]); rc = R["rag_consensus"]
l1, l2 = C["layer1"], C["layer2"]
p2 = "$p<0.001$" if l2["p_value"] < 0.001 else f"$p$={l2['p_value']:.2f}"
L = [r"\begin{table}[H]", r"\centering", r"\small",
 r"\caption{RAG target identification and ComboRank inputs. The RAG block summarizes target identification by five LLMs from BioBERT-retrieved abstracts (drug and protein names mapped to ChEBI and HGNC), the two-model consensus, and agreement with the literature extraction (Jaccard similarity; one-sided Fisher's exact test). Raw records are before name mapping; pairs, drugs, and targets are after. The ComboRank block lists the ranked evidence; its evaluation against trial precedent is in Table~4.}",
 r"\label{tab:rag-comborank-summary}",
 r"\begin{tabular}{>{\RaggedRight\arraybackslash}p{3.4cm}>{\RaggedLeft\arraybackslash}p{1.8cm}>{\RaggedLeft\arraybackslash}p{1.8cm}>{\RaggedLeft\arraybackslash}p{1.8cm}>{\RaggedLeft\arraybackslash}p{1.8cm}}",
 r"\toprule", r"\multicolumn{5}{l}{\textbf{RAG target identification}} \\", r"\midrule",
 r"\textbf{RAG model} & \textbf{Raw records} & \textbf{Unique pairs} & \textbf{Unique drugs} & \textbf{Unique targets} \\", r"\midrule"]
for m in st:
    L.append(f"{NAME.get(m['model'], m['model'])} & {c(m['raw_records'])} & {c(m['unique_pairs'])} & {c(m['unique_drugs'])} & {c(m['unique_proteins'])} \\\\")
L += [rf"\textbf{{Consensus ($\geq$2 models)}} & -- & \textbf{{{c(rc['consensus_pairs'])}}} & \textbf{{{c(rc['consensus_drugs'])}}} & \textbf{{{c(rc['consensus_proteins'])}}} \\", r"\midrule",
 rf"Agreement, layer~1 & \multicolumn{{4}}{{p{{10.0cm}}}}{{{c(l1['shared_pairs'])} drug--target pairs shared with the full consensus network (Jaccard {l1['jaccard_pairs']:.4f}).}} \\",
 rf"Agreement, layer~2 & \multicolumn{{4}}{{p{{10.0cm}}}}{{{c(l2['shared_pairs'])} drug--target pairs shared with the pathway-mapped pairs (Jaccard {l2['jaccard_pairs']:.4f}; odds ratio {l2['odds_ratio']:.1f}; {p2}).}} \\",
 r"\midrule", r"\multicolumn{5}{l}{\textbf{ComboRank}} \\", r"\midrule",
 rf"Candidate pairs & \multicolumn{{4}}{{p{{10.0cm}}}}{{{c(N)} complementary ER$^+$ pairs ordered by Robust Rank Aggregation.}} \\",
 r"Ranked evidence & \multicolumn{4}{p{10.0cm}}{PC pathway coverage; LC LLM consensus; RS RAG support; CC cross-check.} \\",
 r"Reported, not ranked & \multicolumn{4}{p{10.0cm}}{TR trial records (the evaluation benchmark).} \\",
 r"\bottomrule", r"\end{tabular}", r"\end{table}"]
open(OUT, "w").write("\n".join(L) + "\n"); print("wrote", OUT)
