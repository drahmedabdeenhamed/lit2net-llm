"""Supplementary Table S1 (journal): per-model drug-target network size and the consensus network.
Inputs: outs/networks/<model>_summary.json (one per model), outs/networks/consensus_summary_mc2_freq1.json
Output: manuscript/tables/tableS1_topology.tex
Average drug degree = edges / drug nodes; average target degree = edges / target nodes.
Usage (from hamed-litmine/): python code/viz/gen_tableS1.py"""
import json
N = "outs/networks/"
MODELS = [("Llama-3.1-8B-Instruct", "Llama-3.1-8B"), ("Qwen-Qwen2.5-7B-Instruct", "Qwen-2.5-7B"),
          ("google-gemma-2-9b-it", "Gemma-2-9B"), ("google_gemma-2b-it", "Gemma-2B"),
          ("mistralai-Mistral-7B-Instruct-v0.3", "Mistral-7B-v0.3"), ("mistralai_Mistral-7B-Instruct-v0.2", "Mistral-7B-v0.2")]
c = lambda n: f"{n:,}"
def row(label, s, bold=False):
    d, t, e = s["n_drug_nodes"], s["n_target_nodes"], s["n_edges"]
    cells = [label, c(d), c(t), c(e), f"{e/d:.2f}", f"{e/t:.2f}"]
    if bold: cells = [rf"\textbf{{{x}}}" for x in cells]
    return " & ".join(cells) + r" \\"
L = [r"\begin{table}[H]", r"\centering",
     r"\caption{Per-model drug--target network topology and consensus network summary. Average drug out-degree = edges / drug nodes; average target in-degree = edges / target nodes. The consensus row reflects the network obtained after applying a minimum two-model agreement filter (\texttt{MIN\_MODEL\_COUNT} $= 2$).}",
     r"\label{tab:model-topology}", r"\small", r"\begin{tabular}{lrrrcc}", r"\toprule",
     r"\textbf{Model} & \textbf{Drug Nodes} & \textbf{Target Nodes} & \textbf{Edges} & \textbf{Avg Drug Deg.} & \textbf{Avg Target Deg.} \\",
     r"\midrule"]
for key, label in MODELS:
    L.append(row(label, json.load(open(N + key + "_summary.json"))))
cs = json.load(open(N + "consensus_summary_mc2_freq1.json"))
L += [r"\midrule", row(r"Consensus (MC$\geq$2)", cs, bold=True), r"\bottomrule", r"\end{tabular}", r"\end{table}"]
open("manuscript/tables/tableS1_topology.tex", "w").write("\n".join(L) + "\n")
print("wrote manuscript/tables/tableS1_topology.tex")
