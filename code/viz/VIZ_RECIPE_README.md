# Figure recipes — manuscript

How to rebuild the manuscript figures from the pipeline outputs.
Last updated: 2026-11-10.

## How it works

Each figure is built in two steps:

1. **Derive**: read the pipeline outputs (`data/`, `outs/`) and write a small figure-data file (JSON).
2. **Plot**: read that JSON and draw the figure (PDF + PNG).

The plot scripts contain no typed-in data values. Every number on a figure comes from the JSON, and every number in the JSON comes from a pipeline file. The derive scripts also check the data as they run (for example, that per-model counts add up), and stop with an error if a check fails.

## Requirements

| Item | Version used | Needed for |
|---|---|---|
| Python | 3.13 | all steps |
| matplotlib | 3.11 | plot |
| numpy | 2.5 | plot |
| scipy | 1.18 | Fig 4 plot (Mann–Whitney test) |
| networkx | 3.7 | Fig 3 plot |
| adjustText | 1.4 | Fig 3 plot (label placement) |
| Graphviz (`neato`) | 2.43.0 | Fig 3 derive (network layout) |
| Inter font | any | plot (without it, matplotlib substitutes a default font) |

```bash
pip install -r code/viz/requirements.txt
```

`requirements.txt` pins the exact versions above. The Inter font and Graphviz are installed separately (see the comments in that file).

The derive steps use only the Python standard library, apart from Graphviz for Fig 3.

## Recipes

Run every command from the `hamed-litmine/` folder. Plot scripts write their output to the current folder.

### Figure 2 — LLM-driven evidence extraction

```bash
python code/viz/derive_fig2_data.py
python code/viz/gen_fig2_evidence.py
```

| | Files |
|---|---|
| Inputs | `data/extracted_nct_descriptions.json`, `data/processed-nct-2496.pkl`, `outs/networks/<model>_summary.json` (6 models), `outs/networks/consensus_summary_mc2_freq1.json`, `outs/networks/consensus_edges_mc2_freq1.csv` |
| Figure data | `outs/networks/fig2_data.json` |
| Output | `fig2_evidence.pdf`, `fig2_evidence.png` |

Checks: for each model, usable + empty + noisy equal the abstract total; the edge counts at each level of model agreement add up to the consensus edge total.

### Figure 3 — Estrogen signaling pathway overlay

```bash
python code/viz/derive_fig3_data.py
python code/viz/gen_fig3_pathway_v3.py
```

| | Files |
|---|---|
| Inputs | `outs/er_branches/er_branches_all.csv`, `outs/er_branches/er_pathway_summary.json`, `outs/overlay/overlay_drug_target_hits.csv`, `outs/overlay/overlay_drug_coverage.csv` |
| Figure data | `outs/overlay/fig3_data.json` |
| Output | `fig3_pathway_v3.pdf`, `fig3_pathway_v3.png` |

What the derive step builds:

- Nodes: every gene or compound on any of the 383 branches.
- Links: consecutive steps on any branch.
- Node size: the number of distinct drugs targeting the gene.
- Panel b: the ten drugs reaching the most branches (ties listed alphabetically), with branches counted per arm. A branch counts as reached if it contains any of the drug's targets.
- Layout: Graphviz `neato -Gstart=7`, stored in the JSON so the plot looks the same on any machine. Rerunning the derive step with another Graphviz version may move nodes slightly.

Label placement uses adjustText with a fixed number of iterations (`iter_lim=1000`). Its default is a one-second time limit, which made label positions depend on how fast the computer is.

Checks: each drug's per-arm branch counts add up to its total in `overlay_drug_coverage.csv`; there is no tie at rank 10; the arm totals add up to the 383 branches.

### Figure 4 — Complementary drug pairs

```bash
python code/viz/derive_fig4_data.py
python code/viz/gen_fig4_pairs.py
```

| | Files |
|---|---|
| Inputs | `outs/combinations/combination_candidates.csv`, `outs/verifications/verified_combinations.csv`, `outs/er_branches/er_branches_all.csv` |
| Figure data | `outs/combinations/fig4v2_data.json` |
| Output | `fig4_pairs.pdf`, `fig4_pairs.png` |

What the derive step computes:

- Panel a: for each pair, the signaling arms of the branches unique to each drug. A pair counts at most once per arm combination.
- Panel b: shared-branch fraction and number of targets per pair, for the pairs with trial precedent compared with all other pairs.
- Panel c: target combinations (one target from each drug). A pair counts at most once per combination.

Checks: branch and target unions match the CSV columns; all trial-precedent pairs are found among the candidates.

**Patent note:** the inputs to this derive step contain pair names. The figure data (JSON) contains counts only.

### Figure 5 — Does the ranking find combinations already tested in trials?

```bash
python code/viz/derive_fig5_data.py
python code/viz/gen_fig5_ranking.py
```

| | Files |
|---|---|
| Input | `outs/comborank/comborank_all_pairs.csv` |
| Figure data | `outs/comborank/fig5_data.json` |
| Output | `fig5_ranking.pdf`, `fig5_ranking.png` |

What the derive step does:

- Re-ranks all pairs with ComboRank, Borda and Dowdall, leaving out TR (trial records), because trial precedent (TR > 0) is the benchmark.
- Test 1 uses PC, LC, RS and CC. Test 2 uses PC and LC only, because RS and CC come from RAG searches on trial drug names.
- Computes precision, recall and F1 as the ranked list is read. When pairs tie at a cutoff, it counts the expected number of hits.

Checks: it first reproduces the original five-dimension rankings exactly, including the 166 pairs at FDR ≤0.05, and stops if they differ.

**Patent note:** the input contains pair names. The figure data contain counts only.

### Figure 1 — Workflow

A hand-drawn diagram with no data. The editable source is `manuscript/figures/fig1_workflow.svg`. Convert it to PDF with:

```bash
rsvg-convert -f pdf -o fig1_workflow.pdf fig1_workflow.svg
```

## Verification (2026-11-10)

All three figures were rebuilt end to end from the pipeline outputs: derive scripts run on the data, then plot scripts run on the resulting JSON. Each plot script was then run in a fresh Python environment built only from `requirements.txt`. The output was pixel-identical to that of the development machine, and repeated runs gave identical images.

Each plot script resets matplotlib to its defaults before applying its own settings, so a user's local matplotlib configuration cannot change the figure.

## Not yet covered

These figures, still in the manuscript, have not been traced or rebuilt for the journal version:

- Figure 5 (ComboRank / RAG). It must be redacted before release.
- The supplementary figures: ComboRank heatmap, precision–recall, consensus–pathway overview, RAG dual evidence, repurposing lollipop, S1 extraction quality.

The older scripts in this folder (`gen_fig_*.py`, `gen_graphical_abstract_*.py`, `gen_fig3_pathway.py`) are from earlier versions and have not been audited.

## Before any public release

- Release the plot scripts, the figure-data JSONs and this README.
- Hold back any input that contains drug-pair names until the patent is filed.
- Exclude `docs/`, `outs/` and all A549, HER2+ and TNBC material.
- See `manuscript/FIGURE_NOTES.md` for the full checklist.
