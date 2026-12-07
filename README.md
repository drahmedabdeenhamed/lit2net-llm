# Lit2Net: a panel of large language models turns noisy literature extraction into evidence networks for combinatorial drug repurposing

Code and input data for Hamed AA, Fandy TE, Rocha LM (manuscript under submission;
preprint: https://doi.org/10.64898/2026.09.14.728753).

**What is here:** every input the analysis reads, the code of every step, the prompts, and StatsTrace,
the tool that recomputes each number and table in the paper.
**What is not here:** the analysis outputs (LLM extractions, consensus network, candidate drug pairs and their
ranking). No file here names a candidate drug pair, including public source data that happens to mention one,
which is why trial descriptions and Drugs@FDA are retrieved by script rather than included. The outputs are withheld pending a patent application and are available only to editors and reviewers,
on request to the corresponding authors (ahamed4@unl.edu, rocha@binghamton.edu).

## Layout
| Path | Contents |
|---|---|
| `data/pubmed/` | PMIDs of the 595,122 records retrieved on Dec 17, 2025 (query below); abstracts are not redistributed |
| `data/clinicaltrials/nct_ids.txt` | Identifiers of the 2,496 ClinicalTrials.gov trials analysed (descriptions retrieved by script) |
| `data/reference/` | ChEBI release 257 (and the structure table derived from it), HGNC, FDA noise terms (Drugs@FDA retrieved by script) |
| `prompts/` | Prompts P1–P6, as printed in the appendix of the paper |
| `code/*.ipynb` | Pipeline notebooks (outputs cleared) |
| `code/cleanup/` | Name mapping to ChEBI and HGNC, name-validation vote, and the full rerun (`run_rerun_v2.py`) |
| `code/viz/` | Figure and table scripts; `make_numbers.py` writes every number cited in the text |
| `code/statstrace/` | StatsTrace: recomputes every number and table from the outputs (see its README); `--tripod` writes the TRIPOD-LLM checklist |
| `code/ablation/` | Ablation: reruns every step after extraction on consensus networks from subsets of the six models (outputs withheld; the paper reports counts only) |
| `manuscript/numbers.tex`, `numbers.json` | Every number cited in the paper, as written by `make_numbers.py` |
| `WITHHELD_FILES.txt` | The output files withheld (they name drug pairs), available to editors and reviewers |
| `code/checks/`, `code/evidence/`, `code/release/` | Independent checks, prior-work search, release scripts |
| `supplementary/` | Supplementary data (a)–(d) of the paper; lines naming a ranked drug pair are withheld |

## Getting the inputs that are not redistributed
```
python3 code/fetch_pubmed.py --email you@example.org     # PubMed records by PMID (about 2.5 GB)
python3 code/fetch_kegg.py                               # KEGG hsa04915 KGML
python3 code/fetch_trials.py                             # ClinicalTrials.gov brief summaries
python3 code/fetch_drugsfda.py                           # Drugs@FDA
gunzip -k data/reference/*.gz                            # the scripts read the uncompressed reference files
```
PubMed query: `(inhibitor*[Title/Abstract]) AND (receptor[Title/Abstract] OR kinase[Title/Abstract] OR enzyme[Title/Abstract])`

## Running

**Setup.** Python 3.13:
```
pip install -r code/viz/requirements.txt
# or: conda env create -f code/statstrace/environment.yml
```
LLM endpoints are read from environment variables (for example `NRP_API_KEY`); no keys are stored here.

**1. Extract with the LLMs** (open-weight models served with vLLM; needs GPUs)
Run the `pubmed-*` notebooks, then `drug-target-network` and `consensus-network`.

**2. Pathway branches**
Run the `er-pathway-branches` notebook.

**3. Rest of the pipeline** (name mapping, overlay, combinations, trial verification, RAG, cross-validation, ranking)
```
python3 code/cleanup/run_rerun_v2.py
```

**4. Numbers and checks**
```
python3 code/viz/make_numbers.py
python3 code/statstrace/statstrace.py --all
```

**5. Ablation** (optional)
```
python3 code/ablation/make_edge_table.py
for c in k{1..6} single_{0..5} drop_{0..5}; do python3 code/ablation/run_config.py $c; done
for s in summarize stability a3_comborank disagreement make_ablation_numbers make_tableS5 make_ablation_figure; do python3 code/ablation/$s.py; done
```
All commands run from the repository root.

## Known limits (also stated in the paper)
- The LLM extraction steps need substantial computing and may not reproduce exactly.
- The code of the full clinical trial extraction run was not retained; `nct-prompt-engineering-combo-extraction.ipynb`
  is the retained prototype, with its five worked examples withheld (some name pairs ranked in the study).
- The RAG step (`er+_drug-protein-interaction.ipynb`) used a separate corpus of 10,000 ER+ breast cancer abstracts
  (`pubmed-ERbreastca-set.txt`). This file was not retained, and its query could not be recovered, so its records cannot be listed.

## AI assistance
The authors designed and wrote the analysis pipeline. LeapSpace (Elsevier) assisted with the literature search. Claude (Anthropic)
assisted with writing code, which the authors reviewed and ran, for name standardization, for collecting the reported numbers from
the analysis outputs (including the reproducibility tool StatsTrace), and for rendering the tables and figures, and with assembling
this repository, as stated in the manuscript's AI use declaration. No figure or image was produced by generative AI. The authors take
full responsibility for the content.

## License
Code and prompts: MIT License (see LICENSE). Third-party data keep their own licenses: ChEBI (CC BY 4.0) and HGNC (free use); the PubMed and ClinicalTrials.gov identifiers are facts, and the records themselves are retrieved by script.
