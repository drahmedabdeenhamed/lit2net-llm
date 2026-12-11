# Lit2Net: a panel of large language models turns noisy literature extraction into evidence networks for combinatorial drug repurposing

Code and input data for Hamed AA, Fandy TE, Rocha LM (manuscript under submission).
The code of the earlier preprint version (https://doi.org/10.64898/2026.09.14.728753) is commit cb8a5fa.

**What is here:** every input the analysis reads, the code of every step, the prompts (P4 and P6), and StatsTrace,
the tool that recomputes each number and table in the paper.
**What is not here:** the analysis outputs (LLM extractions, consensus network, candidate drug pairs). They are
withheld pending a patent application and are available to editors and reviewers on request to the corresponding
authors (ahamed4@unl.edu, rocha@binghamton.edu). No file here names a candidate drug pair.

## Layout
| Path | Contents |
|---|---|
| `data/pubmed/` | PMIDs of the 595,122 records retrieved on Dec 17, 2025 (query below); abstracts are not redistributed |
| `data/reference/` | ChEBI release 257 (and the structure table derived from it), HGNC, FDA noise terms |
| `prompts/` | Prompts P4 (drug–target extraction) and P6 (validation of name mapping), as printed in the Supplementary information |
| `code/*.ipynb` | Pipeline notebooks: extraction, consensus network, pathway branches, pathway overlay, candidate pairs (outputs cleared) |
| `code/cleanup/` | Name mapping to ChEBI and HGNC, and the name and link validation votes |
| `code/checks/` | Checks against DrugProt, PrimeKG and DrugCombDB; complementary pairs; extraction through any OpenAI-compatible endpoint |
| `code/viz/` | Figure and table scripts; `make_numbers.py` writes every number cited in the text |
| `code/statstrace/` | StatsTrace: recomputes every number and table from the outputs; `--tripod` writes the TRIPOD-LLM checklist |
| `code/statstrace-reproduce.py` | One command: StatsTrace plus the figure scripts (see below) |
| `validation/` | The sampled links, abstracts and every judge response, so link precision can be recomputed |
| `manuscript/numbers.tex`, `numbers.json` | Every number cited in the paper, as written by `make_numbers.py` |

## Getting the inputs that are not redistributed
```
python3 code/fetch_pubmed.py --email you@example.org   # PubMed records by PMID (about 2.5 GB)
python3 code/fetch_kegg.py                             # KEGG hsa04915 KGML
python3 code/fetch_drugsfda.py                         # Drugs@FDA
python3 code/fetch_drugprot.py                         # DrugProt (BioCreative VII), Zenodo 10.5281/zenodo.5042151, CC BY 4.0
python3 code/fetch_primekg.py                          # PrimeKG v2 (Harvard Dataverse 10.7910/DVN/IXA7BM) and the UniChem DrugBank-ChEBI map
gunzip -k data/reference/*.gz                          # the scripts read the uncompressed reference files
```
DrugCombDB (release 2019.05.31; CC BY-NC 4.0) has no stable file links: download the six files listed in
data/reference/drugcombdb/FILES.txt from http://drugcombdb.denglab.org/ into data/reference/drugcombdb/.
Each fetch script checks the MD5 of what it downloads against the files used in the paper.

PubMed query: `(inhibitor*[Title/Abstract]) AND (receptor[Title/Abstract] OR kinase[Title/Abstract] OR enzyme[Title/Abstract])`

## Reproduce the paper (one command)

From the repository root:

    python3 code/statstrace-reproduce.py

- When asked for a folder, press Enter to use statstrace-reproduced/, or type another folder.
- Or give the folder directly: python3 code/statstrace-reproduce.py --out ~/Desktop/lit2net
- It takes about a minute. It rechecks every number against the paper (MATCH or MISMATCH), and regenerates
  Tables 1–3 and the five figures from the analysis outputs, to compare with the paper.
- Results: numbers.tex, tables, figures and a log, in a new dated folder.
- Needs the analysis outputs (outs/, outs_v2/). Some are withheld because they name
  drug pairs; editors and reviewers can request them.
- It starts from the saved LLM outputs; it does not rerun the LLMs.

## Running
**Setup.** Python 3.10 or later:  `pip install -r code/viz/requirements.txt`
LLM endpoints are read from environment variables (for example `NRP_API_KEY`); no keys are stored here.

**1. Extract with the LLMs.** Either run the `pubmed-*` notebooks (vLLM; needs GPUs), or run prompt P4 through
any OpenAI-compatible endpoint, including Ollama on a laptop; the SHA-256 of P4 is written beside each run:
```
python3 code/checks/run_extraction.py --input <file.medline> --host http://localhost:11434/v1 --model <model> --tag <name> --out <file.json>
```
Then run the `drug-target-network` and `consensus-network` notebooks.

**2. Names, pathway and pairs**
```
python3 code/cleanup/run_rerun_v2.py --only inputs
python3 code/cleanup/run_rerun_v2.py --only overlay
python3 code/cleanup/run_rerun_v2.py --only contract        # the pre-specified selection protocol
python3 code/checks/complementary_all.py && python3 code/checks/complementary_all_stats.py
```

**3. Validation**
```
python3 code/checks/drugprot_benchmark.py --score --split development --panel published
python3 code/checks/primekg_agreement.py
python3 code/checks/drugcombdb_overlap.py --cand outs_v2/contract/contract_pairs.csv --tag contract
python3 code/checks/drugcombdb_overlap.py --cand outs_v2/combinations_all/complementary_pairs_all.csv --tag all
python3 code/cleanup/vote_sample.py --mode edges --pool consensus --recompute   # link precision, no API key
python3 code/cleanup/vote_sample.py --mode edges --pool pathway --recompute
```

**4. Numbers, tables and figures**
```
python3 code/statstrace-reproduce.py
```
All commands run from the repository root.

## Known limits (also stated in the paper)
- The LLM extraction needs substantial computing and may not reproduce exactly.
- DrugProt precision is a lower bound (13 relation types; abstracts without titles).

## AI assistance
The authors designed and wrote the analysis pipeline. LeapSpace (Elsevier) assisted with the literature search. Claude (Anthropic),
through Claude Code, assisted with writing code, which the authors reviewed and ran, for mapping names to ChEBI and HGNC, for checking links
against DrugProt, PrimeKG and DrugCombDB, for collecting the reported numbers from
the analysis outputs (including the reproducibility tool StatsTrace), and for rendering the tables and figures, and with assembling
this repository, as stated in the manuscript's AI use declaration. StatsTrace regenerates every reported number and table from the
analysis outputs, and the figure scripts in code/viz/ regenerate every figure. The authors take full responsibility for the content.

## License
Code and prompts: MIT License (see LICENSE). Third-party data keep their own licenses: ChEBI (CC BY 4.0) and HGNC (free use); the PubMed identifiers are facts, and the records themselves are retrieved by script.
