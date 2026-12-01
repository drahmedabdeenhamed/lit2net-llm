# StatsTrace

StatsTrace reproduces the numbers and tables of the paper from the analysis outputs. Give it a number as
printed, the name of a number, or a table. It reports:

- where the number appears in the paper;
- which file, and which part of that file, the number comes from;
- the steps used to recompute it;
- the recomputed value, marked MATCH or MISMATCH against the paper.

Unless told not to, it also reruns the paper's own script for that number and compares that result too.

## Running

Run from the repository root (Python 3.13; `pip install -r code/viz/requirements.txt`):

```
python3 code/statstrace/statstrace.py "81,207"      # a number as printed
python3 code/statstrace/statstrace.py nPairs        # a number's name (see manuscript/numbers.tex)
python3 code/statstrace/statstrace.py "Table 4"     # a table (also "Table S2")
python3 code/statstrace/statstrace.py "Figure 3"    # the numbers in a figure legend
python3 code/statstrace/statstrace.py --all         # every number and table
```

Add `--no-script` to skip rerunning the paper's scripts, which is faster.

## What it reads

| File | Contents |
|---|---|
| `manuscript/numbers.tex`, `numbers.json` | Every number cited in the paper, as written by `code/viz/make_numbers.py` |
| `code/statstrace/registry.json` | Where each number appears in the paper, and which recipe recomputes it |
| `code/statstrace/recipes.py` | One recipe per number: the input files and the computation |
| `WITHHELD_FILES.txt` | The output files withheld because they name drug pairs |
| `outs/`, `outs_v2/` | The analysis outputs (not in this repository) |

## What to expect from this repository

The analysis outputs are not included: they contain the candidate drug pairs, which are withheld pending a patent
application. Run on this repository alone, StatsTrace therefore recomputes nothing. It reports each number as
"requires withheld files (available on request)", together with the files it would need.

To reproduce the numbers, you can either:

1. regenerate the outputs by running the pipeline (see the main README); or
2. as an editor or reviewer, request the outputs from the corresponding authors.

On the authors' complete copy, `--all` recomputes every number in the paper that is derived from data, and all of them
match. Parameters set by the authors (such as thresholds), manual steps, and labels are listed but not recomputed.

## Limits

- Figures are not redrawn. Only the numbers in their legends are checked; the figure scripts are in `code/viz/`.
- The LLM extraction itself is not rerun. Reproduction starts from the saved model outputs.
- StatsTrace never prints drug-pair names. `scan_pairs.py` checks files for pair names before any release.
- `build_registry.py` rebuilds `registry.json` from the manuscript source, which is not in this repository. The saved
  `registry.json` is used instead.
