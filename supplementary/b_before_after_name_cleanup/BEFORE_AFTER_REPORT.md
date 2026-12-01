<!-- 7 line(s) withheld: they name a ranked drug pair (patent pending) -->
# Before/after report: original analysis vs cleaned names (2026-11-12)

Generated from numbers.json (original) and numbers_v2.json (cleaned; `OUTS=outs_v2 NUMBERS_OUT=manuscript/numbers_v2 python code/viz/make_numbers.py`).
Preview figures and tables: `v2_preview/`. The manuscript still uses the original numbers until approved.

Not shown: FDR-based numbers (nSig*, sigPrecision, sigRecall, nCC*) are dropped from the paper; drug names of top-coverage drugs are listed for transparency (single drugs only).

| Macro | Original | Cleaned |
|---|---|---|
| `nTriples` | 947085 | 404155 |
| `nOverlayDrugs` | 7607 | 2194 |
| `nOverlayPairs` | 8335 | 4184 |
[withheld: names a ranked drug pair]
| `covBrA` | 359 | 369 |
[withheld: names a ranked drug pair]
| `covBrB` | 352 | 365 |
| `covDrugC` | erlotinib | retinoic acid |
| `covBrC` | 349 | 364 |
| `covDrugD` | Regorafenib | phorbol 12-myristate 13-acetate |
| `covBrD` | 348 | 364 |
[withheld: names a ranked drug pair]
| `covBrE` | 348 | 364 |
[withheld: names a ranked drug pair]
| `covBrF` | 347 | 364 |
[withheld: names a ranked drug pair]
| `covBrG` | 347 | 362 |
[withheld: names a ranked drug pair]
| `covBrH` | 347 | 362 |
| `covDrugI` | Matairesinol (MAT) | tamoxifen |
| `covBrI` | 347 | 361 |
| `nPairs` | 76617 | 81122 |
| `pctPairs` | 61.4 | 65.0 |
| `nPrecedent` | 72 | 94 |
| `pctPrecedent` | 0.09 | 0.12 |
| `nRestPairs` | 76545 | 81028 |
| `pctGenEgfr` | 99 | 92 |
| `pctPIthreeK` | 5 | 40 |
| `pctPLC` | 0.2 | 0.7 |
| `pctEgfr` | 76 | 84 |
| `topTargetPair` | EGFR--MAPK1 | EGFR--ESR1 |
| `pctTopTargetPair` | 31 | 57 |
| `maxBranchUnion` | 368 | 377 |
| `maxTargetUnion` | 13 | 20 |
| `medFracPrec` | 0.76 | 0.84 |
| `medFracRest` | 0.71 | 0.83 |
| `medTgtPrec` | 4.5 | 8 |
| `medTgtRest` | 3 | 6 |
| `nTrialDrugNames` | 2187 | 947 |
| `nTrialPairs` | 4457 | 1769 |
| `matchAExact` | 42 | 94 |
| `matchASubstring` | 27 | 0 |
| `matchAFuzzy` | 3 | 0 |
| `matchBExact` | 48 | 94 |
| `matchBSubstring` | 21 | 0 |
| `matchBFuzzy` | 3 | 0 |
| `nRagAllPairs` | 5702 | 1693 |
| `nRagPairs` | 733 | 302 |
| `nRagDrugs` | 431 | 221 |
| `nRagProteins` | 278 | 120 |
| `layerOneShared` | 393 | 203 |
| `layerOneOR` | 0.006 | 0.000 |
| `layerTwoShared` | 11 | 32 |
| `layerTwoJaccard` | 0.0012 | 0.0072 |
| `layerTwoOR` | 1.37 | 10.44 |
| `layerTwoP` | 0.19 | 0.00 |
| `nRagDrugMatches` | 144 | 127 |
| `nTopFiftyPrec` | 20 | 23 |
| `pctChance` | 0.09 | 0.12 |
| `hoHitsHundred` | 8 | 12 |
| `hoPrecHundred` | 8.0 | 12.4 |
| `hoTimesChance` | 85 | 107 |
| `pclcPrecHundred` | 0.8 | 0.4 |
| `pclcTimesChance` | 9 | 3 |

## Points that change the story

- PI3K/AKT is no longer rare: 40% of pairs reach it (was 5%). The Results/Discussion claim of PI3K/AKT scarcity no longer holds.
- Top target combination is EGFR + ESR1 (57%), not EGFR + MAPK1 (31%); EGFR in 84% of pairs (was 76%).
- Pairs involve more targets (median 8 vs 6 with/without trial precedent; was 4.5 vs 3).
- RAG and literature now agree at pathway level (32 shared pairs, odds ratio 10.4, p < 0.001; was 11, 1.37, 0.19).
- Held-out ComboRank top 100: 12.4% precision, ~107x chance (was 8.0%, ~85x). Dowdall reaches the same best F1 (0.14).
- PC + LC alone: 0.4% in top 100 (~3x chance; was 0.8%, ~9x).
[withheld: names a ranked drug pair]
