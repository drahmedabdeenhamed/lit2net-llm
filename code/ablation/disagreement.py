#!/usr/bin/env python3
"""How much the six extraction models agree on drug-target edges (after name mapping, before any consensus filter).
Reads outs_ablation/edges_v2_bits.csv (withheld: names drugs) and writes counts only to outs_ablation/a1_disagreement.json.
Run from hamed-litmine/."""
import csv, collections, itertools, json
M = ["Llama-3.1-8B", "Qwen-2.5-7B", "Gemma-2-9B", "Gemma-2B", "Mistral-7B v0.3", "Mistral-7B v0.2"]
cnt = collections.Counter()
for r in csv.DictReader(open("outs_ablation/edges_v2_bits.csv", encoding="utf-8")): cnt[int(r["bits"])] += 1
per = [sum(c for b, c in cnt.items() if b >> i & 1) for i in range(6)]
only = [cnt.get(1 << i, 0) for i in range(6)]
by_k = {k: sum(c for b, c in cnt.items() if bin(b).count("1") == k) for k in range(1, 7)}
jac = [[None] * 6 for _ in range(6)]
for i, j in itertools.combinations(range(6), 2):
    inter = sum(c for b, c in cnt.items() if b >> i & 1 and b >> j & 1)
    jac[i][j] = jac[j][i] = inter / (per[i] + per[j] - inter)
out = {"models": M, "edges_total": sum(cnt.values()), "edges_per_model": per, "edges_only_this_model": only,
       "edges_by_agreement": by_k, "pairwise_jaccard": jac}
json.dump(out, open("outs_ablation/a1_disagreement.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "pairwise_jaccard"}))
