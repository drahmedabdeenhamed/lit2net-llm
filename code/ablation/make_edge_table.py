#!/usr/bin/env python3
"""Ablation inputs, step 1: one table of every mapped drug-target edge with the set of models that reported it.
Same mapping as code/cleanup/b2_make_v2_inputs.py (canonical ChEBI drugs, HGNC targets, the published display
names in outs_v2/cleanup/drug_display_names.tsv). b2 is not changed. Writes outs_ablation/edges_v2_bits.csv
(drug, target, model bitmask, total frequency, drug_key, target_key, frequency per model). Run from hamed-litmine/."""
import csv, os, sys, time
sys.path.insert(0, "code/cleanup")
from drug_names import canonical, load_display, _DISPLAY
from gene_names import genes
csv.field_size_limit(10**9)
MODELS = ["Llama-3.1-8B-Instruct", "Qwen-Qwen2.5-7B-Instruct", "google-gemma-2-9b-it", "google_gemma-2b-it",
          "mistralai-Mistral-7B-Instruct-v0.3", "mistralai_Mistral-7B-Instruct-v0.2"]
import re
def norm_key(s):
    s = s.lower(); s = re.sub(r"[\x00-\x1f\x7f]", "", s); return re.sub(r"\s+", " ", s).strip()
t0 = time.time(); _DISPLAY.clear(); load_display("outs_v2/cleanup/drug_display_names.tsv")
v2 = {}
for mi, m in enumerate(MODELS):
    bit = 1 << mi
    for r in csv.DictReader(open(f"outs/networks/{m}_edges.csv", encoding="utf-8")):
        d, t, f = r["drug"], r["target"], int(float(r["frequency"] or 0))
        cd = canonical(d)
        if not cd: continue
        for g in (genes(t) or (norm_key(t),)):
            e = v2.setdefault((cd, g.lower()), [0, 0, g, [0]*6]); e[0] |= bit; e[1] += f; e[3][mi] += f
    print(f"{m}: done ({time.time()-t0:.0f}s)", flush=True)
os.makedirs("outs_ablation", exist_ok=True)
with open("outs_ablation/edges_v2_bits.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["drug", "target", "bits", "total_frequency", "drug_key", "target_key"] + [f"freq_{i}" for i in range(6)])
    for (d, tk), (b, fr, disp, pf) in v2.items(): w.writerow([d, disp, b, fr, d, tk] + pf)
print(f"edges {len(v2):,}; models {MODELS}; total {time.time()-t0:.0f}s")
