#!/usr/bin/env python3
"""Count (and list) the name mappings eligible for validation: those reached through a changed spelling
(abbreviation in parentheses removed, plural, spacing/hyphens, generic words removed, list split) rather
than a direct match to a ChEBI name/synonym or an HGNC symbol/name.
Two scopes: all kept mappings, and the mappings that enter the pathway analysis (drugs among the
top-500 v2 drugs; targets mapped to a pathway gene). Writes outs_v2/cleanup/vote_scope_*.csv.
Run from hamed-litmine/ after the v2 rerun."""
import csv, json, os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from drug_names import resolve, canonical, load_display
from gene_names import genes
import gene_names as G
from cleanup_common import norm
csv.field_size_limit(10**9)
O = "outs_v2"
load_display(f"{O}/cleanup/drug_display_names.tsv")
top = set()
for r in csv.DictReader(open(f"{O}/combinations/combination_candidates.csv")):
    top.add(r["drug_a"]); top.add(r["drug_b"])
pg = set(json.load(open(f"{O}/overlay/overlay_summary.json"))["pathway_genes_hit"])
MODELS = ["Llama-3.1-8B-Instruct", "Qwen-Qwen2.5-7B-Instruct", "google-gemma-2-9b-it", "google_gemma-2b-it",
          "mistralai-Mistral-7B-Instruct-v0.3", "mistralai_Mistral-7B-Instruct-v0.2"]
dn, tn = collections.Counter(), collections.Counter()
for m in MODELS:
    for r in csv.DictReader(open(f"outs/networks/{m}_edges.csv", encoding="utf-8")):
        dn[r["drug"]] += 1; tn[r["target"]] += 1
drug_rows, tgt_rows = [], []
for n, c in dn.items():
    r = resolve(n)
    if r["canonical"]: drug_rows.append((n, c, canonical(n), r.get("hit_name", ""), bool(r.get("direct")), canonical(n) in top))
for n, c in tn.items():
    g = genes(n)
    if g: tgt_rows.append((n, c, "|".join(g), norm(n) in G._K, any(x in pg for x in g)))
def summary(rows, ex_i, scope_i):
    ne = [r for r in rows if not r[ex_i]]
    return {"kept": len(rows), "changed_spelling": len(ne), "kept_in_scope": sum(r[scope_i] for r in rows),
            "changed_spelling_in_scope": sum(r[scope_i] for r in ne)}
S = {"drugs": summary(drug_rows, 4, 5), "targets": summary(tgt_rows, 3, 4)}
print(json.dumps(S, indent=1))
with open(f"{O}/cleanup/vote_scope_drugs.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["name", "occurrences", "mapped_to", "chebi_entry_name", "direct", "in_top500"])
    w.writerows(sorted(drug_rows, key=lambda r: -r[1]))
with open(f"{O}/cleanup/vote_scope_targets.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["name", "occurrences", "mapped_to", "direct", "pathway_gene"])
    w.writerows(sorted(tgt_rows, key=lambda r: -r[1]))
json.dump(S, open(f"{O}/cleanup/vote_scope_summary.json", "w"), indent=1)
