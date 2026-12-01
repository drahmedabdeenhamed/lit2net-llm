"""Derive Figure 4 data from pipeline outputs. Each pair counts at most once per cell/combination.
Inputs: outs/combinations/combination_candidates.csv, outs/verifications/verified_combinations.csv,
        outs/er_branches/er_branches_all.csv
Output: outs/combinations/fig4v2_data.json (counts only; no pair names)."""
import csv,collections,json,sys
csv.field_size_limit(10**9)
import os
B="outs/"                                  # unchanged inputs (pathway branches)
O=os.environ.get("OUTS","outs")+"/"      # analysis outputs: outs (v1) or outs_v2 (cleaned names)
ARMS=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
arm={b["path"]:b["arm"] for b in csv.DictReader(open(B+"er_branches/er_branches_all.csv"))}
ver={frozenset((x["drug_a"],x["drug_b"])) for x in csv.DictReader(open(O+"verifications/verified_combinations.csv"))}
M=collections.Counter(); AP=collections.Counter(); TP=collections.Counter(); egfr=0; n=0; nver=0
S={g:{"union":[],"frac":[],"tu":[]} for g in ("ver","rest")}
for x in csv.DictReader(open(O+"combinations/combination_candidates.csv")):
    n+=1
    A=set(x["branches_a"].split("|")); B=set(x["branches_b"].split("|"))
    ua={arm[p] for p in A-B}; ub={arm[p] for p in B-A}
    cells={tuple(sorted((a,b),key=ARMS.index)) for a in ua for b in ub}
    for k in cells: M[k]+=1
    for a in {a for k in cells for a in k}: AP[a]+=1  # pairs whose complementary arms include a
    ta=set(x["targets_a"].split("|")); tb=set(x["targets_b"].split("|"))
    for k in {tuple(sorted((a,b))) for a in ta for b in tb if a!=b}: TP[k]+=1
    egfr+="EGFR" in (ta|tb)
    u=len(A|B); assert u==int(x["n_branches_union"])
    assert len(ta|tb)==int(x["n_targets_union"])
    g="ver" if frozenset((x["drug_a"],x["drug_b"])) in ver else "rest"; nver+=g=="ver"
    S[g]["union"].append(u); S[g]["frac"].append(len(A&B)/u); S[g]["tu"].append(len(ta|tb))
assert nver==len(ver), (nver,len(ver))
json.dump({"n_pairs":n,"n_precedent":nver,"arm_matrix":{f"{a}||{b}":v for (a,b),v in M.items()},
           "target_pairs":TP.most_common(30),"egfr_pairs":egfr,"arm_pairs":dict(AP),"stats":S},open(O+"combinations/fig4v2_data.json","w"),sort_keys=True)
print(n,nver,egfr,TP.most_common(3),M.most_common(2))
