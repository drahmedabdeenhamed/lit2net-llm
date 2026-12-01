"""Derive Figure 5 data: held-out evaluation of ComboRank, Borda and Dowdall.
Input:  outs/comborank/comborank_all_pairs.csv (evidence scores per pair, original ranks)
Output: outs/comborank/fig5_data.json (curves and summary numbers; no drug names)

Evidence dimensions (column in the CSV -> name in the paper):
  D1_pathway -> PC pathway coverage, D2_bulkie -> LC LLM consensus, D3_rag -> RS RAG support,
  D4_crossval -> CC cross-check, D5_nct -> TR trial records.
The benchmark is trial precedent (TR > 0), so TR is never used in the rankings evaluated here.
Test 1 ranks with PC, LC, RS, CC. Test 2 ranks with PC and LC only, because RS and CC come from
RAG searches on trial drug names.
Ranking methods reproduce code/comborank.ipynb: per-dimension average ranks; RRA rho (Kolde 2012)
with BH q-values; Borda = sum of ranks; Dowdall = sum of 1/rank. The script first checks that it
reproduces the original five-dimension ranks exactly.
Ties: hits in the top K use the expected number when a tie group straddles position K.
Requires numpy and scipy."""
import csv,json,sys,numpy as np
from scipy.stats import beta, rankdata
IN=sys.argv[1] if len(sys.argv)>1 else "outs/comborank/comborank_all_pairs.csv"
OUT=sys.argv[2] if len(sys.argv)>2 else "outs/comborank/fig5_data.json"
rows=list(csv.DictReader(open(IN))); N=len(rows)
col=lambda c: np.array([float(r[c]) for r in rows])
truth=col("D5_nct")>0; T=int(truth.sum())
assert T==sum(r["verified"]=="True" for r in rows)
def bh(p):
    n=len(p); o=np.argsort(p); q=p[o]*n/np.arange(1,n+1); q=np.minimum.accumulate(q[::-1])[::-1]
    r=np.empty(n); r[o]=np.minimum(q,1); return r
def rank_all(dims):
    R=np.column_stack([rankdata(-col(d),method="average") for d in dims]); k=len(dims)
    F=np.sort(R/N,axis=1)
    rho=np.min(np.column_stack([beta.cdf(F[:,j],j+1,k-j) for j in range(k)]),axis=1)
    return {"ComboRank":rankdata(rho,method="average"),"Borda":rankdata(R.sum(1),method="average"),
            "Dowdall":rankdata(-(1/R).sum(1),method="average"),"q":bh(rho)}
def expected_hits(rank,K):
    o=np.argsort(rank,kind="stable"); r=rank[o]; t=truth[o]; out=[]
    for k in K:
        v=r[k-1]; inside=r<v; grp=r==v
        out.append(t[inside].sum()+(k-inside.sum())*t[grp].sum()/grp.sum())
    return np.array(out,float)
ALL=["D1_pathway","D2_bulkie","D3_rag","D4_crossval","D5_nct"]
five=rank_all(ALL)
for m,c in [("ComboRank","comborank_rank"),("Borda","borda_rank"),("Dowdall","dowdall_rank")]:
    assert np.array_equal(five[m],col(c)), f"{m} does not reproduce the original ranking"
import os  # must match the notebook's own count (166 in v1), read from comborank_summary.json beside the input
assert int((five["q"]<=0.05).sum())==json.load(open(os.path.join(os.path.dirname(IN),"comborank_summary.json")))["significant"]["fdr_0.05"]
K=np.unique(np.concatenate([np.arange(1,1001),np.geomspace(1000,N,200).round().astype(int)]))
tests={"without_TR":["D1_pathway","D2_bulkie","D3_rag","D4_crossval"],"PC_LC_only":["D1_pathway","D2_bulkie"]}
out={"n_pairs":N,"n_precedent":T,"chance_precision":T/N,"K":K.tolist(),"tests":{}}
for name,dims in tests.items():
    rk=rank_all(dims); t={"dimensions":dims,"methods":{}}
    for m in ["ComboRank","Borda","Dowdall"]:
        h=expected_hits(rk[m],K)
        at={str(k):float(expected_hits(rk[m],np.array([k]))[0]) for k in (100,166,500,1000)}
        t["methods"][m]={"hits":h.tolist(),"hits_at":at}
    t["fdr05"]=int((rk["q"]<=0.05).sum()); out["tests"][name]=t
json.dump(out,open(OUT,"w"))
for name,t in out["tests"].items():
    print(name,{m:{k:round(v,1) for k,v in d["hits_at"].items()} for m,d in t["methods"].items()},"FDR<=0.05:",t["fdr05"])
