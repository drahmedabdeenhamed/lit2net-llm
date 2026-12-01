"""Derive Figure 3 data from pipeline outputs.
Inputs:  outs/er_branches/er_branches_all.csv      (383 downstream branches: path, arm)
         outs/er_branches/er_pathway_summary.json  (branches per arm)
         outs/overlay/overlay_drug_target_hits.csv (drug -> pathway gene)
         outs/overlay/overlay_drug_coverage.csv    (branches reached per drug)
Output:  outs/overlay/fig3_data.json
Rules:
  nodes  = every gene/compound on any branch; edges = consecutive steps on any branch
  n_drugs = distinct drugs targeting the gene
  drug_arm = for the ten drugs reaching the most branches, branches reached per arm
             (a branch is reached if it contains any of the drug's targets)
  layout = Graphviz neato (-Gstart=7) coordinates; requires Graphviz (built with 2.43.0)"""
import csv,json,collections,subprocess
import os
B="outs/"                                  # unchanged inputs (pathway branches)
O=os.environ.get("OUTS","outs")+"/"      # analysis outputs: outs (v1) or outs_v2 (cleaned names)
R=list(csv.DictReader(open(B+"er_branches/er_branches_all.csv")))
paths=[(r["path"].split(" -> "),r["arm"]) for r in R]
order=[]; edges=[]
for p,a in paths:
    for x in p:
        if x not in order: order.append(x)
    for e in zip(p,p[1:]):
        if e not in edges: edges.append(e)
H=list(csv.DictReader(open(O+"overlay/overlay_drug_target_hits.csv")))
gd=collections.defaultdict(set); dt=collections.defaultdict(set)
for h in H: gd[h["target"]].add(h["drug"]); dt[h["drug"]].add(h["target"])
nodes=[{"id":x,"n_drugs":len(gd.get(x,()))} for x in sorted(order)]
C=sorted(csv.DictReader(open(O+"overlay/overlay_drug_coverage.csv")),key=lambda c:(-int(c["n_branches_hit"]),c["drug"].lower()))
cut=int(C[9]["n_branches_hit"]); TOP=[c for c in C if int(c["n_branches_hit"])>=cut]   # top 10, plus any drugs tied with the 10th
drug_arm={}; labels={}
for c in TOP:
    k=c["drug"]; cnt=collections.Counter(a for p,a in paths if dt[k]&set(p))
    assert sum(cnt.values())==int(c["n_branches_hit"]),k
    drug_arm[k]=dict(cnt); lab=k.split(" (")[0]; labels[k]=lab[0].upper()+lab[1:]
S=json.load(open(B+"er_branches/er_pathway_summary.json"))
assert sum(S["arms"].values())==len(R)==S["total_branches"]
dot="graph G { overlap=scale; sep=\"+20\"; edge [len=1.7]; node [shape=box,width=1.1,height=0.34,fixedsize=true,label=\"\"];\n"+\
    "".join(f'"{a}" -- "{b}";\n' for n in sorted(order) for a,b in edges if a==n)+"}"  # edges grouped by source (sorted); neato output depends on this order
pl=subprocess.run(["neato","-Tplain","-Gstart=7"],input=dot,capture_output=True,text=True,check=True).stdout
layout={p[1].strip('"'):[float(p[2]),float(p[3])] for p in (l.split() for l in pl.splitlines()) if p and p[0]=="node"}
ver=subprocess.run(["neato","-V"],capture_output=True,text=True).stderr.strip()
assert set(layout)=={n["id"] for n in nodes}
F=O+"cleanup/drug_fda_flags.csv"              # FDA-approved flag (cleaned-name runs only; descriptive)
fda={r["drug"]:int(r["fda_approved"]) for r in csv.DictReader(open(F))} if os.path.exists(F) else None
extra={"drug_fda":{k:fda.get(k,0) for k in drug_arm}} if fda is not None else {}
json.dump({**extra,"nodes":nodes,"edges":[list(e) for e in edges],"drug_arm":drug_arm,"drug_labels":labels,
           "arm_totals":S["arms"],"total_branches":S["total_branches"],"layout":layout,"layout_engine":ver},
          open(O+"overlay/fig3_data.json","w"),indent=1)
print(len(nodes),"nodes",len(edges),"edges",ver)
