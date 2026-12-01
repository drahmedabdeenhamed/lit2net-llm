"""Derive Figure 2 data from pipeline outputs.
Inputs: data/extracted_nct_descriptions.json, data/processed-nct-2496.pkl (Phi-3.5-mini-instruct trial extraction),
        outs/networks/<model>_summary.json, outs/networks/consensus_summary_mc2_freq1.json,
        outs/networks/consensus_edges_mc2_freq1.csv
Output: outs/networks/fig2_data.json"""
import json,pickle,csv,collections
csv.field_size_limit(10**9)
N="outs/networks/"
MODELS=[("Llama-3.1-8B","Llama-3.1-8B-Instruct"),("Qwen-2.5-7B","Qwen-Qwen2.5-7B-Instruct"),
        ("Gemma-2-9B","google-gemma-2-9b-it"),("Gemma-2B","google_gemma-2b-it"),
        ("Mistral-7B-v0.3","mistralai-Mistral-7B-Instruct-v0.3"),("Mistral-7B-v0.2","mistralai_Mistral-7B-Instruct-v0.2")]
desc=json.load(open("data/extracted_nct_descriptions.json"))
P=pickle.load(open("data/processed-nct-2496.pkl","rb"))
nn=[x for x in P if x]
trials={"descriptions":len(desc),"processed":len(P),"structured":len(nn),
        "with_drug":sum(1 for x in nn if x.get("entities")),
        "with_combination":sum(1 for x in nn if x.get("relationships"))}
models=[]; totals=set()
for lab,key in MODELS:
    s=json.load(open(N+f"{key}_summary.json")); totals.add(s["total_raw"])
    assert s["records_used"]+s["n_empty"]+s["n_noisy"]==s["total_raw"],key
    models.append({"label":lab,"usable":s["records_used"],"empty":s["n_empty"],"noisy":s["n_noisy"],"edges":s["n_edges"]})
assert len(totals)==1
cs=json.load(open(N+"consensus_summary_mc2_freq1.json"))
mc=collections.Counter(int(r["model_count"]) for r in csv.DictReader(open(N+"consensus_edges_mc2_freq1.csv")))
assert sum(mc.values())==cs["n_edges"]
out={"trials":trials,"abstracts":totals.pop(),"models":models,"consensus_edges":cs["n_edges"],
     "min_model_count":cs["min_model_count"],"model_count":{str(k):mc[k] for k in sorted(mc)}}
json.dump(out,open(N+"fig2_data.json","w"),indent=1); print(json.dumps(out))
