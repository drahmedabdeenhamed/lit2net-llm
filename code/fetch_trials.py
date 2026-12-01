#!/usr/bin/env python3
"""Retrieve the ClinicalTrials.gov descriptions of the 2,496 trials analysed (not redistributed here).
Usage:  python3 code/fetch_trials.py   -> data/extracted_nct_descriptions.json  ([[NCT id, brief summary], ...], same order)
The paper used the brief summaries as downloaded in April 2025; sponsors may have revised some since."""
import json, os, time, urllib.request
here = os.path.dirname(os.path.abspath(__file__)); data = os.path.join(here, "..", "data")
ids = [l.strip() for l in open(os.path.join(data, "clinicaltrials", "nct_ids.txt")) if l.strip()]
out = []
for i, n in enumerate(ids):
    url = f"https://clinicaltrials.gov/api/v2/studies/{n}?fields=protocolSection.descriptionModule.briefSummary"
    for attempt in range(5):
        try:
            d = json.load(urllib.request.urlopen(url, timeout=60)); break
        except Exception as e:
            print("retry", n, e); time.sleep(5 * (attempt + 1)); d = {}
    out.append([n, d.get("protocolSection", {}).get("descriptionModule", {}).get("briefSummary", "")])
    if i % 250 == 0: print(f"{i:,} / {len(ids):,}")
    time.sleep(0.2)
json.dump(out, open(os.path.join(data, "extracted_nct_descriptions.json"), "w"))
print("saved", len(out))
