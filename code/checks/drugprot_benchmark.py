#!/usr/bin/env python3
"""DrugProt benchmark: how well the published extraction panel reads drug-target relations (Dec 9, 2026).

Gold standard: DrugProt, BioCreative VII track 1 (Miranda-Escalada et al., Database 2023; Zenodo 10.5281/zenodo.5042151,
CC BY 4.0), in data/reference/drugprot/. Expert-annotated chemical-gene relations in PubMed abstracts, so this measures
reading fidelity against people rather than against other language models.

The same system is tested, not a new one:
  --prepare  writes data/reference/drugprot/drugprot_<split>.medline, the gold abstracts in MEDLINE format, so that
             code/pubmed-general-notebook-for-every-model.ipynb reads them unchanged (Bio.Medline, prompt P4).
             Run that notebook once per model, saving each result as
             outs_drugprot/drug_targets_<model>_<split>.json, the format the notebook already writes.
  --score    reads those files, maps names with the published rules (code/cleanup/drug_names.py, gene_names.py),
             forms the consensus at every threshold from 1 to 6, and reports precision, recall and F1 against gold.

Scoring is at the level of (abstract, chemical, gene): did the panel report a relation between this chemical and this
gene in this abstract? Sentence spans were never stored, so span-level scoring is not available, and relation types
are not compared (the extraction records a free-text interaction type, DrugProt uses 13 fixed classes).
Two matchings are reported: surface, the names as written, and mapped, after ChEBI and HGNC normalization of both
sides. Two gold sets are reported: all 13 relation classes, and the therapeutic subset the prompt actually asks for
(INHIBITOR, ACTIVATOR, ANTAGONIST, AGONIST, DIRECT-REGULATOR, INDIRECT-UPREGULATOR, INDIRECT-DOWNREGULATOR and the
combined AGONIST classes). Both are reported whatever they show.
Run from hamed-litmine/:
  python3 code/checks/drugprot_benchmark.py --prepare [--split training|development]
  python3 code/checks/drugprot_benchmark.py --score   [--split training|development] [--panel NAME] [--model TAG]

--panel picks which model files form the panel, so consensus is computed only within that panel:
  published    the six published extraction models (the MODELS list in code/checks/run_ollama_panel.py), the default
  new          the six newer open models (the NEW list in code/checks/run_ollama_panel.py)
  commercial   the commercial models run through their command lines: Claude Haiku, Sonnet and Opus 5.5,
               GPT-6 Luna and GPT-6.2 Sol (a reference for the supplement, not part of the method)
  gemma-4-31B  the single NRP model, scored on its own
--model TAG scores any one model on its own instead (TAG as in outs_drugprot/drug_targets_<TAG>_<split>.json).
Every model in the panel must have its output file; scoring stops and names any that are missing.
Output: outs_v2/checks/drugprot_<split>_<panel or model>.json"""
import argparse, collections, csv, glob, json, os, re, sys
csv.field_size_limit(10**9)
G = "data/reference/drugprot"; OUT = "outs_v2/checks"; PRED = "outs_drugprot"
THERAPEUTIC = {"INHIBITOR", "ACTIVATOR", "ANTAGONIST", "AGONIST", "DIRECT-REGULATOR",
               "INDIRECT-UPREGULATOR", "INDIRECT-DOWNREGULATOR", "AGONIST-ACTIVATOR", "AGONIST-INHIBITOR"}
def nk(s): return re.sub(r"\s+", " ", re.sub(r"[‐-―]", "-", str(s).lower())).strip()
def path(split, kind):
    f = glob.glob(f"{G}/**/{split}/drugprot_{split}_{kind}*.tsv", recursive=True)
    if not f: sys.exit(f"missing: drugprot_{split}_{kind}*.tsv under {G}/ (unzip the Zenodo corpus there)")
    return f[0]

def prepare(split):
    dest = f"{G}/drugprot_{split}.medline"; n = 0
    with open(dest, "w", encoding="utf-8") as fo:
        for r in csv.reader(open(path(split, "abstrac"), encoding="utf-8"), delimiter="\t"):
            if len(r) < 3: continue
            pmid, title, abstract = r[0], r[1], r[2]
            fo.write(f"PMID- {pmid}\nTI  - {title}\nAB  - {abstract}\n\n"); n += 1
    print(f"wrote {dest}: {n} abstracts in MEDLINE format")
    print(f"Next, for each of the six extraction models, run code/pubmed-general-notebook-for-every-model.ipynb with\n"
          f"  read_pubmed_file('{dest}')\n  and save to {PRED}/drug_targets_<model>_{split}.json")

def gold(split):
    ent = collections.defaultdict(dict)
    for r in csv.reader(open(path(split, "entities"), encoding="utf-8"), delimiter="\t"):
        if len(r) >= 6: ent[r[0]][r[1]] = (r[2], r[5])
    allp, ther = collections.defaultdict(set), collections.defaultdict(set)
    for r in csv.reader(open(path(split, "relations"), encoding="utf-8"), delimiter="\t"):
        if len(r) < 4: continue
        a, b = r[2].split(":")[1], r[3].split(":")[1]
        if a not in ent[r[0]] or b not in ent[r[0]]: continue
        pair = (nk(ent[r[0]][a][1]), nk(ent[r[0]][b][1]))
        allp[r[0]].add(pair)
        if r[1] in THERAPEUTIC: ther[r[0]].add(pair)
    return allp, ther

COMMERCIAL = ["claude-haiku-5-5", "claude-sonnet-5-5", "claude-opus-5-5", "gpt-6-luna", "gpt-6.2-sol"]

def panel_models(panel):
    """the output tags of the models that form a panel"""
    if panel in ("published", "new"):
        sys.path.insert(0, "code/checks")
        from run_ollama_panel import PANELS
        return [name for _tag, name in PANELS[panel]]
    if panel == "commercial": return list(COMMERCIAL)
    return [panel]

def predictions(split, panel):
    """model -> pmid -> set of (drug, target) as written, for the models of one panel only"""
    out, parse = {}, {}
    want = panel_models(panel)
    missing = [m for m in want if not os.path.exists(f"{PRED}/drug_targets_{m}_{split}.json")]
    if missing: sys.exit(f"panel {panel}: no output yet for " + ", ".join(missing))
    for m in want:
        f = f"{PRED}/drug_targets_{m}_{split}.json"
        per = collections.defaultdict(set); n = good = 0
        for rec in json.load(open(f, encoding="utf-8")):
            if not rec: continue
            pmid, d = (rec[0], rec[1]) if isinstance(rec, (list, tuple)) else (rec.get("pmid"), rec)
            n += 1
            if not isinstance(d, dict) or "relationships" not in d: continue   # the model's reply was not the schema;
            good += 1                                                          # the published parser keeps the raw text
            for rel in d.get("relationships", []) or []:
                if isinstance(rel, dict) and rel.get("drug") and rel.get("target"):
                    per[str(pmid)].add((nk(rel["drug"]), nk(rel["target"])))
        out[m] = per; parse[m] = {"records": n, "valid_schema": good,
                                  "valid_schema_pct": round(100 * good / n, 1) if n else None}
        print(f"  {m}: {n} records, {good} in the expected schema ({parse[m]['valid_schema_pct']}%), "
              f"{sum(len(v) for v in per.values())} pairs")
    if not out: sys.exit(f"no prediction files in {PRED}/ (see --prepare)")
    n = {}                                             # abstracts each run was given (its .meta.json), so a --limit test or
    for m in out:                                      # a run still in progress cannot enter a panel; an abstract a model
        mp = f"{PRED}/drug_targets_{m}_{split}.meta.json"  # was given but did not answer still counts as covered
        n[m] = json.load(open(mp))["records"] if os.path.exists(mp) else parse[m]["records"]
    if len(set(n.values())) > 1:
        sys.exit(f"panel {panel}: runs cover different numbers of abstracts ({n}); finish the runs first")
    return out, parse

def prf(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else 0.0; r = tp / (tp + fn) if tp + fn else 0.0
    return {"precision_pct": round(100 * p, 1), "recall_pct": round(100 * r, 1),
            "f1": round(2 * p * r / (p + r), 3) if p + r else 0.0, "tp": tp, "fp": fp, "fn": fn}

def score(split, panel):
    sys.path.insert(0, "code/cleanup")
    from drug_names import canonical, load_display
    from gene_names import genes
    load_display("outs_v2/cleanup/drug_display_names.tsv")
    allp, ther = gold(split); preds, parse = predictions(split, panel)
    models = sorted(preds); pmids = {p for v in preds.values() for p in v} | set(allp)
    print(f"gold: {len(allp)} abstracts with a relation; predictions cover {len(pmids)} abstracts; models: {len(models)}")
    _c, _g = {}, {}
    def cd(n):
        if n not in _c: _c[n] = canonical(n) or n
        return _c[n]
    def gt(n):
        if n not in _g: _g[n] = (genes(n) or [n])[0].lower()
        return _g[n]
    def mapped(s): return {(cd(a), gt(b)) for a, b in s}
    res = {"split": split, "panel": panel, "gold_abstracts_with_relation": len(allp), "models": models, "reply_parsing": parse,
           "note": ("the published prompt sends the abstract without the title, so relations whose entities are only "
                    "in the title cannot be found: 7% of gold relations in this corpus"),
           "gold_pairs_all": sum(len(v) for v in allp.values()), "gold_pairs_therapeutic": sum(len(v) for v in ther.values())}
    for gname, G_ in (("all_relation_classes", allp), ("therapeutic_classes", ther)):
        res[gname] = {}
        for mname, M in (("surface", lambda s: s), ("mapped", mapped)):
            rows = {}
            for k in range(1, len(models) + 1):
                tp = fp = fn = 0
                for pmid in pmids:
                    c = collections.Counter()
                    for m in models: c.update(preds[m].get(pmid, set()))
                    pred = M({pair for pair, n in c.items() if n >= k})
                    g = M(G_.get(pmid, set()))
                    tp += len(pred & g); fp += len(pred - g); fn += len(g - pred)
                rows[f"k={k}"] = prf(tp, fp, fn)
            for m in models:                                   # each model on its own
                tp = fp = fn = 0
                for pmid in pmids:
                    pred = M(preds[m].get(pmid, set())); g = M(G_.get(pmid, set()))
                    tp += len(pred & g); fp += len(pred - g); fn += len(g - pred)
                rows[m] = prf(tp, fp, fn)
            res[gname][mname] = rows
    os.makedirs(OUT, exist_ok=True)
    dest = f"{OUT}/drugprot_{split}_{panel}.json"
    json.dump(res, open(dest, "w"), indent=1)
    print(f"\nwrote {dest}")
    for gname in ("all_relation_classes", "therapeutic_classes"):
        print(f"\n== {gname}, mapped names")
        for key, v in res[gname]["mapped"].items():
            print(f"   {key:36s} P {v['precision_pct']:5.1f}  R {v['recall_pct']:5.1f}  F1 {v['f1']:.3f}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", choices=["training", "development"], default="training")
    ap.add_argument("--prepare", action="store_true"); ap.add_argument("--score", action="store_true")
    ap.add_argument("--panel", choices=["published", "new", "commercial", "gemma-4-31B"], default="published",
                    help="which models form the panel; consensus is computed within it only")
    ap.add_argument("--model", help="score this one model on its own instead of a panel")
    a = ap.parse_args()
    if a.prepare: prepare(a.split)
    elif a.score: score(a.split, a.model or a.panel)
    else: ap.error("give --prepare or --score")
