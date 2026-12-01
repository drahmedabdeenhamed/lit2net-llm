"""Build the public supplementary-data folder for the manuscript.

Copies verified supplementary files into release_supplement/ and withholds any line that names
both drugs of ANY candidate drug pair of any run (all complementary pairs, not only top-ranked ones), so no
ranked pair is disclosed while the patent application is pending. Originals are not modified.
Each text file that had lines withheld starts with a note giving the count; README.md lists all.
Run from hamed-litmine/:  python code/release/make_release_supplement.py
"""
import csv, json, os, re, shutil, sys
csv.field_size_limit(10**9)

OUT = "release_supplement"
PAIRS_CSV = "outs_v2/combinations/combination_candidates.csv"
NOTE = "[withheld: names a ranked drug pair]"

# --- every candidate pair ------------------------------------------------------------
partners = {}
for r in csv.DictReader(open(PAIRS_CSV)):
    a, b = r["drug_a"].strip().lower(), r["drug_b"].strip().lower()
    partners.setdefault(a, set()).add(b); partners.setdefault(b, set()).add(a)
import glob   # also every candidate pair of earlier runs (same set as code/statstrace/scan_pairs.py)
for f in sorted(glob.glob("outs*/comborank/comborank_all_pairs.csv")):
    for r in csv.DictReader(open(f)):
        a, b = r["drug_a"].strip().lower(), r["drug_b"].strip().lower()
        partners.setdefault(a, set()).add(b); partners.setdefault(b, set()).add(a)
names = sorted(partners, key=len, reverse=True)
rx = re.compile(r"(?<![a-z0-9])(" + "|".join(re.escape(n) for n in names) + r")(?![a-z0-9])")
def names_pair(line):
    found = set(rx.findall(line.lower()))
    return any(partners[n] & found for n in found)

# --- what goes in --------------------------------------------------------------------
V2, V1 = "outs_v2/cleanup/", "outs_v2_valfix-before/cleanup/"
FILES = {
  "a_name_validation/fresh_sample": [V2 + f for f in ("vote_sample_items_s2.csv", "vote_sample_votes_s2.csv",
        "vote_adjudication_s2.csv", "vote_sample_summary_s2.json", "vote_final_summary_s2.json", "vote_models_s2.json")],
  "a_name_validation/first_sample": [V1 + f for f in ("vote_sample_items.csv", "vote_sample_votes.csv",
        "vote_adjudication.csv", "vote_sample_summary.json", "vote_final_summary.json", "vote_models.json")],
  "b_before_after_name_cleanup": ["manuscript/v2_preview/BEFORE_AFTER_REPORT.md"],
  "c_prior_work_search": ["manuscript/EVIDENCE_SEARCH_2026-11-12.md", "code/evidence/prior_work_search.py"]
        + sorted("manuscript/prior_work_search/" + f for f in os.listdir("manuscript/prior_work_search")),
  "d_independent_checks": sorted("code/checks/" + f for f in os.listdir("code/checks") if f.endswith(".py")),
}
SECRET = re.compile(r"(api[_-]?key|token|secret|password)\s*[=:]\s*['\"][^'\"]{6,}", re.I)

# files are overwritten in place (deletion is not needed)
log = []
for folder, paths in FILES.items():
    os.makedirs(os.path.join(OUT, folder), exist_ok=True)
    for p in paths:
        lines = open(p, encoding="utf-8", errors="replace").read().splitlines()
        assert not any(SECRET.search(l) for l in lines), f"possible secret in {p}"
        if p.endswith(".csv"):                   # keep votes and verdicts; withhold only the text cells
            rows = list(csv.reader(open(p, encoding="utf-8", errors="replace"))); n = 0
            for r in rows[1:]:
                if names_pair(",".join(r)):
                    n += 1
                    for j, cell in enumerate(r):
                        if rx.search(cell.lower()): r[j] = NOTE
                    assert not names_pair(",".join(r))
            dst = os.path.join(OUT, folder, os.path.basename(p))
            csv.writer(open(dst, "w", encoding="utf-8", newline="")).writerows(rows)
            log.append((folder, os.path.basename(p), len(rows) - 1, n)); continue
        kept, n = [], 0
        for i, l in enumerate(lines):
            if i > 0 and names_pair(l):          # never withhold a CSV header line
                n += 1
                kept.append(NOTE if not p.endswith(".csv") else ",".join([NOTE] + [""] * l.count(",")))
            else:
                kept.append(l)
        if n and p.endswith((".md", ".py", ".tsv")):
            kept.insert(0, f"<!-- {n} line(s) withheld: they name a ranked drug pair (patent pending) -->" if p.endswith(".md")
                        else f"# {n} line(s) withheld: they name a ranked drug pair (patent pending)")
        if p.endswith(".json") and n:
            raise SystemExit(f"{p}: JSON names a ranked pair; handle by hand")
        dst = os.path.join(OUT, folder, os.path.basename(p))
        open(dst, "w", encoding="utf-8").write("\n".join(kept) + "\n")
        log.append((folder, os.path.basename(p), len(lines), n))

# --- final check: nothing in the release names a pair --------------------------------
for root, _, fs in os.walk(OUT):
    for f in fs:
        for l in open(os.path.join(root, f), encoding="utf-8"):
            assert not names_pair(l), f"pair name left in {f}"

with open(os.path.join(OUT, "README.md"), "w") as f:
    f.write("# Supplementary data (release copy)\n\n"
            "Generated by `code/release/make_release_supplement.py`. Lines naming both drugs of any candidate drug pair "
            f"are replaced by `{NOTE}` (patent application pending; available to editors and reviewers on request). "
            "Originals are unchanged.\n\n| Folder | File | Lines | Withheld |\n|---|---|---|---|\n")
    for folder, name, nl, n in log: f.write(f"| {folder} | {name} | {nl} | {n} |\n")
print(f"wrote {OUT}/ ({len(log)} files); withheld lines: {sum(x[3] for x in log)}")
for x in log:
    if x[3]: print("  withheld", x[3], "in", x[0] + "/" + x[1])
