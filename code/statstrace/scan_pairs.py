#!/usr/bin/env python3
"""Scan every file in hamed-litmine/ for drug-pair names (provisional patent pending).

Pairs: every candidate pair of every run (comborank_all_pairs.csv in outs/, outs_v2/ and the intermediate outs_v2_*/
folders, plus the v2 pairs rebuilt from the overlay triples). A file "contains" a pair when one line names exactly those two drugs
close together (a pair row, "A + B", "A, B"), or a "drug_a" line is followed by its "drug_b" line. Lines naming three or
more drugs are lists of single drugs and do not count.
Reads text files, pickles (as bytes), zip archives (each member) and PDFs (pdftotext). Images (PNG, JPG) cannot be read
and are listed separately. Files already in WITHHELD_FILES.txt are skipped.
Prints counts and paths only; never prints drug names.
Run from hamed-litmine/:  python3 code/statstrace/scan_pairs.py [--out report.tsv] [--max-mb 64]
--max-mb N   read at most the first N MB of each file (default 64; 0 = whole file). Files larger than that are
             marked "first N MB" in the report.
--root DIR   scan DIR instead of hamed-litmine/ (for example the release folder)
--protect-rank N  block only the pairs named in PROTECTED_PAIRS.txt and every pair ranked N or better in any run,
             instead of every candidate pair. This is the release policy agreed on 2026-12-09: the patented
             combination and the top 10 are withheld, the rest of the ranking may be published so that the
             ranking and its evaluation can be reproduced. Without this flag the scan blocks every pair, as before.
--budget S --state F   stop after S seconds and continue from state file F on the next run (for short shells).
"""
import collections, csv, fnmatch, glob, io, os, re, subprocess, sys, zipfile
import ahocorasick
csv.field_size_limit(10**9)
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(os.path.dirname(HERE))); sys.path.insert(0, HERE)

WITHHELD = {l.strip() for l in open("WITHHELD_FILES.txt") if l.strip() and not l.startswith("#")} if os.path.exists("WITHHELD_FILES.txt") else set()   # not in the public copy
PAIRS = {}            # frozenset(a, b) -> (best rank over runs, precedent)
for f in sorted(glob.glob("outs*/comborank/comborank_all_pairs.csv") +
                glob.glob("outs_ablation/*/comborank/comborank_all_pairs.csv")):   # ablation configs rank pairs too
    for r in csv.DictReader(open(f)):
        k = frozenset((r["drug_a"].lower().strip(), r["drug_b"].lower().strip()))
        rk = float(r["comborank_rank"]); prec = r["verified"] == "True"
        old = PAIRS.get(k, (1e18, False)); PAIRS[k] = (min(old[0], rk), old[1] or prec)
import recipes                                   # v2 pairs rebuilt from the overlay triples (works without withheld files)
for a, b in recipes.pair_list()[1]:
    PAIRS.setdefault(frozenset((a.lower(), b.lower())), (1e18, False))
PROTECT = int(next((sys.argv[i + 1] for i, x in enumerate(sys.argv) if x == "--protect-rank"), 0))
PROTECTED = set()                                 # pairs blocked whatever their rank (the patented combination)
if os.path.exists("PROTECTED_PAIRS.txt"):
    for l in open("PROTECTED_PAIRS.txt", encoding="utf-8"):
        q = [x.strip().lower() for x in re.split(r"\t|,|\s{2,}", l.split("#")[0].strip()) if x.strip()]
        if len(q) == 2: PROTECTED.add(frozenset(q))
if PROTECT:                                       # release policy: block only the protected pairs and the top N
    for k in PROTECTED: PAIRS.setdefault(k, (1e18, False))
    PAIRS = {k: v for k, v in PAIRS.items() if v[0] <= PROTECT or k in PROTECTED}
    if not PROTECTED: print("WARNING: --protect-rank given but PROTECTED_PAIRS.txt holds no pair", file=sys.stderr)
NAMES = {n for k in PAIRS for n in k if len(n) >= 3}
A = ahocorasick.Automaton()
for n in NAMES: A.add_word(n, n)
A.make_automaton()

def names_in(line):
    """Drug names in a line (whole words), with their start positions."""
    out = {}
    for end, n in A.iter(line):
        st = end - len(n) + 1
        if (st == 0 or not line[st - 1].isalnum()) and (end + 1 == len(line) or not line[end + 1].isalnum()): out.setdefault(n, st)
    # drop names that are part of a longer matched name at the same place
    return {n: p for n, p in out.items() if not any(m != n and n in m and q <= p < q + len(m) for m, q in out.items())}

def scan_lines(lines):
    """A pair is found when one line names exactly two drugs, within 80 characters, that form a candidate pair
    (a pair row in a table, 'A + B', 'A, B' ...), or when a 'drug_a' line and the next 'drug_b' line name them.
    Lists of three or more drugs on one line are single-drug lists, not pairs."""
    found = set(); prev = None
    for line in lines:
        low = line.lower(); nm = names_in(low)
        if len(nm) == 2:
            (x, px), (y, py) = nm.items()
            if abs(px - py) <= 80 and frozenset((x, y)) in PAIRS: found.add(frozenset((x, y)))
        if len(nm) == 1 and prev and '"drug_b"' in low:
            k = frozenset((prev, next(iter(nm))))
            if k in PAIRS: found.add(k)
        prev = next(iter(nm)) if len(nm) == 1 and '"drug_a"' in low else None
    return found

MAXB = None; ONLY = None
def text_lines(b, block=1 << 22, maxlen=4096):
    """Lines of a byte stream, read in blocks; very long lines (or binary data) are cut into pieces of maxlen."""
    rest = b""; n = 0
    while True:
        if MAXB and n >= MAXB: break
        chunk = b.read(block); n += len(chunk)
        if not chunk: break
        parts = (rest + chunk).split(b"\n"); rest = parts.pop()
        for part in parts:
            t = part.decode("utf-8", "ignore")
            for i in range(0, max(len(t), 1), maxlen): yield t[i:i + maxlen]
        if len(rest) > maxlen * 4:
            t = rest.decode("utf-8", "ignore"); rest = b""
            for i in range(0, len(t), maxlen): yield t[i:i + maxlen]
    if rest:
        t = rest.decode("utf-8", "ignore")
        for i in range(0, len(t), maxlen): yield t[i:i + maxlen]

def scan_file(p):
    ext = p.rsplit(".", 1)[-1].lower() if "." in os.path.basename(p) else ""
    if ext in ("png", "jpg", "jpeg", "gif", "tif", "tiff", "ico", "icns"): return "image (not readable)", None
    if ext == "pdf":
        r = subprocess.run(["pdftotext", "-q", p, "-"], capture_output=True, text=True, errors="ignore")
        return "pdf text", scan_lines(r.stdout.splitlines())
    if ext in ("zip", "docx", "xlsx", "pptx") and zipfile.is_zipfile(p):
        found = set()
        with zipfile.ZipFile(p) as z:
            for m in z.infolist():
                if m.is_dir(): continue
                with z.open(m) as fh: found |= scan_lines(text_lines(fh))
        return "zip members", found
    with open(p, "rb") as fh: return ("text" if b"\0" not in fh.read(8192) else "binary (bytes)"), scan_lines(text_lines(open(p, "rb")))

def arg(k, d=None): return sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d

def main():
    global MAXB
    import json, time
    out = arg("--out"); mb = float(arg("--max-mb", 64)); MAXB = int(mb * 1e6) if mb else None
    budget = float(arg("--budget", 0)); statef = arg("--state"); t0 = time.time()
    st = json.load(open(statef)) if statef and os.path.exists(statef) else {"done": [], "rows": [], "images": [], "skipped": []}
    global ONLY
    ONLY = set(open(arg("--only")).read().split("\n")) - {""} if arg("--only") else None
    done = set(st["done"]); rows = [tuple(r) for r in st["rows"]]; images = st["images"]; skipped = st["skipped"]
    print(f"pairs: {len(PAIRS):,} " + (f"(protected: {len(PROTECTED)} named, plus every pair ranked {PROTECT} or better)"
          if PROTECT else "across runs (every candidate pair)") + f"; drug names: {len(NAMES):,}", flush=True)
    for root, dirs, files in os.walk(arg("--root", ".")):
        dirs[:] = [d for d in dirs if d not in (".git",)]
        for fn in files:
            p = os.path.relpath(os.path.join(root, fn))
            if p in done or (ONLY is not None and p not in ONLY): continue
            if budget and time.time() - t0 > budget:
                json.dump({"done": sorted(done), "rows": rows, "images": images, "skipped": skipped}, open(statef, "w"))
                print(f"paused after {len(done)} files; run again to continue"); return
            done.add(p)
            if any(p == w or (w.endswith("/") and p.startswith(w)) or ("*" in w and fnmatch.fnmatch(p, w)) for w in WITHHELD):
                skipped.append(p); continue
            print(f"  scanning {p}", file=sys.stderr, flush=True)
            try: kind, found = scan_file(p)
            except Exception as e: rows.append((p, f"error {type(e).__name__}", 0, 0, 0, 0)); continue
            if found is None: images.append(p); continue
            if found:
                top = sum(1 for k in found if PAIRS[k][0] <= 100); prec = sum(1 for k in found if PAIRS[k][1])
                if MAXB and os.path.getsize(p) > MAXB: kind += f", first {mb:g} MB"
                rows.append((p, kind, os.path.getsize(p), len(found), len(found) - prec, top))
    if statef: json.dump({"done": sorted(done), "rows": rows, "images": images, "skipped": skipped, "finished": True}, open(statef, "w"))
    rows.sort(key=lambda r: (-r[4], r[0]))
    if out:
        with open(out, "w") as f:
            f.write("path\tkind\tbytes\tpairs\tpairs_without_trial_precedent\tpairs_in_top100\n")
            for r in rows: f.write("\t".join(map(str, r)) + "\n")
    only = arg("--only")
    print(f"files with pair names: {len(rows)}; images not readable: {len(images)}; already withheld (skipped): {len(skipped)}")
    for r in rows: print(f"{r[3]:>7,} pairs ({r[4]:>7,} without trial precedent, {r[5]:>3} in a top 100)  {r[1]:14s} {r[0]}")
    print("images:"); [print("  " + p) for p in images]

if __name__ == "__main__":
    main()
