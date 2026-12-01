"""Target-name resolution against HGNC (official human gene symbols), used in the v2 rerun.

genes(name) -> tuple of HGNC symbols (empty if the name is not a gene/protein we can identify).
Replaces the v1 rule "gene symbol appears anywhere inside the target name", which matched
VEGFR to EGFR, MAPK14 to MAPK1 and TRAF1 to RAF1.
A name maps to a gene only if, after removing generic words (gene, protein, mRNA, kinase, ...), it
equals that gene's approved symbol, previous symbol (4+ characters), or approved/previous/alias name
(alias symbols, and shorter previous symbols, such as "AKT", "PI3K", "ERK" or "ESR", are not used: they
often name a gene family or another entity). Names that
denote a gene family ("Src kinases", "EGFR family", "pan-ErbB") are not mapped. An approved symbol always
wins over other genes' names.
"Full name (SYMBOL)" forms are checked part by part; lists ("MMP2 and MMP9", "MAP2K1/MEK1") map to
every gene listed, but only if every part maps. Keys shared by two or more genes (within the same
tier), and keys of fewer than three characters, are not used."""
import collections, csv, os, re
from functools import lru_cache
from cleanup_common import norm
REF = os.environ.get("REF_DIR", os.path.join(os.path.dirname(__file__), "../../data/reference"))
_K = {}; _SYM = {}   # _SYM: approved symbols without spaces/hyphens ("Bcl-2" -> BCL2)
GENERIC = {"gene", "genes", "protein", "proteins", "mrna", "mrnas", "expression", "kinase", "kinases", "tyrosine",
           "serine", "threonine", "activity", "signaling", "signalling", "pathway", "promoter", "human", "level",
           "levels", "phosphorylation", "receptor tyrosine kinase", "transcript", "transcripts", "isoform", "subunit"}
def _load():
    if _K: return
    tiers = [collections.defaultdict(set) for _ in range(3)]   # 0 approved symbol, 1 approved/previous name or
    for r in csv.DictReader(open(os.path.join(REF, "hgnc_complete_set.txt"), encoding="utf-8"), delimiter="\t"):
        if r["status"] != "Approved": continue                  #   previous symbol, 2 alias name
        s = r["symbol"]
        tiers[0][norm(s)].add(s); tiers[1][norm(r["name"])].add(s); _SYM.setdefault(norm(s).replace(" ", ""), s)
        for f, t, mn in (("prev_symbol", 1, 4), ("prev_name", 1, 3), ("alias_name", 2, 3)):   # alias symbols not used;
            for a in r[f].split("|"):                    # previous symbols only from 4 characters (validation 2026-11-12:
                k = norm(a.strip('"'))                   # ESR -> ESR1 and ERK -> EPHB2 were wrong)
                if len(k.replace(" ", "")) >= mn: tiers[t][k].add(s)
    for t in reversed(tiers):                                   # higher tiers overwrite lower ones
        for k, v in t.items():
            if len(v) == 1: _K[k] = next(iter(v))
            elif k in _K and t is not tiers[0]: _K.pop(k, None)
def _strip(k):
    w = k.split()
    while w and w[-1] in GENERIC: w = w[:-1]
    while w and w[0] in GENERIC: w = w[1:]
    return " ".join(w)
def _one(s):
    k = norm(s); st = _strip(k)
    return _K.get(k) or _K.get(st) or (_SYM.get(st.replace(" ", "")) if len(st.replace(" ", "")) >= 3 else None)
FAMILY = re.compile(r"\b(family|families|pan|tkis?|kinases|receptors|isoforms|subtypes)\b", re.I)
LISTSEP = re.compile(r"\s*(?:/|,|;|\band\b|&)\s*")
@lru_cache(maxsize=None)
def genes(name):
    _load()
    s = str(name).strip()
    g = _one(s)
    if g: return (g,)
    s2 = re.sub(r"serine/threonine", "serine threonine", s, flags=re.I)
    outside = re.sub(r"\([^()]*\)", "", s2)
    if not LISTSEP.search(outside) and FAMILY.search(outside): return ()   # families: "Src kinases", "EGFR family"
    m = re.match(r"^(.*?)\s*\(([^()]*)\)\s*$", s2)
    if m and not LISTSEP.search(m.group(1)):          # "full name (SYMBOL)" only when the name is not a list
        a, b = _one(m.group(1)), _one(m.group(2))
        if a and b and a != b: return ()
        if a or b: return (a or b,)
    parts = [p for p in re.split(r"\s*(?:/|,|;|\band\b|&)\s*", s) if p.strip()]
    if len(parts) >= 2:
        gs = [_one(p) for p in parts]
        if all(gs): return tuple(dict.fromkeys(gs))
    return ()
