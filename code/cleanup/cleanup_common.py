"""Shared helpers for the drug-name cleanup (hamed-litmine/code/cleanup)."""
import re, unicodedata
GREEK = {"α":"alpha","β":"beta","γ":"gamma","δ":"delta","κ":"kappa","ω":"omega"}
def norm(s):
    """Matching key: lowercase, Greek letters spelled out, punctuation to spaces, spaces collapsed."""
    s = unicodedata.normalize("NFKC", str(s)).lower()
    for g, w in GREEK.items(): s = s.replace(g, w)
    s = re.sub(r"[^a-z0-9]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()
PAREN = re.compile(r"^(.*?)\s*\(((?:[^()]|\([^()]*\))*)\)\s*$")   # allows one nested level, e.g. "(E(2))"
def compact(s):
    """Looser key: norm() without spaces ("ICI 182,780" = "ICI182780", "UO126" = "U0126" not handled)."""
    return norm(s).replace(" ", "")
TM = re.compile(r"\(\s*(?:r|tm)\s*\)|[®™]", re.I)
COMBO = re.compile(r"\b(plus|and|or|with|versus|vs)\b|\+|/", re.I)
def variants(name):
    """Candidate spellings tried in order: as written; without a trailing (...) ; the (...) content;
    simple singular of the last word."""
    name = re.sub(r"\s+", " ", TM.sub(" ", name)).strip()        # drop trademark marks: "Erbitux(R)" -> "Erbitux"
    out = [name]
    m = PAREN.match(name)
    if m:
        out.append(m.group(1))
        # the text in parentheses is not tried when the name before it is a combination
        # (validation 2026-11-12: "Forskolin plus IBMX (IBMX)" was mapped to IBMX alone)
        if not COMBO.search(m.group(1)):
            out.append(m.group(2))
    for v in list(out):
        w = v.rstrip()
        if w.lower().endswith("s") and not w.lower().endswith(("ss", "us", "is")) and len(w) > 4:
            out.append(w[:-1])
    seen, res = set(), []
    for v in out:
        k = norm(v)
        if k and k not in seen: seen.add(k); res.append(v)
    return res
CLASS_RE = re.compile(r"\b(inhibitors?|therap(y|ies)|antibod(y|ies)|agonists?|antagonists?|blockers?|drugs|agents?|"
                      r"statins|chemotherap\w*|modulators?|derivatives?|analogs?|analogues?|vaccines?|"
                      r"treatments?|regimens?|compounds?|extracts?|supplements?|radiation|radiotherapy|surgery|placebo)\b", re.I)
LOCAL = re.compile(r"^(compound|cpd|analog|analogue|derivative)\s*\w{0,4}$|^\d+[a-z]{0,2}$|^[ivx]+$", re.I)
