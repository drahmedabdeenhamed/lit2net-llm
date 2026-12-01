"""Drug-name resolution against ChEBI (plus the 640-term noise list), used everywhere in the v2 rerun.

resolve(name) -> dict(type, canonical, key, chebi_id, evidence)
  type: compound | biologic | class | label | non-drug | combination | unresolved
  canonical: lowercase ChEBI name of the parent structure (compounds) or of the entry (biologics);
             None for everything that is not kept as a drug.
Rules, in order (see DRUG_NAME_FIX_PLAN.md):
  1. paper-local labels ("11d", "compound 4")                     -> label
  2. ChEBI entry with a structure (InChIKey)                      -> compound; salts/charges merged
     by structure skeleton: RDKit largest fragment, neutralized, first InChIKey block
     (stereoisomers therefore merge too, e.g. 17alpha- and 17beta-estradiol); the drug is named after the
     ChEBI entry with that skeleton that is an INN drug name, else neutral single-fragment, else 3-star,
     else shortest (fixed 2026-11-11: earlier naming used the shortest name and mixed two skeleton
     computations, which split 11 drugs and joined 1 pair of structures)
     (chemical elements, e.g. "platinum", are treated as non-drugs)
  3. ChEBI entry without structure and without subclasses         -> biologic (e.g. antibodies)
  4. noise list (only names not resolved by 2-3)                  -> non-drug
  5. ChEBI role, or structure-less entry with subclasses          -> class
  6. class keyword                                                -> class
  7. two resolvable drug names joined by - / + "and"              -> combination (parts kept)
  8. otherwise                                                    -> unresolved (set aside)
Guards: a class-like name resolves to a compound only through a specific identifier inside it
(e.g. "GPER1-specific antagonist (G15)"); matches on synonyms of 3 or fewer characters are not used."""
import collections, gzip, os, re
from functools import lru_cache
from cleanup_common import norm, compact, variants, CLASS_RE, LOCAL, PAREN, TM
REF = os.environ.get("REF_DIR", os.path.join(os.path.dirname(__file__), "../../data/reference"))
_T = {}; _SYN = collections.defaultdict(set); _SYN2 = collections.defaultdict(set); _PRIMARY = set()
_IK2TERM = collections.defaultdict(list); _NOISE = set(); _CH = collections.Counter()
def _load():
    if _T: return
    cur = None
    for line in gzip.open(os.path.join(REF, "chebi.obo.gz"), "rt", encoding="utf-8"):
        line = line.rstrip("\n")
        if line == "[Term]": cur = {"is_a": [], "ik": "", "smi": "", "obs": False, "syn": [], "inn": False, "star3": False}; continue
        if line.startswith("[Typedef]"): cur = None; continue
        if cur is None: continue
        if not line:
            if "id" in cur: _T[cur["id"]] = cur
            cur = None; continue
        k, _, v = line.partition(": ")
        if k == "id": cur["id"] = v
        elif k == "name": cur["name"] = v
        elif k == "is_a": cur["is_a"].append(v.split(" ")[0])
        elif k == "synonym":
            cur["syn"].append(v.split('"')[1])
            if "chebi/INN" in v: cur["inn"] = True
        elif k == "subset" and v.startswith("3:STAR"): cur["star3"] = True
        elif k == "property_value" and "inchi_key_string" in v: cur["ik"] = v.split('"')[1]
        elif k == "property_value" and "smiles_string" in v: cur["smi"] = v.split('"')[1]
        elif k == "is_obsolete" and v == "true": cur["obs"] = True
    for tid, t in _T.items():
        for p in t["is_a"]: _CH[p] += 1
        if t["obs"]: continue
        if t["ik"]: _IK2TERM[t["ik"][:14]].append(tid)    # by structure skeleton (first InChIKey block)
        nm = t.get("name", "")
        if nm: _PRIMARY.add((norm(nm), tid))
        for s in [nm] + t["syn"]:
            if s: _SYN[norm(s)].add(tid); _SYN2[compact(s)].add(tid)
    for l in open(os.path.join(REF, "fda-noise-items.txt"), encoding="utf-8", errors="ignore"):
        if l.strip(): _NOISE.add(norm(l))
_ANC = {}
def _anc(t):
    if t not in _ANC:
        seen, st = set(), [t]
        while st:
            for p in _T.get(st.pop(), {}).get("is_a", []):
                if p not in seen: seen.add(p); st.append(p)
        _ANC[t] = seen
    return _ANC[t]
def _kind(t):
    if _T[t]["ik"]: return "molecule"
    return "role" if "CHEBI:50906" in _anc(t) else "class"
def _lookup(v):
    k, c = norm(v), compact(v)
    ids = _SYN.get(k) or (_SYN2.get(c) if len(c) >= 5 else None)
    if not ids: return None
    if len(c) <= 2: return None                                                  # one/two characters never identify a drug
    if len(c) <= 3 and not any((k, i) in _PRIMARY for i in ids): return None   # short synonym guard
    return sorted(ids, key=lambda i: (_kind(i) != "molecule", int(i.split(":")[1])))[0]
_SKEL = {}; _BYSKEL = collections.defaultdict(list)
def _skeleton(smi, fallback):
    """Structure skeleton: RDKit largest fragment, neutralized, first InChIKey block."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smi) if smi else None
    if m is None: return fallback[:14] if fallback else None
    try:
        ik = Chem.MolToInchiKey(rdMolStandardize.Uncharger().uncharge(rdMolStandardize.LargestFragmentChooser().choose(m)))
        return ik[:14] if ik else (fallback[:14] if fallback else None)
    except Exception:
        return fallback[:14] if fallback else None
def _load_skeletons():
    """Skeleton of every ChEBI molecule, computed once with RDKit and cached next to the ChEBI file."""
    if _SKEL: return
    _load()
    cache = os.path.join(REF, "chebi_skeletons_%s.tsv" % release())
    if os.path.exists(cache):
        for l in open(cache):
            t, k = l.rstrip("\n").split("\t"); _SKEL[t] = k
    else:
        with open(cache + ".tmp", "w") as f:
            for tid, t in _T.items():
                if t["ik"] and not t["obs"]:
                    k = _skeleton(t["smi"], t["ik"])
                    if k: _SKEL[tid] = k; f.write(f"{tid}\t{k}\n")
        os.replace(cache + ".tmp", cache)
    for tid, k in _SKEL.items(): _BYSKEL[k].append(tid)
def _neutral_single(t):
    return "." not in t["smi"] and "+" not in t["smi"] and "-]" not in t["smi"]
def _parent(tid):
    """Skeleton key and display name. The name is the ChEBI entry with that skeleton that is, in order of
    preference: an INN drug name, a neutral single-fragment structure, fully curated (3-star), shortest."""
    _load_skeletons()
    k = _SKEL.get(tid) or _T[tid]["ik"][:14]
    same = _BYSKEL.get(k) or [tid]
    pt = min(same, key=lambda x: (not _T[x]["inn"], not _neutral_single(_T[x]), not _T[x]["star3"],
                                  len(_T[x]["name"]), int(x.split(":")[1])))
    return k, _T[pt]["name"].lower(), pt
@lru_cache(maxsize=None)
def resolve(name):
    _load()
    n = str(name).strip(); out = dict(type="unresolved", canonical=None, key=None, chebi_id=None, evidence="no match")
    if not n or LOCAL.match(n): out.update(type="label", evidence="paper-local label"); return out
    hit, used = None, ""
    for v in variants(n):
        h = _lookup(v)
        if h: hit, used = h, v; break
    pm = PAREN.match(re.sub(r"\s+", " ", TM.sub(" ", n)).strip())
    if hit and pm and re.search(r"\b(analog|analogue|derivative|membrane[- ]permeant)s?\b", pm.group(2), re.I) \
            and norm(pm.group(1)) and norm(pm.group(1)) in norm(pm.group(2)):
        hit = None                                     # "tipifarnib (tipifarnib analog)": names another compound
    cls_ok = hit and not (CLASS_RE.search(n) and (norm(used) == norm(n) or CLASS_RE.search(used))) and not LOCAL.match(used)
    if hit and cls_ok and _kind(hit) == "molecule" and "CHEBI:33250" in _anc(hit):
        out.update(type="non-drug", chebi_id=hit, evidence="chemical element"); return out
    if hit and cls_ok and _kind(hit) == "molecule":
        ik, nm, pt = _parent(hit)
        out.update(type="compound", canonical=nm, key=ik, chebi_id=pt, evidence="ChEBI molecule via '%s'" % used,
                   hit_id=hit, hit_name=_T[hit]["name"], exact=norm(n) == norm(_T[hit]["name"]),
                   matched_as=used, direct=norm(used) == norm(n)); return out
    if hit and cls_ok and _kind(hit) == "class" and _CH.get(hit, 0) == 0:
        out.update(type="biologic", canonical=_T[hit]["name"].lower(), key=hit, chebi_id=hit, evidence="ChEBI entity without structure",
                   hit_id=hit, hit_name=_T[hit]["name"], exact=norm(n) == norm(_T[hit]["name"]),
                   matched_as=used, direct=norm(used) == norm(n)); return out
    if norm(n) in _NOISE: out.update(type="non-drug", evidence="noise list"); return out
    if hit: out.update(type="class", chebi_id=hit, evidence="ChEBI " + _kind(hit)); return out
    if CLASS_RE.search(n): out.update(type="class", evidence="class keyword"); return out
    parts = [p for p in re.split(r"\s*(?:[-/+]|\band\b|\bplus\b)\s*", n) if p]
    if len(parts) >= 2:
        rs = [resolve(p) for p in parts]
        if all(r["canonical"] for r in rs):
            out.update(type="combination", evidence="parts: " + " | ".join(r["canonical"] for r in rs),
                       parts=tuple(r["canonical"] for r in rs)); return out
    return out
_DISPLAY = {}
def load_display(path):
    """Use display names (structure key -> name) written by b2_make_v2_inputs.py."""
    if os.path.exists(path):
        for l in open(path, encoding="utf-8"):
            k, n = l.rstrip("\n").split("\t")[:2]; _DISPLAY[k] = n
    return len(_DISPLAY)
def canonical(name):
    """Drug name used in all outputs, or None if the name is not kept as a single drug.
    With display names loaded: the literature's most frequent spelling for that structure."""
    r = resolve(name)
    if not r["canonical"]: return None
    return _DISPLAY.get(r["key"], r["canonical"])
def release():
    for l in gzip.open(os.path.join(REF, "chebi.obo.gz"), "rt"):
        if l.startswith("data-version"): return l.split()[-1]
