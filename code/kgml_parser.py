"""
kgml_parser.py
==============
Generic parser for KEGG KGML (.xml) pathway files.

Extracts:
  - Genes          (entry type="gene")
  - Compounds      (entry type="compound")
  - Groups/Complexes (entry type="group")
  - Pathway maps   (entry type="map")
  - Relations      (PPrel, GErel, PCrel) with subtypes
  - Reactions      (reversible / irreversible, with substrates / products)
  - Branches       (all downstream or upstream paths from any node)

Usage
-----
    from kgml_parser import KGMLParser
    p = KGMLParser("../data/hsa04012.xml")
    p.parse()

    genes        = p.get_genes()
    compounds    = p.get_compounds()
    relations    = p.get_relations()
    reactions    = p.get_reactions()
    groups       = p.get_groups()
    branches     = p.get_branches("EGFR")          # downstream from EGFR
    branches_up  = p.get_branches("EGFR", direction="upstream")
    summary      = p.summary()
"""

import xml.etree.ElementTree as ET
from collections import defaultdict, deque
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Data classes (plain dicts for portability; typed hints for documentation)
# ---------------------------------------------------------------------------

# Gene  : {id, kegg_ids, symbols, type, link, x, y}
# Relation: {entry1_id, entry2_id, type, subtypes, source_gene, target_gene}
# Reaction: {id, name, type, substrates, products, enzymes}
# Group   : {id, components}        (complex of gene entries)
# Branch  : list of node-symbol lists representing linear paths


class KGMLParser:
    """Parse a single KGML file and expose all biological entities."""

    def __init__(self, filepath: str):
        self.filepath = filepath
        self.tree: Optional[ET.ElementTree] = None
        self.root: Optional[ET.Element] = None

        # Raw entry map: id -> entry dict
        self._entries: Dict[str, dict] = {}

        # Processed collections
        self._genes: List[dict] = []
        self._compounds: List[dict] = []
        self._maps: List[dict] = []
        self._groups: List[dict] = []
        self._relations: List[dict] = []
        self._reactions: List[dict] = []

        # Adjacency for branch extraction (directed)
        self._adj_out: Dict[str, List[str]] = defaultdict(list)   # symbol -> [symbols]
        self._adj_in:  Dict[str, List[str]] = defaultdict(list)

        self._parsed = False

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def parse(self) -> "KGMLParser":
        """Parse the KGML file. Returns self for chaining."""
        self.tree = ET.parse(self.filepath)
        self.root = self.tree.getroot()

        self._parse_entries()
        self._parse_relations()
        self._parse_reactions()
        self._build_adjacency()
        self._parsed = True
        return self

    @property
    def pathway_name(self) -> str:
        self._check_parsed()
        return self.root.attrib.get("title", "unknown")

    @property
    def pathway_id(self) -> str:
        self._check_parsed()
        return self.root.attrib.get("name", "unknown")

    def get_genes(self) -> List[dict]:
        """Return all gene entries (deduplicated by KEGG ID set)."""
        self._check_parsed()
        return self._genes

    def get_compounds(self) -> List[dict]:
        """Return all compound entries."""
        self._check_parsed()
        return self._compounds

    def get_groups(self) -> List[dict]:
        """Return all group (complex) entries with resolved member symbols."""
        self._check_parsed()
        return self._groups

    def get_maps(self) -> List[dict]:
        """Return cross-pathway map references."""
        self._check_parsed()
        return self._maps

    def get_relations(self) -> List[dict]:
        """
        Return all relations.  Each relation dict:
          {entry1_id, entry2_id, relation_type, subtypes,
           source_symbols, target_symbols}
        """
        self._check_parsed()
        return self._relations

    def get_reactions(self) -> List[dict]:
        """
        Return all reactions (metabolic).  Each reaction dict:
          {id, name, type, substrates, products, enzyme_entry_ids}
        """
        self._check_parsed()
        return self._reactions

    def get_branches(
        self,
        start_symbol: str,
        direction: str = "downstream",
        max_depth: int = 20,
    ) -> List[List[str]]:
        """
        Enumerate all simple paths from *start_symbol*.

        Parameters
        ----------
        start_symbol : str
            Gene symbol to start from (e.g. "EGFR", "ERBB2").
            Case-insensitive.
        direction : "downstream" | "upstream"
            Follow outgoing or incoming edges.
        max_depth : int
            Maximum path length (prevents explosion on dense graphs).

        Returns
        -------
        List[List[str]]
            Each inner list is one branch/path: [start, n1, n2, …, leaf].
        """
        self._check_parsed()
        start = start_symbol.upper()
        adj = self._adj_out if direction == "downstream" else self._adj_in

        # BFS to enumerate all simple paths
        paths: List[List[str]] = []
        queue: deque = deque()
        queue.append([start])

        while queue:
            path = queue.popleft()
            current = path[-1]
            neighbours = [n for n in adj.get(current, []) if n not in path]

            if not neighbours or len(path) >= max_depth:
                if len(path) > 1:
                    paths.append(path)
                continue

            for nxt in neighbours:
                queue.append(path + [nxt])

        return paths

    def get_all_branches(self, direction: str = "downstream") -> Dict[str, List[List[str]]]:
        """
        Return branches for *every* gene node as the starting point.

        Returns
        -------
        Dict[str, List[List[str]]]
            {gene_symbol: [[branch1], [branch2], …]}
        """
        self._check_parsed()
        result = {}
        all_symbols = {s for g in self._genes for s in g["symbols"]}
        for sym in all_symbols:
            branches = self.get_branches(sym, direction=direction)
            if branches:
                result[sym] = branches
        return result

    def summary(self) -> dict:
        """Return a plain-dict summary of the parsed pathway."""
        self._check_parsed()
        return {
            "pathway_id":   self.pathway_id,
            "pathway_name": self.pathway_name,
            "file":         self.filepath,
            "n_genes":      len(self._genes),
            "n_compounds":  len(self._compounds),
            "n_groups":     len(self._groups),
            "n_maps":       len(self._maps),
            "n_relations":  len(self._relations),
            "n_reactions":  len(self._reactions),
            "relation_types":  _count_values(self._relations, "relation_type"),
            "subtype_counts":  _count_subtypes(self._relations),
        }

    # ------------------------------------------------------------------
    # Private parsing helpers
    # ------------------------------------------------------------------

    def _parse_entries(self):
        for entry in self.root.findall("entry"):
            eid   = entry.attrib["id"]
            etype = entry.attrib.get("type", "unknown")
            name  = entry.attrib.get("name", "")
            link  = entry.attrib.get("link", "")

            gfx = entry.find("graphics")
            gfx_name = gfx.attrib.get("name", "") if gfx is not None else ""
            x = int(gfx.attrib.get("x", 0)) if gfx is not None else 0
            y = int(gfx.attrib.get("y", 0)) if gfx is not None else 0

            # --- GENE ---
            if etype == "gene":
                kegg_ids = name.split()                       # e.g. ["hsa:1956"]
                symbols  = _parse_symbols(gfx_name)          # first token per alias
                rec = {
                    "id":       eid,
                    "kegg_ids": kegg_ids,
                    "symbols":  symbols,
                    "label":    gfx_name,
                    "type":     etype,
                    "link":     link,
                    "x": x, "y": y,
                }
                self._genes.append(rec)
                self._entries[eid] = rec

            # --- COMPOUND ---
            elif etype == "compound":
                rec = {
                    "id":      eid,
                    "name":    name,
                    "label":   gfx_name,
                    "type":    etype,
                    "link":    link,
                    "x": x, "y": y,
                }
                self._compounds.append(rec)
                self._entries[eid] = rec

            # --- MAP ---
            elif etype == "map":
                rec = {
                    "id":    eid,
                    "name":  name,
                    "label": gfx_name,
                    "type":  etype,
                    "link":  link,
                }
                self._maps.append(rec)
                self._entries[eid] = rec

            # --- GROUP / COMPLEX ---
            elif etype == "group":
                component_ids = [c.attrib["id"] for c in entry.findall("component")]
                rec = {
                    "id":            eid,
                    "type":          etype,
                    "component_ids": component_ids,
                    "members":       [],  # resolved after all entries parsed
                }
                self._groups.append(rec)
                self._entries[eid] = rec

            else:
                self._entries[eid] = {"id": eid, "type": etype, "name": name}

        # Resolve group members
        for grp in self._groups:
            members = []
            for cid in grp["component_ids"]:
                member = self._entries.get(cid)
                if member and member.get("symbols"):
                    members.extend(member["symbols"])
            grp["members"] = members

    def _parse_relations(self):
        for rel in self.root.findall("relation"):
            e1  = rel.attrib["entry1"]
            e2  = rel.attrib["entry2"]
            rtype = rel.attrib.get("type", "unknown")

            subtypes = []
            for st in rel.findall("subtype"):
                subtypes.append({
                    "name":  st.attrib.get("name", ""),
                    "value": st.attrib.get("value", ""),
                })

            src_syms = self._symbols_for(e1)
            tgt_syms = self._symbols_for(e2)

            self._relations.append({
                "entry1_id":      e1,
                "entry2_id":      e2,
                "relation_type":  rtype,
                "subtypes":       subtypes,
                "source_symbols": src_syms,
                "target_symbols": tgt_syms,
            })

    def _parse_reactions(self):
        for rxn in self.root.findall("reaction"):
            rid   = rxn.attrib.get("id", "")
            rname = rxn.attrib.get("name", "")
            rtype = rxn.attrib.get("type", "")

            substrates = [s.attrib.get("name", "") for s in rxn.findall("substrate")]
            products   = [p.attrib.get("name", "") for p in rxn.findall("product")]

            # Some KGML files link enzymes via entry id
            enzyme_ids = [rxn.attrib.get("id", "")]

            self._reactions.append({
                "id":              rid,
                "name":            rname,
                "type":            rtype,
                "substrates":      substrates,
                "products":        products,
                "enzyme_entry_ids": enzyme_ids,
            })

    def _build_adjacency(self):
        """Build symbol-level directed adjacency from relations."""
        for rel in self._relations:
            for src in rel["source_symbols"]:
                for tgt in rel["target_symbols"]:
                    s = src.upper()
                    t = tgt.upper()
                    if t not in self._adj_out[s]:
                        self._adj_out[s].append(t)
                    if s not in self._adj_in[t]:
                        self._adj_in[t].append(s)

    def _symbols_for(self, entry_id: str) -> List[str]:
        """Return gene symbols (or compound name) for an entry id."""
        entry = self._entries.get(entry_id, {})
        if entry.get("type") == "gene":
            return entry.get("symbols", [entry_id])
        if entry.get("type") == "group":
            return entry.get("members", [entry_id])
        if entry.get("type") == "compound":
            return [entry.get("label", entry.get("name", entry_id))]
        return [entry_id]

    def _check_parsed(self):
        if not self._parsed:
            raise RuntimeError("Call .parse() before accessing results.")


# ---------------------------------------------------------------------------
# Utility functions
# ---------------------------------------------------------------------------

def _parse_symbols(gfx_name: str) -> List[str]:
    """
    Extract the primary symbol from a KGML graphics name string.

    Example input:  "ERBB2, CD340, HER-2, HER-2/neu, HER2, ..."
    Returns:        ["ERBB2"]

    For entries with " ... " truncation, still returns the first token.
    """
    if not gfx_name:
        return []
    # Take first alias only (before first comma)
    first = gfx_name.split(",")[0].strip()
    # Strip trailing ellipsis / whitespace
    first = first.rstrip(". ")
    return [first] if first else []


def _count_values(records: List[dict], key: str) -> Dict[str, int]:
    counts: Dict[str, int] = defaultdict(int)
    for r in records:
        counts[r.get(key, "unknown")] += 1
    return dict(counts)


def _count_subtypes(relations: List[dict]) -> Dict[str, int]:
    counts: Dict[str, int] = defaultdict(int)
    for rel in relations:
        for st in rel.get("subtypes", []):
            counts[st["name"]] += 1
    return dict(counts)


# ---------------------------------------------------------------------------
# Convenience: parse all KGML files in a directory
# ---------------------------------------------------------------------------

def parse_directory(data_dir: str, pattern: str = "*.xml") -> List[KGMLParser]:
    """
    Parse every KGML file matching *pattern* in *data_dir*.

    Returns a list of fully-parsed KGMLParser instances.
    """
    import glob, os
    files = sorted(glob.glob(os.path.join(data_dir, pattern)))
    parsers = []
    for f in files:
        p = KGMLParser(f).parse()
        parsers.append(p)
        print(f"Parsed {os.path.basename(f)}: {p.summary()['n_genes']} genes, "
              f"{p.summary()['n_relations']} relations")
    return parsers
