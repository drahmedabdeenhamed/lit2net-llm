#!/usr/bin/env python3
"""Figure: the testable-combination gates (pre-specified selection protocol, Methods) as a flow diagram, in the style of a PRISMA chart.
One box per step with what remains, and a side box with what each gate removes. Every count is read from the
output files at run time, never typed in:
  outs_v2/overlay/overlay_triples.csv, outs_v2/checks/primekg_links_pathway.csv, outs_v2/cleanup/drug_fda_flags.csv,
  outs_v2/contract/contract_summary.json (written by: python code/cleanup/run_rerun_v2.py --only contract)
Prints counts only, never drug names. Needs the Inter font (as Figure 1).
  python3 code/viz/gen_fig_gates.py --out manuscript/figures        (writes fig_gates.svg)
  rsvg-convert -f pdf -o fig_gates.pdf fig_gates.svg"""
import argparse, csv, json, os
from xml.sax.saxutils import escape

def counts():
    trip = list(csv.DictReader(open("outs_v2/overlay/overlay_triples.csv", encoding="utf-8")))
    pk = {(r["drug"], r["target"]) for r in csv.DictReader(open("outs_v2/checks/primekg_links_pathway.csv", encoding="utf-8"))
          if r["in_primekg"] == "True"}
    fda = {r["drug"] for r in csv.DictReader(open("outs_v2/cleanup/drug_fda_flags.csv", encoding="utf-8"))
           if r["fda_approved"] in ("1", "True", "true")}
    summ = json.load(open("outs_v2/contract/contract_summary.json"))
    k = summ["K_used"]
    s0 = trip
    s1 = [r for r in s0 if int(float(r["model_count"])) >= k]
    s2 = [r for r in s1 if (r["drug"], r["target"]) in pk]
    s3 = [r for r in s2 if r["drug"] in fda]
    L = lambda s: len({(r["drug"], r["target"]) for r in s}); Dn = lambda s: len({r["drug"] for r in s})
    g = summ[f"K={k}"]; n = Dn(s3)
    return dict(k=k, l0=L(s0), d0=Dn(s0), l1=L(s1), d1=Dn(s1), l2=L(s2), d2=Dn(s2), l3=L(s3), d3=n,
                pairs=n * (n - 1) // 2, comp=g["complementary_on_contract_links"], final=summ["testable_pairs"])

INK, GREY, LINE, ACC = "#111827", "#4B5563", "#111827", "#1F4E8C"
# same palette as Figure 1: lavender = network medicine, blue = gates, teal = result, orange = excluded
NET_F, NET_S = "#E6DEFF", "#7C3AED"
GATE_F, GATE_S = "#E7ECFB", "#3B5BDB"
END_F, END_S = "#CFF4EC", "#0F766E"
EXC_F, EXC_S, EXC_T = "#FDEDE4", "#C2410C", "#7C2D12"
S = []
def t(x, y, s, size=15, w=400, fill=INK, anchor="middle"):
    S.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{w}" fill="{fill}" text-anchor="{anchor}">{escape(s)}</text>')
def box(x, y, w, h, sw=1.6, fill="#FFFFFF", stroke=LINE):
    S.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def arrow(x1, y1, x2, y2):
    S.append(f'<path d="M{x1:.1f},{y1:.1f} L{x2:.1f},{y2:.1f}" stroke="{LINE}" stroke-width="1.6" fill="none" marker-end="url(#a)"/>')
def f(n): return f"{n:,}"

def draw(c):
    W, MX, BW, BH, SX, SW, SH, GAP = 900, 60, 420, 74, 560, 300, 56, 56
    rows = [("Pathway links", f"reported by ≥2 of 6 LLMs", f"{f(c['l0'])} links · {f(c['d0'])} drugs"),
            (f"Gate 1 · Agreement", f"reported by all {c['k']} LLMs", f"{f(c['l1'])} links · {f(c['d1'])} drugs"),
            ("Gate 2 · Curated support", "curated in PrimeKG", f"{f(c['l2'])} links · {f(c['d2'])} drugs"),
            ("Gate 3 · Testability", "both drugs FDA-approved", f"{f(c['l3'])} links · {f(c['d3'])} drugs"),
            ("Gate 4 · Complementarity", "on the links that pass gates 1–3", f"{f(c['comp'])} of {f(c['pairs'])} drug pairs"),
            ("Testable pairs", "also complementary on all links", f"{f(c['final'])} pairs, unordered")]
    side = [f"Excluded: {f(c['l0'] - c['l1'])} links reported by fewer than {c['k']} LLMs",
            f"Excluded: {f(c['l1'] - c['l2'])} links not curated in PrimeKG",
            f"Excluded: {f(c['l2'] - c['l3'])} links of drugs not FDA-approved",
            f"Excluded: {f(c['pairs'] - c['comp'])} pairs not complementary",
            f"Excluded: {f(c['comp'] - c['final'])} pairs not complementary on all links"]
    y = 30; cx = MX + BW / 2
    for i, (h, sub, n) in enumerate(rows):
        final = i == len(rows) - 1
        fill, stroke = (NET_F, NET_S) if i == 0 else (END_F, END_S) if final else (GATE_F, GATE_S)
        box(MX, y, BW, BH, sw=2.4 if final else 1.8, fill=fill, stroke=stroke)
        t(cx, y + 25, h, 17, 700, stroke); t(cx, y + 45, sub, 14, 400, GREY); t(cx, y + 65, n, 15, 600)
        if not final:
            arrow(cx, y + BH, cx, y + BH + GAP - 2)
            my = y + BH + GAP / 2
            S.append(f'<path d="M{cx:.1f},{my:.1f} L{SX - 2:.1f},{my:.1f}" stroke="{LINE}" stroke-width="1.6" fill="none" marker-end="url(#a)"/>')
            box(SX, my - SH / 2, SW, SH, sw=1.4, fill=EXC_F, stroke=EXC_S)
            words, lines, cur = side[i].split(), [], ""
            for wd in words:
                if len(cur + " " + wd) > 34: lines.append(cur); cur = wd
                else: cur = (cur + " " + wd).strip()
            lines.append(cur)
            for j, ln in enumerate(lines): t(SX + SW / 2, my - 7 * (len(lines) - 1) + 14 * j + 5, ln, 13, 500, EXC_T)
        y += BH + GAP
    H = y - GAP + 30
    return W, H

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default="."); a = ap.parse_args()
    c = counts(); W, H = draw(c)
    head = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
            f'font-family="Inter, Helvetica, Arial, sans-serif">\n<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" '
            f'markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{LINE}"/></marker></defs>\n'
            f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>\n')
    os.makedirs(a.out, exist_ok=True); p = os.path.join(a.out, "fig_gates.svg")
    open(p, "w", encoding="utf-8").write(head + "\n".join(S) + "\n</svg>\n")
    print(json.dumps(c)); print(f"wrote {p}")

if __name__ == "__main__":
    main()
