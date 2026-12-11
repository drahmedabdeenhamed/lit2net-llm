#!/usr/bin/env python3
"""Figure: the testable-combination gates as a decision flow (Dec 10, 2026; style of a card-and-diamond diagram).
Cards with a side label, diamonds for each gate's question (yes = down, no = excluded box on the right), count
badges, and a dashed note with the complementary pairs before the gates. Every count is read from the output files
at run time (same sources as gen_fig_gates.py, plus outs_v2/combinations_all/summary.json). Counts only, no names.
  python3 code/viz/gen_fig_gates_v2.py --out manuscript/figures     (writes fig_gates_v2.svg, .pdf, .png with cairosvg)"""
import os as _os, sys as _sys
if _os.environ.get("PYTHONHASHSEED") != "0":   # set order can move plot elements; fix it so every run draws the same figure
    _os.execve(_sys.executable, [_sys.executable] + _sys.argv, dict(_os.environ, PYTHONHASHSEED="0"))
import argparse, json, os, sys
from xml.sax.saxutils import escape
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_fig_gates import counts

INK, GREY = "#111827", "#4B5563"
SANS = "Inter, Helvetica, Arial, sans-serif"; MONO = "JetBrains Mono, Menlo, DejaVu Sans Mono, Courier New, monospace"
LAV_F, LAV_S = "#EEEAFE", "#7C3AED"      # input (network medicine)
GATE_F, GATE_S = "#EEF2FF", "#3B5BDB"    # gates
END_F, END_S = "#E3F6F1", "#0F766E"      # result
EXC_F, EXC_S, EXC_T = "#FFF4EE", "#E8A586", "#9A3412"
NOTE_F, NOTE_S = "#F8FAFC", "#94A3B8"
S = []
def t(x, y, s, size=15, w=400, fill=INK, anchor="middle", font=SANS, rot=None):
    tr = f' transform="rotate({rot} {x:.1f} {y:.1f})"' if rot else ""
    S.append(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{font}" font-size="{size}" font-weight="{w}" fill="{fill}" '
             f'text-anchor="{anchor}"{tr}>{escape(s)}</text>')
def rect(x, y, w, h, fill, stroke, rx=12, sw=1.5, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    S.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')
def line(pts, color=INK, dash=None, arrow=True, sw=2.2, mk="a"):
    d = "M" + " L".join(f"{a:.1f},{b:.1f}" for a, b in pts)
    ds = f' stroke-dasharray="{dash}"' if dash else ""
    S.append(f'<path d="{d}" stroke="{color}" stroke-width="{sw}" fill="none"{ds}' + (f' marker-end="url(#{mk})"/>' if arrow else '/>'))
def badge(cx, y, s, fill, color="#FFFFFF", size=14):
    w = 9.2 * len(s) * size / 15 + 26
    rect(cx - w / 2, y, w, 26, fill, fill, rx=13, sw=0)
    t(cx, y + 18, s, size, 600, color)
def card(x, y, w, h, side, title, sub, bdg, fill, stroke):
    S.append(f'<rect x="{x+4}" y="{y+4}" width="{w}" height="{h}" rx="12" fill="#E5E7EB"/>')   # soft shadow
    rect(x, y, w, h, "#FFFFFF", stroke)
    S.append(f'<path d="M{x+12},{y} H{x+40} V{y+h} H{x+12} A12,12 0 0 1 {x},{y+h-12} V{y+12} A12,12 0 0 1 {x+12},{y} Z" fill="{fill}" stroke="{stroke}" stroke-width="1.5"/>')
    t(x + 26, y + h / 2, side, 14, 600, stroke, rot=-90)
    cx = x + 40 + (w - 40) / 2
    t(cx, y + 38, title, 20, 700, INK)
    t(cx, y + 64, sub, 14, 400, GREY, font=MONO)
    badge(cx, y + 80, bdg, stroke)
def diamond(cx, cy, w, h, q1, q2=None):
    S.append(f'<path d="M{cx},{cy-h/2} L{cx+w/2},{cy} L{cx},{cy+h/2} L{cx-w/2},{cy} Z" fill="#FFFFFF" stroke="{GATE_S}" stroke-width="1.5"/>')
    if q2: t(cx, cy - 3, q1, 14, 600, INK); t(cx, cy + 15, q2, 14, 600, INK)
    else: t(cx, cy + 5, q1, 14, 600, GATE_S)
def excluded(x, y, w, h, n, what):
    rect(x, y, w, h, EXC_F, EXC_S, rx=10)
    t(x + w / 2, y + 26, n, 17, 700, EXC_T)
    t(x + w / 2, y + 48, what, 13, 400, EXC_T)

def draw(c, pre):
    W, X, CW, CH = 870, 60, 360, 124
    CX = X + CW / 2; EX, EW, EH = 470, 340, 66
    steps = [("Gate 1", "Agreement", "reported by all 6 LLMs", f"{c['l1']:,} links · {c['d1']:,} drugs",
              ("All 6 LLMs?",), f"{c['l0']-c['l1']:,} links", "reported by fewer than 6 LLMs"),
             ("Gate 2", "Curated support", "link curated in PrimeKG", f"{c['l2']:,} links · {c['d2']:,} drugs",
              ("In PrimeKG?",), f"{c['l1']-c['l2']:,} links", "not curated in PrimeKG"),
             ("Gate 3", "Testability", "both drugs FDA-approved", f"{c['l3']:,} links · {c['d3']:,} drugs",
              ("FDA-approved?",), f"{c['l2']-c['l3']:,} links", "drug not FDA-approved"),
             ("Gate 4", "Complementarity", "on links passing gates 1–3", f"{c['comp']:,} of {c['pairs']:,} pairs",
              ("Complementary?",), f"{c['pairs']-c['comp']:,} pairs", "not complementary")]
    y = 30
    card(X, y, CW, CH, "Input", "Pathway links", "reported by ≥2 of 6 LLMs", f"{c['l0']:,} links · {c['d0']:,} drugs", LAV_F, LAV_S)
    # dashed note: complementary pairs before the gates
    rect(EX, y + 6, EW, 92, NOTE_F, NOTE_S, rx=10, dash="6 5")
    t(EX + EW / 2, y + 32, "Before the gates", 15, 700, INK)
    t(EX + EW / 2, y + 58, f"{pre['n_complementary_pairs']:,} complementary pairs", 14, 600, GREY)
    t(EX + EW / 2, y + 80, f"of {pre['n_pairs_checked']:,} possible pairs", 13, 400, GREY, font=MONO)
    line([(X + CW + 4, y + CH / 2), (EX, y + CH / 2)], NOTE_S, dash="6 5", arrow=False)
    y += CH
    DW, DH, G = 190, 64, 20
    for side, title, sub, bdg, q, n, what in steps:
        dy = y + G + DH / 2
        line([(CX, y + 4), (CX, dy - DH / 2)])
        diamond(CX, dy, DW, DH, *q)
        line([(CX + DW / 2, dy), (EX, dy)], EXC_S, sw=1.6, mk="r"); t(CX + DW / 2 + 22, dy - 8, "No", 14, 600, EXC_T)
        excluded(EX, dy - EH / 2, EW, EH, n, what)
        cy = dy + DH / 2 + G
        line([(CX, dy + DH / 2), (CX, cy)]); t(CX + 22, dy + DH / 2 + 15, "Yes", 14, 600, GATE_S, anchor="start")
        card(X, cy, CW, CH, side, title, sub, bdg, GATE_F, GATE_S)
        y = cy + CH
    dy = y + G + DH / 2
    line([(CX, y + 4), (CX, dy - DH / 2)])
    diamond(CX, dy, DW, DH, "On all links?")
    line([(CX + DW / 2, dy), (EX, dy)], EXC_S, sw=1.6, mk="r"); t(CX + DW / 2 + 22, dy - 8, "No", 14, 600, EXC_T)
    excluded(EX, dy - EH / 2, EW, EH, f"{c['comp']-c['final']:,} pairs", "not complementary on all links")
    cy = dy + DH / 2 + G
    line([(CX, dy + DH / 2), (CX, cy)]); t(CX + 22, dy + DH / 2 + 15, "Yes", 14, 600, GATE_S, anchor="start")
    card(X, cy, CW, CH, "Result", "Testable pairs", "unordered · for expert review", f"{c['final']:,} pairs", END_F, END_S)
    # tag, bottom right
    H = cy + CH + 50
    S.append(f'<rect x="{EX+4}" y="{cy+4}" width="{EW}" height="{CH}" rx="14" fill="#E5E7EB"/>')
    S.append(f'<rect x="{EX}" y="{cy}" width="{EW}" height="{CH}" rx="14" fill="url(#g)"/>')
    t(EX + EW / 2, cy + 34, f"{pre['n_complementary_pairs']:,} complementary pairs", 15, 500, "#F0F9FF")
    t(EX + EW / 2, cy + 58, "↓", 18, 700, "#FFFFFF")
    t(EX + EW / 2, cy + 98, f"{c['final']:,} testable pairs", 30, 800, "#FFFFFF")
    head = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H:.0f}" viewBox="0 0 {W} {H:.0f}">'
            '<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
            f'<path d="M0,0 L10,5 L0,10 z" fill="{INK}"/></marker><linearGradient id="g" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#6382EE"/><stop offset="1" stop-color="#22A38C"/></linearGradient><marker id="r" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{EXC_S}"/></marker></defs><rect width="100%" height="100%" fill="#FFFFFF"/>'
            f'<rect x="20" y="12" width="{W-40}" height="{H-24:.0f}" rx="18" fill="#FBFCFE" stroke="#CBD5E1" stroke-width="1.5"/>')
    return head + "".join(S) + "</svg>"

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default="manuscript/figures"); a = ap.parse_args()
    c = counts(); pre = json.load(open("outs_v2/combinations_all/summary.json"))
    svg = draw(c, pre); p = os.path.join(a.out, "fig_gates_v2")
    open(p + ".svg", "w", encoding="utf-8").write(svg)
    import cairosvg
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=p + ".pdf")
    cairosvg.svg2png(bytestring=svg.encode(), write_to=p + ".png", scale=1.5)
    print("wrote", p + ".svg/.pdf/.png", {k: c[k] for k in ("l0", "l1", "l2", "l3", "comp", "final")})
