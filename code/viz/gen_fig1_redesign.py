#!/usr/bin/env python3
"""Figure 1 (Lit2Net workflow): a few large colored blocks around one main flow.
Hand-drawn schematic, no data files. Dec 9, 2026: ranking, trial and RAG routes removed; the testable-combination
gates (pre-specified selection protocol, Methods) added. Numbers are read from manuscript/numbers.tex (Dec 10, 2026).
Sized for an upright page: the canvas is 1400 px wide and is printed 6.5 in wide, so 1 px = 0.334 pt;
no text is smaller than 15 px (5 pt). Text widths are measured with the Inter font files, and the script stops
if any text would not fit its box. Needs Inter (and Pillow for measuring).
  python3 code/viz/gen_fig1_redesign.py --out manuscript/figures        (writes fig1_redesign.svg)
  rsvg-convert -f pdf -o fig1_redesign.pdf fig1_redesign.svg
  rsvg-convert -z 1.25 -o fig1_redesign.png fig1_redesign.svg
Colors: change the constants below (TEAL_L = Evidence extraction, NET = Network medicine, BLUE = gates)."""
import os as _os, sys as _sys
if _os.environ.get("PYTHONHASHSEED") != "0":   # set order can move plot elements; fix it so every run draws the same figure
    _os.execve(_sys.executable, [_sys.executable] + _sys.argv, dict(_os.environ, PYTHONHASHSEED="0"))
import argparse, glob, os
from xml.sax.saxutils import escape
from PIL import ImageFont
import re as _re
# Numbers come from manuscript/numbers.tex (code/viz/make_numbers.py), so the figure cannot drift from the text.
NUM = dict(_re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}", open("manuscript/numbers.tex", encoding="utf-8").read()))

W, H = 1400, 0                                       # H is set from the layout at the end
INK, TEAL_D, BLUE, DARK, YEL, GREY = "#111827", "#0F766E", "#3B5BDB", "#1F2328", "#FFD43B", "#4B5563"
TEAL_L = "#CFF4EC"                                   # lighter green behind Evidence extraction
NET = "#E6DEFF"                                      # lavender behind Network medicine
MIN_PX = 15                                          # 5 pt at 6.5 in print width

# ---------------------------------------------------------------- measuring with the real font
_FILES = {400: "Regular", 500: "Medium", 600: "SemiBold", 700: "Bold", 800: "ExtraBold"}
def _font_path(w):
    for d in ("/usr/share/fonts", os.path.expanduser("~/Library/Fonts"), "/Library/Fonts", "/System/Library/Fonts"):
        hits = glob.glob(f"{d}/**/Inter-{_FILES[w]}.otf", recursive=True) + glob.glob(f"{d}/**/Inter-{_FILES[w]}.ttf", recursive=True)
        if hits: return hits[0]
    raise SystemExit(f"Inter {_FILES[w]} font not found")
_cache = {}
def tw(s, size, w=400):
    k = (size, w)
    if k not in _cache: _cache[k] = ImageFont.truetype(_font_path(w), size=100)
    return _cache[k].getlength(s) * size / 100

def wrap(s, size, w, maxw):
    out, cur = [], ""
    for word in s.split():
        nxt = (cur + " " + word).strip()
        if cur and tw(nxt, size, w) > maxw: out.append(cur); cur = word
        else: cur = nxt
    return out + [cur]

S, CHECKS = [], []
def t(x, y, s, size=16, w=400, fill=INK, anchor="start", limit=None):
    assert size >= MIN_PX, f"text below {MIN_PX}px: {s}"
    if limit is not None:                            # right edge the text must not pass
        right = x + tw(s, size, w) if anchor == "start" else x + tw(s, size, w) / 2 if anchor == "middle" else x
        CHECKS.append((right <= limit + 0.5, s, right, limit))
    S.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{w}" fill="{fill}" text-anchor="{anchor}">{escape(s)}</text>')

def para(x, y, s, size, maxw, fill=GREY, w=400, lh=1.32):
    rows = wrap(s, size, w, maxw)
    for i, r in enumerate(rows): t(x, y + i * size * lh, r, size, w, fill, limit=x + maxw)
    return y + (len(rows) - 1) * size * lh

def box(x, y, w, h, fill="#FFFFFF", stroke=INK, sw=2.5, r=12, shadow=False):
    if shadow: S.append(f'<rect x="{x+6}" y="{y+6}" width="{w}" height="{h}" rx="{r}" fill="{INK}"/>')
    S.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

def tag(x, y, s, size=16, fill=YEL, color=INK, outline=None, limit=None):
    w = tw(s, size, 600) + 20
    S.append(f'<rect x="{x}" y="{y}" width="{w:.1f}" height="{size+13}" rx="4" fill="{fill}"'
             + (f' stroke="{outline}" stroke-width="1.6"' if outline else "") + "/>")
    t(x + 10, y + size + 3.5, s, size, 600, color)
    if limit is not None: CHECKS.append((x + w <= limit + 0.5, s, x + w, limit))
    return y + size + 13

def pills(x, y, names, maxw, size=15, gap=7):
    cx, cy, ph = x, y, size + 12
    for n in names:
        w = tw(n, size, 500) + 22
        if cx > x and cx + w > x + maxw: cx, cy = x, cy + ph + 7
        CHECKS.append((cx + w <= x + maxw + 0.5, n, cx + w, x + maxw))
        S.append(f'<rect x="{cx:.1f}" y="{cy}" width="{w:.1f}" height="{ph}" rx="{ph/2}" fill="#FFFFFF" stroke="{BLUE}" stroke-width="1.3"/>')
        t(cx + w / 2, cy + size + 2.5, n, size, 500, INK, "middle"); cx += w + gap
    return cy + ph

def spread_pills(x, y, names, maxw, size=15):
    """one row of pills spread evenly across maxw"""
    ws = [tw(n, size, 500) + 22 for n in names]; ph = size + 12
    gap = (maxw - sum(ws)) / (len(names) - 1)
    assert gap >= 7, "pills do not fit on one row"
    cx = x
    for n, w in zip(names, ws):
        S.append(f'<rect x="{cx:.1f}" y="{y}" width="{w:.1f}" height="{ph}" rx="{ph/2}" fill="#FFFFFF" stroke="{BLUE}" stroke-width="1.3"/>')
        t(cx + w / 2, y + size + 2.5, n, size, 500, INK, "middle"); cx += w + gap
    return y + ph

def cpara(cx, y, s, size, maxw, fill=INK, w=400, lh=1.32):
    rows = wrap(s, size, w, maxw)
    for i, r in enumerate(rows): t(cx, y + i * size * lh, r, size, w, fill, "middle", limit=cx + maxw / 2)
    return y + (len(rows) - 1) * size * lh

def ctag(cx, y, s, size=16, fill=YEL, color=INK, outline=None):
    return tag(cx - (tw(s, size, 600) + 20) / 2, y, s, size, fill, color, outline)

def cpills(cx, y, names, size=15, gap=7):
    tot = sum(tw(n, size, 500) + 22 for n in names) + gap * (len(names) - 1)
    return pills(cx - tot / 2, y, names, tot + 1, size, gap)

def arrow(pts, color=INK, dash=None):
    d = " ".join(("M" if i == 0 else "L") + f"{a:.1f},{b:.1f}" for i, (a, b) in enumerate(pts))
    ds = f' stroke-dasharray="7 5"' if dash else ""
    S.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.4"{ds} marker-end="url(#a{"e" if color != INK else ""})"/>')

# ---------------------------------------------------------------- inputs
M = 20
box(M, 20, W - 2 * M, 118, shadow=True)
t(44, 92, "Inputs", 34, 800)
cells = [("PubMed abstracts", [f"{NUM['nRecords']} MEDLINE records", "(inhibitor query)"]),
         ("Curated references", ["ChEBI (release 257)", "HGNC · KEGG hsa04915"]),
         ("Link validation", ["DrugProt expert labels", "PrimeKG v2"]),
         ("Testability", ["Drugs@FDA", "(approved drugs)"])]
x0 = 196; cw = (W - M - 16 - x0) / 4
for i, (h, rows) in enumerate(cells):
    x = x0 + i * cw
    if i: S.append(f'<line x1="{x-14:.0f}" y1="36" x2="{x-14:.0f}" y2="122" stroke="#D1D5DB" stroke-width="1.5"/>')
    t(x, 56, h, 18, 700, limit=x + cw - 20)
    for j, r in enumerate(rows): t(x, 82 + j * 21, r, 16, 400, GREY, limit=x + cw - 20)

# ---------------------------------------------------------------- evidence extraction panel
PY = 184
HX, HW = 40, 1286; colw = HW / 3; HY = PY + 58
cx = [HX + (i + 0.5) * colw for i in range(3)]
CY = HY + 86; CH = 128; HH = CY + CH - HY
box(HX, HY, HW, HH, fill=BLUE, stroke=INK, shadow=True)
t(HX + 26, HY + 44, "Panel of six LLMs", 30, 800, "#FFFFFF")
t(HX + 26, HY + 70, "Each model reads every abstract with the same prompt; a link is kept only when at least two models agree.",
  16, 500, "#E0E7FF", limit=HX + HW - 20)
S.append(f'<rect x="{HX}" y="{CY}" width="{HW}" height="{CH}" fill="#FFFFFF" stroke="{INK}" stroke-width="2.5"/>')
t(HX + 18, CY + 34, "Bulk extraction", 20, 800, BLUE)
t(HX + 18, CY + 60, "Six open-weight LLMs · prompt P4 · run locally", 16, 600, INK, limit=HX + 560)
spread_pills(HX + 18, CY + 78, ["Llama-3.1-8B", "Qwen-2.5-7B", "Gemma-2-9B", "Gemma-2B", "Mistral-7B v0.2", "Mistral-7B v0.3"], HW - 240)
tag(HX + HW - 190, CY + 76, "≥2 of 6 LLMs", limit=HX + HW - 14)

# row 2: name mapping -> consensus network -> link validation
R2 = HY + HH + 46; CARDW = colw - 40
def cardx(i): return HX + i * colw + 20
inner = CARDW - 44
def mid(i): return cardx(i) + CARDW / 2
HB = 56                                               # height of each card's colored header
CARD_HEAD = [("Name mapping", TEAL_D), ("Consensus network G*", "#7C3AED"), ("Link validation", "#C2410C")]
y = R2
def card0(G):                                         # name mapping: rows spread by gap G
    m = mid(0)
    yy = cpara(m, y + HB + 16 + G, "Rule-based: drugs → ChEBI, targets → HGNC", 16, inner)
    yy = ctag(m, yy + G - 4, "Checked by three judge LLMs")
    yy = cpills(m, yy + G - 4, ["gpt-oss-120b", "GLM-5.3", "Kimi-K2.7"])
    yy = ctag(m, yy + G - 4, f"{NUM['valDrugTwo']}% drugs · {NUM['valTargetTwo']}% targets", fill="#FFFFFF", color=TEAL_D, outline=TEAL_D)
    return yy + G - y
def card1(G):                                         # consensus network: rows spread by gap G
    m = mid(1)
    yy = cpara(m, y + HB + 16 + G, f"{NUM['nConsensusEdges']} drug–target edges, each with its source abstracts (PMIDs)", 16, inner)
    yy = ctag(m, yy + G - 4, "reported by ≥2 of 6 LLMs")
    return yy + G - y
def measure(f, G):
    n, c = len(S), len(CHECKS); h = f(G); del S[n:]; del CHECKS[c:]; return h
_k2 = len(S)
m = mid(2)
yy = ctag(m, y + HB + 14, "DrugProt (expert labels)")
yy = cpara(m, yy + 22, f"consensus F1 {NUM['dpFoneTwo']} vs {NUM['dpFoneBest']} for the best single LLM", 16, inner)
yy = ctag(m, yy + 14, "PrimeKG (curated links)")
yy = cpara(m, yy + 22, f"{NUM['pkPct']}% of testable links vs {NUM['pkChance']}% at random", 16, inner)
yy = ctag(m, yy + 14, "Four judge LLMs")
yy = cpara(m, yy + 22, f"{NUM['jdConsPct']}% of sampled links stated in the abstract", 16, inner)
h2 = yy + 16 - y
_k3 = len(S)
h0 = card0(max(16, (h2 - measure(card0, 0)) / 5))
h1 = card1(max(16, (h2 - measure(card1, 0)) / 3))
R2H = max(h0, h1, h2)
# the validation card sets the height; the other two spread their rows to fill it
PB = R2 + R2H + 20
panel = [f'<rect x="{M}" y="{PY}" width="{W-2*M}" height="{PB-PY}" rx="6" fill="{TEAL_L}"/>']
t(W - 50, PY + 41, "Evidence extraction", 30, 800, INK, "end")
_boxes = [f'<rect x="{cardx(i)}" y="{R2}" width="{CARDW}" height="{R2H}" rx="12" fill="#FFFFFF" stroke="{INK}" stroke-width="2.5"/>'
          for i in range(3)]
for i, (name, col) in enumerate(CARD_HEAD):              # colored header band with white title
    _boxes.append(f'<path d="M{cardx(i)+12},{R2} H{cardx(i)+CARDW-12} Q{cardx(i)+CARDW},{R2} {cardx(i)+CARDW},{R2+12} '
                  f'V{R2+HB} H{cardx(i)} V{R2+12} Q{cardx(i)},{R2} {cardx(i)+12},{R2} Z" fill="{col}" stroke="{INK}" stroke-width="2.5"/>')
    t(mid(i), R2 + 37, name, 22, 800, "#FFFFFF", "middle", limit=cardx(i) + CARDW - 16)
t(cx[0] + 12, PY - 18, "abstracts", 16, 600)
arrow([(cx[0], 144), (cx[0], HY - 4)])
arrow([(cx[0], HY + HH + 8), (cx[0], R2 - 5)]); t(cx[0] + 12, HY + HH + 31, "extracted links", 15, 600)
arrow([(cardx(0) + CARDW + 3, R2 + R2H / 2), (cardx(1) - 6, R2 + R2H / 2)])
arrow([(cardx(1) + CARDW + 3, R2 + R2H / 2), (cardx(2) - 6, R2 + R2H / 2)], color=TEAL_D, dash=True)

# ---------------------------------------------------------------- bottom row: network medicine -> gates
BY = PB + 62
NX, NW = M, 560
GX = 640; GW = W - M - GX
x, y = NX, BY
t(x + 24, y + 44, "Network medicine", 26, 800)
iw = NW - 48; ix = x + 24
y1 = y + 66
t(ix + 20, y1 + 34, "Pathway overlay", 20, 800)
yy = para(ix + 20, y1 + 62, "KEGG estrogen signaling (hsa04915)", 16, iw - 40)
yy = para(ix + 20, yy + 22, f"{NUM['nBranches']} branches · 5 arms · {NUM['nGenesHit']} of {NUM['nPathGenes']} genes reached", 16, iw - 40)
b1 = yy + 22 - y1
y2 = y1 + b1 + 30
t(ix + 20, y2 + 34, "Complementary pairs", 20, 800)
yy = para(ix + 20, y2 + 62, "each drug reaches a branch the other does not", 16, iw - 40)
yy = tag(ix + 20, yy + 14, "every drug · no cutoff", limit=ix + iw - 20)
b2 = yy + 18 - y2
net_inner = [(ix, y1, iw, b1), (ix, y2, iw, b2)]
net_h = y2 + b2 + 24 - y
x = GX
t(x + 24, y + 44, "Testable-combination gates", 26, 800, "#FFFFFF")
t(x + 24, y + 66, "fixed before counting", 15, 500, "#E0E7FF", limit=x + GW - 20)
ix, iw = x + 24, GW - 48
gy1 = y1 + 12
gates = [("Gate 1 · Agreement", "link reported by all 6 LLMs"), ("Gate 2 · Curated support", "link curated in PrimeKG"),
         ("Gate 3 · Testability", "both drugs FDA-approved"), ("Gate 4 · Complementarity", "on the links that pass gates 1–3")]
yy = gy1 + 36
for g_, d_ in gates:
    S.append(f'<circle cx="{ix+24}" cy="{yy-6}" r="5" fill="{BLUE}"/>')
    t(ix + 38, yy, g_, 17, 700, limit=ix + 300); t(ix + 308, yy, d_, 15, 400, GREY, limit=ix + iw - 16)
    yy += 38
S.append(f'<line x1="{ix+20}" y1="{yy-14}" x2="{ix+iw-20}" y2="{yy-14}" stroke="#D1D5DB" stroke-width="1.5"/>')
t(ix + 20, yy + 16, f"{NUM['nTestable']} testable pairs", 18, 800, BLUE, limit=ix + iw - 16)
t(ix + 20, yy + 42, "→ unordered list for expert review and testing", 16, 600, limit=ix + iw - 16)
g_inner_h = yy + 60 - gy1
inner_h = max(net_h - 66 - 24, g_inner_h)
BH = 66 + 12 + inner_h + 24
if net_h < BH:
    net_inner[1] = (net_inner[1][0], net_inner[1][1], net_inner[1][2], BY + BH - 24 - net_inner[1][1])
blocks = [f'<rect x="{NX}" y="{BY}" width="{NW}" height="{BH}" rx="6" fill="{NET}"/>',
          f'<rect x="{GX}" y="{BY}" width="{GW}" height="{BH}" rx="6" fill="{BLUE}"/>']
for (ix_, iy, iw_, ih) in net_inner:
    blocks.append(f'<rect x="{ix_}" y="{iy}" width="{iw_}" height="{ih}" rx="12" fill="#FFFFFF" stroke="{INK}" stroke-width="2.5"/>')
blocks.append(f'<rect x="{GX+24}" y="{gy1}" width="{GW-48}" height="{BY + BH - 24 - gy1}" rx="12" fill="#FFFFFF" stroke="{INK}" stroke-width="2.5"/>')
arrow([(NX + NW / 2, net_inner[0][1] + net_inner[0][3] + 3), (NX + NW / 2, net_inner[1][1] - 5)])
ey = PB + 30
arrow([(cx[1], R2 + R2H + 4), (cx[1], ey), (NX + NW / 2, ey), (NX + NW / 2, BY - 6)]); t(NX + NW / 2 + 12, BY - 14, "edges", 16, 600)
g = GX - NX - NW
arrow([(NX + NW + 5, BY + BH / 2), (GX - 7, BY + BH / 2)]); t(NX + NW + g / 2, BY + BH / 2 - 12, "pairs", 15, 600, INK, "middle")
H = int(BY + BH + 20)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default="."); a = ap.parse_args()
    bad = [c for c in CHECKS if not c[0]]
    if bad: raise SystemExit("text does not fit: " + "; ".join(f"{s!r} right edge {r:.0f} > {l:.0f}" for _, s, r, l in bad))
    head = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
            f'font-family="Inter, Helvetica, Arial, sans-serif">\n<defs>'
            f'<marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{INK}"/></marker>'
            f'<marker id="ae" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{TEAL_D}"/></marker>'
            f'</defs>\n<rect width="{W}" height="{H}" fill="#FFFFFF"/>\n')
    body = panel + blocks + _boxes + S                # backgrounds first, then cards, then text and arrows
    p = os.path.join(a.out, "fig1_redesign.svg")
    open(p, "w", encoding="utf-8").write(head + "\n".join(body) + "\n</svg>\n")
    import cairosvg                                   # PDF for the manuscript, PNG for review
    cairosvg.svg2pdf(url=p, write_to=p[:-4] + ".pdf"); cairosvg.svg2png(url=p, write_to=p[:-4] + ".png", scale=1.25)
    print(f"wrote {p}  ({W} x {H} px; printed 6.5 in wide: smallest text {MIN_PX * 468 / W:.1f} pt, figure {6.5 * H / W:.2f} in tall)")

if __name__ == "__main__":
    main()
