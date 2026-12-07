from icons import icon
"""Lit2Net architecture figure on a strict grid. Facts from Methods / Algorithm 1 / numbers.tex."""
W, H = 2235, 975
LLM = ("#EEF0FF", "#5B5BD6"); RULE = ("#F3F4F6", "#475569"); GATE = ("#FFF4E5", "#D97706")
DATA = ("#FFFFFF", "#111827"); VAL = ("#ECFDF3", "#16A34A"); EVAL = "#0F766E"
INK, MUTED, GREY = "#111827", "#4B5563", "#6B7280"

# grid
IN_X, IN_W = 30, 200
CW = 230
C = {1: 280, 2: 620, 3: 960, 4: 1300}
GAP = {12: 565, 23: 905, 34: 1245}
NM_X, NM_W = 1610, 230
PR_X, PR_W = 1966, 220
ROW = {"A": (85, 140), "V": (300, 140), "B": (505, 115), "C": (700, 140)}
S = 40
def top(r): return ROW[r][0]
def bot(r): return ROW[r][0] + ROW[r][1]
def mid(r): return ROW[r][0] + ROW[r][1] / 2

out = []
add = out.append

def box(x, y, w, h, style, title, lines=(), ts=16.5, ls=13.5, ic=None):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="{style[0]}" stroke="{style[1]}" stroke-width="2.4"/>')
    if ic: add(icon(ic, x + 11, y + 10, style[1] if style[1] != "#111827" else "#374151", 21))
    tx = x + (39 if ic else 12)
    ty = y + 27
    for t in ([title] if isinstance(title, str) else title):
        add(f'<text x="{tx}" y="{ty}" font-size="{ts}" font-weight="600" fill="{INK}">{t}</text>'); ty += ts + 3
    ty += 2
    for ln in lines:
        add(f'<text x="{x+12}" y="{ty}" font-size="{ls}" fill="{MUTED}">{ln}</text>'); ty += ls + 5
    return ty

def cell(col, row, style, title, lines=(), **kw):
    return box(C[col], top(row), CW, ROW[row][1], style, title, lines, **kw)

def chips(x, y, w, names, cols=2):
    cw = (w - 24 - (cols - 1) * 6) / cols
    for i, n in enumerate(names):
        cx = x + 12 + (i % cols) * (cw + 6); cy = y + (i // cols) * 26
        add(f'<rect x="{cx}" y="{cy}" width="{cw}" height="22" rx="11" fill="#FFFFFF" stroke="{LLM[1]}" stroke-width="1.2"/>')
        add(f'<text x="{cx+cw/2}" y="{cy+15.5}" font-size="11" text-anchor="middle" fill="{INK}">{n}</text>')

def gate(cx, cy, l1, l2):
    s = S
    add(f'<polygon points="{cx},{cy-s} {cx+s},{cy} {cx},{cy+s} {cx-s},{cy}" fill="{GATE[0]}" stroke="{GATE[1]}" stroke-width="2.4"/>')
    add(f'<text x="{cx}" y="{cy-1}" font-size="13" font-weight="700" text-anchor="middle" fill="{GATE[1]}">{l1}</text>')
    add(f'<text x="{cx}" y="{cy+14}" font-size="11.5" text-anchor="middle" fill="{GATE[1]}">{l2}</text>')

def arrow(pts, color=GREY, dash=False):
    p = " ".join(f"{x},{y}" for x, y in pts)
    d = ' stroke-dasharray="6 4"' if dash else ''
    mk = {GREY: "ah", EVAL: "ahe", VAL[1]: "ahv"}[color]
    add(f'<polyline points="{p}" fill="none" stroke="{color}" stroke-width="1.6"{d} marker-end="url(#{mk})"/>')

def label(x, y, t, color=MUTED, anchor="middle"):
    add(f'<text x="{x}" y="{y}" font-size="12.5" font-style="italic" text-anchor="{anchor}" fill="{color}">{t}</text>')

def group(x, y, w, h, name, stroke, fill, tcol=None, dash=False, tdx=14):
    d = ' stroke-dasharray="5 4"' if dash else ''
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="14" fill="{fill}" stroke="{stroke}" stroke-width="1.3"{d}/>')
    tw = len(name) * 8.4 + 22
    add(f'<rect x="{x+tdx}" y="{y-12}" width="{tw}" height="24" rx="12" fill="#FFFFFF" stroke="{stroke}" stroke-width="1.3"/>')
    add(f'<text x="{x+tdx+tw/2}" y="{y+5}" font-size="12.5" font-weight="700" letter-spacing="0.5" text-anchor="middle" fill="{tcol or stroke}">{name}</text>')

add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Inter, Helvetica, Arial, sans-serif">')
add('<defs>')
for mid_, col in (("ah", GREY), ("ahe", EVAL), ("ahv", VAL[1])):
    add(f'<marker id="{mid_}" viewBox="0 0 10 10" refX="10" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{col}"/></marker>')
add('</defs>')
add(f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>')

# ---------- groups ----------
GB = 854  # common bottom of tall groups
group(18, 71, 224, GB - 71, "INPUTS", "#9CA3AF", "#FBFBFC", "#374151")
group(266, 71, 1278, 168, "A · BULK LITERATURE EXTRACTION", LLM[1], "#F8F8FF")
group(C[2] - 14 - (C[2] - C[1]) / 2, 286, 938, 168, "MAPPING VALIDATION", VAL[1], VAL[0], dash=True, tdx=760)
group(266, 491, 598, 143, "B · TRIAL EXTRACTION", LLM[1], "#F8F8FF")
group(266, 686, 938, 168, "C · TRIAL-GUIDED RETRIEVAL-AUGMENTED EXTRACTION", LLM[1], "#F8F8FF", tdx=520)
group(1596, 71, 258, GB - 71, "NETWORK MEDICINE", GREY, "#FBFBFC", "#374151")
group(PR_X - 18, 71, PR_W + 52, GB - 71, "PRIORITIZATION", INK, "#FAFAFF", INK)
group(((C[2] + CW + 14) + 1596) / 2 - CW / 2 - 14, top("B") - 14, CW + 28, ROW["B"][1] + 28, "EVALUATION ONLY", EVAL, "#F0FDFA", dash=True)

# ---------- inputs ----------
box(IN_X, top("A"), IN_W, ROW["A"][1], DATA, "PubMed", ["MEDLINE records with", "an abstract:", "587,256"], ic="docs")
box(IN_X, top("V"), IN_W, ROW["V"][1], DATA, "Curated references", ["ChEBI (release 257)", "HGNC", "KEGG hsa04915 (KGML)"], ic="db")
box(IN_X, top("B"), IN_W, ROW["B"][1], DATA, "ClinicalTrials.gov", ["2,496 trial", "descriptions"], ic="clip")
box(IN_X, top("C"), IN_W, ROW["C"][1], DATA, "ER+ breast cancer", ["abstracts: 10,000", "(PubMed export)"], ic="docs")

# ---------- row A ----------
cell(1, "A", LLM, "Six open-weight LLMs", ["prompt P4 · strict JSON"], ic="chip")
chips(C[1], top("A") + 60, CW, ["Llama-3.1-8B", "Qwen-2.5-7B", "Gemma-2-9B", "Gemma-2B", "Mistral-7B v0.2", "Mistral-7B v0.3"])
cell(2, "A", DATA, "Per-model graphs", ["one drug→target graph per LLM"], ic="graph")
for i in range(6):
    add(icon("graph", C[2] + 36 + (i % 3) * 66, top("A") + 64 + (i // 3) * 34, LLM[1], 26))
cell(3, "A", RULE, "Name mapping", ["rule-based", "drugs → ChEBI", "targets → HGNC"], ic="link")
gate(GAP[34], mid("A"), "≥2 of 6", "LLMs")
cell(4, "A", DATA, "Consensus network", ["G*", "760,743", "drug–target edges"], ic="netcheck")
y = mid("A")
arrow([(IN_X + IN_W, y), (C[1] - 2, y)])
arrow([(C[1] + CW, y), (C[2] - 2, y)])
arrow([(C[2] + CW, y), (C[3] - 2, y)])
arrow([(C[3] + CW, y), (GAP[34] - S - 2, y)])
arrow([(GAP[34] + S, y), (C[4] - 2, y)])

# references feed
mx, kx = C[3] + CW / 2, NM_X + NM_W - 40
add(f'<polyline points="{IN_X+IN_W},{mid("V")} 254,{mid("V")} 254,42 {kx},42" fill="none" stroke="{GREY}" stroke-width="1.6"/>')
arrow([(mx, 42), (mx, top("A") - 2)])
arrow([(kx, 42), (kx, top("A") - 2)])
label(mx - 10, 36, "ChEBI · HGNC", anchor="end")
label(kx - 10, 36, "KEGG", anchor="end")

# ---------- row V (validation), centered under route A ----------
VD = -(C[2] - C[1]) / 2
V2, V3, V4, VG = C[2] + VD, C[3] + VD, C[4] + VD, GAP[34] + VD
box(V2, top("V"), CW, ROW["V"][1], RULE, "Random samples", ["200 drug names", "200 target names", "(changed spellings)"], ic="dice")
box(V3, top("V"), CW, ROW["V"][1], LLM, "Three judge LLMs", ["prompt P6 · never guess"], ic="scales")
chips(V3, top("V") + 60, CW, ["gpt-oss-120b", "GLM-5.3", "Kimi-K2.7"])
gate(VG, mid("V"), "vote", "3 judges")
box(V4, top("V"), CW, ROW["V"][1], DATA, "Validated mapping", ["unanimous vote: final", "split vote: Claude adjudicates", "after rule fixes:", "91.0% drugs · 94.0% targets"], ls=13, ic="shield")
y = mid("V")
arrow([(V2 + CW, y), (V3 - 2, y)])
arrow([(V3 + CW, y), (VG - S - 2, y)])
arrow([(VG + S, y), (V4 - 2, y)])
sx = C[3] + 50
arrow([(sx, bot("A")), (sx, 256), (V2 + CW / 2, 256), (V2 + CW / 2, top("V") - 2)], color=VAL[1])
label((sx + V2 + CW / 2) / 2, 251, "sample", VAL[1])
fx = C[3] + CW - 30
arrow([(VG, mid("V") - S), (VG, 268), (fx, 268), (fx, bot("A") + 2)], color=VAL[1])
label((VG + fx) / 2 + 2, 263, "rules corrected", VAL[1])

# ---------- row B ----------
cell(1, "B", LLM, "Phi-3.5-mini-instruct", ["prompts P1–P3", "zero-shot and few-shot"], ic="chip")
gate(GAP[12], mid("B"), "≥2 of 3", "prompts")
cell(2, "B", DATA, "Trial combinations", ["mapped to ChEBI", "→ queries for route C", "→ trial precedent"], ic="pills")
y = mid("B")
arrow([(IN_X + IN_W, y), (C[1] - 2, y)])
arrow([(C[1] + CW, y), (GAP[12] - S - 2, y)])
arrow([(GAP[12] + S, y), (C[2] - 2, y)])

# ---------- row C ----------
cell(1, "C", RULE, "BioBERT retrieval", ["top 3 similar abstracts", "per trial combination"], ic="search")
cell(2, "C", LLM, "Five open-weight LLMs", ["prompt P5"], ic="chip")
chips(C[2], top("C") + 60, CW, ["Phi-4", "Aya-Expanse-32B", "Gemma-3-27B", "Mistral-7B", "Qwen-2.5-32B"])
gate(GAP[23], mid("C"), "≥2 of 5", "LLMs")
cell(3, "C", DATA, "RAG consensus", ["drug–protein pairs", "→ RAG support", "→ cross-method agreement"], ic="graph")
y = mid("C")
arrow([(IN_X + IN_W, y), (C[1] - 2, y)])
arrow([(C[1] + CW, y), (C[2] - 2, y)])
arrow([(C[2] + CW, y), (GAP[23] - S - 2, y)])
arrow([(GAP[23] + S, y), (C[3] - 2, y)])
qx = C[2] + CW / 2
arrow([(qx, bot("B")), (qx, 660), (C[1] + CW / 2, 660), (C[1] + CW / 2, top("C") - 2)])
label((qx + C[1] + CW / 2) / 2, 654, "query: drug names")

# ---------- network medicine ----------
box(NM_X, top("A"), NM_W, ROW["A"][1], RULE, "Pathway overlay", ["KEGG estrogen signaling", "383 branches · 5 arms", "35 of 63 genes reached"], ts=16, ic="branch")
PY = 392
box(NM_X, PY, NM_W, 140, RULE, "Complementary pairs", ["each drug reaches a", "branch the other does not", "81,207 of 124,750"], ts=16, ic="venn")
box(NM_X, top("C"), NM_W, ROW["C"][1], RULE, "Cross-method agreement", ["RAG vs bulk network", "odds ratio 10.9"], ts=14.5, ic="merge")
arrow([(C[4] + CW, mid("A")), (NM_X - 2, mid("A"))])
arrow([(NM_X + NM_W / 2, bot("A")), (NM_X + NM_W / 2, PY - 2)])
arrow([(C[3] + CW, mid("C")), (NM_X - 2, mid("C"))])
arrow([(C[4] + CW, bot("A") - 20), (1568, bot("A") - 20), (1568, mid("C") - 25), (NM_X - 2, mid("C") - 25)])

# ---------- prioritization ----------
add(icon("rank", PR_X, top("A") + 2, INK, 26))
add(f'<text x="{PR_X+34}" y="{top("A")+22}" font-size="21" font-weight="700" fill="{INK}">ComboRank</text>')
add(f'<text x="{PR_X}" y="{top("A")+44}" font-size="13" fill="{MUTED}">rule-based · 4 evidence dimensions</text>')
dims = [("Pathway coverage", 175), ("LLM consensus", 225), ("Cross-method agreement", 275), ("RAG support", 325)]
for t, yy in dims:
    add(f'<rect x="{PR_X}" y="{yy-16}" width="{PR_W}" height="32" rx="7" fill="#FFFFFF" stroke="{GREY}"/>')
    add(f'<text x="{PR_X+12}" y="{yy+5}" font-size="13.5" fill="{INK}">{t}</text>')
B1, B2, B3 = 1882, 1902, 1922
arrow([(NM_X + NM_W, PY + 70), (B1, PY + 70), (B1, 175), (PR_X - 2, 175)])
arrow([(B1, 225), (PR_X - 2, 225)])
arrow([(NM_X + NM_W, mid("C")), (B2, mid("C")), (B2, 275), (PR_X - 2, 275)])
rx = 1460
arrow([(rx, mid("C")), (rx, GB + 18), (B3, GB + 18), (B3, 325), (PR_X - 2, 325)])
bx = PR_X + PR_W + 16
add(f'<polyline points="{PR_X+PR_W},175 {bx},175 {bx},325 {PR_X+PR_W},325" fill="none" stroke="{GREY}" stroke-width="1.6"/>')
for yy in (225, 275):
    add(f'<line x1="{PR_X+PR_W}" y1="{yy}" x2="{bx}" y2="{yy}" stroke="{GREY}" stroke-width="1.6"/>')
cx_, cy_ = PR_X + PR_W / 2, 450
arrow([(bx, 325), (bx, cy_), (cx_ + 40, cy_)])
add(f'<circle cx="{cx_}" cy="{cy_}" r="38" fill="{LLM[0]}" stroke="{GREY}" stroke-width="1.6"/>')
add(f'<text x="{cx_}" y="{cy_+6}" font-size="16" font-weight="700" text-anchor="middle" fill="{INK}">RRA</text>')
add(f'<text x="{cx_}" y="{cy_+60}" font-size="13" text-anchor="middle" fill="{MUTED}">robust rank aggregation</text>')
arrow([(cx_, cy_ + 68), (cx_, cy_ + 88)])
for i, w in enumerate([170, 150, 130, 110, 90]):
    add(f'<rect x="{PR_X+8}" y="{cy_+98+i*14}" width="{w+20}" height="8" rx="4" fill="{"#5B5BD6" if i < 2 else "#D1D5DB"}"/>')
add(f'<text x="{cx_}" y="{cy_+195}" font-size="16" font-weight="600" text-anchor="middle" fill="{INK}">Ranked pairs</text>')
add(f'<text x="{cx_}" y="{cy_+215}" font-size="13.5" text-anchor="middle" fill="{MUTED}">for expert review</text>')

# ---------- evaluation ----------
EX = ((C[2] + CW + 14) + 1596) / 2 - CW / 2
add(icon("flag", EX + 10, top("B") + 10, EVAL, 21))
add(f'<text x="{EX+38}" y="{top("B")+27}" font-size="16" font-weight="700" fill="{EVAL}">Trial precedent</text>')
for i, t in enumerate(["94 complementary pairs with", "trial precedent: benchmark", "for the ranking, not a", "ranking input"]):
    add(f'<text x="{EX+12}" y="{top("B")+52+i*18.5}" font-size="13.5" fill="{INK}">{t}</text>')
arrow([(C[2] + CW, mid("B")), (EX - 15, mid("B"))], color=EVAL, dash=True)
label((C[2] + CW + EX - 16) / 2, mid("B") - 7, "trial precedent", EVAL)
ex_c = EX + CW / 2
arrow([(cx_, cy_ + 225), (cx_, GB + 40), (ex_c, GB + 40), (ex_c, bot("B") + 15)], color=EVAL, dash=True)
label((ex_c + cx_) / 2 + 120, GB + 34, "ranking evaluated against trial precedent", EVAL)

# ---------- legend ----------
_leg = ["LLM step", "Rule-based step", "Consensus or vote gate", "Data or data product", "Validation", "Evaluation only"]
_tot = sum(64 + len(t) * 8 for t in _leg) - 34
lx, ly = (W - _tot) / 2, 940
for kind, st, t in [("r", LLM, "LLM step"), ("r", RULE, "Rule-based step"), ("g", GATE, "Consensus or vote gate"),
                    ("r", DATA, "Data or data product"), ("d", VAL, "Validation"), ("d", ("#F0FDFA", EVAL), "Evaluation only")]:
    if kind == "g":
        add(f'<polygon points="{lx+11},{ly-11} {lx+22},{ly} {lx+11},{ly+11} {lx},{ly}" fill="{st[0]}" stroke="{st[1]}" stroke-width="1.5"/>')
    else:
        d = ' stroke-dasharray="4 3"' if kind == "d" else ''
        add(f'<rect x="{lx}" y="{ly-9}" width="22" height="18" rx="4" fill="{st[0]}" stroke="{st[1]}" stroke-width="1.5"{d}/>')
    add(f'<text x="{lx+30}" y="{ly+4}" font-size="14" fill="{INK}">{t}</text>')
    lx += 64 + len(t) * 8
add('</svg>')
open("lit2net_architecture.svg", "w").write("\n".join(out))
print("ok")
