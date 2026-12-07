"""Simple 22x22 line icons drawn from primitives (no external assets)."""
def icon(name, x, y, c, s=22):
    k = s / 22
    def P(d): return f'<path d="{d}" fill="none" stroke="{c}" stroke-width="{1.6/k:.2f}" stroke-linecap="round" stroke-linejoin="round"/>'
    def Cc(cx, cy, r, fill="none"): return f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{fill}" stroke="{c}" stroke-width="{1.6/k:.2f}"/>'
    def R(x0, y0, w, h, r=2, fill="none"): return f'<rect x="{x0}" y="{y0}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{c}" stroke-width="{1.6/k:.2f}"/>'
    g = {
     "docs": R(6, 2, 13, 16) + R(3, 5, 13, 16, fill="#fff") + P("M6 10h7M6 13h7M6 16h5"),
     "db": P("M4 5c0-1.7 3.1-3 7-3s7 1.3 7 3v12c0 1.7-3.1 3-7 3s-7-1.3-7-3z") + P("M4 5c0 1.7 3.1 3 7 3s7-1.3 7-3M4 11c0 1.7 3.1 3 7 3s7-1.3 7-3"),
     "clip": R(4, 4, 14, 17) + R(8, 2, 6, 4, 1, "#fff") + P("M7 11l2 2 4-4M7 17h8"),
     "chip": R(5, 5, 12, 12) + R(8, 8, 6, 6, 1) + P("M9 2v3M13 2v3M9 17v3M13 17v3M2 9h3M2 13h3M17 9h3M17 13h3"),
     "graph": Cc(5, 6, 2.2) + Cc(17, 5, 2.2) + Cc(11, 12, 2.2) + Cc(5, 18, 2.2) + Cc(17, 18, 2.2) + P("M6.7 7.5l2.6 3M15.4 6.5l-2.8 4M9.5 13.6l-3 3M12.5 13.6l3 3"),
     "link": P("M9 13l4-4") + P("M10.5 6.5l1.8-1.8a3.5 3.5 0 015 5l-1.8 1.8") + P("M11.5 15.5l-1.8 1.8a3.5 3.5 0 01-5-5l1.8-1.8"),
     "netcheck": Cc(5, 5, 2) + Cc(13, 4, 2) + Cc(5, 13, 2) + P("M6.5 6.2l5 -1.2M5 7v4M6.5 12l5 -6.5") + Cc(16, 16, 5, "#fff") + P("M13.8 16l1.6 1.6 3-3"),
     "dice": R(3, 3, 16, 16, 3) + f'<circle cx="7.5" cy="7.5" r="1.3" fill="{c}"/><circle cx="14.5" cy="14.5" r="1.3" fill="{c}"/><circle cx="11" cy="11" r="1.3" fill="{c}"/>',
     "scales": P("M11 3v16M6 19h10M4 6h14") + P("M4 6l-2.5 6h5zM18 6l-2.5 6h5z"),
     "shield": P("M11 2l7 3v6c0 4.5-3 8-7 9-4-1-7-4.5-7-9V5z") + P("M8 11l2.2 2.2L14.5 9"),
     "pills": R(2, 8, 11, 6, 3) + P("M7.5 8v6") + f'<g transform="rotate(-35 15 12)">' + R(11, 9, 10, 6, 3, "#fff") + P("M16 9v6") + '</g>',
     "search": Cc(9, 9, 6) + P("M13.5 13.5L19 19"),
     "branch": Cc(4, 11, 2) + Cc(18, 4, 2) + Cc(18, 11, 2) + Cc(18, 18, 2) + P("M6 11h10M6 10l10-5.5M6 12l10 5.5"),
     "venn": Cc(8, 11, 6) + Cc(14, 11, 6),
     "merge": P("M3 5h5l5 6h6M3 17h5l5-6") + P("M16 8l3 3-3 3"),
     "rank": P("M3 19h16") + R(4, 11, 4, 8, 1) + R(9, 5, 4, 14, 1) + R(14, 14, 4, 5, 1),
     "flag": P("M5 21V3M5 4h11l-2.5 4L16 12H5"),
    }[name]
    return f'<g transform="translate({x},{y}) scale({k})">{g}</g>'
