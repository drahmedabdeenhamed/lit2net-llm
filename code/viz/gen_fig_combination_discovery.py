"""
Generate Figure 3: ER+ Combination Discovery.

This figure is intentionally table-driven. It visualizes the story captured in:
  - Table: ER+ complementary pair discovery and ClinicalTrials.gov verification

Run from the repository root:
    python3 code/viz/gen_fig_combination_discovery.py

Outputs:
    cellpress/figures/fig_combination_discovery.pdf
    cellpress/figures/fig_combination_discovery.png
"""

from __future__ import annotations

import math
import os
from pathlib import Path

# Matplotlib needs a writable cache on this workstation.
BASE = Path(__file__).resolve().parents[2]
MPL_CACHE = BASE / ".cache" / "matplotlib"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, PathPatch, Rectangle, Wedge
from matplotlib.path import Path
from matplotlib.ticker import FuncFormatter


OUT_DIR = BASE / "cellpress" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
DPI = 360


# Source: Table "ER+ complementary pair discovery and ClinicalTrials.gov verification"
N_DRUGS = 500
TOTAL_PAIRS = 124_750
COMPLEMENTARY_PAIRS = 76_617
NON_COMPLEMENTARY_PAIRS = TOTAL_PAIRS - COMPLEMENTARY_PAIRS
COMPLEMENTARITY_RATE = 100 * COMPLEMENTARY_PAIRS / TOTAL_PAIRS
NCT_VERIFIED = 72
NCT_RATE = 100 * NCT_VERIFIED / COMPLEMENTARY_PAIRS
MAX_BRANCH_UNION = 368
MAX_GENE_UNION = 13

MATCH_TIERS = [
    ("Exact", 42, 48),
    ("Substring", 27, 21),
    ("Fuzzy", 3, 3),
]

# Denominators from the ER+ pathway table, used only to contextualize maxima.
TOTAL_BRANCHES = 383
TOTAL_GENES = 63


INK = "#17212B"
MUTED = "#56616F"
GRID = "#E7EAF0"
BLUE = "#3B82F6"
CYAN = "#10B7C6"
GREEN = "#2CC36B"
GOLD = "#F2B63F"
CORAL = "#FF6B6B"
PURPLE = "#9B6BD3"
SLATE = "#667085"
LIGHT_BG = "#F7F9FC"


def fmt_int(value: int) -> str:
    return f"{value:,}"


def add_panel_label(ax, label: str, title: str) -> None:
    ax.text(
        0.0,
        1.025,
        label,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=19,
        fontweight="bold",
        color=INK,
    )
    ax.text(
        0.075,
        1.030,
        title,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=15.5,
        fontweight="bold",
        color=INK,
    )


def clean_axis(ax) -> None:
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(axis="both", length=0)


def draw_ribbon(ax, p0, p1, width0, width1, color, alpha=0.65, zorder=1):
    """Draw a smooth closed ribbon in axes coordinates."""
    x0, y0 = p0
    x1, y1 = p1
    dx = x1 - x0
    c0 = (x0 + dx * 0.46, y0)
    c1 = (x1 - dx * 0.46, y1)
    verts = [
        (x0, y0 + width0 / 2),
        (c0[0], c0[1] + width0 / 2),
        (c1[0], c1[1] + width1 / 2),
        (x1, y1 + width1 / 2),
        (x1, y1 - width1 / 2),
        (c1[0], c1[1] - width1 / 2),
        (c0[0], c0[1] - width0 / 2),
        (x0, y0 - width0 / 2),
        (x0, y0 + width0 / 2),
    ]
    codes = [
        Path.MOVETO,
        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,
        Path.LINETO,
        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,
        Path.CLOSEPOLY,
    ]
    patch = PathPatch(
        Path(verts, codes),
        transform=ax.transAxes,
        facecolor=color,
        edgecolor="none",
        alpha=alpha,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def flow_node(ax, x, y, width, height, value, label, color, value_size=18, label_size=10.5):
    xy = (x - width / 2, y - height / 2)
    ax.add_patch(
        FancyBboxPatch(
            (xy[0] + 0.008, xy[1] - 0.010),
            width,
            height,
            boxstyle=f"round,pad=0.010,rounding_size={height * 0.48}",
            transform=ax.transAxes,
            facecolor="#B9C3D0",
            edgecolor="none",
            alpha=0.20,
            zorder=4,
        )
    )
    ax.add_patch(
        FancyBboxPatch(
            xy,
            width,
            height,
            boxstyle=f"round,pad=0.010,rounding_size={height * 0.48}",
            transform=ax.transAxes,
            facecolor=color,
            edgecolor="white",
            linewidth=2.2,
            alpha=0.96,
            zorder=5,
        )
    )
    ax.text(
        x,
        y + height * 0.135,
        value,
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=value_size,
        fontweight="bold",
        color="white",
        zorder=6,
    )
    ax.text(
        x,
        y - height * 0.225,
        label,
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=label_size,
        fontweight="bold",
        color="white",
        linespacing=0.98,
        zorder=6,
    )


def stage_arrow(ax, start, end, color="#D4DAE4", lw=8.5, alpha=0.72, zorder=2):
    arrow = FancyArrowPatch(
        start,
        end,
        transform=ax.transAxes,
        arrowstyle="-|>",
        mutation_scale=18,
        linewidth=lw,
        color=color,
        alpha=alpha,
        shrinkA=0,
        shrinkB=0,
        capstyle="round",
        joinstyle="round",
        zorder=zorder,
    )
    ax.add_patch(arrow)


def small_node_cloud(ax, center, width, height):
    cx, cy = center
    colors = [PURPLE, BLUE, CYAN, GREEN, GOLD, CORAL]
    k = 0
    for row in range(7):
        y = cy - height * 0.36 + row * height * 0.12
        n = 7 + (row % 2)
        row_width = width * (0.48 + 0.05 * row)
        for col in range(n):
            x = cx - row_width / 2 + col * row_width / max(n - 1, 1)
            x += math.sin((row + 1) * (col + 2)) * width * 0.010
            yj = y + math.cos((row + 2) * (col + 1)) * height * 0.010
            ax.add_patch(
                Circle(
                    (x, yj),
                    0.0077,
                    transform=ax.transAxes,
                    facecolor=colors[k % len(colors)],
                    edgecolor="white",
                    linewidth=0.65,
                    alpha=0.82,
                    zorder=5,
                )
            )
            k += 1


def stage_frame(ax, cx, cy, width, height, edge="#D8DEE8", face="#F8FAFC"):
    x = cx - width / 2
    y = cy - height / 2
    ax.add_patch(
        FancyBboxPatch(
            (x + 0.010, y - 0.012),
            width,
            height,
            boxstyle="round,pad=0.004,rounding_size=0.020",
            transform=ax.transAxes,
            facecolor="#9AA6B7",
            edgecolor="none",
            alpha=0.13,
            zorder=2,
        )
    )
    frame = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.004,rounding_size=0.020",
        transform=ax.transAxes,
        facecolor=face,
        edgecolor=edge,
        linewidth=1.25,
        zorder=3,
    )
    ax.add_patch(frame)
    return x, y, width, height, frame


def draw_drug_library_stage(ax, cx, cy, width, height):
    x, y, width, height, _frame = stage_frame(ax, cx, cy, width, height)
    colors = [PURPLE, BLUE, CYAN, GREEN, GOLD, CORAL]
    k = 0
    for row in range(7):
        yy = y + height * (0.805 - row * 0.052)
        n = 6 + (row % 2)
        for col in range(n):
            xx = x + width * (0.185 + col * 0.126)
            xx += math.sin((row + 2) * (col + 1)) * width * 0.010
            ax.add_patch(
                Circle(
                    (xx, yy),
                    width * 0.033,
                    transform=ax.transAxes,
                    facecolor=colors[k % len(colors)],
                    edgecolor="white",
                    linewidth=0.55,
                    alpha=0.85,
                    zorder=5,
                )
            )
            k += 1

    ax.text(cx, y + height * 0.295, "500", transform=ax.transAxes, ha="center", va="center", fontsize=24.0, color=INK, fontweight="bold", zorder=6)
    ax.text(cx, y + height * 0.145, "drug\nuniverse", transform=ax.transAxes, ha="center", va="center", fontsize=10.8, color=MUTED, fontweight="bold", linespacing=0.90, zorder=6)


def draw_pair_stage(ax, cx, cy, width, height):
    x, y, width, height, _frame = stage_frame(ax, cx, cy, width, height)
    ax.text(cx, y + height * 0.800, r"$\binom{500}{2}$", transform=ax.transAxes, ha="center", va="center", fontsize=15.8, color=MUTED, fontweight="bold", zorder=6)
    pair_matrix(ax, x + width * 0.135, y + height * 0.390, width * 0.730, height * 0.270)
    ax.text(cx, y + height * 0.255, "124,750", transform=ax.transAxes, ha="center", va="center", fontsize=21.7, color=INK, fontweight="bold", zorder=6)
    ax.text(cx, y + height * 0.115, "pairwise\ncombinations", transform=ax.transAxes, ha="center", va="center", fontsize=9.8, color=MUTED, fontweight="bold", linespacing=0.90, zorder=6)


def pair_matrix(ax, x0, y0, width, height):
    verts = [
        (x0, y0),
        (x0 + width, y0),
        (x0 + width, y0 + height),
        (x0, y0),
    ]
    codes = [Path.MOVETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY]
    ax.add_patch(
        PathPatch(
            Path(verts, codes),
            transform=ax.transAxes,
            facecolor="#F8FAFC",
            edgecolor="#C9D1DE",
            linewidth=1.2,
            zorder=3,
        )
    )

    for i in range(12):
        frac = (i + 1) / 13
        ax.plot(
            [x0 + width * frac, x0 + width],
            [y0, y0 + height * (1 - frac)],
            transform=ax.transAxes,
            color="#DDE4EE",
            lw=1.0,
            alpha=0.85,
            zorder=4,
        )

    for row in range(13):
        y = y0 + height * (row + 0.75) / 14
        min_x = x0 + width * ((y - y0) / height)
        span = x0 + width - min_x
        n = max(2, 14 - row)
        for col in range(n):
            x = min_x + span * 0.085 + span * 0.830 * col / max(n - 1, 1)
            ax.add_patch(
                Circle(
                    (x, y),
                    0.0038,
                    transform=ax.transAxes,
                    facecolor=BLUE if row > 4 else "#A8B3C2",
                    edgecolor="none",
                    alpha=0.65,
                    zorder=5,
                )
            )


def draw_sieve(ax, x, y, width, height):
    stage_frame(ax, x, y, width, height)
    for i, color in enumerate([BLUE, CYAN, GREEN]):
        xx = x - width * 0.26 + i * width * 0.26
        ax.plot(
            [xx, xx],
            [y - height * 0.31, y + height * 0.31],
            transform=ax.transAxes,
            color=color,
            lw=3.4,
            alpha=0.75,
            solid_capstyle="round",
            zorder=5,
        )
        for j in range(4):
            yy = y - height * 0.225 + j * height * 0.15
            ax.add_patch(
                Circle(
                    (xx, yy),
                    0.010,
                    transform=ax.transAxes,
                    facecolor="white",
                    edgecolor=color,
                    linewidth=1.25,
                    alpha=0.92,
                    zorder=6,
                )
            )


def draw_candidate_stack(ax, x, y, width, height):
    retained = COMPLEMENTARY_PAIRS / TOTAL_PAIRS
    retained_h = height * retained
    rejected_h = height - retained_h

    shadow = FancyBboxPatch(
        (x + 0.010, y - 0.012),
        width,
        height,
        boxstyle="round,pad=0.004,rounding_size=0.018",
        transform=ax.transAxes,
        facecolor="#AEB8C6",
        edgecolor="none",
        alpha=0.16,
        zorder=2,
    )
    ax.add_patch(shadow)
    clip = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.004,rounding_size=0.018",
        transform=ax.transAxes,
        facecolor="none",
        edgecolor="#D5DCE7",
        linewidth=1.0,
        zorder=6,
    )
    ax.add_patch(clip)

    rejected_rect = Rectangle((x, y), width, rejected_h, transform=ax.transAxes, facecolor="#B7C0CD", edgecolor="none", alpha=0.72, zorder=3)
    retained_rect = Rectangle((x, y + rejected_h), width, retained_h, transform=ax.transAxes, facecolor=BLUE, edgecolor="none", alpha=0.92, zorder=3)
    for rect in (rejected_rect, retained_rect):
        rect.set_clip_path(clip)
        ax.add_patch(rect)

    ax.plot([x, x + width], [y + rejected_h, y + rejected_h], transform=ax.transAxes, color="white", lw=1.4, zorder=7)

    for i in range(9):
        yy = y + height * (0.14 + i * 0.080)
        ax.plot([x + width * 0.090, x + width * 0.910], [yy, yy], transform=ax.transAxes, color="white", lw=0.9, alpha=0.22, zorder=5)

    ax.text(x + width / 2, y + rejected_h + retained_h * 0.665, "76,617", transform=ax.transAxes, ha="center", va="center", fontsize=22.5, color="white", fontweight="bold", zorder=8)
    ax.text(x + width / 2, y + rejected_h + retained_h * 0.325, "complementary\ncandidates", transform=ax.transAxes, ha="center", va="center", fontsize=10.6, color="white", fontweight="bold", linespacing=0.92, zorder=8)
    ax.text(x + width / 2, y + rejected_h * 0.675, "48,133", transform=ax.transAxes, ha="center", va="center", fontsize=14.2, color="white", fontweight="bold", zorder=8)
    ax.text(x + width / 2, y + rejected_h * 0.285, "excluded", transform=ax.transAxes, ha="center", va="center", fontsize=9.6, color="white", fontweight="bold", zorder=8)

    ax.text(x + width * 0.50, y + height + 0.048, f"{COMPLEMENTARITY_RATE:.1f}% retained", transform=ax.transAxes, ha="center", va="center", fontsize=13.0, color=BLUE, fontweight="bold")
    ax.text(x + width * 0.50, y - 0.055, "38.6% non-complementary", transform=ax.transAxes, ha="center", va="center", fontsize=9.7, color=MUTED, fontweight="bold")


def draw_nct_evidence(ax, center):
    cx, cy = center
    width, height = 0.150, 0.560
    x = cx - width / 2
    y = cy - height / 2
    top_h = height * 0.610

    ax.add_patch(
        FancyBboxPatch(
            (x + 0.010, y - 0.012),
            width,
            height,
            boxstyle="round,pad=0.004,rounding_size=0.020",
            transform=ax.transAxes,
            facecolor="#9AA6B7",
            edgecolor="none",
            alpha=0.15,
            zorder=2,
        )
    )
    frame = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.004,rounding_size=0.020",
        transform=ax.transAxes,
        facecolor="none",
        edgecolor="#B7E4C7",
        linewidth=1.35,
        zorder=7,
    )
    ax.add_patch(frame)

    top_rect = Rectangle((x, y + height - top_h), width, top_h, transform=ax.transAxes, facecolor=GREEN, edgecolor="none", alpha=0.96, zorder=3)
    bottom_rect = Rectangle((x, y), width, height - top_h, transform=ax.transAxes, facecolor="#ECFDF3", edgecolor="none", alpha=0.98, zorder=3)
    for rect in (top_rect, bottom_rect):
        rect.set_clip_path(frame)
        ax.add_patch(rect)

    ax.plot([x, x + width], [y + height - top_h, y + height - top_h], transform=ax.transAxes, color="white", lw=1.5, alpha=0.92, zorder=8)
    for i in range(3):
        yy = y + height - top_h + top_h * (0.24 + i * 0.19)
        ax.plot([x + width * 0.18, x + width * 0.82], [yy, yy], transform=ax.transAxes, color="white", lw=0.95, alpha=0.25, zorder=4)

    ax.text(cx, y + height - top_h * 0.565, "72", transform=ax.transAxes, ha="center", va="center", fontsize=26.5, color="white", fontweight="bold", zorder=9)
    ax.text(cx, y + (height - top_h) * 0.515, "NCT\nverified", transform=ax.transAxes, ha="center", va="center", fontsize=10.4, color=GREEN, fontweight="bold", linespacing=0.95, zorder=9)

    check_center = (x + width * 0.820, y + height - top_h * 0.260)
    ax.add_patch(Circle(check_center, 0.021, transform=ax.transAxes, facecolor="white", edgecolor=GREEN, linewidth=1.3, zorder=10))
    check = Path(
        [
            (check_center[0] - 0.010, check_center[1] + 0.000),
            (check_center[0] - 0.003, check_center[1] - 0.008),
            (check_center[0] + 0.012, check_center[1] + 0.010),
        ],
        [Path.MOVETO, Path.LINETO, Path.LINETO],
    )
    ax.add_patch(PathPatch(check, transform=ax.transAxes, facecolor="none", edgecolor=GREEN, linewidth=1.8, capstyle="round", joinstyle="round", zorder=11))


def panel_a(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    add_panel_label(ax, "A", "Candidate enumeration and NCT verification")

    y_mid = 0.555
    stage_w = 0.150
    stage_h = 0.560
    x_drugs, x_pairs, x_sieve, x_candidates, x_nct = [0.080 + i * 0.20875 for i in range(5)]

    arrow_color = "#CBD5E1"
    arrow_pad = 0.006
    for left, right in zip([x_drugs, x_pairs, x_sieve, x_candidates], [x_pairs, x_sieve, x_candidates, x_nct]):
        stage_arrow(
            ax,
            (left + stage_w / 2 + arrow_pad, y_mid),
            (right - stage_w / 2 - arrow_pad, y_mid),
            arrow_color,
            7.7,
            0.72,
        )

    draw_drug_library_stage(ax, x_drugs, y_mid, stage_w, stage_h)
    draw_pair_stage(ax, x_pairs, y_mid, stage_w, stage_h)

    draw_sieve(ax, x_sieve, y_mid, stage_w, stage_h)
    ax.text(x_sieve, 0.935, "ER+ branch\ncomplementarity", transform=ax.transAxes, ha="center", va="center", fontsize=11.8, color=INK, fontweight="bold", linespacing=0.95)
    ax.text(x_sieve, 0.176, "sieve", transform=ax.transAxes, ha="center", va="center", fontsize=11.0, color=MUTED, fontweight="bold")

    draw_candidate_stack(ax, x_candidates - stage_w / 2, 0.275, stage_w, stage_h)

    draw_nct_evidence(ax, (x_nct, y_mid))
    ax.text(x_nct, 0.210, f"72/76,617 ({NCT_RATE:.2f}%)", transform=ax.transAxes, ha="center", va="center", fontsize=10.7, color=MUTED, fontweight="bold")


def panel_b(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    add_panel_label(ax, "B", "Mutual branch complementarity criterion")

    center_a = (0.345, 0.620)
    center_b = (0.655, 0.620)
    r = 0.305

    ax.add_patch(Circle(center_a, r, transform=ax.transAxes, facecolor="#DBEAFE", edgecolor=BLUE, linewidth=2.2, alpha=0.90, zorder=1))
    ax.add_patch(Circle(center_b, r, transform=ax.transAxes, facecolor="#FFE4E6", edgecolor=CORAL, linewidth=2.2, alpha=0.82, zorder=2))
    ax.add_patch(Circle((0.500, 0.620), 0.150, transform=ax.transAxes, facecolor="#F8FAFC", edgecolor="#D3DAE4", linewidth=1.2, alpha=0.92, zorder=3))

    # Small branch ticks around each drug coverage set give the panel a network/pathway feel.
    for cx, cy, color, start, stop in [
        (*center_a, BLUE, 130, 322),
        (*center_b, CORAL, -142, 50),
    ]:
        for angle in [start + i * (stop - start) / 8 for i in range(9)]:
            rad = math.radians(angle)
            x0 = cx + math.cos(rad) * (r + 0.014)
            y0 = cy + math.sin(rad) * (r + 0.014)
            x1 = cx + math.cos(rad) * (r + 0.045)
            y1 = cy + math.sin(rad) * (r + 0.045)
            ax.plot([x0, x1], [y0, y1], transform=ax.transAxes, color=color, lw=2.7, alpha=0.72, solid_capstyle="round", zorder=4)

    ax.text(0.270, 0.620, "Drug A\nunique\nbranches", transform=ax.transAxes, ha="center", va="center", fontsize=13.8, color=INK, fontweight="bold", linespacing=0.95, zorder=5)
    ax.text(0.500, 0.620, "shared", transform=ax.transAxes, ha="center", va="center", fontsize=13.4, color=INK, fontweight="bold", zorder=5)
    ax.text(0.730, 0.620, "Drug B\nunique\nbranches", transform=ax.transAxes, ha="center", va="center", fontsize=13.8, color=INK, fontweight="bold", linespacing=0.95, zorder=5)

    ax.text(
        0.500,
        0.145,
        r"$\mathcal{B}_A \setminus \mathcal{B}_B \ne \emptyset$"
        "\n"
        r"$\mathcal{B}_B \setminus \mathcal{B}_A \ne \emptyset$",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=16.8,
        color=INK,
        fontweight="bold",
        linespacing=1.35,
    )
    ax.text(
        0.500,
        0.030,
        "both drugs must contribute nonredundant ER+ branch coverage",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=11.0,
        color=MUTED,
        fontweight="bold",
    )


def gauge(ax, y, value, total, label, color, height=0.105):
    frac = value / total
    x0, x1 = 0.165, 0.775
    h = height
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, transform=ax.transAxes, facecolor="#E7EAF0", edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((x0, y - h / 2), (x1 - x0) * frac, h, transform=ax.transAxes, facecolor=color, edgecolor="none", alpha=0.92, zorder=2))
    ax.text(0.030, y, label, transform=ax.transAxes, ha="left", va="center", fontsize=12.2, color=INK, fontweight="bold")
    ax.text(x0 + (x1 - x0) * frac - 0.012, y, f"{value}", transform=ax.transAxes, ha="right", va="center", fontsize=15.0, color="white", fontweight="bold", zorder=3)
    stat_label = f"{value}/{total}\n({frac*100:.1f}%)"
    ax.text(x1 + 0.025, y, stat_label, transform=ax.transAxes, ha="left", va="center", fontsize=10.5, color=MUTED, fontweight="bold", linespacing=0.95)


def panel_c(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    add_panel_label(ax, "C", "Maximum union coverage")

    gauge(ax, 0.785, MAX_GENE_UNION, TOTAL_GENES, "Genes", PURPLE, height=0.400)
    gauge(ax, 0.310, MAX_BRANCH_UNION, TOTAL_BRANCHES, "Branches", BLUE, height=0.400)

    ax.text(
        0.500,
        0.010,
        "maximum pair-level union observed among the 76,617 complementary candidates",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=11.2,
        color=MUTED,
        fontweight="bold",
    )


def panel_d(ax):
    add_panel_label(ax, "D", "NCT match-tier resolution")
    tiers = [t[0] for t in MATCH_TIERS]
    drug_a = [t[1] for t in MATCH_TIERS]
    drug_b = [t[2] for t in MATCH_TIERS]
    x = [0.00, 0.74, 1.48]
    w = 0.33

    bars_a = ax.bar([i - w / 2 for i in x], drug_a, width=w, color=BLUE, alpha=0.92, label="Drug A", edgecolor="white", linewidth=1.0)
    bars_b = ax.bar([i + w / 2 for i in x], drug_b, width=w, color=CORAL, alpha=0.88, label="Drug B", edgecolor="white", linewidth=1.0)
    for bars in (bars_a, bars_b):
        for bar in bars:
            val = int(bar.get_height())
            if val >= 40:
                ax.text(bar.get_x() + bar.get_width() / 2, val - 1.2, f"{val}", ha="center", va="top", fontsize=11.8, color="white", fontweight="bold")
            else:
                ax.text(bar.get_x() + bar.get_width() / 2, val + 1.3, f"{val}", ha="center", va="bottom", fontsize=11.8, color=INK, fontweight="bold")

    ax.text(
        0.980,
        0.890,
        "72 verified pairs\nfrom 76,617 candidates",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=11.2,
        color=GREEN,
        fontweight="bold",
        linespacing=1.0,
    )
    ax.set_xticks(x)
    ax.set_xticklabels(tiers, fontsize=11.5)
    ax.set_xlim(-0.45, 2.20)
    ax.set_ylim(0, 53)
    ax.set_ylabel("")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _pos: f"{y:.0f}"))
    ax.grid(axis="y", color=GRID, linewidth=1.0)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", bbox_to_anchor=(0.015, 0.995), frameon=False, fontsize=10.6, ncol=2, borderaxespad=0.0)
    clean_axis(ax)


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "axes.titleweight": "bold",
            "axes.labelcolor": MUTED,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )

    fig = plt.figure(figsize=(15.6, 9.2), constrained_layout=False)
    gs = fig.add_gridspec(
        2,
        2,
        height_ratios=[0.95, 1.05],
        left=0.045,
        right=0.975,
        bottom=0.070,
        top=0.900,
        wspace=0.165,
        hspace=0.320,
    )

    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    panel_a(ax_a)
    panel_b(ax_b)

    # Split the lower-right area into two compact axes with shared visual style.
    bbox = gs[1, 1].get_position(fig)
    ax_c.remove()
    ax_c = fig.add_axes([bbox.x0, bbox.y0 + bbox.height * 0.900, bbox.width, bbox.height * 0.390])
    ax_d = fig.add_axes([bbox.x0, bbox.y0, bbox.width, bbox.height * 0.735])
    panel_c(ax_c)
    panel_d(ax_d)

    fig.suptitle(
        "ER+ combination discovery and clinical-trial verification",
        fontsize=21,
        fontweight="bold",
        color=INK,
        y=0.970,
        ha="center",
    )

    for ext in ("pdf", "png"):
        out = OUT_DIR / f"fig_combination_discovery.{ext}"
        fig.savefig(out, bbox_inches="tight", dpi=DPI if ext == "png" else None, pad_inches=0.18)
        print(f"saved {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
