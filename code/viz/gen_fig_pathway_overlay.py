"""
Generate an ER+ Pathway Overlay multi-panel figure.

This figure is intentionally table-driven. It visualizes the story captured in:
  - Table: ER+ estrogen signaling pathway arm structure
  - Table: ER+ pathway overlay output
  - Table: Top ten drugs by ER+ branch coverage

Run from the repository root:
    python3 code/viz/gen_fig_pathway_overlay.py

Outputs:
    cellpress/figures/fig_pathway_overlay.pdf
    cellpress/figures/fig_pathway_overlay.png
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
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, PathPatch, Rectangle, Wedge
from matplotlib.path import Path
from matplotlib.ticker import FuncFormatter


OUT_DIR = BASE / "cellpress" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
DPI = 360


# Source: Table "ER+ estrogen signaling pathway arm structure"
PATHWAY_ARMS = [
    ("Genomic/Nuclear", 324, "ESR1, NCOA2, PGR, RARA, BCL2"),
    ("EGFR/MAPK", 33, "EGFR, HRAS, RAF1, MAPK1, GRB2, SRC"),
    ("PKA/cAMP", 16, "ADCY1, PRKACA, CREB3, GNAS, GPER1"),
    ("PI3K/AKT", 4, "AKT3, NOS3"),
    ("PLCbeta/PKC", 3, "GNAQ, PLCB1, PRKCD, ITPR1"),
    ("Other", 3, "GABBR1, GNAI1, OPRM1"),
]
TOTAL_BRANCHES = 383
PATHWAY_GENES = 63
PATHWAY_RELATIONS = 68


# Source: Table "ER+ pathway overlay output"
OVERLAY = {
    "triples": 947_085,
    "unique_drugs": 7_607,
    "drug_target_pairs": 8_335,
    "genes_hit": 35,
    "genes_total": 63,
    "branches_hit": 383,
    "branches_total": 383,
    "consensus_edges": 760_743,
}


# Source: Table "Top ten drugs by ER+ branch coverage"
TOP_DRUGS = [
    ("Tamoxifen", 359, 8),
    ("Resveratrol", 352, 9),
    ("erlotinib", 349, 9),
    ("Regorafenib", 348, 6),
    ("genistein", 348, 5),
    ("Quercetin", 347, 8),
    ("Metformin", 347, 8),
    ("Daidzein", 347, 6),
    ("Matairesinol", 347, 4),
    ("gallocatechin", 344, 3),
]


INK = "#17212B"
MUTED = "#56616F"
GRID = "#E7EAF0"
BLUE = "#2563A6"
CYAN = "#0797A5"
GREEN = "#239465"
GOLD = "#D29D2A"
CORAL = "#D65F5F"
PURPLE = "#7A5AA6"
SLATE = "#495465"
LIGHT_BG = "#F7F9FC"


ARM_COLORS = {
    "Genomic/Nuclear": "#3B82F6",
    "EGFR/MAPK": "#FF6B6B",
    "PKA/cAMP": "#10B7C6",
    "PI3K/AKT": "#2CC36B",
    "PLCbeta/PKC": "#F2B63F",
    "Other": "#9B6BD3",
}


def fmt_int(value: float, _pos: int | None = None) -> str:
    if value >= 1_000_000:
        return f"{value / 1_000_000:.1f}M"
    if value >= 1_000:
        return f"{value / 1_000:.0f}k"
    return f"{value:.0f}"


def add_panel_label(ax, label: str, title: str = "") -> None:
    ax.text(
        0.0,
        1.015,
        label,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=19,
        fontweight="bold",
        color=INK,
    )
    if title:
        ax.text(
            0.07,
            1.018,
            title,
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=16,
            fontweight="bold",
            color=INK,
        )


def rounded_box(ax, xy, width, height, fc, ec="#D5DCE5", lw=1.2, radius=0.035):
    shadow = FancyBboxPatch(
        (xy[0] + 0.011, xy[1] - 0.011),
        width,
        height,
        boxstyle=f"round,pad=0.012,rounding_size={radius}",
        facecolor="#CBD3DD",
        edgecolor="none",
        alpha=0.20,
        transform=ax.transAxes,
        zorder=1,
    )
    ax.add_patch(shadow)
    patch = FancyBboxPatch(
        xy,
        width,
        height,
        boxstyle=f"round,pad=0.012,rounding_size={radius}",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        transform=ax.transAxes,
        zorder=2,
    )
    ax.add_patch(patch)
    return patch


def draw_wide_arrow(ax, xy1, xy2):
    ax.add_patch(
        FancyArrowPatch(
            xy1,
            xy2,
            transform=ax.transAxes,
            arrowstyle="Simple,head_length=20,head_width=24,tail_width=8",
            facecolor="#B7C0CB",
            edgecolor="#B7C0CB",
            linewidth=0.0,
            alpha=0.95,
            zorder=1.5,
        )
    )


def clean_axis(ax) -> None:
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(axis="both", length=0)


def panel_a(ax):
    add_panel_label(ax, "A")
    arms = PATHWAY_ARMS
    labels = [x[0] for x in arms]
    values = [x[1] for x in arms]
    y = list(range(len(arms)))
    colors = [ARM_COLORS[label] for label in labels]

    bars = ax.barh(y, values, color=colors, edgecolor="white", linewidth=1.2, height=0.68)
    bars[0].set_path_effects([pe.SimpleLineShadow(offset=(1.2, -1.2), alpha=0.18), pe.Normal()])

    for i, (label, value) in enumerate(zip(labels, values)):
        frac = 100 * value / TOTAL_BRANCHES
        if value > 55:
            ax.text(value - 8, i, f"{value}", ha="right", va="center", fontsize=13.5, color="white", fontweight="bold")
            ax.text(value + 7, i, f"{frac:.1f}%", ha="left", va="center", fontsize=11.8, color=MUTED, fontweight="bold")
        else:
            ax.text(value + 7, i, f"{value}  ({frac:.1f}%)", ha="left", va="center", fontsize=12.0, color=INK, fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=11.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 360)
    ax.set_xlabel("Downstream signaling branches", fontsize=11.4, color=MUTED)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _pos: f"{x:.0f}"))
    ax.grid(axis="x", color=GRID, linewidth=1.0)
    ax.set_axisbelow(True)
    clean_axis(ax)


def panel_b(ax):
    ax.set_axis_off()
    add_panel_label(ax, "B", "Radial ER+ overlay map")
    ax.set_aspect("equal")
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.30, 1.30)

    start = 102
    r_outer = 1.02
    ring_width = 0.19
    for arm, branches, _genes in PATHWAY_ARMS:
        theta = 360 * branches / TOTAL_BRANCHES
        end = start - theta
        color = ARM_COLORS[arm]
        ax.add_patch(
            Wedge(
                (0, 0),
                r_outer,
                end,
                start,
                width=ring_width,
                facecolor=color,
                edgecolor="white",
                linewidth=2.0,
                alpha=0.96,
                zorder=2,
            )
        )
        start = end

    ax.add_patch(Circle((0, 0), 0.70, facecolor="#F7F9FC", edgecolor="#D8DEE8", linewidth=1.4, zorder=1))
    ax.add_patch(Wedge((0, 0), 0.66, 90, -270, width=0.055, facecolor=GREEN, edgecolor="white", linewidth=1.4, zorder=3))
    ax.add_patch(Wedge((0, 0), 0.56, 90, 90 - 360 * OVERLAY["genes_hit"] / OVERLAY["genes_total"], width=0.055, facecolor=CYAN, edgecolor="white", linewidth=1.4, zorder=3))

    ax.add_patch(Circle((0, 0), 0.50, facecolor=PURPLE, edgecolor="white", linewidth=3.0, zorder=5))
    ax.text(0, 0.115, f"{OVERLAY['triples']:,}", ha="center", va="center", fontsize=16.8, color="white", fontweight="bold", zorder=6)
    ax.text(0, -0.095, "drug-target-\nbranch triples", ha="center", va="center", fontsize=10.6, color="white", fontweight="bold", linespacing=0.95, zorder=6)

    def callout(x, y, value, label, color, ha="center"):
        ax.plot([x - 0.16, x + 0.16], [y - 0.055, y - 0.055], color=color, lw=4.5, solid_capstyle="round", zorder=4)
        ax.text(x, y + 0.030, value, ha=ha, va="center", fontsize=14.5, color=color, fontweight="bold", zorder=5)
        ax.text(x, y - 0.105, label, ha=ha, va="center", fontsize=9.4, color=MUTED, fontweight="bold", zorder=5, linespacing=0.95)

    callout(-1.08, 0.84, f"{OVERLAY['consensus_edges']:,}", "consensus edges", BLUE)
    callout(1.08, 0.84, "8,335", "drug-target pairs", BLUE)
    callout(-1.08, -0.91, "383/383", "branches covered", GREEN)
    callout(0.0, -1.05, "35/63", "genes hit", CYAN)
    callout(1.08, -0.91, "7,607", "pathway-hit drugs", GOLD)

    ax.text(0, 1.15, "Arc length encodes ER+ pathway branch structure", ha="center", va="center", fontsize=10.8, color=MUTED, fontweight="bold")


def draw_progress(ax, y, label, hit, total, color):
    pct = hit / total
    ax.text(0.02, y + 0.055, label, transform=ax.transAxes, ha="left", va="bottom", fontsize=13.4, color=INK, fontweight="bold")
    ax.text(0.98, y + 0.055, f"{hit}/{total} ({pct*100:.1f}%)", transform=ax.transAxes, ha="right", va="bottom", fontsize=13.4, color=color, fontweight="bold")
    ax.add_patch(Rectangle((0.02, y), 0.96, 0.045, transform=ax.transAxes, facecolor="#E4E9F0", edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((0.02, y), 0.96 * pct, 0.045, transform=ax.transAxes, facecolor=color, edgecolor="none", zorder=2))


def draw_metric(ax, x, number, label, color):
    ax.text(x, 0.315, number, transform=ax.transAxes, ha="center", va="center", fontsize=25.0, color=INK, fontweight="bold")
    ax.text(x, 0.205, label, transform=ax.transAxes, ha="center", va="center", fontsize=12.1, color=MUTED, fontweight="bold", linespacing=1.05)
    ax.plot([x - 0.105, x + 0.105], [0.125, 0.125], transform=ax.transAxes, color=color, lw=6.0, solid_capstyle="round")


def draw_coverage_gauge(ax, x, y, pct, value, label, color):
    radius = 0.090
    ax.add_patch(Wedge((x, y), radius, 0, 360, width=0.020, transform=ax.transAxes, facecolor="#E2E8F0", edgecolor="none", zorder=1))
    ax.add_patch(Wedge((x, y), radius, 90, 90 - 360 * pct, width=0.020, transform=ax.transAxes, facecolor=color, edgecolor="none", zorder=2))
    ax.text(x, y + 0.008, value, transform=ax.transAxes, ha="center", va="center", fontsize=13.8, color=INK, fontweight="bold")
    ax.text(x, y - 0.060, label, transform=ax.transAxes, ha="center", va="top", fontsize=10.6, color=MUTED, fontweight="bold", linespacing=0.98)


def draw_scale_bubble(ax, x, y, r, number, label, color):
    ax.add_patch(Circle((x + 0.012, y - 0.012), r, transform=ax.transAxes, facecolor="#AAB6C4", edgecolor="none", alpha=0.18, zorder=1))
    ax.add_patch(Circle((x, y), r, transform=ax.transAxes, facecolor=color, edgecolor="white", lw=2.5, alpha=0.95, zorder=2))
    ax.text(x, y + r * 0.16, number, transform=ax.transAxes, ha="center", va="center", fontsize=21.5 if r > 0.13 else 17.2, color="white", fontweight="bold", zorder=3)
    ax.text(x, y - r * 0.30, label, transform=ax.transAxes, ha="center", va="center", fontsize=11.2 if r > 0.13 else 10.2, color="white", fontweight="bold", linespacing=0.96, zorder=3)


def panel_c(ax):
    ax.set_axis_off()
    add_panel_label(ax, "C", "Overlay scale and coverage")

    ax.text(0.03, 0.845, "Coverage checks", transform=ax.transAxes, ha="left", fontsize=13.6, color=INK, fontweight="bold")
    draw_coverage_gauge(ax, 0.22, 0.690, 1.0, "383/383", "branches\ncovered", GREEN)
    draw_coverage_gauge(ax, 0.47, 0.690, OVERLAY["genes_hit"] / OVERLAY["genes_total"], "35/63", "genes with\ndrug hit", CYAN)

    ax.text(0.03, 0.495, "Scale of the projected evidence space", transform=ax.transAxes, ha="left", fontsize=13.6, color=INK, fontweight="bold")
    draw_scale_bubble(ax, 0.22, 0.285, 0.165, "947,085", "triples", PURPLE)
    draw_scale_bubble(ax, 0.55, 0.285, 0.113, "8,335", "drug-target\npairs", BLUE)
    draw_scale_bubble(ax, 0.80, 0.285, 0.107, "7,607", "pathway-hit\ndrugs", GOLD)

    ax.text(
        0.73,
        0.690,
        "Branch coverage is complete;\ngene coverage is broad but selective.",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=12.2,
        color=MUTED,
        fontweight="bold",
        linespacing=1.05,
    )


def panel_d(ax):
    add_panel_label(ax, "B")
    drugs = [x[0] for x in TOP_DRUGS][::-1]
    branches = [x[1] for x in TOP_DRUGS][::-1]
    genes = [x[2] for x in TOP_DRUGS][::-1]
    y = list(range(len(drugs)))

    min_x = 343.8
    colors = [plt.cm.viridis((g - 3) / 6) for g in genes]

    for yi, branch, gene, color in zip(y, branches, genes, colors):
        ax.plot([min_x, branch], [yi, yi], color="#B9C4D0", lw=3.7, solid_capstyle="round", zorder=1)
        ax.scatter(branch, yi, s=240 + gene * 82, color=color, edgecolor="white", linewidth=2.3, zorder=3)
        ax.text(branch + 0.82, yi, f"{branch}", ha="left", va="center", fontsize=12.0, color=INK, fontweight="bold")
        ax.text(branch + 2.65, yi, f"{gene} genes", ha="left", va="center", fontsize=10.8, color=MUTED, fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels(drugs, fontsize=11.8)
    ax.set_xlim(343.4, 363.8)
    ax.set_xlabel("Distinct ER+ signaling branches covered", fontsize=11.4, color=MUTED)
    ax.grid(axis="x", color=GRID, linewidth=1.0)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _pos: f"{x:.0f}"))
    clean_axis(ax)


def overlay_metric_ribbon(fig) -> None:
    ax = fig.add_axes([0.075, 0.760, 0.85, 0.125])
    ax.set_axis_off()
    ax.plot([0.02, 0.98], [0.12, 0.12], transform=ax.transAxes, color=GRID, lw=1.4)

    count_metrics = [
        (0.16, OVERLAY["triples"], "drug-target-branch\ntriples", PURPLE),
        (0.38, OVERLAY["drug_target_pairs"], "drug-target\npairs", BLUE),
        (0.58, OVERLAY["unique_drugs"], "pathway-hit\ndrugs", GOLD),
    ]
    max_log = max(math.log10(v) for _x, v, _label, _color in count_metrics)
    for x, value, label, color in count_metrics:
        scaled = math.log10(value) / max_log
        size = 280 + 1050 * scaled**2
        ax.scatter([x], [0.50], s=size, transform=ax.transAxes, color=color, alpha=0.92, edgecolor="white", linewidth=2.0, zorder=3)
        ax.text(x, 0.835, f"{value:,}", transform=ax.transAxes, ha="center", va="center", fontsize=15.5, color=color, fontweight="bold", zorder=4)
        ax.text(x, 0.205, label, transform=ax.transAxes, ha="center", va="center", fontsize=10.2, color=MUTED, fontweight="bold", linespacing=0.95)

    gene_x = 0.82
    gene_y = 0.50
    gene_w = 0.24
    gene_h = 0.105
    gene_frac = OVERLAY["genes_hit"] / OVERLAY["genes_total"]
    ax.add_patch(Rectangle((gene_x - gene_w / 2, gene_y - gene_h / 2), gene_w, gene_h, transform=ax.transAxes, facecolor="#E4E9F0", edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((gene_x - gene_w / 2, gene_y - gene_h / 2), gene_w * gene_frac, gene_h, transform=ax.transAxes, facecolor=CYAN, edgecolor="none", zorder=2))
    ax.text(gene_x, 0.835, "35/63", transform=ax.transAxes, ha="center", va="center", fontsize=15.5, color=CYAN, fontweight="bold", zorder=4)
    ax.text(gene_x, gene_y, "55.6%", transform=ax.transAxes, ha="center", va="center", fontsize=12.2, color=INK, fontweight="bold", zorder=4)
    ax.text(gene_x, 0.205, "pathway genes\nwith drug hit", transform=ax.transAxes, ha="center", va="center", fontsize=10.2, color=MUTED, fontweight="bold", linespacing=0.95)


def draw_curve(ax, x0, y0, x1, y1, color, lw=2.0, alpha=0.35, zorder=1):
    path = Path(
        [(x0, y0), (x0 + 0.14, y0), (x1 - 0.18, y1), (x1, y1)],
        [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
    )
    ax.add_patch(
        PathPatch(
            path,
            facecolor="none",
            edgecolor=color,
            linewidth=lw,
            alpha=alpha,
            capstyle="round",
            joinstyle="round",
            zorder=zorder,
        )
    )


def draw_integrated_overlay(ax) -> None:
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    hub = (0.360, 0.455)
    arm_ys = [0.875, 0.725, 0.595, 0.480, 0.370, 0.275]
    arm_x0 = 0.075
    arm_max_w = 0.275
    max_arm = max(branches for _arm, branches, _genes in PATHWAY_ARMS)

    for (arm, branches, _genes), y in zip(PATHWAY_ARMS, arm_ys):
        color = ARM_COLORS[arm]
        frac = branches / TOTAL_BRANCHES
        bar_w = 0.035 + arm_max_w * (branches / max_arm)
        bar_end = arm_x0 + bar_w
        lw = 1.3 + 5.3 * math.sqrt(frac)

        ax.plot([arm_x0, bar_end], [y, y], color=color, lw=16, solid_capstyle="butt", zorder=4)
        ax.text(arm_x0 - 0.014, y, arm, ha="right", va="center", fontsize=12.0, color=INK)
        ax.text(
            bar_end + 0.014,
            y,
            f"{branches} ({frac*100:.1f}%)",
            ha="left",
            va="center",
            fontsize=11.5,
            color=INK,
            fontweight="bold",
        )
        draw_curve(ax, bar_end + 0.035, y, hub[0] - 0.092, hub[1], color, lw=lw, alpha=0.20, zorder=1)

    ax.add_patch(Ellipse((hub[0] + 0.006, hub[1] - 0.009), 0.205, 0.255, facecolor="#B8C1CD", edgecolor="none", alpha=0.12, zorder=2))
    ax.add_patch(Ellipse(hub, 0.205, 0.255, facecolor="#F8F5FC", edgecolor="#DDD2EF", linewidth=1.4, zorder=4))
    ax.add_patch(Ellipse(hub, 0.176, 0.218, facecolor="none", edgecolor="#B69AD6", linewidth=5.2, alpha=0.66, zorder=5))
    ax.add_patch(Ellipse(hub, 0.126, 0.156, facecolor="#FFFFFF", edgecolor="#F4F0FA", linewidth=1.8, zorder=6))

    node_layout = [
        (-0.048, 0.046, "#75A9EA", 0.012),
        (-0.018, 0.064, "#5FCBD3", 0.010),
        (0.027, 0.054, "#67CF8C", 0.011),
        (0.052, 0.013, "#E2B858", 0.010),
        (0.022, -0.045, "#B192DA", 0.012),
        (-0.040, -0.035, "#F09090", 0.010),
        (0.000, 0.000, "#A489C9", 0.014),
    ]
    for x0, y0, color, _r in node_layout[:-1]:
        draw_curve(ax, hub[0], hub[1], hub[0] + x0, hub[1] + y0, "#C8D0DA", lw=1.0, alpha=0.44, zorder=6)
    for x0, y0, color, r in node_layout:
        ax.add_patch(Circle((hub[0] + x0, hub[1] + y0), r, facecolor=color, edgecolor="white", linewidth=1.0, zorder=7))

    hub_caption_color = "#667085"
    ax.text(hub[0], hub[1] + 0.162, f"{OVERLAY['triples']:,}", ha="center", va="center", fontsize=15.4, color="#9A7BBE", fontweight="bold", zorder=8)
    ax.text(hub[0], hub[1] - 0.166, "drug-target-branch triples", ha="center", va="center", fontsize=9.3, color=hub_caption_color, fontweight="bold", zorder=8)
    ax.text(hub[0], hub[1] - 0.230, f"{OVERLAY['drug_target_pairs']:,} pairs  |  {OVERLAY['unique_drugs']:,} drugs  |  {OVERLAY['genes_hit']}/{OVERLAY['genes_total']} genes", ha="center", va="center", fontsize=10.3, color=hub_caption_color, fontweight="bold")

    drug_min, drug_max = 344, 360
    axis_x0, axis_x1 = 0.675, 0.925
    drug_ys = list(reversed([0.215 + i * 0.073 for i in range(len(TOP_DRUGS))]))
    branch_to_x = lambda branch: axis_x0 + (branch - drug_min) / (drug_max - drug_min) * (axis_x1 - axis_x0)
    tick_values = [345, 350, 355, 360]

    for tick in tick_values:
        x = branch_to_x(tick)
        ax.plot([x, x], [0.135, 0.890], color=GRID, lw=1.0, zorder=0)
        ax.text(x, 0.102, f"{tick}", ha="center", va="center", fontsize=10.2, color=INK)

    colors = [plt.cm.viridis((genes - 3) / 6) for _drug, _branches, genes in TOP_DRUGS]
    for (drug, branches, genes), y, color in zip(TOP_DRUGS, drug_ys, colors):
        x = branch_to_x(branches)
        ax.plot([axis_x0, x], [y, y], color="#B9C4D0", lw=3.5, solid_capstyle="round", zorder=3)
        draw_curve(ax, hub[0] + 0.092, hub[1], axis_x0 - 0.030, y, "#8795A6", lw=1.15, alpha=0.24, zorder=1)
        ax.text(axis_x0 - 0.018, y, drug, ha="right", va="center", fontsize=11.1, color=INK)
        ax.scatter(x, y, s=230 + genes * 76, color=color, edgecolor="white", linewidth=2.2, zorder=6)
        ax.text(x + 0.016, y, f"{branches}", ha="left", va="center", fontsize=11.5, color=INK, fontweight="bold", zorder=7)
        ax.text(x + 0.058, y, f"{genes} genes", ha="left", va="center", fontsize=10.1, color=MUTED, fontweight="bold", zorder=7)

    ax.text((axis_x0 + axis_x1) / 2, 0.062, "Distinct ER+ signaling branches covered", ha="center", va="center", fontsize=10.9, color=hub_caption_color, fontweight="bold")
    ax.text(0.245, 0.062, f"ER+ pathway scaffold: {TOTAL_BRANCHES} branches, {PATHWAY_GENES} genes, {PATHWAY_RELATIONS} relations", ha="center", va="center", fontsize=10.9, color=hub_caption_color, fontweight="bold")


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "axes.titlesize": 14,
            "axes.labelsize": 11.5,
            "xtick.labelsize": 10.5,
            "ytick.labelsize": 10.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.dpi": DPI,
            "savefig.dpi": DPI,
        }
    )

    fig = plt.figure(figsize=(15.6, 7.1), facecolor="white", constrained_layout=False)
    ax = fig.add_axes([0.045, 0.060, 0.930, 0.850])
    draw_integrated_overlay(ax)

    fig.suptitle(
        "ER+ pathway overlay and pharmacological coverage",
        x=0.5,
        y=0.982,
        ha="center",
        fontsize=18.5,
        fontweight="bold",
        color=INK,
    )

    for ext in ("pdf", "png"):
        out = OUT_DIR / f"fig_pathway_overlay.{ext}"
        fig.savefig(out, bbox_inches="tight", pad_inches=0.12, dpi=DPI if ext == "png" else None)
        print(f"saved {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
