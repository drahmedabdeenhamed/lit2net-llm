"""
Generate an Evidence Construction multi-panel figure.

This figure is intentionally table-driven. It visualizes the story captured in:
  - Table: Clinical trial corpus processing summary
  - Table: Per-model LLM extraction processing statistics
  - Table: Per-model drug--target network topology and consensus summary

Run from the repository root:
    python3 code/viz/gen_fig_evidence_construction.py

Outputs:
    cellpress/figures/fig_evidence_construction.pdf
    cellpress/figures/fig_evidence_construction.png
"""

from __future__ import annotations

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
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import FuncFormatter


OUT_DIR = BASE / "cellpress" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
DPI = 360


# Source: Table "Clinical trial corpus processing summary"
CLINICAL_FUNNEL = [
    ("Descriptions\nretrieved", 2279),
    ("Non-null\nrecords", 2261),
    ("Records with\n>=1 drug", 1652),
    ("Records with\ncombination", 1559),
    ("Pairwise\ncombinations", 2621),
]


# Source: Table "Per-model LLM extraction processing statistics"
PROCESSING = [
    ("Llama-3.1-8B", "8B", 528_906, 44_231, 14_119, "Included"),
    ("Qwen2.5-7B", "7B", 426_213, 160_949, 94, "Included"),
    ("Gemma-2-9B", "9B", 487_781, 96_022, 3_453, "Included"),
    ("Gemma-2B", "2B", 282_857, 2_863, 301_536, "Included"),
    ("Mistral-7B-v0.3", "7B", 477_834, 106_418, 3_004, "Included"),
    ("Mistral-7B-v0.2", "7B", 374_480, 202_174, 10_602, "Included"),
]
SUBMITTED_RECORDS = 587_256
EXCLUDED_MODEL = "Llama-3.1-70B"


# Source: Table "Per-model drug--target network topology and consensus network summary"
NETWORKS = [
    ("Llama-3.1-8B", 285_078, 279_644, 1_024_220),
    ("Gemma-2-9B", 287_943, 214_416, 855_628),
    ("Qwen2.5-7B", 230_077, 230_987, 841_320),
    ("Mistral-7B-v0.3", 252_732, 268_461, 794_468),
    ("Mistral-7B-v0.2", 215_747, 285_804, 629_454),
    ("Gemma-2B", 99_911, 146_487, 438_481),
]
CONSENSUS = ("Consensus\nMC>=2", 197_336, 176_767, 760_743)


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


def fmt_int(value: float, _pos: int | None = None) -> str:
    if value >= 1_000_000:
        return f"{value / 1_000_000:.1f}M"
    if value >= 1_000:
        return f"{value / 1_000:.0f}k"
    return f"{value:.0f}"


def pct(n: int, d: int = SUBMITTED_RECORDS) -> float:
    return 100 * n / d


def add_panel_label(ax, label: str, title: str, subtitle: str | None = None) -> None:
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
    if subtitle:
        ax.text(
            0.07,
            0.958,
            subtitle,
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=10.8,
            color=MUTED,
        )


def rounded_box(ax, xy, width, height, fc, ec="none", lw=1.2, radius=0.035, shadow=True):
    if shadow:
        patch_shadow = FancyBboxPatch(
            (xy[0] + 0.012, xy[1] - 0.012),
            width,
            height,
            boxstyle=f"round,pad=0.012,rounding_size={radius}",
            facecolor="#CBD3DD",
            edgecolor="none",
            alpha=0.25,
            transform=ax.transAxes,
            zorder=1,
        )
        ax.add_patch(patch_shadow)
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


def draw_arrow(ax, xy1, xy2, color="#A7B0BA", lw=2.4):
    ax.add_patch(
        FancyArrowPatch(
            xy1,
            xy2,
            transform=ax.transAxes,
            arrowstyle="-|>",
            mutation_scale=18,
            linewidth=lw,
            color=color,
            shrinkA=4,
            shrinkB=4,
            zorder=1.5,
        )
    )


def panel_a(ax):
    ax.set_axis_off()
    add_panel_label(ax, "A", "Evidence streams")

    rounded_box(ax, (0.020, 0.55), 0.43, 0.34, "#EAF3FF", ec="#C9DAEF")
    rounded_box(ax, (0.550, 0.55), 0.43, 0.34, "#EAF8F6", ec="#C9E7E1")
    rounded_box(ax, (0.11, 0.09), 0.78, 0.32, "#F1EDFA", ec="#DAD0EC")

    ax.text(0.235, 0.815, "ClinicalTrials.gov", transform=ax.transAxes, fontsize=16.0, fontweight="bold", color=BLUE, ha="center")
    ax.text(0.235, 0.710, "2,279", transform=ax.transAxes, fontsize=29, fontweight="bold", color=INK, ha="center")
    ax.text(0.235, 0.625, "trial descriptions", transform=ax.transAxes, fontsize=13.5, color=MUTED, ha="center")

    ax.text(0.765, 0.815, "PubMed", transform=ax.transAxes, fontsize=16.0, fontweight="bold", color=CYAN, ha="center")
    ax.text(0.765, 0.710, "595,122", transform=ax.transAxes, fontsize=29, fontweight="bold", color=INK, ha="center")
    ax.text(0.765, 0.625, "abstracts", transform=ax.transAxes, fontsize=13.5, color=MUTED, ha="center")

    draw_arrow(ax, (0.235, 0.55), (0.39, 0.41))
    draw_arrow(ax, (0.765, 0.55), (0.61, 0.41))

    ax.text(0.50, 0.335, "Consensus network", transform=ax.transAxes, fontsize=16.0, fontweight="bold", color=PURPLE, ha="center")
    ax.text(0.50, 0.245, "760,743 edges", transform=ax.transAxes, fontsize=28, fontweight="bold", color=INK, ha="center")
    ax.text(0.50, 0.160, "minimum two-model agreement", transform=ax.transAxes, fontsize=12.5, color=MUTED, ha="center")


def panel_b(ax):
    add_panel_label(ax, "B", "Clinical-trial extraction yield")
    ax.set_xlim(0, len(CLINICAL_FUNNEL))
    ax.set_ylim(0, 1)
    ax.axis("off")

    vals = [v for _, v in CLINICAL_FUNNEL]
    max_val = max(vals)
    colors = ["#D9E8FA", "#AFCFF0", "#7DB5DF", "#4C97C9", "#1F6CAB"]

    for i, ((label, val), color) in enumerate(zip(CLINICAL_FUNNEL, colors)):
        cx = i + 0.50
        radius = 0.22 + 0.11 * (val / max_val)
        ax.add_patch(Circle((cx + 0.025, 0.55 - 0.025), radius, facecolor="#B9C3D0", edgecolor="none", alpha=0.22, zorder=1))
        ax.add_patch(Circle((cx, 0.55), radius, facecolor=color, edgecolor="white", linewidth=2.4, zorder=2))
        ax.text(cx, 0.555, f"{val:,}", ha="center", va="center", fontsize=16.5, fontweight="bold", color=INK, zorder=3)
        if i < len(CLINICAL_FUNNEL) - 1:
            draw_arrow(ax, ((i + 0.74) / len(CLINICAL_FUNNEL), 0.55), ((i + 1.26) / len(CLINICAL_FUNNEL), 0.55), color="#A5AFBC", lw=2.0)


def panel_c(ax):
    add_panel_label(ax, "C", "LLM processing outcomes")
    labels = [f"{m}\n({p})" for m, p, *_ in PROCESSING]
    used = [pct(row[2]) for row in PROCESSING]
    empty = [pct(row[3]) for row in PROCESSING]
    noisy = [pct(row[4]) for row in PROCESSING]
    y = list(range(len(PROCESSING)))

    ax.barh(y, used, color=GREEN, label="records used", edgecolor="white", linewidth=0.8)
    ax.barh(y, empty, left=used, color="#D8DEE8", label="empty", edgecolor="white", linewidth=0.8)
    ax.barh(y, noisy, left=[u + e for u, e in zip(used, empty)], color="#E88A8A", label="filtered/noisy", edgecolor="white", linewidth=0.8, alpha=0.72)

    for i, row in enumerate(PROCESSING):
        used_n, empty_n, noisy_n = row[2], row[3], row[4]
        ax.text(used[i] / 2, i, f"{used_n/1000:.0f}k", ha="center", va="center", fontsize=10.5, fontweight="bold", color="white")
        if noisy[i] > 3:
            ax.text(used[i] + empty[i] + noisy[i] / 2, i, f"{noisy_n/1000:.0f}k", ha="center", va="center", fontsize=9.8, fontweight="bold", color="white")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=10.8)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Outcome distribution across valid records (%)", fontsize=11.2, color=MUTED)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _pos: f"{x:.0f}%"))
    ax.grid(axis="x", color=GRID, linewidth=1.0)
    ax.set_axisbelow(True)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False, fontsize=10.5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(axis="both", length=0)


def panel_d(ax):
    add_panel_label(ax, "D", "Network yield and consensus")
    ordered = sorted(NETWORKS, key=lambda x: x[3], reverse=True)
    labels = [x[0].replace("Mistral-7B-", "Mistral\n").replace("Llama-3.1-", "Llama\n").replace("Gemma-", "Gemma\n").replace("Qwen2.5-", "Qwen\n") for x in ordered] + ["Consensus\nMC>=2"]
    edges = [x[3] for x in ordered] + [CONSENSUS[3]]
    drugs = [x[1] for x in ordered] + [CONSENSUS[1]]
    targets = [x[2] for x in ordered] + [CONSENSUS[2]]
    colors = [BLUE] * len(ordered) + [PURPLE]
    x = list(range(len(labels)))

    bars = ax.bar(x, edges, color=colors, width=0.66, edgecolor="white", linewidth=1.4)
    bars[-1].set_path_effects([pe.SimpleLineShadow(offset=(1.5, -1.5), alpha=0.25), pe.Normal()])

    for i, (edge, drug, target) in enumerate(zip(edges, drugs, targets)):
        label = f"{edge/1_000_000:.2f}M" if edge >= 1_000_000 else f"{edge/1000:.0f}k"
        ax.text(
            i,
            edge - 38_000,
            label,
            va="top",
            ha="center",
            fontsize=10.8,
            color="white",
            fontweight="bold",
        )
    consensus_x = len(labels) - 1
    ax.text(
        consensus_x,
        CONSENSUS[3] + 54_000,
        f"{CONSENSUS[1]:,} drugs\n{CONSENSUS[2]:,} targets",
        ha="center",
        va="bottom",
        fontsize=10.2,
        color=PURPLE,
        fontweight="bold",
        linespacing=1.05,
    )

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9.6)
    ax.set_ylim(0, 1_035_000)
    ax.yaxis.set_major_formatter(FuncFormatter(fmt_int))
    ax.set_ylabel("Drug-target edges", fontsize=11.2, color=MUTED)
    ax.grid(axis="y", color=GRID, linewidth=1.0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(axis="both", length=0)

    # The edge-count reduction is described in the table legend/text; keep the panel uncluttered.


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

    fig = plt.figure(figsize=(15.6, 11.2), facecolor="white", constrained_layout=False)
    gs = fig.add_gridspec(
        2,
        2,
        left=0.045,
        right=0.985,
        top=0.875,
        bottom=0.075,
        wspace=0.19,
        hspace=0.34,
        height_ratios=[0.95, 1.10],
    )

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])

    # Panel D benefits from more vertical plotting space than the stacked bars
    # in Panel C, so give it a custom taller axes that uses the central whitespace.
    d_pos = gs[1, 1].get_position(fig)
    b_pos = gs[0, 1].get_position(fig)
    d_top = min(b_pos.y0 - 0.035, d_pos.y1 + 0.105)
    ax_d = fig.add_axes([d_pos.x0, d_pos.y0, d_pos.width, d_top - d_pos.y0])

    panel_a(ax_a)
    panel_b(ax_b)
    panel_c(ax_c)
    panel_d(ax_d)

    fig.suptitle(
        "Evidence construction for ER+ breast cancer drug-combination discovery",
        x=0.5,
        y=0.982,
        ha="center",
        fontsize=18.5,
        fontweight="bold",
        color=INK,
    )
    fig.text(
        0.5,
        0.944,
        "Source: Tables 1-3",
        ha="center",
        va="top",
        fontsize=17.0,
        fontweight="bold",
        color=MUTED,
    )

    for ext in ("pdf", "png"):
        out = OUT_DIR / f"fig_evidence_construction.{ext}"
        fig.savefig(out, bbox_inches="tight", pad_inches=0.12, dpi=DPI if ext == "png" else None)
        print(f"saved {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
