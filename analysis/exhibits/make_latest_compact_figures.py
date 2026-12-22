#!/usr/bin/env python3
"""Rebuild manuscript exhibits from the frozen figure-source tables."""

import csv
import json
import math
import os
from pathlib import Path
import shutil

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.text import Text
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "data"
OUTPUT = Path(os.environ["REPRO_OUTPUT"])
OUTPUT.mkdir(parents=True, exist_ok=True)
FONT_DIR = os.environ.get("REPRO_FONT_DIR")
if FONT_DIR:
    for filename in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
        font = Path(FONT_DIR) / filename
        if font.is_file():
            font_manager.fontManager.addfont(str(font))
try:
    font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=False,
    )
    FONT_FAMILY = "Arial"
except ValueError:
    FONT_FAMILY = "Liberation Sans"
TYPE_GEOMETRY = {}


FAMILIES = ["ds2_6M", "ds2_12M", "ds3_3M", "ds4_post", "mao_1M"]
FAMILY_LABELS = {
    "ds2_6M": "Taiwan · 6 mo",
    "ds2_12M": "Taiwan · 12 mo",
    "ds3_3M": "Korea · 3 mo",
    "ds4_post": "Russia · 1–3 d",
    "mao_1M": "China · 1 mo",
}
SHORT_LABELS = {
    "ds2_6M": "Taiwan 6 mo",
    "ds2_12M": "Taiwan 12 mo",
    "ds3_3M": "Korea 3 mo",
    "ds4_post": "Russia 1–3 d",
    "mao_1M": "China 1 mo",
}
FAMILY_COLORS = {
    "ds2_6M": "#356C9A",
    "ds2_12M": "#4E9A9A",
    "ds3_3M": "#8778A9",
    "ds4_post": "#BE715E",
    "mao_1M": "#B88735",
}
FAMILY_TEXT_COLORS = {
    "ds2_6M": "#285576",
    "ds2_12M": "#306B6B",
    "ds3_3M": "#655481",
    "ds4_post": "#8F4D3F",
    "mao_1M": "#78581C",
}
DARK = "#263746"
MID = "#687783"
GRID = "#E2E7EA"
PALE = "#F3F6F7"
BLUE = "#356C9A"
TEAL = "#4E9A9A"
RUST = "#BE715E"
GOLD = "#B88735"
VIOLET = "#8778A9"

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": [FONT_FAMILY, "Liberation Sans", "DejaVu Sans"],
        "font.weight": "bold",
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
        "mathtext.fontset": "custom",
        "mathtext.rm": f"{FONT_FAMILY}:weight=bold",
        "mathtext.it": f"{FONT_FAMILY}:style=italic:weight=bold",
        "mathtext.bf": f"{FONT_FAMILY}:weight=bold",
        "mathtext.default": "bf",
        "font.size": 7.5,
        "axes.labelsize": 7.5,
        "axes.titlesize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "legend.frameon": False,
        "savefig.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def read_csv(name):
    with (INPUT / name).open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def number(row, field):
    value = row.get(field, "")
    if value is None or value == "":
        return math.nan
    return float(value)


def flag(value):
    return str(value).strip().lower() in {"true", "1", "yes"}


def panel(ax, letter, title):
    ax.text(-0.09, 1.07, letter.upper(), transform=ax.transAxes,
            ha="left", va="top", fontsize=18, fontweight="bold", color=DARK)
    ax.set_title(title, loc="left", fontweight="bold", color=DARK, pad=6)


def finish_text(fig, name):
    """Enforce bold Arial and record the full-size visible text geometry."""
    fig.canvas.draw()
    for item in fig.findobj(match=Text):
        item.set_fontfamily(FONT_FAMILY)
        item.set_fontweight("bold")
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    texts = []
    for item in fig.findobj(match=Text):
        if item.get_visible() and item.get_text().strip():
            box = item.get_window_extent(renderer)
            texts.append({
                "text": item.get_text(),
                "pt": item.get_fontsize(),
                "box_pt": [round(value * 72 / fig.dpi, 2) for value in box.extents],
            })
    TYPE_GEOMETRY[name] = texts


def save_main(fig, stem, *, tight=True):
    finish_text(fig, stem)
    fig.savefig(
        OUTPUT / f"{stem}.svg",
        bbox_inches="tight" if tight else None,
        facecolor="white",
        metadata={"Title": stem, "Creator": "Feng et al."},
    )
    fig.savefig(
        OUTPUT / f"{stem}.pdf",
        bbox_inches="tight" if tight else None,
        facecolor="white",
        metadata={"Title": stem, "Creator": "Feng et al.", "Producer": "Feng et al."},
    )
    fig.savefig(
        OUTPUT / f"{stem}.png",
        dpi=600,
        bbox_inches="tight" if tight else None,
        facecolor="white",
        metadata={"Software": "Feng et al."},
    )
    plt.close(fig)


def finite_or_bound(value):
    if value is None or value == "":
        return math.nan
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def clip_interval(lo, hi, limit):
    """Return display endpoints and whether an arrow is needed at either end."""
    if math.isnan(lo) or math.isnan(hi):
        return math.nan, math.nan, False, False
    lo_arrow = lo == -math.inf or (math.isfinite(lo) and lo < -limit)
    hi_arrow = hi == math.inf or (math.isfinite(hi) and hi > limit)
    left = -limit if lo_arrow else lo
    right = limit if hi_arrow else hi
    return max(-limit, left), min(limit, right), lo_arrow, hi_arrow


# Figure 1: the discovery freeze and categorical follow-up visits.
visits = read_csv("figure_source/Figure1_cohort_visits.csv")
assert len(visits) == 5
visit_lookup = {(row["cohort"], row["visit"]): int(row["n_pairs"]) for row in visits}
assert visit_lookup[("Taiwan", "6 months")] == 10
assert visit_lookup[("Taiwan", "12 months")] == 10

fig = plt.figure(figsize=(7.35, 4.75))
grid = fig.add_gridspec(
    1,
    2,
    width_ratios=[0.84, 1.76],
    wspace=0.22,
    left=0.075,
    right=0.99,
    top=0.83,
    bottom=0.09,
)
ax_a = fig.add_subplot(grid[0, 0])
ax_a.set_axis_off()
panel(ax_a, "A", "Cross-sectional discovery")
panel_a_label = ax_a.texts[0]
panel_a_label.set_text("A")
panel_a_label.set_fontsize(18)
panel_a_label.set_position((-0.17, 1.07))
panel_a_label.set_fontfamily(FONT_FAMILY)
panel_a_label.set_fontweight("bold")
ax_a.set_title(
    "Cross-sectional discovery",
    loc="left",
    fontsize=10.8,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=DARK,
    pad=8,
)
ax_a.add_patch(
    Rectangle(
        (0.025, 0.035),
        0.95,
        0.91,
        transform=ax_a.transAxes,
        facecolor="#EDF3F8",
        edgecolor="#D4E1EA",
        linewidth=0.8,
        zorder=0,
    )
)
for box_y, box_h in [(0.67, 0.24), (0.36, 0.24), (0.07, 0.21)]:
    ax_a.add_patch(
        Rectangle(
            (0.045, box_y),
            0.91,
            box_h,
            transform=ax_a.transAxes,
            facecolor="white",
            edgecolor="#C6D5E0",
            linewidth=0.85,
            zorder=1,
        )
    )
ax_a.text(
    0.5,
    0.86,
    "52 vs 52",
    transform=ax_a.transAxes,
    ha="center",
    va="center",
    fontsize=13.0,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=BLUE,
    zorder=2,
)
ax_a.text(
    0.5,
    0.747,
    "Postoperative participants\nand healthy controls",
    transform=ax_a.transAxes,
    ha="center",
    va="center",
    fontsize=9.0,
    linespacing=1.1,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=DARK,
    zorder=2,
)
ax_a.annotate(
    "",
    xy=(0.5, 0.615),
    xytext=(0.5, 0.655),
    xycoords="axes fraction",
    arrowprops={"arrowstyle": "-|>", "color": BLUE, "linewidth": 1.0, "mutation_scale": 7},
    zorder=2,
)
ax_a.text(
    0.5,
    0.525,
    "112",
    transform=ax_a.transAxes,
    ha="center",
    va="center",
    fontsize=13.0,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=MID,
    zorder=2,
)
ax_a.text(
    0.5,
    0.42,
    "shared genus-level\nfeatures screened",
    transform=ax_a.transAxes,
    ha="center",
    va="center",
    fontsize=9.0,
    linespacing=1.1,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=DARK,
    zorder=2,
)
ax_a.annotate(
    "",
    xy=(0.5, 0.295),
    xytext=(0.5, 0.345),
    xycoords="axes fraction",
    arrowprops={"arrowstyle": "-|>", "color": BLUE, "linewidth": 1.0, "mutation_scale": 7},
    zorder=2,
)
ax_a.text(
    0.5,
    0.175,
    "20 features selected",
    transform=ax_a.transAxes,
    ha="center",
    va="center",
    fontsize=11.5,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=BLUE,
    zorder=2,
)

ax_b = fig.add_subplot(grid[0, 1])
ax_b.set_axis_off()
panel(ax_b, "B", "Paired follow-up · 5 visit-specific comparisons / 4 cohorts")
panel_b_label = ax_b.texts[0]
panel_b_label.set_text("B")
panel_b_label.set_fontsize(18)
panel_b_label.set_position((-0.085, 1.07))
panel_b_label.set_fontfamily(FONT_FAMILY)
panel_b_label.set_fontweight("bold")
ax_b.set_title(
    "Paired follow-up across 4 cohorts and 5 visits",
    loc="left",
    fontsize=9.7,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=DARK,
    pad=8,
)
ax_b.text(
    0.99,
    0.97,
    "n = pre- and postoperative sample pairs",
    transform=ax_b.transAxes,
    ha="right",
    va="top",
    fontsize=9.0,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color=MID,
)

rows = [
    {
        "name": "Taiwan",
        "source": "PRJNA1188648",
        "note": "same 10 participants at both visits",
        "y": 0.79,
        "color": BLUE,
        "points": [(0.61, "6 mo", 10), (0.86, "12 mo", 10)],
    },
    {
        "name": "Korea · Ajou",
        "source": "Mendeley cohort",
        "note": "",
        "y": 0.58,
        "color": VIOLET,
        "points": [(0.73, "3 mo", 21)],
    },
    {
        "name": "Russia",
        "source": "PRJNA687360",
        "note": "acute perioperative sampling",
        "y": 0.37,
        "color": RUST,
        "points": [(0.73, "post-op 1–3 d", 28)],
    },
    {
        "name": "China · Ye–Mao",
        "source": "PRJNA1314443",
        "note": "Selected by diarrhea status\nand demographics",
        "y": 0.16,
        "color": GOLD,
        "points": [(0.73, "1 mo", 45)],
    },
]
for row in rows:
    y = row["y"]
    ax_b.text(
        0.01,
        y + 0.05,
        row["name"],
        transform=ax_b.transAxes,
        ha="left",
        va="center",
        fontsize=9.5,
        fontweight="bold",
        fontfamily=FONT_FAMILY,
        color=DARK,
    )
    if row["note"]:
        ax_b.text(
            0.01,
            y - 0.008,
            row["source"],
            transform=ax_b.transAxes,
            ha="left",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            fontfamily=FONT_FAMILY,
            color=MID,
        )
        ax_b.text(
            0.01,
            y - (0.077 if "\n" in row["note"] else 0.062),
            row["note"],
            transform=ax_b.transAxes,
            ha="left",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            fontfamily=FONT_FAMILY,
            color=MID,
        )
    else:
        ax_b.text(
            0.01,
            y - 0.035,
            row["source"],
            transform=ax_b.transAxes,
            ha="left",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            fontfamily=FONT_FAMILY,
            color=MID,
        )
    for x, label, n_pairs in row["points"]:
        ax_b.scatter(
            [x],
            [y],
            transform=ax_b.transAxes,
            s=42,
            color=row["color"],
            edgecolor="white",
            linewidth=0.7,
            zorder=3,
        )
        ax_b.text(
            x,
            y + 0.055,
            f"{label} · n={n_pairs}",
            transform=ax_b.transAxes,
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
            fontfamily=FONT_FAMILY,
            color=DARK,
        )
save_main(fig, "Figure1")

# Figure 2: all 100 frozen units, with the signed max-T result shown separately.
_figure23_font_keys = ("font.family", "font.sans-serif", "font.weight", "axes.labelweight", "axes.titleweight")
_figure23_rc_before = {key: mpl.rcParams[key] for key in _figure23_font_keys}
mpl.rcParams.update(
    {
        "font.family": FONT_FAMILY,
        "font.sans-serif": [FONT_FAMILY, "Liberation Sans", "DejaVu Sans"],
        "font.weight": "bold",
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
    }
)


def figure23_panel(ax, letter, title, *, y=1.08, figure_left=None):
    """Use a consistent bold Arial panel heading in the compact figures."""
    position = ax.transAxes
    label_x, title_x = -0.095, 0.0
    if figure_left is not None:
        position = mpl.transforms.blended_transform_factory(ax.figure.transFigure, ax.transAxes)
        label_x, title_x = figure_left
    ax.text(
        label_x,
        y,
        letter,
        transform=position,
        ha="left",
        va="top",
        fontsize=18,
        fontfamily=FONT_FAMILY,
        fontweight="bold",
        color=DARK,
        clip_on=False,
    )
    ax.text(
        title_x,
        y,
        title,
        transform=position,
        ha="left",
        va="top",
        fontsize=9.6,
        fontfamily=FONT_FAMILY,
        fontweight="bold",
        color=DARK,
        clip_on=False,
    )


def figure23_style_ticks(ax, fontsize=8.0):
    ax.tick_params(axis="both", labelsize=fontsize)
    for label in [*ax.get_xticklabels(), *ax.get_yticklabels()]:
        label.set_fontfamily(FONT_FAMILY)
        label.set_fontweight("bold")
        label.set_fontsize(fontsize)


_figure23_legend_prop = {"family": FONT_FAMILY, "weight": "bold", "size": 8.0}

target = read_csv("figure_source/Figure2_frozen_100_source.csv")
assert len(target) == 100
assert all(sum(row["family"] == family for row in target) == 20 for family in FAMILIES)
signed_hits = [
    row for row in target if flag(row["contrast_two_sided_joint_ci_excludes_zero"])
]
megamonas_hits = [
    row for row in signed_hits if row["genus"] == "Megamonas"
]
lactobacillus_reverse = [
    row
    for row in target
    if row["genus"] == "Lactobacillus"
    and row["family"] in {"ds2_6M", "ds2_12M"}
    and number(row, "delta_x_locked_point") > 0
    and number(row, "delta_w_median_clr") < 0
]
assert len(signed_hits) == 13
assert len(megamonas_hits) == 3
assert len(lactobacillus_reverse) == 2

genus_order = [row["genus"] for row in target if row["family"] == FAMILIES[0]]
assert len(genus_order) == 20 and len(set(genus_order)) == 20
by_cell = {(row["genus"], row["family"]): row for row in target}
assert len(by_cell) == 100

fig = plt.figure(figsize=(7.45, 8.35))
grid = fig.add_gridspec(
    2,
    1,
    height_ratios=[1.0, 2.05],
    hspace=0.32,
    left=0.135,
    right=0.99,
    top=0.95,
    bottom=0.075,
)
scatter_grid = grid[0].subgridspec(
    1, 2, width_ratios=[0.90, 1.10], wspace=0.16
)
ax = fig.add_subplot(scatter_grid[0, 0])
figure23_panel(ax, "A", "Cross-sectional and paired estimates", figure_left=(0.018, 0.088))
for family in FAMILIES:
    group = [row for row in target if row["family"] == family]
    for row in group:
        x = number(row, "delta_x_locked_point")
        y = number(row, "delta_w_median_clr")
        ax.scatter(
            [x],
            [y],
            s=23,
            marker="o",
            facecolors=FAMILY_COLORS[family],
            edgecolors=FAMILY_COLORS[family],
            linewidths=0.75,
            alpha=0.9,
            zorder=3,
        )
hit_xy = [
    (number(row, "delta_x_locked_point"), number(row, "delta_w_median_clr"))
    for row in signed_hits
]
ax.scatter(
    [point[0] for point in hit_xy],
    [point[1] for point in hit_xy],
    s=43,
    marker="o",
    facecolors="none",
    edgecolors=DARK,
    linewidths=1.2,
    zorder=4,
)
meg_xy = [
    (number(row, "delta_x_locked_point"), number(row, "delta_w_median_clr"))
    for row in megamonas_hits
]
ax.scatter(
    [point[0] for point in meg_xy],
    [point[1] for point in meg_xy],
    s=47,
    marker="D",
    facecolors="none",
    edgecolors=GOLD,
    linewidths=1.4,
    zorder=5,
)
all_xy = [
    (number(row, "delta_x_locked_point"), number(row, "delta_w_median_clr"))
    for row in target
]
low = min(min(x, y) for x, y in all_xy) - 0.7
high = max(max(x, y) for x, y in all_xy) + 0.9
ax.plot([low, high], [low, high], color=MID, linestyle="--", linewidth=0.8, zorder=1)
ax.axhline(0, color="#9AA6AE", linewidth=0.7, zorder=0)
ax.axvline(0, color="#9AA6AE", linewidth=0.7, zorder=0)
ax.set_xlim(low, high)
ax.set_ylim(low, high)
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel(
    "Cross-sectional contrast, ΔX (CLR)",
    fontsize=8.6,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    labelpad=5,
)
ax.set_ylabel(
    "Median paired change, ΔW (CLR)",
    fontsize=8.6,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    labelpad=5,
)
ax.grid(color=GRID, linewidth=0.45)
figure23_style_ticks(ax, 8.0)

label_y = (
    number(lactobacillus_reverse[0], "delta_w_median_clr")
    + number(lactobacillus_reverse[1], "delta_w_median_clr")
) / 2
label_x = number(lactobacillus_reverse[0], "delta_x_locked_point")
ax.annotate(
    "Taiwan Lactobacillus\n6 & 12 mo · ΔX > 0, ΔW < 0",
    xy=(label_x, label_y),
    xytext=(6.25, -3.02),
    textcoords="data",
    ha="right",
    va="center",
    fontsize=8.0,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    color=DARK,
    bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "#D4DDE2", "alpha": 0.95},
    arrowprops={"arrowstyle": "->", "color": MID, "linewidth": 0.75},
)

handles = [
    Line2D(
        [0], [0], marker="o", color="none", markerfacecolor=FAMILY_COLORS[f],
        markeredgecolor=FAMILY_COLORS[f], markersize=5.0, label=SHORT_LABELS[f]
    )
    for f in FAMILIES
]
handles += [
    Line2D(
        [0], [0], marker="o", color="none", markerfacecolor="none",
        markeredgecolor=DARK, markersize=5.5, label="Simultaneous interval for ΔX − ΔW excludes 0"
    ),
    Line2D(
        [0], [0], marker="D", color="none", markerfacecolor="none",
        markeredgecolor=GOLD, markersize=5.5, label="Exploratory reduction in absolute magnitude"
    ),
    Line2D([0], [0], color=MID, linestyle="--", linewidth=0.8, label="Equal estimates (ΔW = ΔX)"),
]
legend_ax = fig.add_subplot(scatter_grid[0, 1])
legend_ax.set_axis_off()
legend_ax.text(
    0.02,
    0.98,
    "13/100 signed differences had\nintervals excluding 0",
    transform=legend_ax.transAxes,
    ha="left",
    va="top",
    fontsize=10.0,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    color=DARK,
)
legend_ax.text(
    0.02,
    0.77,
    "3/100 also showed exploratory\nreductions in magnitude (Megamonas)",
    transform=legend_ax.transAxes,
    ha="left",
    va="top",
    fontsize=8.6,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    color=FAMILY_TEXT_COLORS["mao_1M"],
)
legend_ax.legend(
    handles=handles,
    loc="upper left",
    bbox_to_anchor=(0.00, 0.57),
    ncol=1,
    prop=_figure23_legend_prop,
    labelspacing=0.62,
    handletextpad=0.5,
    borderaxespad=0.0,
)

ax = fig.add_subplot(grid[1, 0])
figure23_panel(ax, "B", "Direction of signed differences (ΔX − ΔW)", figure_left=(0.018, 0.088))
ax.set_axis_off()
matrix_ax = ax.inset_axes([0.00, 0.02, 1.0, 0.94])
matrix_ax.set_xlim(-2.60, 5.02)
matrix_ax.set_ylim(-1.55, 20.45)
matrix_ax.set_axis_off()
for column, family in enumerate(FAMILIES):
    matrix_ax.text(
        column + 0.5,
        20.0,
        ["Taiwan\n6 mo", "Taiwan\n12 mo", "Korea\n3 mo", "Russia\n1–3 d", "China\n1 mo"][column],
        ha="center",
        va="bottom",
        fontsize=8.6,
        fontfamily=FONT_FAMILY,
        fontweight="bold",
        color=FAMILY_TEXT_COLORS[family],
    )
for row_index, genus in enumerate(genus_order):
    y = 19 - row_index
    matrix_ax.text(
        -0.12,
        y,
        genus,
        ha="right",
        va="center",
        fontsize=8.1,
        fontfamily=FONT_FAMILY,
        fontweight="bold",
        color=DARK,
    )
    for column, family in enumerate(FAMILIES):
        row = by_cell[(genus, family)]
        x = column
        is_hit = flag(row["contrast_two_sided_joint_ci_excludes_zero"])
        is_meg = genus == "Megamonas"
        face = "#FFFFFF"
        edge = "#D9E0E4"
        linewidth = 0.55
        symbol = ""
        if is_hit:
            lo = number(row, "underlying_both_population_contrast_joint_lo_deltaX_minus_deltaW")
            hi = number(row, "underlying_both_population_contrast_joint_hi_deltaX_minus_deltaW")
            assert lo > 0 or hi < 0
            sign = "+" if lo > 0 else "−"
            face = BLUE if lo > 0 else RUST
            edge = GOLD if is_meg else face
            linewidth = 1.35 if is_meg else 0.65
            symbol = sign
        matrix_ax.add_patch(
            Rectangle(
                (x + 0.04, y - 0.36),
                0.92,
                0.72,
                facecolor=face,
                edgecolor=edge,
                linewidth=linewidth,
            )
        )
        if symbol:
            matrix_ax.text(
                x + 0.5,
                y,
                symbol,
                ha="center",
                va="center",
                fontsize=10.0,
                fontfamily=FONT_FAMILY,
                fontweight="bold",
                color="white",
            )
for x in range(6):
    matrix_ax.plot([x, x], [-0.38, 19.58], color="#E6EAED", linewidth=0.4, zorder=0)
matrix_ax.text(
    0.0,
    -0.62,
    "+ or −: interval excludes 0. Blank: interval includes 0.\n"
    "Gold border: exploratory reduction in absolute magnitude.",
    ha="left",
    va="top",
    fontsize=8.0,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    color=DARK,
)
save_main(fig, "Figure2")


# Figure 3: training-fold error and external paired comparisons remain separate.
training = read_csv("figure_source/Figure3_training_folds.csv")
external = read_csv("figure_source/Figure3_external_differences.csv")
assert len(training) == 3
assert len(external) == 5
training_labels = {
    "ZhangYF_2020": "Zhang YF 2020",
    "ZhangXY_2021": "Zhang XY 2021",
    "GuYY_2017": "Gu YY 2017",
}
external_labels = {
    "Finland · primary descriptive": "Finland (primary)",
    "Finland · all-post sensitivity": "Finland (all post samples)",
}

fig = plt.figure(figsize=(7.10, 7.50))
fig.text(0.018, 0.980, "A", va="top", fontsize=18, color="black")
fig.text(0.074, 0.976, "Prediction errors in held-out trials",
         va="top", fontsize=13, color="black")
ax = fig.add_axes((0.224, 0.626, 0.509, 0.289))
models = [
    ("mae_fixed_k", "Refitted scaling\n(kΔX)", BLUE, "o"),
    ("mae_null", "Zero prediction (0)", TEAL, "s"),
    ("mae_identity", "Unscaled prediction\n(ΔX)", MID, "D"),
]
ybase = np.arange(len(training))[::-1]
offsets = [0.23, 0.0, -0.23]
for (field, label, color, marker), offset in zip(models, offsets):
    values = [number(row, field) for row in training]
    yvals = ybase + offset
    ax.scatter(
        values,
        yvals,
        s=48,
        marker=marker,
        color=color,
        edgecolor="white",
        linewidth=0.6,
        zorder=3,
    )
    for x, y in zip(values, yvals):
        ax.annotate(
            f"{x:.3f}",
            (x, y),
            xytext=(6, 0),
            textcoords="offset points",
            fontsize=10.4,
            fontfamily=FONT_FAMILY,
            fontweight="bold",
            va="center",
            color="black",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 0.2},
        )
means = {
    field: float(np.mean([number(row, field) for row in training])
    )
    for field, _, _, _ in models
}
for field, label, color, marker in models:
    ax.axvline(means[field], color=color, linestyle=":", linewidth=0.95, alpha=0.85)
ax.set_yticks(
    ybase,
    [
        f"{training_labels[row['held_out_cohort']]}\nk={number(row, 'k_training'):.3f}"
        for row in training
    ],
)
ax.set_xlim(0, 1.47)
ax.set_ylim(-0.55, 2.55)
ax.set_xlabel(
    "Mean absolute error (CLR)",
    fontsize=11.4,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    labelpad=5,
)
ax.grid(axis="x", color=GRID, linewidth=0.45)
ax.set_axisbelow(True)
figure23_style_ticks(ax, 10.6)
ax.tick_params(axis="both", labelcolor="black")

figure3_training_legend = [
    Line2D(
        [0], [0], marker=marker, color=color, markersize=6.0, linewidth=0,
        label=f"{label}\nmean MAE {means[field]:.3f}"
    )
    for field, label, color, marker in models
]
fig.legend(
    handles=figure3_training_legend,
    loc="center left",
    bbox_to_anchor=(0.753, 0.768),
    prop={"family": FONT_FAMILY, "weight": "bold", "size": 9.7},
    labelspacing=0.85,
    handletextpad=0.45,
    borderaxespad=0.0,
)

fig.text(0.018, 0.513, "B", va="top", fontsize=18, color="black")
fig.text(0.074, 0.509, "Paired differences in prediction error in external studies",
         va="top", fontsize=13, color="black")

figure3_external_legend = [
    Line2D(
        [0], [0], marker="o", color=BLUE, markersize=6.0, linewidth=0,
        label="Fixed scaling minus zero prediction"
    ),
    Line2D(
        [0], [0], marker="s", color=MID, markersize=6.0, linewidth=0,
        label="Fixed scaling minus unscaled prediction"
    ),
    Line2D(
        [0], [0], marker="o", color=MID, markerfacecolor="white",
        markeredgecolor=MID, markersize=6.0, linewidth=0,
        label="Open markers: Finland point estimates"
    ),
]
fig.legend(
    handles=figure3_external_legend,
    loc="upper left",
    bbox_to_anchor=(0.072, 0.465),
    prop={"family": FONT_FAMILY, "weight": "bold", "size": 10.6},
    labelspacing=0.38,
    handletextpad=0.5,
    borderaxespad=0.0,
)

ax = fig.add_axes((0.282, 0.076, 0.691, 0.294))
yvals = np.arange(len(external))[::-1]
comparisons = [
    ("delta_k_minus_zero", "delta_k_minus_zero_lo", "delta_k_minus_zero_hi", 0.12, BLUE, "o"),
    (
        "delta_k_minus_identity",
        "delta_k_minus_identity_lo",
        "delta_k_minus_identity_hi",
        -0.12,
        MID,
        "s",
    ),
]
all_limits = [0.0]
for index, row in enumerate(external):
    for value_field, lo_field, hi_field, offset, color, marker in comparisons:
        x = number(row, value_field)
        lo = finite_or_bound(row.get(lo_field, ""))
        hi = finite_or_bound(row.get(hi_field, ""))
        if math.isfinite(lo):
            all_limits.append(lo)
        if math.isfinite(hi):
            all_limits.append(hi)
        if flag(row["interval_available"]) and math.isfinite(lo) and math.isfinite(hi):
            ax.errorbar(
                x,
                yvals[index] + offset,
                xerr=[[x - lo], [hi - x]],
                fmt=marker,
                color=color,
                ecolor=color,
                markersize=5.5,
                markeredgewidth=0.8,
                capsize=2.5,
                linewidth=1.0,
                elinewidth=0.95,
                zorder=3,
            )
        else:
            ax.scatter(
                [x],
                [yvals[index] + offset],
                marker=marker,
                s=48,
                facecolor="white",
                edgecolor=color,
                linewidth=1.1,
                zorder=3,
            )
        all_limits.append(x)
ax.axvline(0, color="black", linestyle="--", linewidth=0.9, zorder=0)
span = max(all_limits) - min(all_limits)
margin = max(0.025, span * 0.10)
ax.set_xlim(min(all_limits) - margin, max(all_limits) + margin)
ax.set_ylim(-0.60, len(external) - 0.35)
ax.set_yticks(
    yvals,
    [
        f"{external_labels.get(row['setting'], row['setting'])}\nn={row['n_treatment_control']}"
        for row in external
    ],
)
ax.set_xlabel(
    "Difference in mean absolute error (CLR)",
    fontsize=11.4,
    fontfamily=FONT_FAMILY,
    fontweight="bold",
    labelpad=5,
)
ax.grid(axis="x", color=GRID, linewidth=0.45)
ax.set_axisbelow(True)
ax.tick_params(axis="y", length=0, pad=5)
figure23_style_ticks(ax, 10.6)
ax.tick_params(axis="both", labelcolor="black")
save_main(fig, "Figure3", tight=False)
mpl.rcParams.update(_figure23_rc_before)

# Figure 4: visit leave-out Holm signal and the published S08 sensitivity counts.
leave_out = read_csv("figure_source/Figure4_leave_one_family_out.csv")
s08 = read_csv("supplement/S08_Joint_sensitivity.csv")
assert len(leave_out) == 5
s08_conditions = {
    "112bin_pseudo0.5_existing_primary": "112 features, 0.5",
    "112bin_pseudo0.1": "112 features, 0.1",
    "112bin_pseudo1.0": "112 features, 1.0",
    "111named_pseudo0.5": "111 named\nfeatures, 0.5",
}
s08_selected = [row for row in s08 if row["condition"] in s08_conditions]
assert len(s08_selected) == 4
expected_s08 = [
    (13, 100),
    (7, 100),
    (14, 100),
    (13, 95),
]
for row, expected in zip(s08_selected, expected_s08):
    observed = (
        int(float(row["T2_target_signed_intervals_excluding_zero"])),
        int(float(row["T2_frozen_target_cells_present"])),
    )
    assert observed == expected

# 6.5 in = 468 pt manuscript width. Keep text at or above 9 pt at final size.
fig = plt.figure(figsize=(6.5, 4.8))
grid = fig.add_gridspec(
    1,
    2,
    width_ratios=[1.08, 1.40],
    wspace=0.50,
    left=0.25,
    right=0.99,
    top=0.84,
    bottom=0.31,
)
ax_a = fig.add_subplot(grid[0, 0])
ax_b = fig.add_subplot(grid[0, 1])

for axis, letter, title in (
    (ax_a, "A", "Omit one visit at a time"),
    (ax_b, "B", "Vary the CLR settings"),
):
    axis_left = axis.get_position().x0
    figure23_panel(
        axis,
        letter,
        title,
        y=1.08,
        figure_left=(max(0.01, axis_left - 0.05), axis_left),
    )
    axis.texts[-1].set_fontsize(12)
    for heading in axis.texts:
        heading.set_color("black")

leave_order = ["mao_1M", "ds4_post", "ds3_3M", "ds2_12M", "ds2_6M"]
leave_lookup = {row["omitted_family"]: row for row in leave_out}
assert set(leave_lookup) == set(FAMILIES)
for index, family in enumerate(leave_order):
    row = leave_lookup[family]
    count = int(row["holm_significant_cells"])
    remaining = int(row["remaining_cells"])
    assert remaining == 448
    ax_a.barh(
        index,
        count,
        height=0.46,
        color=RUST if family == "mao_1M" else TEAL,
        alpha=0.92,
        zorder=2,
    )
    ax_a.text(
        max(count, 0) + 0.08,
        index,
        f"{count}/{remaining}",
        va="center",
        fontsize=10.8,
        fontweight="bold",
        fontfamily=FONT_FAMILY,
        color="black",
    )
ax_a.set_yticks(
    range(len(leave_order)),
    [f"Omit {FAMILY_LABELS[family]}" for family in leave_order],
)
ax_a.set_xlim(0, 2.0)
ax_a.set_xticks([0, 1])
ax_a.set_xlabel(
    "Significant ΔW sign tests\n(Holm-adjusted)",
    fontsize=10.2,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color="black",
    labelpad=8,
)
ax_a.grid(axis="x", color=GRID, linewidth=0.45)
ax_a.set_axisbelow(True)
ax_a.tick_params(axis="x", length=4, pad=5, colors=DARK)
ax_a.tick_params(axis="y", length=0, pad=6, colors=DARK)

row_positions = np.arange(len(s08_selected))[::-1]
for index, row in enumerate(s08_selected):
    hits = int(float(row["T2_target_signed_intervals_excluding_zero"]))
    denominator = int(float(row["T2_frozen_target_cells_present"]))
    baseline = row["condition"] == "112bin_pseudo0.5_existing_primary"
    color = BLUE if baseline else (GOLD if row["condition"] == "111named_pseudo0.5" else TEAL)
    ax_b.plot(
        [0, hits],
        [row_positions[index], row_positions[index]],
        color="#D8E0E4",
        linewidth=2.0,
        zorder=1,
    )
    ax_b.scatter(
        [hits],
        [row_positions[index]],
        s=52,
        color=color,
        edgecolor="white",
        linewidth=0.7,
        zorder=3,
    )
    ax_b.text(
        hits + 0.44,
        row_positions[index],
        f"{hits}/{denominator}",
        va="center",
        fontsize=10.8,
        fontweight="bold",
        fontfamily=FONT_FAMILY,
        color="black",
    )
ax_b.set_yticks(
    row_positions,
    [s08_conditions[row["condition"]] for row in s08_selected],
)
ax_b.set_xlim(0, 18)
ax_b.set_xticks([0, 5, 10, 15])
ax_b.set_xlabel(
    "ΔX − ΔW intervals\nexcluding 0 (count)",
    fontsize=10.2,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color="black",
    labelpad=8,
)
ax_b.grid(axis="x", color=GRID, linewidth=0.45)
ax_b.set_axisbelow(True)
ax_b.tick_params(axis="x", length=4, pad=5, colors=DARK)
ax_b.tick_params(axis="y", length=0, pad=6, colors=DARK)
ax_b.text(
    0,
    -0.52,
    "Rows give reference set size\nand pseudocount. Blue marks\nthe primary setting.",
    transform=ax_b.transAxes,
    ha="left",
    va="bottom",
    fontsize=9.8,
    fontweight="bold",
    fontfamily=FONT_FAMILY,
    color="black",
)

for axis in (ax_a, ax_b):
    for tick_label in axis.get_xticklabels() + axis.get_yticklabels():
        tick_label.set_fontfamily(FONT_FAMILY)
        tick_label.set_fontweight("bold")
        tick_label.set_fontsize(10.0)
        tick_label.set_color("black")
save_main(fig, "Figure4")

# Supplementary Figure S1: all 405 training ratios with study and pooled medians.
ratios = read_csv("figure_source/FigureS1_training_ratios.csv")
assert len(ratios) == 405
study_order = ["ZhangYF_2020", "ZhangXY_2021", "GuYY_2017"]
study_labels = {
    "ZhangYF_2020": "Zhang YF 2020",
    "ZhangXY_2021": "Zhang XY 2021",
    "GuYY_2017": "Gu YY 2017",
}
study_colors = {
    "ZhangYF_2020": BLUE,
    "ZhangXY_2021": TEAL,
    "GuYY_2017": VIOLET,
}
pooled = np.asarray([number(row, "ratio") for row in ratios], dtype=float)
assert np.all(np.isfinite(pooled))
q1, pooled_median, q3 = np.quantile(pooled, [0.25, 0.5, 0.75])
fig_s1 = plt.figure(figsize=(7.8, 4.95))
fig_s1.suptitle("Supplementary Figure S1", y=0.985, fontsize=11.5, color=DARK)
ax = fig_s1.add_subplot(111)
linthresh = 0.25
ax.set_xscale("symlog", linthresh=linthresh, linscale=0.65, base=10)
ax.axvspan(q1, q3, color=BLUE, alpha=0.09, zorder=0)
ax.axvline(0, color=MID, linewidth=0.9, linestyle="--", zorder=0)
ax.axvline(1, color="#9AA6AE", linewidth=0.9, linestyle=":", zorder=0)
ax.axvline(pooled_median, color=BLUE, linewidth=1.2, linestyle="-.", zorder=1)
for index, study in enumerate(study_order):
    values = np.asarray(
        [number(row, "ratio") for row in ratios if row["cohort"] == study],
        dtype=float,
    )
    assert len(values) == 135
    jitter = ((np.arange(len(values)) % 13) - 6) * 0.014
    y = 2 - index
    ax.scatter(
        values,
        np.full(len(values), y) + jitter,
        s=12,
        color=study_colors[study],
        alpha=0.48,
        edgecolor="none",
        zorder=2,
    )
    ax.scatter(
        [float(np.median(values))],
        [y],
        s=46,
        marker="D",
        facecolor="white",
        edgecolor=study_colors[study],
        linewidth=1.1,
        zorder=4,
    )

# Pad in display coordinates so markers fit at either end of the symlog axis.
scale_transform = ax.xaxis.get_transform()
bounds = scale_transform.transform([pooled.min(), pooled.max()])
padding = (bounds[1] - bounds[0]) * 0.018
ax.set_xlim(*scale_transform.inverted().transform(bounds + [-padding, padding]))
ax.set_yticks(
    [2, 1, 0],
    [f"{study_labels[s]} · n=135" for s in study_order],
    fontsize=9.0,
)
ax.set_ylim(-0.48, 2.48)
ax.set_xlabel("Species-level ratio ΔW/ΔX (symlog scale)", fontsize=9.2, labelpad=6)
ax.grid(axis="x", color=GRID, linewidth=0.45)
ax.set_axisbelow(True)
ax.tick_params(axis="x", labelsize=8.4, length=3)
handles = [
    Line2D([0], [0], color=MID, linestyle="--", linewidth=0.9, label="Zero"),
    Line2D([0], [0], color="#9AA6AE", linestyle=":", linewidth=0.9, label="Equal contrasts (1)"),
    Line2D([0], [0], color=BLUE, linestyle="-.", linewidth=1.2, label="Pooled median"),
    Line2D(
        [0],
        [0],
        marker="D",
        color="none",
        markerfacecolor="white",
        markeredgecolor=DARK,
        markersize=5.0,
        label="Within-study medians",
    ),
    Patch(facecolor=BLUE, edgecolor="none", alpha=0.09, label="Pooled IQR"),
]
ax.legend(
    handles=handles,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.02),
    ncol=5,
    fontsize=8.0,
    columnspacing=0.8,
    handletextpad=0.4,
    borderaxespad=0,
)
fig_s1.subplots_adjust(left=0.245, right=0.985, top=0.87, bottom=0.18)
fig_s1.text(
    0.245,
    0.024,
    f"405 species-by-trial ratios. Median k = {pooled_median:.3f} "
    f"(interquartile range {q1:.3f}–{q3:.3f}).\n"
    f"Range: {pooled.min():.3f} to {pooled.max():.3f}.",
    fontsize=8.0,
    color=MID,
)


# Supplementary Figure S2: every frozen genus × visit unit and both interval types.
effects = read_csv("figure_source/FigureS2_frozen_effects_100.csv")
assert len(effects) == 100
effects_by_cell = {(row["genus"], row["family"]): row for row in effects}
assert len(effects_by_cell) == 100
genus_order_s2 = [
    row["genus"] for row in effects if row["family"] == FAMILIES[0]
]
assert len(genus_order_s2) == 20 and len(set(genus_order_s2)) == 20
display_limit = 10.0
clipped_endpoints = 0
fig_s2, axes = plt.subplots(
    1,
    5,
    figsize=(8.25, 9.2),
    sharex=False,
    sharey=True,
    gridspec_kw={"wspace": 0.16},
)
fig_s2.suptitle("Supplementary Figure S2", y=0.985, fontsize=12.0, color=DARK)
for column, (axis, family) in enumerate(zip(axes, FAMILIES)):
    for row_index, genus in enumerate(genus_order_s2):
        row = effects_by_cell[(genus, family)]
        y = 19 - row_index
        dx = number(row, "delta_x_locked_point")
        xlo = finite_or_bound(row.get("delta_x_locked_lo", ""))
        xhi = finite_or_bound(row.get("delta_x_locked_hi", ""))
        dw = number(row, "delta_w_median_clr")
        wlo = finite_or_bound(row.get("delta_w_joint_bootstrap_lo", ""))
        whi = finite_or_bound(row.get("delta_w_joint_bootstrap_hi", ""))

        # Frozen discovery estimate and released bounds, on the upper track.
        left, right, xlo_arrow, xhi_arrow = clip_interval(xlo, xhi, display_limit)
        axis.hlines(y + 0.15, left, right, color="#85929A", linewidth=0.8, zorder=1)
        if xlo_arrow:
            axis.scatter(
                [-display_limit], [y + 0.15], marker="<", s=18, color="#687783",
                clip_on=False, zorder=3
            )
            clipped_endpoints += 1
        if xhi_arrow:
            axis.scatter(
                [display_limit], [y + 0.15], marker=">", s=18, color="#687783",
                clip_on=False, zorder=3
            )
            clipped_endpoints += 1
        if math.isfinite(dx):
            if dx < -display_limit:
                axis.scatter([-display_limit], [y + 0.15], marker="<", s=19, color=DARK, clip_on=False, zorder=4)
                clipped_endpoints += 1
            elif dx > display_limit:
                axis.scatter([display_limit], [y + 0.15], marker=">", s=19, color=DARK, clip_on=False, zorder=4)
                clipped_endpoints += 1
            else:
                axis.scatter(
                    [dx], [y + 0.15], marker="s", s=19, facecolor="white",
                    edgecolor=DARK, linewidth=0.85, zorder=4
                )

        # Median paired change and the released joint bootstrap interval, lower track.
        left, right, wlo_arrow, whi_arrow = clip_interval(wlo, whi, display_limit)
        axis.hlines(
            y - 0.15,
            left,
            right,
            color=FAMILY_COLORS[family],
            linewidth=1.0,
            zorder=1,
        )
        if wlo_arrow:
            axis.scatter(
                [-display_limit], [y - 0.15], marker="<", s=18,
                color=FAMILY_COLORS[family], clip_on=False, zorder=3
            )
            clipped_endpoints += 1
        if whi_arrow:
            axis.scatter(
                [display_limit], [y - 0.15], marker=">", s=18,
                color=FAMILY_COLORS[family], clip_on=False, zorder=3
            )
            clipped_endpoints += 1
        if math.isfinite(dw):
            if dw < -display_limit:
                axis.scatter(
                    [-display_limit], [y - 0.15], marker="<", s=19,
                    color=FAMILY_COLORS[family], clip_on=False, zorder=4
                )
                clipped_endpoints += 1
            elif dw > display_limit:
                axis.scatter(
                    [display_limit], [y - 0.15], marker=">", s=19,
                    color=FAMILY_COLORS[family], clip_on=False, zorder=4
                )
                clipped_endpoints += 1
            else:
                axis.scatter(
                    [dw], [y - 0.15], marker="o", s=19,
                    color=FAMILY_COLORS[family], edgecolor="white",
                    linewidth=0.45, zorder=4
                )

    axis.set_xscale("symlog", linthresh=0.5, linscale=0.65, base=10)
    axis.set_xlim(-display_limit, display_limit)
    axis.set_ylim(-0.72, 19.72)
    axis.axvline(0, color=MID, linewidth=0.7, linestyle="--", zorder=0)
    axis.set_axisbelow(True)
    axis.set_title(
        f"{FAMILY_LABELS[family]}\nn = {int(effects_by_cell[(genus_order_s2[0], family)]['n_pairs'])} pairs",
        fontsize=8.5,
        fontweight="bold",
        color=FAMILY_TEXT_COLORS[family],
        pad=6,
    )
    if column == 0:
        labels = ["−10", "0", ""]
    elif column == len(FAMILIES) - 1:
        labels = ["", "0", "+10"]
    else:
        labels = ["", "0", ""]
    axis.set_xticks([-10, 0, 10], labels, fontsize=8.0)
    axis.tick_params(axis="x", labelsize=8.0, length=2.5, pad=3)
    if column == 0:
        axis.set_yticks(range(20), genus_order_s2[::-1], fontsize=8.1)
        axis.tick_params(axis="y", length=0, pad=9)
    else:
        axis.tick_params(axis="y", left=False, labelleft=False)

legend_handles = [
    Line2D(
        [0], [0], marker="s", markerfacecolor="white", markeredgecolor=DARK,
        color="#85929A", linewidth=0.8, markersize=4.8,
        label="Discovery ΔX and nominal bootstrap interval",
    ),
    Line2D(
        [0], [0], marker="o", markerfacecolor=BLUE, markeredgecolor="white",
        color=BLUE, linewidth=1.0, markersize=4.8,
        label="Paired ΔW and simultaneous bootstrap interval",
    ),
    Line2D(
        [0], [0], marker=">", color=MID, linewidth=0, markersize=5.0,
        label="Estimate or bound beyond ±10 CLR",
    ),
]
fig_s2.legend(
    handles=legend_handles,
    loc="lower center",
    bbox_to_anchor=(0.62, 0.067),
    ncol=2,
    fontsize=8.0,
    columnspacing=0.8,
    handletextpad=0.45,
    borderaxespad=0,
    frameon=False,
)
fig_s2.supxlabel("CLR units (shared symlog scale; −10 to +10)", y=0.136, fontsize=9.2)
fig_s2.text(
    0.30,
    0.022,
    "The intervals describe ΔX and ΔW separately.\n"
    "Figure 2 reports the simultaneous intervals for their difference.",
    fontsize=8.0,
    color=MID,
)
fig_s2.subplots_adjust(left=0.30, right=0.99, top=0.92, bottom=0.19)

finish_text(fig_s1, "Supplementary Figure S1")
finish_text(fig_s2, "Supplementary Figure S2")


# One combined two-page supplementary PDF; each page remains vector text/line art.
with PdfPages(
    OUTPUT / "Supplementary_Figures.pdf",
    metadata={"Title": "Supplementary Figures S1 and S2", "Creator": "Feng et al.", "Producer": "Feng et al."},
) as pdf:
    pdf.savefig(fig_s1, bbox_inches="tight", facecolor="white")
    pdf.savefig(fig_s2, bbox_inches="tight", facecolor="white")
plt.close(fig_s1)
plt.close(fig_s2)

print(
    "Figure 1: 5 visit-specific comparisons; Taiwan visits share 10 participants.",
    flush=True,
)
print(
    f"Figure 2: {len(target)} points; {len(signed_hits)}/100 signed joint intervals exclude 0; "
    f"{len(megamonas_hits)} Megamonas units are exploratory.",
    flush=True,
)
print(
    f"Figure 3: {len(training)} held-out trials; {len(external)} external settings, including two Finland definitions.",
    flush=True,
)
print(
    "Figure 4 S08 target hits: "
    + ", ".join(
        f"{int(float(row['T2_target_signed_intervals_excluding_zero']))}/"
        f"{int(float(row['T2_frozen_target_cells_present']))}"
        for row in s08_selected
    ),
    flush=True,
)
print(
    f"Supplementary S1: {len(ratios)} ratios; pooled median={pooled_median:.6f}; "
    f"range={pooled.min():.6f} to {pooled.max():.6f}.",
    flush=True,
)
print(
    f"Supplementary S2: {len(effects)} cells; {clipped_endpoints} estimates/bounds marked outside ±{display_limit:g} CLR.",
    flush=True,
)
for path in sorted(OUTPUT.glob("*.pdf")) + sorted(OUTPUT.glob("*.png")):
    print(f"{path.name}\t{path.stat().st_size}", flush=True)

(OUTPUT / "text_geometry.json").write_text(json.dumps(TYPE_GEOMETRY, indent=2), encoding="utf-8")

# Preserve the public reproduction contract by copying all frozen figure-source
# CSVs verbatim. The renderers use these tables and do not recalculate results.
source_data = OUTPUT / "source_data"
source_data.mkdir(exist_ok=True)
for path in sorted((ROOT / "data" / "figure_source").glob("*.csv")):
    shutil.copyfile(path, source_data / path.name)
