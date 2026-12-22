# -*- coding: utf-8 -*-
"""Layout Figures 1 and 2 from the frozen aggregate source files.
No inferential values are recalculated; panel marks are mapped from released flags.
"""
from __future__ import annotations
import csv
import os
from pathlib import Path
import math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(os.environ['REPRO_OUTPUT'])
SRC = ROOT / 'data' / 'figure_source'
SUP = ROOT / 'data' / 'supplement'
REF = ROOT / 'data' / 'reference'
OUT.mkdir(parents=True, exist_ok=True)

font_dir = os.environ.get('REPRO_FONT_DIR')
if font_dir:
    font_manager.fontManager.addfont(Path(font_dir) / 'arial.ttf')
    font_manager.fontManager.addfont(Path(font_dir) / 'arialbd.ttf')
mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
    'font.weight': 'bold',
    'axes.labelweight': 'bold',
    'axes.titleweight': 'bold',
    'font.size': 7.4,
    'axes.labelsize': 7.4,
    'axes.titlesize': 8.8,
    'xtick.labelsize': 6.8,
    'ytick.labelsize': 6.8,
    'axes.linewidth': 0.65,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'svg.fonttype': 'none',
    'savefig.facecolor': 'white',
    'axes.facecolor': 'white',
})

DARK = '#263746'
MID = '#687783'
GRID = '#DDE4E8'
COHORTS = {
    'ds2_6M': ('Taiwan · 6 mo', '#356C9A'),
    'ds2_12M': ('Taiwan · 12 mo', '#4E9A9A'),
    'ds3_3M': ('Ajou · 3 mo', '#8778A9'),
    'ds4_post': ('Russia · 1–3 d', '#BE715E'),
    'mao_1M': ('Ye–Mao · 1 mo', '#B88735'),
}


def read_rows(path: Path):
    with path.open('r', newline='', encoding='utf-8-sig') as handle:
        return list(csv.DictReader(handle))


def save(fig, stem):
    fig.savefig(OUT / f'{stem}.svg', bbox_inches='tight', pad_inches=0.035, facecolor='white', metadata={'Creator': 'Feng et al.'})
    fig.savefig(OUT / f'{stem}.pdf', bbox_inches='tight', pad_inches=0.035, facecolor='white', metadata={'Creator': 'Feng et al.', 'Producer': 'Feng et al.'})
    fig.savefig(OUT / f'{stem}.png', dpi=300, bbox_inches='tight', pad_inches=0.035, facecolor='white', metadata={'Software': 'Feng et al.'})
    plt.close(fig)


def panel_header(fig, x, y, letter, title):
    fig.text(x, y, letter, ha='left', va='top', fontsize=18, fontweight='bold', color=DARK)
    fig.text(x + 0.045, y - 0.006, title, ha='left', va='top', fontsize=8.8, fontweight='bold', color=DARK)


# Figure 1: a simple discovery sequence and aligned follow-up visit grid.
visits = read_rows(SRC / 'Figure1_cohort_visits.csv')
fig = plt.figure(figsize=(7.3, 3.85), facecolor='white')
panel_header(fig, 0.055, 0.94, 'A', 'Cross-sectional discovery')
panel_header(fig, 0.345, 0.94, 'B', 'Paired follow-up across four cohorts and five visits')

ax_a = fig.add_axes([0.055, 0.15, 0.245, 0.68])
ax_a.set_axis_off()
ax_a.set_xlim(0, 1)
ax_a.set_ylim(0, 1)
steps = [
    (0.78, '52 vs 52', 'postoperative participants\nand healthy controls'),
    (0.49, '112', 'shared genus-level\nfeatures'),
    (0.20, '20', 'features frozen for\npaired follow-up'),
]
for y, number, label in steps:
    ax_a.text(0.5, y, number, ha='center', va='center', fontsize=13.2, fontweight='bold', color=DARK)
    ax_a.text(0.5, y - 0.095, label, ha='center', va='top', fontsize=7.1, fontweight='bold', color=MID, linespacing=1.12)
for y0, y1 in [(0.577, 0.540), (0.285, 0.247)]:
    ax_a.annotate('', xy=(0.5, y1), xytext=(0.5, y0), arrowprops={'arrowstyle': '-|>', 'lw': 0.85, 'color': MID, 'shrinkA': 0, 'shrinkB': 0})

ax_b = fig.add_axes([0.345, 0.16, 0.615, 0.66])
ax_b.set_axis_off()
ax_b.set_xlim(0, 1)
ax_b.set_ylim(0, 1)
visit_labels = ['1–3 days', '1 month', '3 months', '6 months', '12 months']
col_x = [0.39, 0.53, 0.67, 0.81, 0.95]
for x, label in zip(col_x, visit_labels):
    ax_b.text(x, 0.92, label, ha='center', va='bottom', fontsize=6.9, fontweight='bold', color=DARK)
    ax_b.plot([x, x], [0.12, 0.85], color=GRID, lw=0.5, zorder=0)

row_info = [
    ('Taiwan', 'PRJNA1188648', 0.72, '#356C9A'),
    ('South Korea · Ajou', 'Mendeley 10.17632/hyndhh7xgn.1', 0.54, '#8778A9'),
    ('Russia', 'PRJNA687360', 0.36, '#BE715E'),
    ('Mainland China · Ye–Mao', 'PRJNA1314443', 0.18, '#B88735'),
]
visit_x = {'6 months': col_x[3], '12 months': col_x[4], '3 months': col_x[2], 'post-op 1–3 days': col_x[0], '1 month': col_x[1]}
row_by_cohort = {'Taiwan': 0, 'Korea (Ajou)': 1, 'Russia': 2, 'China (Mao)': 3}
row_y = {'Taiwan': 0.72, 'Korea (Ajou)': 0.54, 'Russia': 0.36, 'China (Mao)': 0.18}
row_color = {'Taiwan': '#356C9A', 'Korea (Ajou)': '#8778A9', 'Russia': '#BE715E', 'China (Mao)': '#B88735'}
for name, source, y, color in row_info:
    ax_b.text(0.015, y + 0.025, name, ha='left', va='center', fontsize=7.2, fontweight='bold', color=DARK)
    ax_b.text(0.015, y - 0.040, source, ha='left', va='center', fontsize=6.1, fontweight='bold', color=MID)

for row in visits:
    cohort = row['cohort']
    x = visit_x[row['visit']]
    y = row_y[cohort]
    color = row_color[cohort]
    ax_b.scatter([x], [y + 0.005], s=34, color=color, edgecolor='white', linewidth=0.6, zorder=2)
    ax_b.text(x, y - 0.045, f"{row['n_pairs']} pairs", ha='center', va='top', fontsize=6.1, fontweight='bold', color=DARK)

fig.text(0.345, 0.055, 'Visit columns are categorical; Taiwan’s two visits share the same 10 participants.', ha='left', va='bottom', fontsize=6.6, fontweight='bold', color=MID)
save(fig, 'Figure1')

# Figure 2: the plotted observations, flags, and ordering are taken directly
# from the released aggregate data.
points = read_rows(SRC / 'Figure2_frozen_100_source.csv')
joint = read_rows(SUP / 'S03_Joint_560.csv')
frozen = read_rows(REF / 'T2_frozen_signature.csv')
assert len(points) == 100
order = [r['genus'] for r in frozen]
map_joint = {(r['family'], r['genus']): r for r in joint}
family_order = list(COHORTS)
assert len(order) == 20
assert set((r['family'], r['genus']) for r in points) == {
    (family, genus) for family in family_order for genus in order
}

width, height = 522, 562
fig = plt.figure(figsize=(width / 72, height / 72), facecolor='white')
ink = '#111111'
gold = '#9b6811'
positive_fill = '#356c9a'
negative_fill = '#a95947'


def put(x, y, label, size, **kwargs):
    kwargs.setdefault('ha', 'left')
    kwargs.setdefault('va', 'center')
    kwargs.setdefault('color', ink)
    return fig.text(x / width, y / height, label, fontsize=size,
                    fontweight='bold', **kwargs)


def axes_at(x, y, w, h):
    return fig.add_axes([x / width, y / height, w / width, h / height])


def marked(family, genus, field):
    return map_joint[(family, genus)][field].lower() == 'true'


put(9, 547, 'A', 18)
put(32, 547, 'Frozen cross-sectional contrast and paired change', 12.5)
put(9, 302, 'B', 18)
put(32, 302, 'Sign of ΔX − ΔW by feature and visit', 12.5)

ax = axes_at(48, 347, 222, 181)
xy = [(float(r['delta_x_locked_point']), float(r['delta_w_median_clr'])) for r in points]
lo = min(min(x, y) for x, y in xy) - 0.35
hi = max(max(x, y) for x, y in xy) + 0.35
count_signed = 0
count_mag = 0
for r, (x, y) in zip(points, xy, strict=True):
    family, genus = r['family'], r['genus']
    _, color = COHORTS[family]
    signed = r['contrast_two_sided_joint_ci_excludes_zero'].lower() == 'true'
    assert signed == marked(family, genus, 'joint_delta_x_minus_delta_w_excludes_zero')
    magnitude = marked(family, genus, 'joint_abs_magnitude_reduction_excludes_zero')
    count_signed += signed
    count_mag += magnitude
    ax.scatter([x], [y], s=29, marker='o', facecolor=color, edgecolor=color,
               linewidth=0.65, alpha=0.92, zorder=3)
    if signed:
        ax.scatter([x], [y], s=54, marker='o', facecolor='none', edgecolor=ink,
                   linewidth=1.2, zorder=4)
    if magnitude:
        ax.scatter([x], [y], s=67, marker='D', facecolor='none', edgecolor=gold,
                   linewidth=1.4, zorder=5)

assert (count_signed, count_mag) == (13, 3)
ax.plot([lo, hi], [lo, hi], color='#61666c', ls=(0, (3, 2)), lw=1.0, zorder=1)
ax.axhline(0, color='#7f858c', lw=0.9, zorder=0)
ax.axvline(0, color='#bdc3c9', lw=0.75, zorder=0)
ax.set_xlim(lo, hi)
ax.set_ylim(lo, hi)
ax.set_aspect('equal', adjustable='box')
ax.set_xlabel('Frozen discovery contrast, ΔX (CLR)', fontsize=10.4, labelpad=5, color=ink)
ax.set_ylabel('Median paired change, ΔW (CLR)', fontsize=10.4, labelpad=5, color=ink)
ax.tick_params(length=3.0, width=0.7, pad=3, labelsize=10, colors=ink)
ax.grid(color=GRID, lw=0.55)

labels = axes_at(0, 0, width, height)
labels.set_axis_off()
labels.set_xlim(0, width)
labels.set_ylim(0, height)
labels.set_zorder(2)
put(286, 508, f'{count_signed}/100', 16)
put(356, 508, 'Signed joint intervals\nexcluded zero', 10.0, linespacing=1.12)
put(286, 470, f'{count_mag}/100', 16, color=gold)
put(356, 470, 'Also showed smaller absolute\npaired changes (exploratory)',
    10.0, linespacing=1.12)
put(286, 438, 'All three involved Megamonas.', 9.5)
put(286, 414, 'Lactobacillus: ΔX > 0 and ΔW < 0\nat both Taiwan visits.',
    9.5, linespacing=1.12)
labels.plot([286, 511], [397, 397], color=GRID, lw=0.9, clip_on=False)
put(287, 386, 'Visit', 9.5)
put(404, 386, 'Plot markers', 9.5)
for (_, (label, color)), y in zip(COHORTS.items(), (373, 360, 347, 334, 321)):
    labels.scatter([291], [y], s=33, color=color, edgecolor='white', linewidth=0.6)
    put(301, y, label, 9.3)
labels.scatter([408], [370], s=49, marker='o', facecolor='none', edgecolor=ink, linewidth=1.2)
put(419, 370, 'Joint interval\nexcludes zero', 9.2, linespacing=1.10)
labels.scatter([408], [345], s=54, marker='D', facecolor='none', edgecolor=gold, linewidth=1.3)
put(419, 345, 'Exploratory\nmagnitude reduction', 9.2, linespacing=1.10)
labels.plot([401, 414], [321, 321], color='#61666c', ls=(0, (3, 2)), lw=1.0)
put(419, 321, 'Equal estimates (y = x)', 9.2)

heat = axes_at(168, 30, 343, 230)
heat.set_xlim(-0.55, 4.55)
heat.set_ylim(-0.55, len(order) - 0.45)
heat.invert_yaxis()
heat.set_yticks(range(len(order)), [name.replace('_', ' ') for name in order],
                fontweight='bold', fontsize=9.7, color=ink)
heat.set_xticks(range(len(family_order)), [
    'Taiwan\n6 mo', 'Taiwan\n12 mo', 'Ajou\n3 mo', 'Russia\n1–3 d', 'Ye–Mao\n1 mo'
], fontweight='bold', fontsize=10.4, color=ink)
heat.tick_params(axis='x', top=False, bottom=False, labeltop=True, labelbottom=False, pad=5, length=0)
heat.tick_params(axis='y', left=False, right=False, labelleft=True, labelright=False, pad=5, length=0)
for yi, genus in enumerate(order):
    for xi, family in enumerate(family_order):
        r = map_joint[(family, genus)]
        excludes = r['joint_delta_x_minus_delta_w_excludes_zero'].lower() == 'true'
        magnitude = r['joint_abs_magnitude_reduction_excludes_zero'].lower() == 'true'
        lower = float(r['boot_joint_maxT_deltaX_minus_deltaW_lo'])
        upper = float(r['boot_joint_maxT_deltaX_minus_deltaW_hi'])
        sign = '+' if lower > 0 else '−' if upper < 0 else ''
        assert bool(sign) == excludes
        fill = positive_fill if sign == '+' else negative_fill if sign == '−' else 'white'
        heat.add_patch(Rectangle((xi - 0.44, yi - 0.38), 0.88, 0.76, facecolor=fill,
                                 edgecolor=gold if magnitude else '#cfd8df',
                                 linewidth=1.25 if magnitude else 0.6))
        if excludes:
            heat.text(xi, yi, sign, ha='center', va='center', fontsize=10.5,
                      fontweight='bold', color='white')
for spine in heat.spines.values():
    spine.set_visible(False)

put(20, 18, '+ / −: simultaneous interval excludes 0. Blank: interval includes 0.', 9.4)
put(20, 6, 'Gold outline: exploratory reduction in absolute magnitude.', 9.4)

fig.canvas.draw()
renderer = fig.canvas.get_renderer()
frame = fig.bbox
for artist in fig.texts + ax.get_xticklabels() + ax.get_yticklabels() + [
    ax.xaxis.label, ax.yaxis.label, *heat.get_xticklabels(), *heat.get_yticklabels()
]:
    box = artist.get_window_extent(renderer)
    assert box.x0 >= frame.x0 - 0.5 and box.y0 >= frame.y0 - 0.5, artist.get_text()
    assert box.x1 <= frame.x1 + 0.5 and box.y1 <= frame.y1 + 0.5, artist.get_text()

fig.savefig(OUT / 'Figure2.svg', facecolor='white', metadata={'Creator': 'Feng et al.'})
fig.savefig(OUT / 'Figure2.pdf', facecolor='white', metadata={'Creator': 'Feng et al.', 'Producer': 'Feng et al.'})
fig.savefig(OUT / 'Figure2.png', dpi=600, facecolor='white', metadata={'Software': 'Feng et al.'})
plt.close(fig)
print(f'Figure 2 units: {len(points)}, signed exclusions: {count_signed}, magnitude reductions: {count_mag}')
