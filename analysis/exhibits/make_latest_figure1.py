import csv
import hashlib
import json
import os
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "figure_source" / "Figure1_cohort_visits.csv"
OUTPUT = Path(os.environ["REPRO_OUTPUT"])
OUTPUT.mkdir(exist_ok=True)

font_dir = os.environ.get("REPRO_FONT_DIR")
if font_dir:
    font_manager.fontManager.addfont(Path(font_dir) / "arial.ttf")
    font_manager.fontManager.addfont(Path(font_dir) / "arialbd.ttf")
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.weight": "bold",
    "text.color": "black",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
})

with SOURCE.open(encoding="utf-8-sig", newline="") as source:
    visits = list(csv.DictReader(source))
expected = {
    ("Taiwan", "6 months"): 10,
    ("Taiwan", "12 months"): 10,
    ("Korea (Ajou)", "3 months"): 21,
    ("Russia", "post-op 1–3 days"): 28,
    ("China (Mao)", "1 month"): 45,
}
assert len(visits) == 5
assert {(row["cohort"], row["visit"]): int(row["n_pairs"]) for row in visits} == expected

figure = plt.figure(figsize=(7.1, 3.34), facecolor="white")
canvas = figure.add_axes((0, 0, 1, 1))
canvas.set_xlim(0, 1)
canvas.set_ylim(0, 1)
canvas.axis("off")


def text(x, y, label, size, align="left"):
    return canvas.text(x, y, label, fontsize=size, ha=align, va="center",
                       color="black", fontweight="bold", linespacing=1.18)


accent = "#376C70"
rule = "#D9E1E2"
text(.029, .904, "A", 18)
text(.082, .904, "Cross-sectional discovery", 13)
text(.429, .904, "B", 18)
text(.482, .904, "Paired follow-up across four cohorts", 13)
canvas.plot([.031, .383], [.838, .838], lw=.8, color=accent)
canvas.plot([.431, .965], [.838, .838], lw=.8, color=accent)

# The A flow preserves the discovery group sizes and the two feature counts.
steps = (
    (.708, "52 vs 52", "Postoperative patients\nand healthy controls"),
    (.488, "112", "Shared genus-level\nfeatures"),
    (.268, "20", "Features fixed for\npaired follow-up"),
)
for y, value, label in steps:
    text(.103, y, value, 16, "center")
    text(.186, y, label, 9.65)
for top, bottom in ((.646, .555), (.426, .335)):
    canvas.annotate("", xy=(.103, bottom), xytext=(.103, top),
                    arrowprops={"arrowstyle": "-|>", "color": accent, "lw": 1.0,
                                "mutation_scale": 8, "shrinkA": 0, "shrinkB": 0})

# List the actual visits rather than assigning a separate mostly empty column to each date.
visit_layout = {
    ("Taiwan", "6 months"): (.650, "6 months"),
    ("Taiwan", "12 months"): (.564, "12 months"),
    ("Korea (Ajou)", "3 months"): (.446, "3 months"),
    ("Russia", "post-op 1–3 days"): (.324, "1–3 days"),
    ("China (Mao)", "1 month"): (.202, "1 month"),
}
cohorts = {
    "Taiwan": (.607, "Taiwan", "PRJNA1188648"),
    "Korea (Ajou)": (.446, "South Korea · Ajou", "10.17632/hyndhh7xgn.1"),
    "Russia": (.324, "Russia", "PRJNA687360"),
    "China (Mao)": (.202, "Mainland China · Ye–Mao", "PRJNA1314443"),
}
text(.436, .760, "Cohort / data source", 9.2)
text(.758, .760, "Postoperative visit", 9.2, "center")
text(.944, .760, "Pairs", 9.2, "center")
for y in (.715, .506, .385, .263):
    canvas.plot([.431, .965], [y, y], lw=.45, color=rule)

for y, name, accession in cohorts.values():
    text(.436, y + .023, name, 10.1)
    text(.436, y - .030, accession, 8.55)
for row in visits:
    y, visit = visit_layout[(row["cohort"], row["visit"])]
    text(.758, y, visit, 10.05, "center")
    text(.944, y, row["n_pairs"], 10.65, "center")

# A small shared bracket joins the two Taiwanese visits without repeating their cohort label.
canvas.plot([.676, .664, .664, .676], [.650, .650, .564, .564],
            lw=.7, color=accent, solid_capstyle="round")
text(.436, .086, "Taiwan’s two visits share the same 10 participants.", 8.7)

figure.canvas.draw()
renderer = figure.canvas.get_renderer()
labels = canvas.texts
for i, a in enumerate(labels):
    a_box = a.get_window_extent(renderer)
    if not a.get_text():
        continue
    assert figure.bbox.contains(a_box.x0, a_box.y0)
    assert figure.bbox.contains(a_box.x1, a_box.y1)
    for b in labels[i + 1:]:
        if b.get_text():
            assert not a_box.overlaps(b.get_window_extent(renderer)), (a.get_text(), b.get_text())

figure.savefig(OUTPUT / "Figure1.pdf", metadata={"Creator": "Feng et al.", "Producer": "Feng et al."})
figure.savefig(OUTPUT / "Figure1.png", dpi=300, metadata={"Software": "Feng et al."})
figure.savefig(OUTPUT / "Figure1.svg", metadata={"Creator": "Feng et al."})
print(json.dumps({
    "visit_rows": len(visits),
    "pair_counts_by_source_order": [int(row["n_pairs"]) for row in visits],
    "fixed_discovery_counts": [52, 52, 112, 20],
    "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    "panel_letters_pt": 18,
    "panel_titles_pt": 13,
    "all_labels_black_and_nonoverlapping": True,
}, indent=2))
