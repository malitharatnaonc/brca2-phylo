"""
Shared publication style for every figure in the pipeline.

    import plot_style as ps
    ps.apply()
    fig, ax = plt.subplots(figsize=(ps.SINGLE, 2.4))
    ...
    ps.save(fig, "results/figures/name.png")   # also writes name.pdf

- Arial throughout (Helvetica / Liberation Sans as metric-compatible
  fallbacks, e.g. on Nemo where Arial isn't installed).
- Sizes for figures printed at journal column width: 7 pt text, 6 pt tick
  labels, 0.6 pt axes; widths SINGLE (89 mm), ONE_HALF (120 mm) and
  DOUBLE (183 mm) - Nature/Cell column widths.
- save() writes a 600 dpi PNG and a vector PDF with TrueType (type 42)
  fonts, so the text stays editable in Illustrator / Inkscape.
- No chart titles or footnotes inside the figure: what used to be there is
  in docs/figure_captions.md, as draft figure legends.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

MM = 1 / 25.4
SINGLE, ONE_HALF, DOUBLE = 89 * MM, 120 * MM, 183 * MM

INK, INK_2, INK_3 = "#0b0b0b", "#52514e", "#898781"
# Validated categorical palette, fixed order (dataviz validate_palette.js).
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]

FONT = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
TEXT, SMALL, TINY = 7, 6, 5


def apply():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": FONT,
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.cal": "Arial",
        "font.size": TEXT, "axes.labelsize": TEXT, "axes.titlesize": TEXT,
        "xtick.labelsize": SMALL, "ytick.labelsize": SMALL, "legend.fontsize": SMALL,
        "legend.title_fontsize": SMALL,
        "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
        "xtick.color": INK, "ytick.color": INK,
        "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "axes.labelpad": 2.5,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "lines.linewidth": 0.8, "patch.linewidth": 0.5,
        "legend.frameon": False, "legend.handlelength": 1.2, "legend.handletextpad": 0.4,
        "legend.borderaxespad": 0.2, "legend.labelspacing": 0.3,
        "figure.facecolor": "white", "savefig.facecolor": "white",
        "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


def panel_label(ax, letter, x=-0.02, y=1.0):
    """Bold lowercase panel letter at the axes' top-left, outside the frame."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="right", va="bottom")


def place_labels(ax, xs, ys, labels, fontsize=4.5, style="normal", obstacles=None):
    """Greedy label placement in points: each label tries a few offsets
    around its marker and takes the first that clears the labels already
    placed (and the other markers), so clustered points stay readable.
    `obstacles` = (xs, ys) of further markers to keep clear of (default:
    only the labelled ones). Call after the axes limits and figure layout
    are final."""
    to_pt = 72 / ax.figure.dpi
    pts = ax.transData.transform(np.column_stack([xs, ys])) * to_pt
    others = pts if obstacles is None else \
        ax.transData.transform(np.column_stack(obstacles)) * to_pt
    w_digit, h = 0.6 * fontsize, 0.8 * fontsize
    offsets = [(2, 1.5), (2, -1.5 - h), (-2, 1.5), (-2, -1.5 - h), (4, 5), (4, -5 - h),
               (-4, 5), (-4, -5 - h), (7, -h / 2), (-7, -h / 2)]
    placed = []  # boxes (x0, y0, x1, y1) in points
    data = list(zip(np.asarray(xs, float), np.asarray(ys, float)))
    for (px, py), xy, text in sorted(zip(pts.tolist(), data, labels), key=lambda t: -t[0][1]):
        w = w_digit * len(text)
        for dx, dy in offsets:
            x0 = px + dx if dx > 0 else px + dx - w
            box = (x0, py + dy, x0 + w, py + dy + h)
            clear = all(box[2] < b[0] or box[0] > b[2] or box[3] < b[1] or box[1] > b[3]
                        for b in placed)
            clear &= not any(box[0] - 1.5 < qx < box[2] + 1.5 and box[1] - 1.5 < qy < box[3] + 1.5
                             for qx, qy in others.tolist() if (qx, qy) != (px, py))
            if clear:
                break
        placed.append(box)
        ax.annotate(text, xy,
                    xytext=(box[0] - px, box[1] - py), textcoords="offset points",
                    fontsize=fontsize, fontweight="bold" if style == "normal" else "normal",
                    style=style, ha="left", va="bottom", zorder=5)


def save(fig, png_path):
    fig.savefig(png_path)
    fig.savefig(os.path.splitext(png_path)[0] + ".pdf")
    plt.close(fig)
