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


def save(fig, png_path):
    fig.savefig(png_path)
    fig.savefig(os.path.splitext(png_path)[0] + ".pdf")
    plt.close(fig)
