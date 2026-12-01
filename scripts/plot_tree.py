"""
Circular plot of the species-deduplicated IQ-TREE tree with three rings:
clade, foldedness (fraction of residues confident; real AF2 where AFDB has
a model, otherwise predicted) and identity to the human DBD. The
highlighted homologs from rank_candidates.py (`highlight_no`) and human
BRCA2 are marked, so you can see where the candidates sit phylogenetically.

The ML tree is unrooted; it's midpoint-rooted here for display only - not a
claim about where the true root of the BRCA2 family lies.

Usage:
    python plot_tree.py <homologs.dedup.treefile> <candidates.tsv> <out.png>
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch, Wedge

import plot_style as ps

INK, INK_2, BRANCH = ps.INK, ps.INK_2, "#9a9993"
CLADES = list(zip(  # fixed order, validated palette slots 1-5
    ["Vertebrates", "Invertebrates", "Fungi", "Plants", "Other eukaryotes"], ps.PALETTE))
NO_DATA = "#ecebe7"
BLUES = LinearSegmentedColormap.from_list("blues", ["#cde2fb", "#3987e5", "#0d366b"])
GREYS = LinearSegmentedColormap.from_list("greys", ["#f0efec", "#898781", "#2b2a27"])


def clade_of(lineage: str) -> str:
    parts = lineage.split(";") if isinstance(lineage, str) else []
    if "Vertebrata" in parts:
        return "Vertebrates"
    if "Metazoa" in parts:
        return "Invertebrates"
    if "Fungi" in parts:
        return "Fungi"
    if "Viridiplantae" in parts:
        return "Plants"
    return "Other eukaryotes"


def layout(tree):
    """Tip angles in ladderized order; node radius = root distance."""
    tips = tree.get_terminals()
    angle = {t: 2 * np.pi * i / len(tips) for i, t in enumerate(tips)}
    radius = {tree.root: 0.0}
    for clade in tree.find_clades(order="preorder"):
        for child in clade.clades:
            radius[child] = radius[clade] + (child.branch_length or 0.0)
    for clade in tree.find_clades(order="postorder"):
        if clade.clades:
            angle[clade] = np.mean([angle[c] for c in clade.clades])
    return angle, radius


def polar(ax, theta, r, **kw):
    ax.plot(r * np.cos(theta), r * np.sin(theta), **kw)


def spread(angles: list[float], min_gap: float) -> list[float]:
    """Nudge sorted label angles apart so numbers don't overlap."""
    out = list(angles)
    for _ in range(50):
        for i in range(1, len(out)):
            if out[i] - out[i - 1] < min_gap:
                mid = (out[i] + out[i - 1]) / 2
                out[i - 1], out[i] = mid - min_gap / 2, mid + min_gap / 2
    return out


def main(tree_path, cand_path, out_path):
    tree = Phylo.read(tree_path, "newick")
    tree.root_at_midpoint()
    tree.ladderize()
    cand = pd.read_csv(cand_path, sep="\t").set_index("uniprot_id")
    angle, radius = layout(tree)
    rmax = max(radius.values())

    ps.apply()
    fig = plt.figure(figsize=(ps.DOUBLE, ps.DOUBLE * 0.78))
    ax = fig.add_axes([0.25, 0.0, 0.75, 1.0])
    ax.set_aspect("equal")
    ax.axis("off")

    for clade in tree.find_clades(order="preorder"):
        if not clade.clades:
            continue
        r = radius[clade]
        child_angles = [angle[c] for c in clade.clades]
        arc = np.linspace(min(child_angles), max(child_angles), 40)
        polar(ax, arc, np.full_like(arc, r), color=BRANCH, lw=0.25)
        for c in clade.clades:
            polar(ax, np.array([angle[c]] * 2), np.array([r, radius[c]]), color=BRANCH, lw=0.25)

    tips = tree.get_terminals()
    width = 360 / len(tips)
    rings = [(1.03, 0.05), (1.09, 0.05), (1.15, 0.05)]  # (inner radius, thickness) x rmax
    clade_colour = dict(CLADES)
    for t in tips:
        row = cand.loc[t.name]
        a = np.degrees(angle[t])
        values = [
            clade_colour[clade_of(row["lineage"])],
            BLUES(row["fold_frac_confident"]),
            GREYS(row["closeness_dbd"]) if pd.notna(row["closeness_dbd"]) else NO_DATA,
        ]
        for (r0, dr), colour in zip(rings, values):
            ax.add_patch(Wedge((0, 0), (r0 + dr) * rmax, a - width / 2, a + width / 2,
                               width=dr * rmax, facecolor=colour, edgecolor="none"))

    # Highlighted homologs: numbered callouts outside the rings.
    marks = [(angle[t], int(cand.loc[t.name, "highlight_no"])) for t in tips
             if pd.notna(cand.loc[t.name, "highlight_no"])]
    human = next(t for t in tips if t.name == "P51587")
    marks.append((angle[human], "H"))
    marks.sort(key=lambda m: m[0])
    label_angles = spread([m[0] for m in marks], np.radians(4.5))
    for (a, label), la in zip(marks, label_angles):
        r_tip, r_lab = 1.205 * rmax, 1.36 * rmax
        ax.plot([r_tip * np.cos(a), r_lab * 0.97 * np.cos(la)],
                [r_tip * np.sin(a), r_lab * 0.97 * np.sin(la)], color=INK, lw=0.4)
        ax.scatter([r_tip * np.cos(a)], [r_tip * np.sin(a)], s=3, color=INK, zorder=5, linewidths=0)
        ax.text(r_lab * np.cos(la), r_lab * np.sin(la), str(label), fontsize=ps.SMALL,
                fontweight="bold", color=INK, ha="center", va="center")

    # Left column: numbered key, clade legend, ring colour scales.
    key = cand[cand["highlight_no"].notna()].sort_values("highlight_no")
    entries = [(str(int(r.highlight_no)), r.species_name) for r in key.itertuples()]
    entries.append(("H", "Homo sapiens"))
    top, step = 0.97, 0.026
    fig.text(0.01, top, "Pareto-front homologs", fontweight="bold", va="top")
    for k, (no, name) in enumerate(entries):
        y = top - 0.035 - k * step
        fig.text(0.025, y, no, fontweight="bold", ha="right", va="top", fontsize=ps.SMALL)
        fig.text(0.035, y, name, style="italic", va="top", fontsize=ps.SMALL)

    y = top - 0.035 - len(entries) * step - 0.03
    fig.text(0.01, y, "Rings (inner to outer)", fontweight="bold", va="top")
    fig.text(0.01, y - 0.033, "Clade", va="top", fontsize=ps.SMALL)
    fig.legend(handles=[Patch(color=c, label=n) for n, c in CLADES], loc="upper left",
               bbox_to_anchor=(0.005, y - 0.05), fontsize=ps.SMALL, handlelength=1.0,
               handleheight=0.8)
    y -= 0.05 + len(CLADES) * 0.026 - 0.01
    for cmap, title, ticks in [(BLUES, "Fraction confident", ["0", "0.5", "1"]),
                               (GREYS, "DBD identity to human (%)", ["0", "50", "100"])]:
        fig.text(0.01, y, title, va="top", fontsize=ps.SMALL)
        cax = fig.add_axes([0.012, y - 0.05, 0.17, 0.012])
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap), cax=cax, orientation="horizontal")
        cb.set_ticks([0, 0.5, 1])
        cb.set_ticklabels(ticks)
        cb.ax.tick_params(labelsize=ps.TINY, width=0.5, length=2, pad=1)
        cb.outline.set_visible(False)
        y -= 0.1
    nd = fig.add_axes([0.012, y - 0.012, 0.012, 0.012])
    nd.set_facecolor(NO_DATA)
    nd.set_xticks([])
    nd.set_yticks([])
    for sp in nd.spines.values():
        sp.set_visible(False)
    fig.text(0.03, y - 0.006, "No unambiguous DBD alignment", va="center", fontsize=ps.TINY)

    lim = 1.45 * rmax
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ps.save(fig, out_path)
    print(f"Tree figure -> {out_path}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
