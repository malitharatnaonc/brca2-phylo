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

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch, Wedge

INK, INK_2, BRANCH = "#0b0b0b", "#52514e", "#9a9993"
CLADES = [  # fixed order, validated palette slots 1-5
    ("Vertebrates", "#2a78d6"),
    ("Invertebrates", "#eb6834"),
    ("Fungi", "#1baf7a"),
    ("Plants", "#eda100"),
    ("Other eukaryotes", "#e87ba4"),
]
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

    fig, ax = plt.subplots(figsize=(11, 11))
    ax.set_aspect("equal")
    ax.axis("off")

    for clade in tree.find_clades(order="preorder"):
        if not clade.clades:
            continue
        r = radius[clade]
        child_angles = [angle[c] for c in clade.clades]
        arc = np.linspace(min(child_angles), max(child_angles), 40)
        polar(ax, arc, np.full_like(arc, r), color=BRANCH, lw=0.35)
        for c in clade.clades:
            polar(ax, np.array([angle[c]] * 2), np.array([r, radius[c]]), color=BRANCH, lw=0.35)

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

    # Direct clade labels (some clade colours are low-contrast on white).
    names = [clade_of(cand.loc[t.name, "lineage"]) for t in tips]
    i = 0
    while i < len(tips):
        j = i
        while j + 1 < len(tips) and names[j + 1] == names[i]:
            j += 1
        if j - i >= 40:
            mid = (angle[tips[i]] + angle[tips[j]]) / 2
            r = 1.25 * rmax
            ax.text(r * np.cos(mid), r * np.sin(mid), names[i], fontsize=8, color=INK,
                    ha="center", va="center", rotation=np.degrees(mid) - 90
                    if np.sin(mid) >= 0 else np.degrees(mid) + 90)
        i = j + 1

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
                [r_tip * np.sin(a), r_lab * 0.97 * np.sin(la)], color=INK, lw=0.6)
        ax.scatter([r_tip * np.cos(a)], [r_tip * np.sin(a)], s=10, color=INK, zorder=5)
        ax.text(r_lab * np.cos(la), r_lab * np.sin(la), str(label), fontsize=9,
                fontweight="bold", color=INK, ha="center", va="center")

    key = cand[cand["highlight_no"].notna()].sort_values("highlight_no")
    lines = [f"{int(r.highlight_no):>2}  {r.species_name}" for r in key.itertuples()]
    lines.append(" H  Homo sapiens")
    fig.text(0.02, 0.98, "Highlighted homologs\n(numbers as in candidates_tradeoff.png)",
             fontsize=8.5, fontweight="bold", va="top", color=INK)
    fig.text(0.02, 0.93, "\n".join(lines), fontsize=7.5, va="top", family="monospace", color=INK)

    handles = [Patch(color=c, label=n) for n, c in CLADES]
    fig.legend(handles=handles, loc="upper right", frameon=False, fontsize=8,
               title="Rings, inside → out:\nclade, foldedness, DBD identity\n\nClade",
               title_fontsize=8.5)

    for k, (cmap, title) in enumerate([(BLUES, "Foldedness (fraction confident)"),
                                       (GREYS, "Identity to human DBD")]):
        cax = fig.add_axes([0.72, 0.09 - 0.045 * k, 0.22, 0.012])
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap), cax=cax, orientation="horizontal")
        cb.set_ticks([0, 0.5, 1])
        cb.set_ticklabels(["0", "0.5", "1"] if k == 0 else ["0%", "50%", "100%"])
        cb.ax.tick_params(labelsize=7, colors=INK_2)
        cb.outline.set_visible(False)
        cax.set_title(title, fontsize=7.5, color=INK, loc="left")
    fig.text(0.02, 0.02, f"{len(tips)} homologs, species-deduplicated IQ-TREE ML tree, "
             "midpoint-rooted for display. Light grey in the identity ring: no unambiguous "
             "DBD alignment.", fontsize=7, color=INK_2)

    lim = 1.45 * rmax
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="white")
    print(f"Tree figure -> {out_path}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
