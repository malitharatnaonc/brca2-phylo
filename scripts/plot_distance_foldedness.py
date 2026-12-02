"""
Foldedness vs evolutionary distance from human BRCA2.

x  patristic distance from the human tip (P51587) in the species-
   deduplicated IQ-TREE ML tree: summed branch lengths, substitutions per
   site. Rooting doesn't affect it (the tree is re-rooted on the human
   branch only to read all distances in one pass).
y  best available fraction of residues with pLDDT >= 70 per homolog:
   ColabFold (shortlist) > AFDB model > sequence-predicted
   (candidates.tsv `best_frac_confident` / `best_fold_source`).
Grey line: median foldedness in sliding distance windows, all homologs.

Writes the distances to <distances.tsv> as well.

--with-dbd drops "Partial/no DBD" homologs (fragments without the DNA-
binding domain, e.g. the 73 deleted mammalian BRC-block-only entries that
sit near human at ~0 foldedness) from the plot and the rolling median.

--size-by-length scales marker area with sequence length and lowers the
opacity, to show which points are short (e.g. DBD-only gene models).

Usage:
    python plot_distance_foldedness.py <homologs.dedup.treefile> <candidates.tsv> \
        <distances.tsv> <out.png> [--with-dbd] [--size-by-length]
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.lines import Line2D

import plot_style as ps
from plot_tree import CLADES, clade_of

HUMAN = "P51587"
SOURCES = [  # (best_fold_source, label, marker style)
    ("predicted", "Predicted from sequence", dict(s=4, facecolor="none", linewidths=0.4)),
    ("afdb", "AFDB model", dict(s=4, linewidths=0)),
    ("colabfold", "ColabFold (5 models)", dict(s=14, linewidths=0.6, edgecolors=ps.INK)),
]


def distances_from(tree, name: str) -> pd.Series:
    tips = tree.get_terminals()
    ref = next(t for t in tips if t.name == name)
    tree.root_with_outgroup(ref)  # root on ref's branch: d(ref, x) = depth(ref) + depth(x)
    depth = tree.depths()
    return pd.Series({t.name: 0.0 if t is ref else depth[t] + depth[ref] for t in tips},
                     name="dist_to_human")


def rolling_median(x, y, width, step):
    centres = np.arange(x.min() + width / 2, x.max() - width / 2 + step, step)
    med = [np.median(y[(x >= c - width / 2) & (x < c + width / 2)]) if
           ((x >= c - width / 2) & (x < c + width / 2)).sum() >= 15 else np.nan for c in centres]
    return centres, np.array(med)


def length_area(length, scale: float = 22.0):
    """Marker area (pt^2) proportional to length: 4000 aa -> `scale`."""
    return scale * np.asarray(length, dtype=float) / 4000


def main(tree_path, cand_path, dist_path, out_path, with_dbd=False, size_by_length=False):
    tree = Phylo.read(tree_path, "newick")
    dist = distances_from(tree, HUMAN)
    dist.rename_axis("uniprot_id").to_csv(dist_path, sep="\t", float_format="%.5f")
    df = pd.read_csv(cand_path, sep="\t").set_index("uniprot_id").join(dist)
    if with_dbd:
        df = df[df["completeness"] != "Partial/no DBD"]
    if "best_frac_confident" not in df:
        sys.exit("candidates.tsv has no best_frac_confident - rerun rank_candidates.py with "
                 "the ColabFold metrics as 7th argument")
    df["clade"] = df["lineage"].map(clade_of)
    colour = dict(CLADES)

    ps.apply()
    fig, ax = plt.subplots(figsize=(ps.ONE_HALF, ps.ONE_HALF * 0.62))
    ax.set_xlim(-0.3, df["dist_to_human"].max() * 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.spines["left"].set_bounds(0, 1)
    ax.set_xlabel("Patristic distance from human BRCA2 (substitutions per site)")
    ax.set_ylabel("Fraction confident (pLDDT ≥ 70)")
    fig.tight_layout(rect=(0, 0, 0.74, 1))

    for source, _, style in SOURCES:
        for clade, c in CLADES:
            s = df[(df["best_fold_source"] == source) & (df["clade"] == clade)]
            kw = dict(style)
            if source == "predicted":
                kw["edgecolor"] = c
            else:
                kw["facecolor"] = c
            alpha = 0.9 if source == "colabfold" else 0.6
            if size_by_length:
                kw["s"] = length_area(s["length"], 40 if source == "colabfold" else 22)
                alpha = 0.55 if source == "colabfold" else 0.3
            ax.scatter(s["dist_to_human"], s["best_frac_confident"], alpha=alpha,
                       zorder=4 if source == "colabfold" else 2,
                       rasterized=source != "colabfold", **kw)
    xs, med = rolling_median(df["dist_to_human"].to_numpy(), df["best_frac_confident"].to_numpy(),
                             width=0.4, step=0.05)
    ax.plot(xs, med, color=ps.INK_2, lw=1.0, zorder=3)

    lab = df[df["highlight_no"].notna() | (df.index == HUMAN)]
    labels = ["H" if a == HUMAN else str(int(n)) for a, n in zip(lab.index, lab["highlight_no"])]
    # Avoid only the large ColabFold markers: the background cloud is too
    # dense to keep clear of, and trying pushes labels away from their points.
    cf = df[df["best_fold_source"] == "colabfold"]
    ps.place_labels(ax, lab["dist_to_human"], lab["best_frac_confident"], labels,
                    fontsize=ps.TINY, obstacles=(cf["dist_to_human"], cf["best_frac_confident"]))
    top = cf[cf["highlight_no"].isna() & (cf.index != HUMAN)].nlargest(1, "best_frac_confident")
    for acc, r in top.iterrows():
        g, sp = r["species_name"].split()[:2]
        ax.annotate(f"{g[0]}. {sp}", (r["dist_to_human"], r["best_frac_confident"]),
                    xytext=(4, 3), textcoords="offset points", fontsize=ps.TINY, style="italic")

    present = [n for n, _ in CLADES if (df["clade"] == n).any()]
    h_clade = [Line2D([], [], ls="", marker="o", mfc=colour[n], mec=colour[n], ms=3.5, label=n)
               for n in present]
    h_src = [Line2D([], [], ls="", marker="o", mfc="none", mec=ps.INK_2, ms=3, mew=0.5,
                    label="Predicted from sequence"),
             Line2D([], [], ls="", marker="o", mfc=ps.INK_2, mec=ps.INK_2, ms=3, label="AFDB model"),
             Line2D([], [], ls="", marker="o", mfc=ps.INK_3, mec=ps.INK, ms=4.5, mew=0.6,
                    label="ColabFold (5 models)"),
             Line2D([], [], color=ps.INK_2, lw=1.0, label="Rolling median")]
    leg = fig.legend(handles=h_clade, loc="upper left", bbox_to_anchor=(0.75, 0.97),
                     title="Clade", alignment="left")
    fig.add_artist(leg)
    src_leg = fig.legend(handles=h_src, loc="upper left", bbox_to_anchor=(0.75, 0.5),
                         title="Foldedness from", alignment="left")
    if size_by_length:
        fig.add_artist(src_leg)
        h_size = [Line2D([], [], ls="", marker="o", mfc=ps.INK_3, mec="none", alpha=0.6,
                         ms=np.sqrt(length_area(L)), label=f"{L} aa") for L in (1000, 2000, 4000)]
        fig.legend(handles=h_size, loc="upper left", bbox_to_anchor=(0.75, 0.2),
                   title="Length (marker area)", alignment="left", ncol=3, columnspacing=0.6,
                   handletextpad=0.2)
    ps.save(fig, out_path)
    print(f"{len(df)} homologs; distances -> {dist_path}; figure -> {out_path}")


if __name__ == "__main__":
    main(*sys.argv[1:5], with_dbd="--with-dbd" in sys.argv[5:],
         size_by_length="--size-by-length" in sys.argv[5:])
