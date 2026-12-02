"""
Packing across every homolog with a real AF2 model (ColabFold shortlist or
AlphaFold DB): the largest rigid unit at the 15 A PAE cutoff
(parse_colabfold.py; candidates.tsv `best_rigid_*`, ColabFold > AFDB).

a  identity to the human DBD vs fraction of the protein in that unit -
   the candidates_tradeoff plot with "how much is one compact body" on y
b  length vs residues in the unit - is the rigid unit always just the DBD?
   Shaded band: the human DBD span (helical to OB3, 2479-3190 = 712 aa)
   +-20%.

Colour = completeness class (as candidates_tradeoff); large ringed =
ColabFold (5 models), small = AFDB model.

Usage:
    python plot_packing.py <candidates.tsv> <out.png>
"""
import sys

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

import plot_style as ps
from rank_candidates import CLASSES

HUMAN = "P51587"
HUMAN_DBD = 3190 - 2479 + 1


def main(cand_path, out_path):
    df = pd.read_csv(cand_path, sep="\t").set_index("uniprot_id")
    if "best_rigid_frac" not in df:
        sys.exit("candidates.tsv has no best_rigid_frac - rerun rank_candidates.py with the "
                 "ColabFold metrics and afdb_packing.tsv as 7th and 8th arguments")
    df = df[df["best_rigid_source"].isin(["colabfold", "afdb"])]
    colour = dict(CLASSES)

    ps.apply()
    fig, axes = plt.subplots(1, 2, figsize=(ps.DOUBLE, ps.DOUBLE * 0.4))
    a, b = axes
    a.set_xlim(15, 102)
    a.set_ylim(-0.03, 1.03)
    a.spines["left"].set_bounds(0, 1)
    a.set_xlabel("Identity to human DBD (%)")
    a.set_ylabel("Fraction of protein in largest rigid unit")
    b.set_xscale("log")
    b.set_xlim(90, 5000)
    b.set_ylim(-20, 1000)
    b.set_xlabel("Length (aa)")
    b.set_ylabel("Residues in largest rigid unit")
    b.axhspan(0.8 * HUMAN_DBD, 1.2 * HUMAN_DBD, color=ps.INK_3, alpha=0.15, lw=0, zorder=0)
    b.text(95, 1.2 * HUMAN_DBD + 8, "Human DBD size ±20%", fontsize=ps.TINY, color=ps.INK_2,
           va="bottom")
    b.plot([90, 1000], [90, 1000], color=ps.INK_2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    b.text(600, 640, "whole protein", fontsize=ps.TINY, color=ps.INK_2, rotation=38,
           ha="center", va="bottom", rotation_mode="anchor")
    fig.tight_layout(rect=(0, 0.1, 1, 1), w_pad=2.5)

    for name, c in CLASSES:
        for source in ("afdb", "colabfold"):
            s = df[(df["completeness"] == name) & (df["best_rigid_source"] == source)]
            kw = (dict(s=16, edgecolors=ps.INK, linewidths=0.6, zorder=4) if source == "colabfold"
                  else dict(s=5, linewidths=0, alpha=0.7, zorder=3))
            a.scatter(100 * s["closeness_dbd"], s["best_rigid_frac"], color=c, **kw)
            b.scatter(s["length"], s["best_rigid_residues"], color=c, **kw)

    lab = df[df["highlight_no"].notna() | (df.index == HUMAN)]
    labels = ["H" if i == HUMAN else str(int(n)) for i, n in zip(lab.index, lab["highlight_no"])]
    big = df[df["best_rigid_source"] == "colabfold"]
    shown = lab["closeness_dbd"].notna()
    ps.place_labels(a, 100 * lab.loc[shown, "closeness_dbd"], lab.loc[shown, "best_rigid_frac"],
                    [l for l, k in zip(labels, shown) if k], fontsize=ps.TINY,
                    obstacles=(100 * big["closeness_dbd"], big["best_rigid_frac"]))
    ps.place_labels(b, lab["length"], lab["best_rigid_residues"], labels, fontsize=ps.TINY,
                    obstacles=(big["length"], big["best_rigid_residues"]))
    ps.panel_label(a, "a", x=-0.12)
    ps.panel_label(b, "b", x=-0.12)

    n = df["best_rigid_source"].value_counts()
    handles = [Line2D([], [], ls="", marker="o", mfc=c, mec=c, ms=3.5, label=name)
               for name, c in CLASSES]
    handles += [Line2D([], [], ls="", marker="o", mfc=ps.INK_3, mec=ps.INK_3, ms=2.5,
                       label=f"AFDB model ($n$ = {n.get('afdb', 0)})"),
                Line2D([], [], ls="", marker="o", mfc=ps.INK_3, mec=ps.INK, ms=4.5, mew=0.6,
                       label=f"ColabFold, 5 models ($n$ = {n.get('colabfold', 0)})")]
    fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0),
               columnspacing=1.2)
    ps.save(fig, out_path)
    print(f"Packing figure ({len(df)} homologs with a real model) -> {out_path}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
