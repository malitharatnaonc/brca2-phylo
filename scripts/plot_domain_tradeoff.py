"""
Foldedness vs closeness to human, domain by domain: the candidates_tradeoff
plot repeated as small multiples, with x = identity to human over each
BRCA2 domain (from domain_map.py's MSA mapping) instead of the DBD alone.
y is the same whole-protein foldedness as candidates_tradeoff (fraction of
residues with pLDDT >= 70; AFDB model where available, else predicted).

A homolog appears in a panel only where the domain is mapped: >= 50% of the
human domain's alignment columns occupied (domain_map.MIN_COVERAGE).

    BRC repeats     mean identity over the repeats that are mapped (each
                    repeat counts once); short motifs, so noisy
    DBD             helical + OB1 + OB2/tower + OB3 pooled - exact, since a
                    domain's identity denominator is coverage x human length.
                    MSA-based, so not identical to candidates_tradeoff's
                    local-alignment DBD identity

Usage:
    python plot_domain_tradeoff.py <candidates.tsv> <domain_mapping.tsv> <out.png>
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import plot_style as ps
from domain_map import MIN_COVERAGE
from rank_candidates import CLASSES

HUMAN = "P51587"
DBD_PARTS = ["Helical", "OB1", "OB2 + tower", "OB3"]
PANELS = [  # (column in the wide table, panel title)
    ("PALB2-binding", "PALB2-binding"),
    ("BRC repeats", "BRC repeats (mean)"),
    ("Helical", "Helical"),
    ("OB1", "OB1"),
    ("OB2 + tower", "OB2 + tower"),
    ("OB3", "OB3"),
    ("TR2 (C-term RAD51)", "TR2 (C-terminal RAD51)"),
    ("DBD", "DBD (helical–OB3)"),
]


def domain_identity(mapping: pd.DataFrame) -> pd.DataFrame:
    """Wide table: one identity column per panel, NaN where not mapped."""
    m = mapping.copy()
    m["human_len"] = m["human_end"] - m["human_start"] + 1
    m["aligned"] = m["coverage"] * m["human_len"]  # columns where both have a residue
    m["identical"] = m["identity"].fillna(0) * m["aligned"]
    ok = m[m["coverage"] >= MIN_COVERAGE]

    wide = ok[ok["group"] != "BRC repeats"].pivot(index="uniprot_id", columns="domain",
                                                   values="identity")
    wide["BRC repeats"] = ok[ok["group"] == "BRC repeats"].groupby("uniprot_id")["identity"].mean()
    dbd = m[m["domain"].isin(DBD_PARTS)].groupby("uniprot_id")[
        ["aligned", "identical", "human_len"]].sum()
    dbd = dbd[dbd["aligned"] / dbd["human_len"] >= MIN_COVERAGE]
    wide["DBD"] = dbd["identical"] / dbd["aligned"]
    return wide


def place_numbers(ax, xs, ys, numbers, fontsize=4.5):
    """Greedy label placement in points: each number tries a few offsets
    around its marker and takes the first that clears the labels already
    placed (and the other markers), so clustered homologs stay readable."""
    to_pt = 72 / ax.figure.dpi
    pts = ax.transData.transform(np.column_stack([xs, ys])) * to_pt
    w_digit, h = 0.6 * fontsize, 0.8 * fontsize
    offsets = [(2, 1.5), (2, -1.5 - h), (-2, 1.5), (-2, -1.5 - h), (4, 5), (4, -5 - h),
               (-4, 5), (-4, -5 - h), (7, -h / 2), (-7, -h / 2)]
    placed = []  # boxes (x0, y0, x1, y1) in points
    data = list(zip(np.asarray(xs, float), np.asarray(ys, float)))
    for (px, py), xy, no in sorted(zip(pts.tolist(), data, numbers), key=lambda t: -t[0][1]):
        text = str(int(no))
        w = w_digit * len(text)
        for dx, dy in offsets:
            x0 = px + dx if dx > 0 else px + dx - w
            box = (x0, py + dy, x0 + w, py + dy + h)
            clear = all(box[2] < b[0] or box[0] > b[2] or box[3] < b[1] or box[1] > b[3]
                        for b in placed)
            clear &= not any(box[0] - 1.5 < qx < box[2] + 1.5 and box[1] - 1.5 < qy < box[3] + 1.5
                             for qx, qy in pts.tolist() if (qx, qy) != (px, py))
            if clear:
                break
        placed.append(box)
        ax.annotate(text, xy,
                    xytext=(box[0] - px, box[1] - py), textcoords="offset points",
                    fontsize=fontsize, fontweight="bold", ha="left", va="bottom", zorder=5)


def main(cand_path, mapping_path, out_path):
    cand = pd.read_csv(cand_path, sep="\t").set_index("uniprot_id")
    wide = domain_identity(pd.read_csv(mapping_path, sep="\t"))
    df = cand.join(wide, how="left")

    ps.apply()
    fig, axes = plt.subplots(2, 4, figsize=(ps.DOUBLE, ps.DOUBLE * 0.56), sharey=True)
    for ax in axes.flat:  # fix limits and layout first: label placement uses them
        ax.set_xlim(-2, 102)
        ax.set_ylim(-0.03, 1.03)
        ax.set_title("x", loc="left", pad=3, fontsize=ps.SMALL)
    for ax in axes[1]:
        ax.set_xlabel("Identity to human (%)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Fraction confident (pLDDT ≥ 70)")
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=0.8, h_pad=1.2)
    for ax, letter, (col, title) in zip(axes.flat, "abcdefgh", PANELS):
        shown = df[df[col].notna()]
        for name, colour in CLASSES:
            sub = shown[shown["completeness"] == name]
            for source, filled in [("predicted", False), ("afdb", True)]:
                s = sub[sub["fold_source"] == source]
                ax.scatter(100 * s[col], s["fold_frac_confident"], s=3,
                           facecolor=colour if filled else "none", edgecolor=colour,
                           linewidths=0.35, alpha=0.75 if name != "Partial/no DBD" else 0.4,
                           rasterized=True)
        hl = shown[shown["highlight_no"].notna()]
        ax.scatter(100 * hl[col], hl["fold_frac_confident"], s=7, facecolor="none",
                   edgecolor=ps.INK, linewidths=0.5, zorder=4)
        place_numbers(ax, 100 * hl[col], hl["fold_frac_confident"], hl["highlight_no"])
        if HUMAN in shown.index:
            h = shown.loc[HUMAN]
            ax.scatter([100 * h[col]], [h["fold_frac_confident"]], s=14, marker="D",
                       facecolor="none", edgecolor=ps.INK, linewidths=0.6, zorder=4)
        ax.set_title(f"{title}  ($n$ = {len(shown)})", loc="left", pad=3, fontsize=ps.SMALL)
        ax.set_xlim(-2, 102)
        ax.set_xticks([0, 50, 100])
        ax.set_ylim(-0.03, 1.03)
        ax.spines["left"].set_bounds(0, 1)
        ax.spines["bottom"].set_bounds(0, 100)
        ps.panel_label(ax, letter, x=-0.08, y=1.02)
    handles = [Line2D([], [], ls="", marker="o", mfc=c, mec=c, ms=3, label=n)
               for n, c in CLASSES]
    handles += [Line2D([], [], ls="", marker="o", mfc=ps.INK_2, mec=ps.INK_2, ms=3,
                       label="AFDB model"),
                Line2D([], [], ls="", marker="o", mfc="none", mec=ps.INK_2, ms=3, mew=0.5,
                       label="Predicted from sequence"),
                Line2D([], [], ls="", marker="o", mfc="none", mec=ps.INK, ms=3.5, mew=0.6,
                       label="Pareto-front homolog (numbered)"),
                Line2D([], [], ls="", marker="D", mfc="none", mec=ps.INK, ms=3.5, mew=0.6,
                       label="Human BRCA2")]
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0),
               columnspacing=1.2)
    ps.save(fig, out_path)
    print(f"Per-domain trade-off -> {out_path}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
