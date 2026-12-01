"""
Two diagnostic figures for the foldedness screen:

1. plddt_calibration.png - metapredict-predicted vs real AlphaFold DB
   metrics on the homologs AFDB covers (exact-sequence, full-length models).
   Top row: "how much is folded" metrics (usable for triage). Bottom row:
   "where is the disorder" metrics (not usable - need real models).
2. foldedness_overview.png - fraction of confident residues vs length for
   every homolog: real AF2 values where AFDB has a model, predicted
   otherwise, with the triage cutoff and human BRCA2 marked.

Usage:
    python plot_foldedness.py <foldedness_predicted.tsv> <foldedness_afdb.tsv> <triage_cutoff> <out_dir>
"""
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import pearsonr

import plot_style as ps

BLUE = ps.PALETTE[0]  # real AF2 (AFDB)
GREY = ps.INK_3       # predicted only

PANELS = [
    ("mean_plddt", "Mean pLDDT"),
    ("frac_confident", "Fraction confident"),
    ("core_frac_confident", "Core fraction confident"),
    ("internal_disordered_residues", "Internal disordered residues"),
]


def calibration(pred, afdb, out_path):
    m = afdb.merge(pred, on="uniprot_id", suffixes=("_afdb", "_pred"))
    fig, axes = plt.subplots(2, 2, figsize=(ps.ONE_HALF, ps.ONE_HALF * 0.92))
    for ax, letter, (col, label) in zip(axes.flat, "abcd", PANELS):
        x, y = m[f"{col}_afdb"], m[f"{col}_pred"]
        ok = x.notna() & y.notna()
        ax.scatter(x[ok], y[ok], s=3, color=BLUE, alpha=0.4, linewidths=0, rasterized=True)
        lo, hi = min(x[ok].min(), y[ok].min()), max(x[ok].max(), y[ok].max())
        pad = 0.03 * (hi - lo)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color=ps.INK_2, lw=0.6, ls=(0, (3, 2)))
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_aspect("equal")
        ax.text(0.04, 0.96, f"$r$ = {pearsonr(x[ok], y[ok])[0]:.2f}\n$n$ = {ok.sum()}",
                transform=ax.transAxes, va="top", ha="left", fontsize=ps.SMALL)
        ax.set_xlabel(f"{label}, AFDB")
        ax.set_ylabel(f"{label}, predicted")
        ps.panel_label(ax, letter, x=-0.3)
    fig.tight_layout(w_pad=1.5, h_pad=1.2)
    ps.save(fig, out_path)


def overview(pred, afdb, cutoff, out_path):
    real = afdb[["uniprot_id", "length", "frac_confident"]]
    only_pred = pred[~pred["uniprot_id"].isin(real["uniprot_id"])]
    fig, ax = plt.subplots(figsize=(ps.SINGLE, ps.SINGLE * 0.72))
    ax.scatter(only_pred["length"], only_pred["frac_confident"], s=3, color=GREY, alpha=0.5,
               linewidths=0, rasterized=True, label=f"Predicted only ($n$ = {len(only_pred)})")
    ax.scatter(real["length"], real["frac_confident"], s=3, color=BLUE, alpha=0.6,
               linewidths=0, rasterized=True, label=f"AFDB model ($n$ = {len(real)})")
    ax.axhline(cutoff, color=ps.INK_2, lw=0.6, ls=(0, (3, 2)))
    n_pass = (only_pred["frac_confident"] >= cutoff).sum()
    ax.text(ax.get_xlim()[1], cutoff + 0.01, f"Triage cutoff ({n_pass} predicted-only pass)",
            ha="right", va="bottom", color=ps.INK_2, fontsize=ps.TINY)
    human = pred[pred["uniprot_id"] == "P51587"].iloc[0]
    ax.scatter([human["length"]], [human["frac_confident"]], s=14, facecolor="none",
               edgecolor=ps.INK, linewidths=0.8, zorder=3)
    ax.annotate("Human BRCA2", (human["length"], human["frac_confident"]),
                xytext=(6, 10), textcoords="offset points", fontsize=ps.SMALL,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=ps.INK, shrinkA=0, shrinkB=3))
    ax.set_xlabel("Length (aa)")
    ax.set_ylabel("Fraction confident (pLDDT ≥ 70)")
    ax.set_ylim(-0.03, 1.03)
    ax.spines["left"].set_bounds(0, 1)
    ax.legend(loc="upper right", markerscale=2.5)
    ps.save(fig, out_path)


if __name__ == "__main__":
    pred_path, afdb_path, cutoff, out_dir = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    os.makedirs(out_dir, exist_ok=True)
    ps.apply()
    pred = pd.read_csv(pred_path, sep="\t")
    afdb = pd.read_csv(afdb_path, sep="\t")
    calibration(pred, afdb, os.path.join(out_dir, "plddt_calibration.png"))
    overview(pred, afdb, cutoff, os.path.join(out_dir, "foldedness_overview.png"))
    print(f"Figures -> {out_dir}")
