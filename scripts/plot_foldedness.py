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

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import pearsonr

BLUE = "#2a78d6"     # real AF2 (AFDB)
GREY = "#8f8e88"     # predicted only
INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#e6e5e0"

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK_2, "axes.labelcolor": INK, "axes.titlesize": 9,
    "xtick.color": INK_2, "ytick.color": INK_2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "figure.facecolor": "white", "savefig.dpi": 200,
})

PANELS = [
    ("mean_plddt", "Mean pLDDT"),
    ("frac_confident", "Fraction confident (pLDDT ≥ 70)"),
    ("core_frac_confident", "Core: fraction confident"),
    ("internal_disordered_residues", "Internal disordered residues"),
]


def calibration(pred, afdb, out_path):
    m = afdb.merge(pred, on="uniprot_id", suffixes=("_afdb", "_pred"))
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.6))
    for ax, (col, label) in zip(axes.flat, PANELS):
        x, y = m[f"{col}_afdb"], m[f"{col}_pred"]
        ok = x.notna() & y.notna()
        ax.scatter(x[ok], y[ok], s=9, color=BLUE, alpha=0.45, linewidths=0)
        lo, hi = min(x[ok].min(), y[ok].min()), max(x[ok].max(), y[ok].max())
        ax.plot([lo, hi], [lo, hi], color=INK_2, lw=0.8, ls="--")
        ax.set_title(f"{label}\nr = {pearsonr(x[ok], y[ok])[0]:.2f}  (n = {ok.sum()})", loc="left")
        ax.set_xlabel("AlphaFold DB (real)")
        ax.set_ylabel("metapredict (predicted)")
    fig.suptitle("Predicted vs real AF2 confidence, homologs with an AFDB model",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def overview(pred, afdb, cutoff, out_path):
    real = afdb[["uniprot_id", "length", "frac_confident"]]
    only_pred = pred[~pred["uniprot_id"].isin(real["uniprot_id"])]
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.scatter(only_pred["length"], only_pred["frac_confident"], s=9, color=GREY, alpha=0.5,
               linewidths=0, label=f"Predicted only (n = {len(only_pred)})")
    ax.scatter(real["length"], real["frac_confident"], s=9, color=BLUE, alpha=0.6,
               linewidths=0, label=f"Real AF2 model, AFDB (n = {len(real)})")
    ax.axhline(cutoff, color=INK_2, lw=0.8, ls="--")
    n_pass = (only_pred["frac_confident"] >= cutoff).sum()
    ax.text(ax.get_xlim()[1], cutoff, f"triage cutoff {cutoff:.2f}: {n_pass} predicted-only pass ",
            ha="right", va="bottom", color=INK_2, fontsize=8)
    human = pred[pred["uniprot_id"] == "P51587"].iloc[0]
    ax.scatter([human["length"]], [human["frac_confident"]], s=40, facecolor="none",
               edgecolor=INK, linewidths=1.2, zorder=3)
    ax.annotate("Human BRCA2", (human["length"], human["frac_confident"]),
                xytext=(6, 6), textcoords="offset points", color=INK, fontsize=8)
    ax.set_xlabel("Length (aa)")
    ax.set_ylabel("Fraction confident (pLDDT ≥ 70)")
    ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="upper right", frameon=False)
    ax.set_title("How folded is each homolog?", loc="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


if __name__ == "__main__":
    pred_path, afdb_path, cutoff, out_dir = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    os.makedirs(out_dir, exist_ok=True)
    pred = pd.read_csv(pred_path, sep="\t")
    afdb = pd.read_csv(afdb_path, sep="\t")
    calibration(pred, afdb, os.path.join(out_dir, "plddt_calibration.png"))
    overview(pred, afdb, cutoff, os.path.join(out_dir, "foldedness_overview.png"))
    print(f"Figures -> {out_dir}")
