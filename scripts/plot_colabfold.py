"""
Figures for the ColabFold shortlist (45 homologs, 5 AF2 models each).

1. colabfold_summary.png
   a  screen value (AFDB model or sequence-predicted) vs ColabFold fraction
      confident - did the cheap screen rank homologs correctly?
   b  DBD identity to human vs ColabFold fraction confident
   c  DBD identity to human vs fraction of the protein in the largest rigid
      unit (15 A PAE cutoff) - how much of a construct would be one
      compact particle
   Bars in b and c: range across the 5 models (rank-1 value marked).
2. colabfold_vs_screen.png - sequence-predicted (metapredict) vs ColabFold
   fraction confident for every shortlisted homolog; vertical bars = range
   over the 5 ColabFold models (rank-1 value marked); ringed = also has an
   AFDB model.
3. colabfold_pae.png - rank-1 PAE maps for the numbered homologs in the
   shortlist, the best non-numbered ColabFold homolog and human, with the
   DBD (helical to OB3, from the MSA domain mapping) marked on both axes.

Usage:
    python plot_colabfold.py <candidates.tsv> <domain_mapping.tsv> \
        <colabfold_root> <out_dir>
"""
import glob
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

import plot_style as ps
from compact_colabfold import load_scores
from plot_tree import CLADES, clade_of

HUMAN = "P51587"
PAE_CMAP = LinearSegmentedColormap.from_list("pae", ["#0d366b", "#3987e5", "#cde2fb", "#ffffff"])


def label_of(r) -> str:
    if r.name == HUMAN:
        return "H"
    if pd.notna(r["highlight_no"]):
        return str(int(r["highlight_no"]))
    genus, species = r["species_name"].split()[:2]
    return f"{genus[0]}. {species}"


def summary(cf: pd.DataFrame, out_path: str, n_named: int = 1):
    colour = {n: c for n, c in CLADES}
    cf = cf.assign(clade=cf["lineage"].map(clade_of), label=cf.apply(label_of, axis=1))
    # Label the numbered homologs, human and the best few un-numbered ones.
    named = cf[cf["highlight_no"].isna() & (cf.index != HUMAN)].nlargest(n_named, "cf_rigid_frac")
    show_label = cf["highlight_no"].notna() | (cf.index == HUMAN) | cf.index.isin(named.index)

    fig, axes = plt.subplots(1, 3, figsize=(ps.DOUBLE, ps.DOUBLE * 0.36))
    panels = [
        ("fold_frac_confident", "cf_frac_confident", None,
         "Screen fraction confident", "ColabFold fraction confident"),
        ("dbd_pct", "cf_frac_confident", ("cf_frac_confident_min", "cf_frac_confident_max"),
         "Identity to human DBD (%)", "ColabFold fraction confident"),
        ("dbd_pct", "cf_rigid_frac", ("rigid_frac_min", "rigid_frac_max"),
         "Identity to human DBD (%)", "Fraction in largest rigid unit"),
    ]
    cf = cf.assign(dbd_pct=100 * cf["closeness_dbd"],
                   rigid_frac_min=cf["cf_rigid_residues_min"] / cf["length"],
                   rigid_frac_max=cf["cf_rigid_residues_max"] / cf["length"])
    for ax, (x, y, *_rest, xl, yl) in zip(axes, panels):
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.set_ylim(-0.03, 0.83)
        ax.spines["left"].set_bounds(0, 0.8)
    axes[0].set_xlim(-0.03, 0.83)
    axes[0].spines["bottom"].set_bounds(0, 0.8)
    for ax in axes[1:]:
        ax.set_xlim(25, 102)
    fig.tight_layout(rect=(0, 0.1, 1, 1), w_pad=1.5)

    for ax, letter, (x, y, bars, *_labels) in zip(axes, "abc", panels):
        if bars:
            ax.vlines(cf[x], cf[bars[0]], cf[bars[1]], color=ps.INK_3, lw=0.6, zorder=1)
        else:
            ax.plot([0, 0.8], [0, 0.8], color=ps.INK_2, lw=0.6, ls=(0, (3, 2)), zorder=1)
        for clade, c in CLADES:
            sub = cf[cf["clade"] == clade]
            if bars:
                ax.scatter(sub[x], sub[y], s=10, color=c, linewidths=0, zorder=3)
            else:
                for source, filled in [("afdb", True), ("predicted", False)]:
                    s = sub[sub["fold_source"] == source]
                    ax.scatter(s[x], s[y], s=10, facecolor=c if filled else "white",
                               edgecolor=c, linewidths=0.7, zorder=3)
        lab = cf[show_label]
        numeric = lab["label"].str.match(r"^(\d+|H)$")
        every = (cf[x], cf[y])
        ps.place_labels(ax, lab.loc[numeric, x], lab.loc[numeric, y],
                        lab.loc[numeric, "label"].tolist(), fontsize=ps.TINY, obstacles=every)
        ps.place_labels(ax, lab.loc[~numeric, x], lab.loc[~numeric, y],
                        lab.loc[~numeric, "label"].tolist(), fontsize=ps.TINY, style="italic",
                        obstacles=every)
        ps.panel_label(ax, letter, x=-0.2)

    present = [n for n, _ in CLADES if (cf["clade"] == n).any()]
    handles = [Line2D([], [], ls="", marker="o", mfc=colour[n], mec=colour[n], ms=3.5, label=n)
               for n in present]
    handles += [Line2D([], [], ls="", marker="o", mfc=ps.INK_2, mec=ps.INK_2, ms=3.5,
                       label="Screen: AFDB model"),
                Line2D([], [], ls="", marker="o", mfc="white", mec=ps.INK_2, ms=3.5, mew=0.7,
                       label="Screen: predicted"),
                Line2D([], [], color=ps.INK_3, lw=0.6, label="Range over 5 models")]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), bbox_to_anchor=(0.5, 0),
               columnspacing=1.0)
    ps.save(fig, out_path)


def vs_screen(cf: pd.DataFrame, out_path: str):
    from scipy.stats import pearsonr
    cf = cf.assign(clade=cf["lineage"].map(clade_of), label=cf.apply(label_of, axis=1))
    colour = dict(CLADES)
    x, y = "pred_frac_confident", "cf_frac_confident"
    fig, ax = plt.subplots(figsize=(ps.SINGLE, ps.SINGLE * 1.12))
    ax.set_xlim(-0.03, 0.83)
    ax.set_ylim(-0.03, 0.83)
    ax.set_aspect("equal")
    ax.spines["left"].set_bounds(0, 0.8)
    ax.spines["bottom"].set_bounds(0, 0.8)
    ax.set_xlabel("Predicted from sequence, fraction confident")
    ax.set_ylabel("ColabFold fraction confident")
    fig.tight_layout(rect=(0, 0.13, 1, 1))

    ax.plot([0, 0.8], [0, 0.8], color=ps.INK_2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.vlines(cf[x], cf["cf_frac_confident_min"], cf["cf_frac_confident_max"],
              color=ps.INK_3, lw=0.7, zorder=2)
    for clade, c in CLADES:
        sub = cf[cf["clade"] == clade]
        ax.scatter(sub[x], sub[y], s=10, color=c, linewidths=0, zorder=3)
    afdb = cf[cf["fold_source"] == "afdb"]
    ax.scatter(afdb[x], afdb[y], s=30, facecolor="none", edgecolor=ps.INK, linewidths=0.6,
               zorder=4)
    rho = pearsonr(cf[x], cf[y])[0]
    bias = (cf[y] - cf[x]).median()
    ax.text(0.03, 0.97, f"$r$ = {rho:.2f}, $n$ = {len(cf)}\nmedian difference {bias:+.2f}",
            transform=ax.transAxes, va="top", fontsize=ps.TINY)
    every = (cf[x], cf[y])
    lab = cf[cf["label"].str.match(r"^(\d+|H)$")]
    ps.place_labels(ax, lab[x], lab[y], lab["label"].tolist(), fontsize=ps.TINY, obstacles=every)
    named = cf[~cf["label"].str.match(r"^(\d+|H)$")].nlargest(1, y)
    ps.place_labels(ax, named[x], named[y], named["label"].tolist(), fontsize=ps.TINY,
                    style="italic", obstacles=every)

    r_afdb = pearsonr(afdb["fold_frac_confident"], afdb[y])[0] if len(afdb) > 2 else np.nan
    present = [n for n, _ in CLADES if (cf["clade"] == n).any()]
    handles = [Line2D([], [], ls="", marker="o", mfc=colour[n], mec=colour[n], ms=3.5, label=n)
               for n in present]
    handles += [Line2D([], [], color=ps.INK_3, lw=0.7, label="Range over 5 models"),
                Line2D([], [], ls="", marker="o", mfc="none", mec=ps.INK, ms=5, mew=0.6,
                       label=f"Has AFDB model ($r$ = {r_afdb:.2f} vs ColabFold)")]
    fig.legend(handles=handles, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0),
               columnspacing=0.8, fontsize=ps.TINY)
    ps.save(fig, out_path)


def pae_gallery(cf: pd.DataFrame, mapping: pd.DataFrame, root: str, out_path: str):
    chosen = cf[cf["highlight_no"].notna()].sort_values("highlight_no")
    best_other = cf[cf["highlight_no"].isna() & (cf.index != HUMAN)].nlargest(1, "cf_rigid_frac")
    chosen = pd.concat([best_other, chosen, cf.loc[[HUMAN]]])
    n = len(chosen)
    ncol = 5
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(ps.DOUBLE, ps.DOUBLE / ncol * 0.98 * nrow))
    dbd = mapping[mapping["domain"].isin(["Helical", "OB3"]) & (mapping["coverage"] >= 0.5)]
    for ax, (acc, r) in zip(axes.flat, chosen.iterrows()):
        npz = glob.glob(os.path.join(root, "*", f"{acc}_scores.npz"))[0]
        pae = load_scores(npz)["pae"][0]
        L = len(pae)
        im = ax.imshow(pae, cmap=PAE_CMAP, vmin=0, vmax=30, extent=(0.5, L + 0.5, L + 0.5, 0.5),
                       interpolation="nearest", rasterized=True)
        d = dbd[dbd["uniprot_id"] == acc].set_index("domain")
        if {"Helical", "OB3"} <= set(d.index):
            a, b = d.loc["Helical", "start"], d.loc["OB3", "end"]
            for draw in (lambda: ax.plot([a, b], [-0.025 * L] * 2, clip_on=False),
                         lambda: ax.plot([-0.025 * L] * 2, [a, b], clip_on=False)):
                draw()[0].set(color=ps.PALETTE[2], lw=1.5, solid_capstyle="butt")
        ax.set_xlim(0.5, L + 0.5)
        ax.set_ylim(L + 0.5, 0.5)
        no = label_of(r)
        numbered = no.isdigit() or no == "H"
        ax.set_title(r["species_name"], loc="left", fontsize=ps.TINY, style="italic", pad=8,
                     x=0.12 if numbered else 0)
        if numbered:
            ax.text(0, 1.045, no, transform=ax.transAxes, fontsize=ps.SMALL, fontweight="bold",
                    ha="left", va="bottom")
        ax.set_xticks([1, L])
        ax.set_yticks([1, L])
        ax.tick_params(labelsize=ps.TINY, length=1.5, pad=1)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(True)
    for ax in axes.flat[n:]:
        ax.axis("off")
    fig.tight_layout(rect=(0, 0, 0.93, 1), w_pad=0.6, h_pad=0.8)
    cax = fig.add_axes([0.945, 0.3, 0.012, 0.4])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Predicted aligned error (Å)", fontsize=ps.TINY)
    cb.ax.tick_params(labelsize=ps.TINY, length=1.5, width=0.5)
    cb.outline.set_visible(False)
    ps.save(fig, out_path)


def main(cand_path, mapping_path, root, out_dir):
    ps.apply()
    cand = pd.read_csv(cand_path, sep="\t").set_index("uniprot_id")
    if "cf_frac_confident" not in cand:
        sys.exit("candidates.tsv has no ColabFold columns - rerun rank_candidates.py with "
                 "results/metrics/colabfold_metrics.tsv as the 7th argument")
    cf = cand[cand["cf_frac_confident"].notna()]
    summary(cf, os.path.join(out_dir, "colabfold_summary.png"))
    vs_screen(cf, os.path.join(out_dir, "colabfold_vs_screen.png"))
    pae_gallery(cf, pd.read_csv(mapping_path, sep="\t"), root,
                os.path.join(out_dir, "colabfold_pae.png"))
    print(f"ColabFold figures ({len(cf)} homologs) -> {out_dir}")


if __name__ == "__main__":
    main(*sys.argv[1:5])
