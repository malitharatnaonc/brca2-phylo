"""
Combine "how folded" (foldedness_metrics.py) with "how close to human, and
how complete" (human_similarity.py) into one candidate table, and plot the
trade-off.

Foldedness uses the real AlphaFold DB model where one exists (exact
sequence, full length), otherwise the metapredict prediction - `fold_source`
says which. Closeness is identity to the human DBD, counted only where that
alignment is unambiguous (shuffle Z > 10).

Completeness classes:
    "Complete"        DBD >= 70% covered by significant profile hits, at
                      least one Pfam BRC repeat (the minimal functional unit:
                      RAD51 binding + DSS1/ssDNA binding), and not likely
                      truncated
    "DBD, truncated or no BRC"
                      DBD present but no BRC detected, or likely truncated
    "Partial/no DBD"  fragments or gene models missing most of the DBD

"Likely truncated": under 60% of the median length of the closest clade
(longest shared lineage prefix) with >= 10 homologs, or not starting with
Met. Without this, truncated vertebrate gene models (~1100 aa vs ~3300 for
their relatives) looked like the best-folded close homologs - an artefact:
no full-length vertebrate BRCA2 here has >33% of residues confident.

`pareto` marks complete homologs that no other complete homolog beats on
both closeness and foldedness - the natural first shortlist.

Usage:
    python rank_candidates.py <homolog_metrics.tsv> <foldedness_predicted.tsv> \
        <foldedness_afdb.tsv> <human_similarity.tsv> <out.tsv> <figure.png>
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MIN_Z = 10
TRUNCATED_BELOW = 0.6
MIN_CLADE_SIZE = 10
CLASSES = [  # (name, colour) - validated pair + recessive grey for context
    ("Partial/no DBD", "#898781"),
    ("DBD, truncated or no BRC", "#eb6834"),
    ("Complete", "#2a78d6"),
]


def clade_relative_length(df: pd.DataFrame) -> pd.Series:
    """Length / median length of the deepest lineage prefix shared by
    >= MIN_CLADE_SIZE homologs."""
    lineages = df["lineage"].str.split(";")
    prefix_lengths: dict[str, list[int]] = {}
    for lin, length in zip(lineages, df["length"]):
        for d in range(1, len(lin) + 1):
            prefix_lengths.setdefault(";".join(lin[:d]), []).append(length)
    medians = {k: np.median(v) for k, v in prefix_lengths.items() if len(v) >= MIN_CLADE_SIZE}
    out = []
    for lin, length in zip(lineages, df["length"]):
        med = next((medians[";".join(lin[:d])] for d in range(len(lin), 0, -1)
                    if ";".join(lin[:d]) in medians), np.nan)
        out.append(length / med)
    return pd.Series(out, index=df.index)
INK, INK_2, GRID = "#0b0b0b", "#52514e", "#e6e5e0"


def build_table(metrics, pred, afdb, sim) -> pd.DataFrame:
    fold_cols = ["uniprot_id", "frac_confident", "mean_plddt", "core_len",
                 "internal_disordered_residues"]
    real = afdb[fold_cols].assign(fold_source="afdb")
    predicted = pred.loc[~pred["uniprot_id"].isin(real["uniprot_id"]), fold_cols].assign(
        fold_source="predicted")
    fold = pd.concat([real, predicted]).add_prefix("fold_").rename(
        columns={"fold_uniprot_id": "uniprot_id", "fold_fold_source": "fold_source"})
    # The predicted value is also kept for every homolog, for the triage rule.
    fold = fold.merge(pred[["uniprot_id", "frac_confident"]].rename(
        columns={"frac_confident": "pred_frac_confident"}), on="uniprot_id")

    keep = ["uniprot_id", "organism_name", "species_name", "lineage", "length",
            "n_brc_repeats", "pct_disorder"]
    df = metrics[keep].merge(fold, on="uniprot_id").merge(sim, on="uniprot_id")
    df["kingdom"] = df["lineage"].str.split(";").map(
        lambda l: next((x for x in ["Metazoa", "Fungi", "Viridiplantae"] if x in l), "Other"))

    df["len_vs_clade"] = clade_relative_length(df)
    df["likely_truncated"] = (df["len_vs_clade"] < TRUNCATED_BELOW) | ~df["starts_with_met"]
    df["completeness"] = np.select(
        [df["has_dbd"] & (df["n_brc_repeats"] > 0) & ~df["likely_truncated"], df["has_dbd"]],
        ["Complete", "DBD, truncated or no BRC"], default="Partial/no DBD")
    df["closeness_dbd"] = df["identity_dbd"].where(df["z_dbd"] > MIN_Z)

    complete = df[(df["completeness"] == "Complete") & df["closeness_dbd"].notna()]
    x, y = complete["closeness_dbd"].to_numpy(), complete["fold_frac_confident"].to_numpy()
    dominated = [((x >= xi) & (y >= yi) & ((x > xi) | (y > yi))).any() for xi, yi in zip(x, y)]
    df["pareto"] = df["uniprot_id"].isin(complete.loc[~np.array(dominated), "uniprot_id"])
    # Shared numbering for every plot: front points below 90% DBD identity,
    # by increasing identity (the near-human ones are summarised by human).
    numbered = df[df["pareto"] & (df["closeness_dbd"] < 0.9)].sort_values("closeness_dbd")
    df["highlight_no"] = df["uniprot_id"].map(
        dict(zip(numbered["uniprot_id"], range(1, len(numbered) + 1)))).astype("Int64")
    return df.sort_values(["pareto", "fold_frac_confident"], ascending=False)


def plot(df: pd.DataFrame, out_path: str):
    plt.rcParams.update({
        "font.size": 9, "axes.edgecolor": INK_2, "axes.labelcolor": INK,
        "xtick.color": INK_2, "ytick.color": INK_2, "axes.spines.top": False,
        "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
        "grid.linewidth": 0.6, "savefig.dpi": 200,
    })
    fig, ax = plt.subplots(figsize=(11.5, 6.2))
    fig.subplots_adjust(left=0.07, right=0.72, bottom=0.13, top=0.93)
    shown = df[df["closeness_dbd"].notna()]
    for name, colour in CLASSES:
        sub = shown[shown["completeness"] == name]
        for source, filled in [("predicted", False), ("afdb", True)]:
            s = sub[sub["fold_source"] == source]
            ax.scatter(100 * s["closeness_dbd"], s["fold_frac_confident"], s=14,
                       facecolor=colour if filled else "none", edgecolor=colour,
                       linewidths=0.8, alpha=0.75 if name != "Partial/no DBD" else 0.45,
                       label=f"{name} ({len(sub)})" if source == "afdb" else None)

    front = df[df["pareto"]].sort_values("closeness_dbd")
    ax.plot(100 * front["closeness_dbd"], front["fold_frac_confident"], color=INK_2,
            lw=0.8, ls="--", zorder=2)
    # Numbered markers + a key beside the plot: front points sit too close
    # together for direct name labels. Near-human ones are summarised by the
    # human marker.
    key = []
    for _, r in df[df["highlight_no"].notna()].sort_values("highlight_no").iterrows():
        i = r["highlight_no"]
        name = r["species_name"] if isinstance(r["species_name"], str) else r["organism_name"]
        src = "AF2" if r["fold_source"] == "afdb" else "pred."
        key.append(f"{i:>2}  {name}\n      {r['length']} aa, {100 * r['closeness_dbd']:.0f}% DBD id, "
                   f"{r['fold_frac_confident']:.2f} conf. ({src})")
        ax.annotate(str(i), (100 * r["closeness_dbd"], r["fold_frac_confident"]),
                    xytext=(4, 4), textcoords="offset points", fontsize=7.5,
                    color=INK, fontweight="bold")
    fig.text(0.735, 0.93, "Pareto front (complete homologs)", fontsize=8.5, color=INK,
             va="top", fontweight="bold")
    fig.text(0.735, 0.895, "\n".join(key), fontsize=7, color=INK, va="top",
             family="monospace", linespacing=1.35)

    human = df[df["uniprot_id"] == "P51587"].iloc[0]
    ax.scatter([100 * human["closeness_dbd"]], [human["fold_frac_confident"]], s=60,
               facecolor="none", edgecolor=INK, linewidths=1.4, zorder=4)
    ax.annotate("Human BRCA2", (100 * human["closeness_dbd"], human["fold_frac_confident"]),
                xytext=(-8, 8), textcoords="offset points", ha="right", fontsize=8, color=INK)

    ax.set_xlabel("Identity to human BRCA2 DBD (%)")
    ax.set_ylabel("Fraction of residues confident (pLDDT ≥ 70)")
    ax.set_ylim(-0.02, 1.05)
    handles, labels = ax.get_legend_handles_labels()
    from matplotlib.lines import Line2D
    handles += [Line2D([], [], ls="", marker="o", mfc=INK_2, mec=INK_2, ms=4),
                Line2D([], [], ls="", marker="o", mfc="none", mec=INK_2, ms=4),
                Line2D([], [], color=INK_2, lw=0.8, ls="--")]
    labels += ["Real AF2 model (AFDB)", "Predicted from sequence", "Best trade-off (Pareto front)"]
    ax.legend(handles, labels, loc="upper right", frameon=False, fontsize=7.5)
    n_hidden = df["closeness_dbd"].isna().sum()
    ax.set_title("Foldedness vs closeness to human, all homologs", loc="left", fontsize=10, color=INK)
    ax.text(0, -0.13, f"{n_hidden} homologs without an unambiguous DBD alignment (Z ≤ {MIN_Z}) not shown.",
            transform=ax.transAxes, fontsize=7, color=INK_2)
    fig.savefig(out_path)
    plt.close(fig)


if __name__ == "__main__":
    metrics_p, pred_p, afdb_p, sim_p, out_p, fig_p = sys.argv[1:7]
    read = lambda p: pd.read_csv(p, sep="\t")
    df = build_table(read(metrics_p), read(pred_p), read(afdb_p), read(sim_p))
    df.to_csv(out_p, sep="\t", index=False, float_format="%.4f")
    plot(df, fig_p)
    print(f"{len(df)} homologs -> {out_p}; completeness: {df['completeness'].value_counts().to_dict()}; "
          f"Pareto front: {df['pareto'].sum()}; figure -> {fig_p}")
