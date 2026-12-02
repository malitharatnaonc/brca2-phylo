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

ColabFold (optional 7th argument, parse_colabfold.py output) adds `cf_*`
columns for the shortlisted homologs: fraction confident, pTM, the largest
rigid unit at the 15 A PAE cutoff (the one the 5 models agree on - 10 A
often flips between models) and its agreement across models. The screen
values (`fold_*`, AFDB or predicted) still drive `pareto` / `highlight_no`:
they exist for every homolog on one scale, so mixing in ColabFold for 45 of
them would compare unlike with unlike (and renumber every figure).
`best_frac_confident` / `best_fold_source` give the best available value
per homolog: ColabFold > AFDB > predicted.

AFDB packing (optional 8th argument, afdb_packing.py output) adds
`afdb_rigid_*` columns - the same 15 A largest-rigid-unit metrics from the
AFDB model's PAE - and `best_rigid_frac` / `best_rigid_residues` /
`best_rigid_source` (ColabFold > AFDB; empty without a real model).

Usage:
    python rank_candidates.py <homolog_metrics.tsv> <foldedness_predicted.tsv> \
        <foldedness_afdb.tsv> <human_similarity.tsv> <out.tsv> <figure.png> \
        [colabfold_metrics.tsv [afdb_packing.tsv]]
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import plot_style as ps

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


CF_COLUMNS = {  # parse_colabfold.py column -> candidates.tsv column
    "frac_confident": "cf_frac_confident",
    "frac_confident_min": "cf_frac_confident_min",
    "frac_confident_max": "cf_frac_confident_max",
    "mean_plddt": "cf_mean_plddt",
    "ptm": "cf_ptm",
    "largest_rigid_residues_pae15": "cf_rigid_residues",
    "largest_rigid_residues_min_pae15": "cf_rigid_residues_min",
    "largest_rigid_residues_max_pae15": "cf_rigid_residues_max",
    "largest_rigid_frac_pae15": "cf_rigid_frac",
    "largest_rigid_span_pae15": "cf_rigid_span",
    "rigid_compactness_pae15": "cf_rigid_compactness",
    "rigid_jaccard_min_pae15": "cf_rigid_agreement",
}


def add_colabfold(df: pd.DataFrame, cf: pd.DataFrame) -> pd.DataFrame:
    cf = cf[["uniprot_id", *CF_COLUMNS]].rename(columns=CF_COLUMNS)
    df = df.merge(cf, on="uniprot_id", how="left")
    has = df["cf_frac_confident"].notna()
    df["best_frac_confident"] = df["cf_frac_confident"].where(has, df["fold_frac_confident"])
    df["best_fold_source"] = np.where(has, "colabfold", df["fold_source"])
    return df


AFDB_PACKING_COLUMNS = {
    "largest_rigid_residues_pae15": "afdb_rigid_residues",
    "largest_rigid_frac_pae15": "afdb_rigid_frac",
    "largest_rigid_span_pae15": "afdb_rigid_span",
    "rigid_compactness_pae15": "afdb_rigid_compactness",
}


def add_afdb_packing(df: pd.DataFrame, pk: pd.DataFrame) -> pd.DataFrame:
    pk = pk[["uniprot_id", *AFDB_PACKING_COLUMNS]].rename(columns=AFDB_PACKING_COLUMNS)
    df = df.merge(pk, on="uniprot_id", how="left")
    cf = df["cf_rigid_frac"].notna() if "cf_rigid_frac" in df else pd.Series(False, df.index)
    af = df["afdb_rigid_frac"].notna()
    df["best_rigid_frac"] = np.where(cf, df.get("cf_rigid_frac"), df["afdb_rigid_frac"])
    df["best_rigid_residues"] = np.where(cf, df.get("cf_rigid_residues"),
                                         df["afdb_rigid_residues"])
    df["best_rigid_source"] = np.select([cf, af], ["colabfold", "afdb"], default="")
    return df


def plot(df: pd.DataFrame, out_path: str):
    from matplotlib.lines import Line2D
    ps.apply()
    fig = plt.figure(figsize=(ps.DOUBLE, ps.DOUBLE * 0.46))
    ax = fig.add_axes([0.07, 0.11, 0.53, 0.86])
    shown = df[df["closeness_dbd"].notna()]
    for name, colour in CLASSES:
        sub = shown[shown["completeness"] == name]
        for source, filled in [("predicted", False), ("afdb", True)]:
            s = sub[sub["fold_source"] == source]
            ax.scatter(100 * s["closeness_dbd"], s["fold_frac_confident"], s=6,
                       facecolor=colour if filled else "none", edgecolor=colour,
                       linewidths=0.5, alpha=0.8 if name != "Partial/no DBD" else 0.45,
                       label=f"{name} ({len(sub)})" if source == "afdb" else None)

    front = df[df["pareto"]].sort_values("closeness_dbd")
    ax.plot(100 * front["closeness_dbd"], front["fold_frac_confident"], color=ps.INK_2,
            lw=0.6, ls=(0, (3, 2)), zorder=2)
    # Numbered markers + a key beside the plot: front points sit too close
    # together for direct name labels. Near-human ones are summarised by the
    # human marker.
    hl = df[df["highlight_no"].notna()].sort_values("highlight_no")
    # The low-identity end of the front is too dense for labels beside the
    # points: fan those out into a column with leader lines (same order as
    # the points, so leaders don't cross).
    crowded = hl[hl["closeness_dbd"] < 0.45]
    fan_y = dict(zip(crowded["highlight_no"],
                     np.linspace(0.78, 0.40, len(crowded)) if len(crowded) else []))
    for _, r in hl.iterrows():
        xy = (100 * r["closeness_dbd"], r["fold_frac_confident"])
        if r["highlight_no"] in fan_y:
            ax.annotate(str(r["highlight_no"]), xy, xytext=(46, fan_y[r["highlight_no"]]),
                        textcoords="data", fontsize=ps.TINY, fontweight="bold", va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=ps.INK_2,
                                        shrinkA=2, shrinkB=1.5))
        else:
            ax.annotate(str(r["highlight_no"]), xy, xytext=(2.5, 2.5),
                        textcoords="offset points", fontsize=ps.TINY, fontweight="bold")
    x_no, x_name, top, step = 0.635, 0.655, 0.97, 0.064
    fig.text(x_no, top, "Pareto-front homologs", fontweight="bold", va="top")
    for k, (_, r) in enumerate(hl.iterrows()):
        y = top - 0.06 - k * step
        name = r["species_name"] if isinstance(r["species_name"], str) else r["organism_name"]
        src = "AFDB" if r["fold_source"] == "afdb" else "predicted"
        fig.text(x_no + 0.012, y, str(r["highlight_no"]), fontweight="bold", ha="right",
                 va="top", fontsize=ps.SMALL)
        fig.text(x_name, y, name, style="italic", va="top", fontsize=ps.SMALL)
        fig.text(x_name, y - 0.026, f"{r['length']} aa · {100 * r['closeness_dbd']:.0f}% DBD identity · "
                 f"{r['fold_frac_confident']:.2f} confident ({src})", va="top",
                 fontsize=ps.TINY, color=ps.INK_2)

    human = df[df["uniprot_id"] == "P51587"].iloc[0]
    ax.scatter([100 * human["closeness_dbd"]], [human["fold_frac_confident"]], s=22,
               facecolor="none", edgecolor=ps.INK, linewidths=0.9, zorder=4)
    ax.annotate("Human BRCA2", (100 * human["closeness_dbd"], human["fold_frac_confident"]),
                xytext=(0, -7), textcoords="offset points", ha="right", va="top",
                fontsize=ps.SMALL)

    ax.set_xlabel("Identity to human BRCA2 DBD (%)")
    ax.set_ylabel("Fraction confident (pLDDT ≥ 70)")
    ax.set_ylim(-0.03, 1.05)
    ax.spines["left"].set_bounds(0, 1)
    handles, labels = ax.get_legend_handles_labels()
    handles += [Line2D([], [], ls="", marker="o", mfc=ps.INK_2, mec=ps.INK_2, ms=3),
                Line2D([], [], ls="", marker="o", mfc="none", mec=ps.INK_2, ms=3, mew=0.6),
                Line2D([], [], color=ps.INK_2, lw=0.6, ls=(0, (3, 2)))]
    labels += ["AFDB model", "Predicted from sequence", "Pareto front"]
    ax.legend(handles, labels, loc="upper right", markerscale=1.6)
    ps.save(fig, out_path)


if __name__ == "__main__":
    metrics_p, pred_p, afdb_p, sim_p, out_p, fig_p = sys.argv[1:7]
    read = lambda p: pd.read_csv(p, sep="\t")
    df = build_table(read(metrics_p), read(pred_p), read(afdb_p), read(sim_p))
    if len(sys.argv) > 7:
        df = add_colabfold(df, read(sys.argv[7]))
    if len(sys.argv) > 8:
        df = add_afdb_packing(df, read(sys.argv[8]))
    df.to_csv(out_p, sep="\t", index=False, float_format="%.4f")
    plot(df, fig_p)
    print(f"{len(df)} homologs -> {out_p}; completeness: {df['completeness'].value_counts().to_dict()}; "
          f"Pareto front: {df['pareto'].sum()}; ColabFold: "
          f"{df['cf_frac_confident'].notna().sum() if 'cf_frac_confident' in df else 0}; figure -> {fig_p}")
