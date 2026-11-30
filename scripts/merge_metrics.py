"""
Merge disorder/composition metrics, BRC-repeat counts, and taxonomy into
one per-homolog table. Run locally.

Taxonomy comes from resolve_taxonomy.py (representative's own organism),
not hits_with_taxonomy.tsv, whose UniRef90 `Tax=` labels are cluster LCAs.
Homologs dropped by dedup_species.py as same-species duplicates are
excluded, so the table matches the pruned (.dedup) trees.
"""
import sys
import pandas as pd


def merge_all(disorder_path, brc_path, tax_path, dedup_path) -> pd.DataFrame:
    disorder = pd.read_csv(disorder_path, sep="\t")
    brc = pd.read_csv(brc_path, sep="\t")
    tax = pd.read_csv(tax_path, sep="\t")
    dedup = pd.read_csv(dedup_path, sep="\t")

    tax_small = tax[["uniprot_id", "organism_name", "taxon_id", "species_taxon_id",
                     "species_name", "lineage"]].drop_duplicates()

    kept = set(dedup.loc[dedup["keep"], "uniprot_id"])
    disorder = disorder[disorder["uniprot_id"].isin(kept)]

    merged = disorder.merge(brc, on="uniprot_id", how="left")
    merged = merged.merge(tax_small, on="uniprot_id", how="left")

    merged["n_brc_repeats"] = merged["n_brc_repeats"].fillna(0).astype(int)

    # Quick composite "amenability" proxy at the sequence level only -
    # structure-derived terms get folded in later once AFDB/ESMFold data lands.
    merged["seq_amenability_z"] = (
        -zscore(merged["length"])
        - zscore(merged["pct_disorder"].fillna(merged["pct_disorder"].mean()))
        - zscore(merged["frac_disorder_long_stretch"].fillna(0))
    )
    return merged


def zscore(series: pd.Series) -> pd.Series:
    return (series - series.mean()) / series.std(ddof=0)


if __name__ == "__main__":
    if "snakemake" in globals():
        disorder_path = snakemake.input["disorder"]
        brc_path = snakemake.input["brc"]
        tax_path = snakemake.input["tax"]
        dedup_path = snakemake.input["dedup"]
        out_path = snakemake.output[0]
    else:
        disorder_path, brc_path, tax_path, dedup_path, out_path = sys.argv[1:6]

    merged = merge_all(disorder_path, brc_path, tax_path, dedup_path)
    merged = merged.sort_values("seq_amenability_z", ascending=False)
    merged.to_csv(out_path, sep="\t", index=False)
    print(f"Merged metrics for {len(merged)} homologs -> {out_path}")
