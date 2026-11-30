"""
Collapse homologs that turn out to share a species once taxonomy is
resolved properly (see resolve_taxonomy.py), and prune the dropped ones
from the existing IQ-TREE trees rather than re-inferring them.

Keep rule mirrors filter_hits.select_top_per_species: highest
core_domain_coverage, best_evalue as tiebreak. Homologs that only resolve
above species level (species_taxon_id missing) are grouped by their own
taxon_id, i.e. never collapsed with anything.

Pruning a tip from an ML tree gives the induced subtree on the remaining
taxa: when a parent is left with one child the two branches are merged and
their lengths summed, so patristic distances between kept tips are
unchanged (checked below on a random sample of pairs). UFBoot supports on
the surviving splits carry over as-is.

Pruned trees are written next to the originals with `.dedup` inserted
before the extension - the originals are never modified.

Usage:
    python dedup_species.py <homolog_taxonomy.tsv> <homologs_filtered.tsv> \
        <species_dedup.tsv> <tree> [<tree> ...]
"""
import random
import sys

import pandas as pd
from Bio import Phylo


def choose_kept(tax: pd.DataFrame, filtered: pd.DataFrame) -> pd.DataFrame:
    df = tax.merge(filtered[["uniprot_id", "core_domain_coverage", "best_evalue"]],
                   on="uniprot_id", how="left")
    df["species_group"] = df["species_taxon_id"].fillna(df["taxon_id"])
    df = df.sort_values(["core_domain_coverage", "best_evalue"], ascending=[False, True])
    df["keep"] = ~df.duplicated("species_group", keep="first")
    kept = df[df["keep"]].set_index("species_group")["uniprot_id"]
    df["kept_representative"] = df["species_group"].map(kept)
    return df[["uniprot_id", "organism_name", "species_taxon_id", "species_name",
               "species_group", "core_domain_coverage", "best_evalue", "keep",
               "kept_representative"]]


def prune_tree(in_path: str, drop: set[str]) -> str:
    tree = Phylo.read(in_path, "newick")
    tips_before = {t.name for t in tree.get_terminals()}
    missing = drop - tips_before
    if missing:
        raise ValueError(f"{len(missing)} dropped ids not in {in_path}: {sorted(missing)[:5]}")
    kept_tips = sorted(tips_before - drop)

    random.seed(0)
    pairs = [tuple(random.sample(kept_tips, 2)) for _ in range(200)]
    before = [tree.distance(a, b) for a, b in pairs]

    for name in drop:
        tree.prune(name)

    tips_after = {t.name for t in tree.get_terminals()}
    assert tips_after == set(kept_tips), "tip set after pruning is not the expected one"
    after = [tree.distance(a, b) for a, b in pairs]
    worst = max(abs(x - y) for x, y in zip(before, after))
    assert worst < 1e-6, f"patristic distances changed by up to {worst}"

    dot = in_path.rfind(".")
    out_path = f"{in_path[:dot]}.dedup{in_path[dot:]}"
    # IQ-TREE writes 10-decimal branch lengths and integer UFBoot supports;
    # keep both rather than Bio.Phylo's 5-decimal / 2-decimal defaults.
    Phylo.write(tree, out_path, "newick",
                format_branch_length="%1.10f", format_confidence="%1.0f")
    print(f"  {in_path}: {len(tips_before)} -> {len(tips_after)} tips "
          f"(distance check max diff {worst:.1e}) -> {out_path}")
    return out_path


if __name__ == "__main__":
    tax_path, filtered_path, out_path, *trees = sys.argv[1:]
    tax = pd.read_csv(tax_path, sep="\t")
    filtered = pd.read_csv(filtered_path, sep="\t")

    dedup = choose_kept(tax, filtered)
    dedup.to_csv(out_path, sep="\t", index=False)
    drop = set(dedup.loc[~dedup["keep"], "uniprot_id"])
    n_groups = dedup.loc[~dedup["keep"], "species_group"].nunique()
    print(f"{len(dedup)} homologs -> {dedup['keep'].sum()} kept; dropping {len(drop)} "
          f"duplicates across {n_groups} species -> {out_path}")

    for tree_path in trees:
        prune_tree(tree_path, drop)
