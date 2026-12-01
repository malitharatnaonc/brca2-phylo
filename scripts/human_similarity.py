"""
How close is each homolog to human BRCA2, and is it a complete protein?

The project aim is a homolog that is easier to purify but not so divergent
that findings don't transfer to human BRCA2, so this pairs with
foldedness_metrics.py's "how folded" axis.

Two kinds of evidence, each used for what it's reliable at:

* Which human regions the homolog contains - from the significant
  (i-Evalue <= 0.01) jackhmmer domain hits in hits_raw.tsv. The profile
  model is human-length (3418), so hmm_from/hmm_to are human residue
  numbers, and profile hits stay meaningful for divergent homologs where a
  pairwise alignment would be guesswork.
    region_cov_<region>  fraction of that human region covered
    n_brc_covered        BRC repeats (of 8) with >= 70% coverage
    has_<region>         coverage >= 70%

* Sequence identity to human - from local (Smith-Waterman, BLOSUM62)
  alignments, each with a shuffle Z-score: the alignment score against
  N_SHUFFLES shuffled copies of the homolog, (S - mean) / sd. Global
  alignment with free end gaps was tried first and is degenerate here: an
  unrelated sequence can hang almost entirely off one end of the
  3418-residue human protein and score "100% identity" over ~2 residues.
    identity_local   identical / aligned pairs in the best local alignment
    local_human_frac fraction of human residues inside that alignment
    z_local          shuffle Z-score of that alignment
    identity_dbd, dbd_aligned_frac, z_dbd
                     same, aligning the homolog to the human DBD only
                     (the folded core, and present in most homologs)
  Z > ~10 is unambiguous homology at this length; low-Z identities are
  close to what an unrelated sequence would give and shouldn't be ranked.

Usage:
    python human_similarity.py <homologs.fasta> <hits_raw.tsv> <homolog_metrics.tsv> <out.tsv>
"""
import random
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

HUMAN = "P51587"
MAX_DOMAIN_EVALUE = 0.01
PRESENT = 0.7

# Human BRCA2 residue ranges. BRC repeats and DBD as in filter_hits.CORE_DOMAINS.
BRC = [(1002, 1036), (1212, 1246), (1421, 1454), (1517, 1550),
       (1664, 1696), (1837, 1869), (1972, 2005), (2051, 2084)]
REGIONS = {
    "palb2_binding": (10, 40),       # N-terminal PALB2-binding region
    "brc_block": (1002, 2084),       # BRC1 start .. BRC8 end
    "dbd": (2474, 3190),             # helical + OB1 + tower + OB2/OB3
    "cterm_rad51": (3265, 3330),     # C-terminal RAD51-binding region (TR2)
}

N_SHUFFLES = 10
DBD = REGIONS["dbd"]

_aligner = None
_human = None


def _init(human_seq):
    global _aligner, _human
    _aligner = Align.PairwiseAligner(
        mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-11, extend_gap_score=-1)
    _human = human_seq


def _local(ref: str, target: str, key: str) -> tuple[float, float, float]:
    """(identity, fraction of ref inside the alignment, shuffle Z-score)."""
    aln = _aligner.align(ref, target)[0]
    hc, tc = aln.coordinates
    pairs = ident = 0
    for hs, he, ts, te in zip(hc[:-1], hc[1:], tc[:-1], tc[1:]):
        if he > hs and te > ts:  # aligned block, not a gap
            pairs += he - hs
            ident += sum(ref[hs + k] == target[ts + k] for k in range(he - hs))
    rng = random.Random(key)
    null = []
    for _ in range(N_SHUFFLES):
        shuffled = list(target)
        rng.shuffle(shuffled)
        null.append(_aligner.score(ref, "".join(shuffled)))
    sd = np.std(null)
    z = (aln.score - np.mean(null)) / sd if sd > 0 else np.nan
    return (ident / pairs if pairs else np.nan, (hc[-1] - hc[0]) / len(ref), z)


def _align_one(item):
    acc, seq = item
    identity, frac, z = _local(_human, seq, acc)
    identity_dbd, dbd_frac, z_dbd = _local(_human[DBD[0] - 1:DBD[1]], seq, acc + "_dbd")
    return {"uniprot_id": acc, "identity_local": identity, "local_human_frac": frac,
            "z_local": z, "identity_dbd": identity_dbd, "dbd_aligned_frac": dbd_frac,
            "z_dbd": z_dbd}


def region_coverage(hits: pd.DataFrame) -> pd.DataFrame:
    sig = hits[hits["i_evalue"] <= MAX_DOMAIN_EVALUE]
    rows = []
    for acc, g in sig.groupby("uniprot_id"):
        covered = np.zeros(3419, dtype=bool)  # 1-based human positions
        for a, b in zip(g["hmm_from"], g["hmm_to"]):
            covered[a:b + 1] = True
        row = {"uniprot_id": acc}
        for name, (a, b) in REGIONS.items():
            row[f"region_cov_{name}"] = covered[a:b + 1].mean()
            row[f"has_{name}"] = row[f"region_cov_{name}"] >= PRESENT
        row["n_brc_covered"] = sum(covered[a:b + 1].mean() >= PRESENT for a, b in BRC)
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    fasta_path, hits_path, metrics_path, out_path = sys.argv[1:5]
    seqs = {r.id: str(r.seq) for r in SeqIO.parse(fasta_path, "fasta")}
    ids = pd.read_csv(metrics_path, sep="\t")["uniprot_id"].tolist()

    with Pool(initializer=_init, initargs=(seqs[HUMAN],)) as pool:
        ident = pd.DataFrame(pool.map(_align_one, [(a, seqs[a]) for a in ids], chunksize=8))

    cov = region_coverage(pd.read_csv(hits_path, sep="\t"))
    out = ident.merge(cov, on="uniprot_id", how="left")
    no_sig = out["region_cov_dbd"].isna()
    if no_sig.any():
        print(f"WARNING: {no_sig.sum()} homologs have no domain hit with i-Evalue <= "
              f"{MAX_DOMAIN_EVALUE} - region coverage set to 0 for them")
        for col in [c for c in out if c.startswith("region_cov_")]:
            out[col] = out[col].fillna(0.0)
        for col in [c for c in out if c.startswith("has_")]:
            out[col] = out[col].fillna(False).astype(bool)
        out["n_brc_covered"] = out["n_brc_covered"].fillna(0).astype(int)
    out["starts_with_met"] = out["uniprot_id"].map(lambda a: seqs[a].startswith("M"))
    out.to_csv(out_path, sep="\t", index=False, float_format="%.4f")
    print(f"Human similarity for {len(out)} homologs -> {out_path}")
