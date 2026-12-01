"""
Choose which homologs get real ColabFold models, and split them into
length-tiered chunks for a Slurm job array on Nemo.

Why a shortlist: the sequence-based pLDDT predictor is good enough to rule
homologs out but not to rank them (see plddt_calibration.tsv), and it gives
no PAE, so it can't say whether folded domains pack together. Real models
are needed for the final ranking, but not for all ~1100 homologs AFDB
doesn't cover.

Selected (reason column records which apply):
    highlighted   Pareto-front homologs from rank_candidates.py with only
                  predicted values
    triage        complete homologs with predicted fraction confident >=
                  TRIAGE_CUTOFF (keeps ~95% of truly well-folded homologs in
                  the calibration set)
    band          best-folded complete homologs per DBD-identity band, so the
                  middle of the trade-off plot gets real models too
    control       homologs that already have an AFDB model - checks our
                  ColabFold setup reproduces AFDB's pLDDT
    reference     human BRCA2 (AFDB has no full-length model of it)

Tiers (ColabFold memory/time grow ~quadratically with length):
    short  <= 2000 aa, CHUNK_SIZE per array task
    mid    2000-2700 aa, one per task
    long   > 2700 aa, one per task (needs unified memory; may still fail)

Outputs, under <out_dir>:
    shortlist.tsv   one row per homolog with reasons and tier
    chunks/*.fasta  one fasta per array task
    manifest.tsv    task_id, chunk, tier, n_seq, max_len (read by the sbatch)

Usage:
    python build_colabfold_shortlist.py <candidates.tsv> <homologs_filtered.fasta> <out_dir>
"""
import os
import sys

import pandas as pd
from Bio import SeqIO

TRIAGE_CUTOFF = 0.454
BANDS = [(0.40, 0.50), (0.50, 0.60), (0.60, 0.70), (0.70, 0.85), (0.85, 0.95)]
PER_BAND = 4
CONTROL_HIGHLIGHTS = [1, 4, 5]  # have AFDB models: Ignelater, Gigaspora, Phaseolus
HUMAN = "P51587"
TIERS = [("short", 2000), ("mid", 2700), ("long", float("inf"))]
CHUNK_SIZE = 4


def select(c: pd.DataFrame) -> pd.DataFrame:
    pred = c["fold_source"] == "predicted"
    complete = c["completeness"] == "Complete"
    reasons: dict[str, list[str]] = {}

    def add(ids, reason):
        for a in ids:
            reasons.setdefault(a, []).append(reason)

    add(c.loc[c["highlight_no"].notna() & pred, "uniprot_id"], "highlighted")
    add(c.loc[pred & complete & (c["pred_frac_confident"] >= TRIAGE_CUTOFF), "uniprot_id"], "triage")
    pool = c[pred & complete & c["closeness_dbd"].notna()]
    for lo, hi in BANDS:
        band = pool[(pool["closeness_dbd"] >= lo) & (pool["closeness_dbd"] < hi)]
        add(band.nlargest(PER_BAND, "pred_frac_confident")["uniprot_id"], f"band_{lo:.2f}-{hi:.2f}")
    add(c.loc[c["highlight_no"].isin(CONTROL_HIGHLIGHTS), "uniprot_id"], "control")
    add([HUMAN], "reference")

    out = c[c["uniprot_id"].isin(reasons)].copy()
    out["reason"] = out["uniprot_id"].map(lambda a: ";".join(reasons[a]))
    out["tier"] = out["length"].map(lambda L: next(name for name, cap in TIERS if L <= cap))
    cols = ["uniprot_id", "species_name", "kingdom", "length", "tier", "reason", "highlight_no",
            "completeness", "closeness_dbd", "fold_source", "fold_frac_confident",
            "pred_frac_confident"]
    return out[cols].sort_values(["tier", "length"])


def write_chunks(sl: pd.DataFrame, seqs: dict, out_dir: str) -> pd.DataFrame:
    chunk_dir = os.path.join(out_dir, "chunks")
    os.makedirs(chunk_dir, exist_ok=True)
    rows, task = [], 0
    for tier, _ in TIERS:
        members = sl[sl["tier"] == tier].sort_values("length")  # similar lengths together
        size = CHUNK_SIZE if tier == "short" else 1
        for i in range(0, len(members), size):
            task += 1
            group = members.iloc[i:i + size]
            name = f"{task:03d}_{tier}"
            with open(os.path.join(chunk_dir, f"{name}.fasta"), "w") as fh:
                for acc in group["uniprot_id"]:
                    fh.write(f">{acc}\n{seqs[acc]}\n")
            rows.append({"task_id": task, "chunk": name, "tier": tier,
                         "n_seq": len(group), "max_len": int(group["length"].max())})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    cand_path, fasta_path, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    seqs = {r.id: str(r.seq) for r in SeqIO.parse(fasta_path, "fasta")}
    sl = select(pd.read_csv(cand_path, sep="\t"))
    sl.to_csv(os.path.join(out_dir, "shortlist.tsv"), sep="\t", index=False, float_format="%.4f")
    manifest = write_chunks(sl, seqs, out_dir)
    manifest.to_csv(os.path.join(out_dir, "manifest.tsv"), sep="\t", index=False)
    print(f"{len(sl)} homologs -> {out_dir}/shortlist.tsv")
    print(manifest.groupby("tier").agg(tasks=("task_id", "size"), seqs=("n_seq", "sum"),
                                       max_len=("max_len", "max")).to_string())
