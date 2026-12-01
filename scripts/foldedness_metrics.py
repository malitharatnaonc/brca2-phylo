"""
Per-homolog "how folded is it" metrics from a per-residue pLDDT track -
either predicted from sequence (metapredict's AF2-pLDDT predictor, all
homologs, laptop, minutes) or real (AlphaFold DB confidence files, for
calibrating the prediction).

The project aim is a homolog that is compact and folded overall - easier to
purify than human BRCA2 - so the metrics separate disorder that a construct
can simply trim (N/C-terminal tails) from disorder inside the folded part:

    mean_plddt, frac_confident (>=70), frac_very_low (<50)
    core_start/core_end   first..last residue where the smoothed track
                          (centred 15-residue mean) reaches >=70
    n_tail, c_tail        residues outside the core (trimmable)
    core_len, core_frac_confident
    internal_disordered_runs     smoothed <50 stretches of >=30 residues
                                 inside the core
    internal_disordered_residues total residues in those stretches
    longest_internal_disordered  longest such stretch

Ambiguous residues (X/B/Z/U/O) make metapredict refuse the sequence. For
prediction only they're replaced with a placeholder, then masked to NaN so
they count in no metric; `frac_masked` records how much was masked.

Usage:
    python foldedness_metrics.py predicted <homologs.fasta> <homolog_metrics.tsv> <out.tsv> <plddt_out.npz>
    python foldedness_metrics.py afdb <homologs.fasta> <afdb_hits.tsv> <afdb_plddt_dir> <out.tsv>

Needs KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1 on the arm64 Mac (see runbook).
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from Bio import SeqIO

CONFIDENT = 70
VERY_LOW = 50
SMOOTH_WINDOW = 15
MIN_INTERNAL_RUN = 30
AMBIGUOUS = {"X": "G", "B": "N", "Z": "Q", "U": "C", "O": "K"}


def smooth(track: np.ndarray, window: int = SMOOTH_WINDOW) -> np.ndarray:
    """Centred rolling mean that ignores NaN (masked) positions."""
    s = pd.Series(track)
    return s.rolling(window, center=True, min_periods=1).mean().to_numpy()


def runs(mask: np.ndarray) -> list[tuple[int, int]]:
    """(start, end) inclusive of each run of True."""
    padded = np.concatenate([[False], mask, [False]]).astype(int)
    edges = np.flatnonzero(np.diff(padded))
    return [(s, e - 1) for s, e in zip(edges[::2], edges[1::2])]


def metrics(track: np.ndarray) -> dict:
    L = len(track)
    valid = ~np.isnan(track)
    v = track[valid]
    out = {
        "length": L,
        "frac_masked": 1 - valid.mean(),
        "mean_plddt": v.mean(),
        "frac_confident": (v >= CONFIDENT).mean(),
        "frac_very_low": (v < VERY_LOW).mean(),
    }
    sm = smooth(track)
    folded = np.flatnonzero(sm >= CONFIDENT)
    if len(folded) == 0:
        return out | {"core_start": np.nan, "core_end": np.nan, "n_tail": L, "c_tail": 0,
                      "core_len": 0, "core_frac_confident": np.nan,
                      "internal_disordered_runs": 0, "internal_disordered_residues": 0,
                      "longest_internal_disordered": 0}
    start, end = folded[0], folded[-1]
    core = track[start:end + 1]
    core_valid = core[~np.isnan(core)]
    long_runs = [(s, e) for s, e in runs(sm[start:end + 1] < VERY_LOW)
                 if e - s + 1 >= MIN_INTERNAL_RUN]
    lengths = [e - s + 1 for s, e in long_runs]
    return out | {
        "core_start": start + 1,  # 1-based residue numbers
        "core_end": end + 1,
        "n_tail": start,
        "c_tail": L - 1 - end,
        "core_len": end - start + 1,
        "core_frac_confident": (core_valid >= CONFIDENT).mean(),
        "internal_disordered_runs": len(long_runs),
        "internal_disordered_residues": sum(lengths),
        "longest_internal_disordered": max(lengths, default=0),
    }


def predict_tracks(seqs: dict[str, str]) -> dict[str, np.ndarray]:
    import metapredict as meta
    ids = list(seqs)
    cleaned = ["".join(AMBIGUOUS.get(c, c) for c in seqs[i]) for i in ids]
    # Batch mode returns [[sequence, scores], ...]; match back by sequence
    # rather than trusting the order.
    batch = meta.predict_pLDDT(cleaned, show_progress_bar=True)  # AF2 0-100 scale
    by_seq = {s: scores for s, scores in batch}
    tracks = {}
    for i, s in zip(ids, cleaned):
        p = by_seq[s]
        t = np.asarray(p, dtype=float)
        assert len(t) == len(seqs[i]), f"{i}: prediction length {len(t)} != {len(seqs[i])}"
        t[[c in AMBIGUOUS for c in seqs[i]]] = np.nan
        tracks[i] = t
    return tracks


if __name__ == "__main__":
    mode = sys.argv[1]
    seqs = {r.id: str(r.seq) for r in SeqIO.parse(sys.argv[2], "fasta")}

    if mode == "predicted":
        metrics_path, out_path, npz_path = sys.argv[3:6]
        ids = pd.read_csv(metrics_path, sep="\t")["uniprot_id"]  # dedup'd set
        tracks = predict_tracks({i: seqs[i] for i in ids})
        np.savez_compressed(npz_path, **tracks)
    elif mode == "afdb":
        hits_path, plddt_dir, out_path = sys.argv[3:6]
        hits = pd.read_csv(hits_path, sep="\t")
        # Only models of exactly our sequence, full length - otherwise the
        # per-residue comparison with the prediction is misaligned.
        usable = hits[hits["afdb_seq_matches"]
                      & (hits["afdb_uniprot_start"] == 1)
                      & (hits["afdb_uniprot_end"] == hits["uniprot_id"].map(lambda a: len(seqs[a])))]
        print(f"{len(usable)}/{len(hits)} AFDB models are full-length models of our exact sequence")
        tracks = {}
        for acc in usable["uniprot_id"]:
            with open(os.path.join(plddt_dir, f"{acc}.json")) as fh:
                tracks[acc] = np.asarray(json.load(fh), dtype=float)
            assert len(tracks[acc]) == len(seqs[acc]), f"{acc}: pLDDT length mismatch"
    else:
        sys.exit(f"unknown mode {mode}")

    rows = [{"uniprot_id": acc} | metrics(t) for acc, t in tracks.items()]
    pd.DataFrame(rows).to_csv(out_path, sep="\t", index=False, float_format="%.4f")
    print(f"Foldedness metrics ({mode}) for {len(rows)} homologs -> {out_path}")
