"""
Summarise ColabFold shortlist predictions: the same foldedness metrics as
for AFDB / predicted pLDDT (foldedness_metrics.metrics, so the numbers are
directly comparable), plus packing metrics from the PAE matrix that only a
real model can give.

Uses the rank_001 model (ColabFold ranks by mean pLDDT) of every query with
a .done.txt under <colabfold_root>/<chunk>/. Scores are read from the
compacted <acc>_scores.npz (compact_colabfold.py) when present, otherwise
from the raw *_scores_rank_001_*.json.

Packing metrics:
    folded segments      runs of >= MIN_SEGMENT residues whose smoothed
                         pLDDT is >= 70
    rigid units          folded segments grouped (single linkage) when the
                         mean PAE between them, both directions, is <= the
                         cutoff - AF2 is confident of their relative
                         placement, i.e. they pack as one body. Reported at
                         a strict (10 A) and a lenient (15 A) cutoff, suffix
                         _pae10 / _pae15: the choice is a judgement call (in
                         the 1-model pilot, human's helical domain sits
                         12 A from OB1 without DSS1), so a conclusion should
                         hold at both.
    agreement (npz input, all models)
                         frac_confident_min/max, largest_rigid_residues_min/max
                         and rigid_jaccard_min (worst overlap of the rank-1
                         rigid unit with another model's) per cutoff
    largest_rigid_residues / largest_rigid_frac
                         size of the biggest rigid unit - the closest proxy
                         here for "one compact particle"
    rigid_compactness    radius of gyration of that unit's CA atoms divided
                         by the typical value for a globular protein of the
                         same size (2.2 * N^0.38 A); ~1 = globular, >>1 =
                         elongated

Usage:
    python parse_colabfold.py <colabfold_root> <out.tsv>
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser

from compact_colabfold import load_scores
from foldedness_metrics import CONFIDENT, metrics, runs, smooth

MIN_SEGMENT = 40
RIGID_PAE_CUTOFFS = (10.0, 15.0)


def rigid_units(pae: np.ndarray, segments: list[tuple[int, int]], cutoff: float) -> list[list[int]]:
    parent = list(range(len(segments)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, (a0, a1) in enumerate(segments):
        for j in range(i + 1, len(segments)):
            b0, b1 = segments[j]
            inter = (pae[a0:a1 + 1, b0:b1 + 1].mean() + pae[b0:b1 + 1, a0:a1 + 1].mean()) / 2
            if inter <= cutoff:
                parent[find(i)] = find(j)
    groups: dict[int, list[int]] = {}
    for i in range(len(segments)):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def folded_segments(plddt: np.ndarray) -> list[tuple[int, int]]:
    return [(s, e) for s, e in runs(smooth(plddt) >= CONFIDENT) if e - s + 1 >= MIN_SEGMENT]


def largest_rigid(plddt: np.ndarray, pae: np.ndarray, cutoff: float):
    """(segments, groups, best group, its residue indices) - empty if nothing folded."""
    segments = folded_segments(plddt)
    if not segments:
        return segments, [], [], np.array([], dtype=int)
    groups = rigid_units(pae, segments, cutoff)
    sizes = [sum(segments[i][1] - segments[i][0] + 1 for i in g) for g in groups]
    best = groups[int(np.argmax(sizes))]
    residues = np.concatenate([np.arange(segments[i][0], segments[i][1] + 1) for i in best])
    return segments, groups, best, residues


def summarise(scores: dict, pdb_path: str) -> dict:
    plddt = np.asarray(scores["plddt"], dtype=float)
    pae = np.asarray(scores["pae"], dtype=float)
    row = metrics(plddt) | {"ptm": float(scores["ptm"]), "max_pae": float(scores["max_pae"])}
    row["n_folded_segments"] = len(folded_segments(plddt))
    ca = {res.id[1]: res["CA"].coord for res in PDBParser(QUIET=True).get_structure("m", pdb_path)
          .get_residues() if "CA" in res}
    for cutoff in RIGID_PAE_CUTOFFS:
        sfx = f"_pae{cutoff:.0f}"
        segments, groups, best, residues = largest_rigid(plddt, pae, cutoff)
        if not segments:
            row |= {f"n_rigid_units{sfx}": 0, f"largest_rigid_residues{sfx}": 0,
                    f"largest_rigid_frac{sfx}": 0.0, f"largest_rigid_span{sfx}": "",
                    f"rigid_compactness{sfx}": np.nan}
            continue
        coords = np.array([ca[r + 1] for r in residues if r + 1 in ca])
        rg = np.sqrt(((coords - coords.mean(axis=0)) ** 2).sum(axis=1).mean())
        row |= {
            f"n_rigid_units{sfx}": len(groups),
            f"largest_rigid_residues{sfx}": len(residues),
            f"largest_rigid_frac{sfx}": len(residues) / len(plddt),
            f"largest_rigid_span{sfx}": ";".join(f"{segments[i][0] + 1}-{segments[i][1] + 1}"
                                                for i in sorted(best)),
            f"rigid_compactness{sfx}": rg / (2.2 * len(residues) ** 0.38),
        }
    return row


def model_agreement(z: dict) -> dict:
    """Do the 5 models agree? Spread of fraction confident, size range of the
    largest rigid unit, and the worst overlap (Jaccard) between the rank-1
    model's rigid unit and any other model's - low = the packing call
    depends on which model you look at."""
    n = len(z["plddt"])
    frac = [metrics(np.asarray(z["plddt"][i], dtype=float))["frac_confident"] for i in range(n)]
    row = {"n_models_scored": n, "frac_confident_min": min(frac), "frac_confident_max": max(frac)}
    for cutoff in RIGID_PAE_CUTOFFS:
        sfx = f"_pae{cutoff:.0f}"
        sets = [set(largest_rigid(np.asarray(z["plddt"][i], dtype=float),
                                  np.asarray(z["pae"][i], dtype=float), cutoff)[3].tolist())
                for i in range(n)]
        sizes = [len(x) for x in sets]
        jacc = [len(sets[0] & x) / len(sets[0] | x) if sets[0] | x else 1.0 for x in sets[1:]]
        row |= {f"largest_rigid_residues_min{sfx}": min(sizes),
                f"largest_rigid_residues_max{sfx}": max(sizes),
                f"rigid_jaccard_min{sfx}": min(jacc) if jacc else np.nan}
    return row


if __name__ == "__main__":
    root, out_path = sys.argv[1:3]
    rows = []
    for done in sorted(glob.glob(os.path.join(root, "*", "*.done.txt"))):
        chunk_dir, acc = os.path.dirname(done), os.path.basename(done)[: -len(".done.txt")]
        npz = os.path.join(chunk_dir, f"{acc}_scores.npz")
        jsons = sorted(glob.glob(os.path.join(chunk_dir, f"{acc}_scores_rank_001_*.json")))
        pdbs = sorted(glob.glob(os.path.join(chunk_dir, f"{acc}_*rank_001_*.pdb")))
        agreement = {}
        if os.path.exists(npz):
            z = load_scores(npz)
            scores = {k: z[k][0] for k in ("plddt", "pae", "ptm", "max_pae")}
            rank1 = str(z["model"][0])
            agreement = model_agreement(z)
        elif jsons:
            scores = json.load(open(jsons[0]))
            rank1 = os.path.basename(jsons[0]).split("_scores_rank_001_alphafold2_ptm_")[1][:-5]
        else:
            scores = None
        if scores is None or not pdbs:
            print(f"WARNING: {acc} has .done.txt but no rank_001 scores/model in {chunk_dir}")
            continue
        config = json.load(open(os.path.join(chunk_dir, "config.json")))
        rows.append({"uniprot_id": acc, "chunk": os.path.basename(chunk_dir),
                     "num_models": config.get("num_models"), "rank1_model": rank1}
                    | summarise(scores, pdbs[0]) | agreement)
    df = pd.DataFrame(rows)
    df.to_csv(out_path, sep="\t", index=False, float_format="%.4f")
    print(f"{len(df)} ColabFold models summarised -> {out_path}")
