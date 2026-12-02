"""
Shrink a ColabFold output tree to what the analysis needs (~10x smaller).

The bulk of colabfold_batch output is the per-model *_scores_rank_*.json:
a full L x L PAE matrix as decimal text (~80 MB per model for human BRCA2),
plus *_predicted_aligned_error_v1.json, a duplicate of the rank-1 PAE.
Per query this writes one <acc>_scores.npz holding all models, in rank
order:

    plddt     (n_models, L) float32     exact
    pae       (n_models, L, L) uint8    PAE x PAE_SCALE, rounded - 1/8 A
                                         steps, max error 0.0625 A (ColabFold
                                         caps PAE at 31.75 A, so it fits)
    ptm, max_pae (n_models,)            exact
    model     (n_models,) str           e.g. model_2_seed_000

then, only after reloading the npz and checking it against every JSON,
deletes those JSONs and the <acc>_env/ intermediate MMseqs2 files. Kept as
is: models (.pdb), the query MSA (<acc>.a3m - reusable for AF3), the
pLDDT/PAE/coverage PNGs, config.json, log.txt, .done.txt.

Read the npz with load_scores() (parse_colabfold.py does).

Dry run by default (reports what it would do); --delete to remove files.

Usage:
    python compact_colabfold.py <colabfold_root> [--delete]
"""
import glob
import json
import os
import re
import shutil
import sys

import numpy as np

PAE_SCALE = 8
SCORES_RE = re.compile(r"_scores_rank_(\d{3})_alphafold2_ptm_(model_\d+_seed_\d+)\.json$")


def load_scores(npz_path: str) -> dict:
    """npz -> dict with float PAE, as plain numpy arrays."""
    with np.load(npz_path) as z:
        out = {k: z[k] for k in z.files}
    out["pae"] = out["pae"].astype(np.float32) / PAE_SCALE
    return out


def compact_query(chunk_dir: str, acc: str, delete: bool) -> int:
    jsons = sorted(glob.glob(os.path.join(chunk_dir, f"{acc}_scores_rank_*.json")))
    npz_path = os.path.join(chunk_dir, f"{acc}_scores.npz")
    if not jsons:
        if not os.path.exists(npz_path):
            raise RuntimeError(f"{acc}: neither scores JSONs nor {npz_path}")
        return 0  # already compacted
    ranked = sorted((int(SCORES_RE.search(p).group(1)), SCORES_RE.search(p).group(2), p)
                    for p in jsons)
    scores = [json.load(open(p)) for _, _, p in ranked]
    pae = np.stack([np.asarray(s["pae"], dtype=np.float32) for s in scores])
    if pae.max() * PAE_SCALE > 255:
        raise RuntimeError(f"{acc}: PAE {pae.max()} too large for uint8 at scale {PAE_SCALE}")
    np.savez_compressed(
        npz_path,
        plddt=np.stack([np.asarray(s["plddt"], dtype=np.float32) for s in scores]),
        pae=np.round(pae * PAE_SCALE).astype(np.uint8),
        ptm=np.array([s["ptm"] for s in scores], dtype=np.float64),
        max_pae=np.array([s["max_pae"] for s in scores], dtype=np.float64),
        model=np.array([m for _, m, _ in ranked]),
    )

    back = load_scores(npz_path)
    for i, s in enumerate(scores):
        assert np.array_equal(back["plddt"][i], np.asarray(s["plddt"], dtype=np.float32)), acc
        assert np.abs(back["pae"][i] - pae[i]).max() <= 0.5 / PAE_SCALE + 1e-6, acc
        assert back["ptm"][i] == s["ptm"] and back["max_pae"][i] == s["max_pae"], acc

    doomed = [p for _, _, p in ranked]
    doomed += glob.glob(os.path.join(chunk_dir, f"{acc}_predicted_aligned_error_v1.json"))
    env = os.path.join(chunk_dir, f"{acc}_env")
    freed = sum(os.path.getsize(p) for p in doomed)
    if os.path.isdir(env):
        freed += sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(env) for f in fs)
    if delete:
        for p in doomed:
            os.remove(p)
        shutil.rmtree(env, ignore_errors=True)
    else:
        os.remove(npz_path)  # dry run leaves the tree as it was
    return freed


if __name__ == "__main__":
    root = sys.argv[1]
    delete = "--delete" in sys.argv[2:]
    total = 0
    for done in sorted(glob.glob(os.path.join(root, "*", "*.done.txt"))):
        chunk_dir, acc = os.path.dirname(done), os.path.basename(done)[: -len(".done.txt")]
        freed = compact_query(chunk_dir, acc, delete)
        total += freed
        print(f"{acc}: {'freed' if delete else 'would free'} {freed / 1e6:.0f} MB")
    print(f"Total {'freed' if delete else 'would free'}: {total / 1e9:.2f} GB"
          + ("" if delete else "  (dry run - rerun with --delete)"))
