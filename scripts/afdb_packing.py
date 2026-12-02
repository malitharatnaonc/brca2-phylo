"""
PAE packing metrics for AlphaFold DB models - the same summarise() as for
the ColabFold shortlist (parse_colabfold.py), so the numbers are directly
comparable: foldedness metrics plus the largest rigid unit at 10 and 15 A.

AFDB has one model per entry, so there is no across-model agreement here;
from the ColabFold run, only the 15 A rigid unit is reproducible between
models, so use the _pae15 columns.

Input: the directory written by fetch_afdb_structures.py
(<acc>.pdb.gz + <acc>_scores.npz).

Usage:
    python afdb_packing.py <afdb_structures_dir> <out.tsv>
"""
import glob
import gzip
import os
import sys

import pandas as pd

from compact_colabfold import load_scores
from parse_colabfold import summarise

if __name__ == "__main__":
    in_dir, out_path = sys.argv[1:3]
    rows = []
    for npz in sorted(glob.glob(os.path.join(in_dir, "*_scores.npz"))):
        acc = os.path.basename(npz)[: -len("_scores.npz")]
        z = load_scores(npz)
        scores = {k: z[k][0] for k in ("plddt", "pae", "ptm", "max_pae")}
        with gzip.open(os.path.join(in_dir, f"{acc}.pdb.gz"), "rt") as fh:
            rows.append({"uniprot_id": acc} | summarise(scores, fh))
    df = pd.DataFrame(rows)
    df.to_csv(out_path, sep="\t", index=False, float_format="%.4f")
    print(f"{len(df)} AFDB models summarised -> {out_path}")
