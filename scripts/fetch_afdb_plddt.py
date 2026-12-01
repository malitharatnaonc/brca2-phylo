"""
Download per-residue pLDDT for every homolog AlphaFold DB covers (from
afdb_lookup.py's afdb_hits.tsv), one confidence JSON per accession, cached
in an output directory so re-runs only fetch what's missing.

Used to calibrate metapredict's sequence-based pLDDT predictor against real
AF2 models before trusting it on the homologs AFDB doesn't cover.

Same failure handling as the other fetch scripts: retries on transient
errors, explicit per-accession reasons, non-zero exit if anything is still
missing.

Usage:
    python fetch_afdb_plddt.py <afdb_hits.tsv> <out_dir>
"""
import json
import os
import sys
import time

import pandas as pd
import requests


def confidence_url(model_url: str) -> str:
    # .../AF-<acc>-F1-model_v6.pdb -> .../AF-<acc>-F1-confidence_v6.json
    stem, version = model_url.rsplit("-model_", 1)
    return f"{stem}-confidence_{version.rsplit('.', 1)[0]}.json"


def fetch(url: str, retries: int = 4, backoff: float = 2.0) -> tuple[list | None, str | None]:
    last_error = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=60)
            if resp.status_code == 200:
                return resp.json()["confidenceScore"], None
            last_error = f"HTTP {resp.status_code}"
            if resp.status_code not in (429, 500, 502, 503, 504):
                break
        except Exception as e:
            last_error = f"{type(e).__name__}: {e}"[:200]
        time.sleep(backoff * (attempt + 1))
    return None, last_error


if __name__ == "__main__":
    hits_path, out_dir = sys.argv[1:3]
    os.makedirs(out_dir, exist_ok=True)
    hits = pd.read_csv(hits_path, sep="\t")

    todo = [r for r in hits.itertuples()
            if not os.path.exists(os.path.join(out_dir, f"{r.uniprot_id}.json"))]
    print(f"{len(hits) - len(todo)} cached, fetching {len(todo)}")
    failed = []
    for i, r in enumerate(todo):
        scores, error = fetch(confidence_url(r.afdb_model_url))
        if scores is None:
            failed.append((r.uniprot_id, error))
        else:
            with open(os.path.join(out_dir, f"{r.uniprot_id}.json"), "w") as fh:
                json.dump(scores, fh)
        if i % 50 == 0:
            print(f"  fetched {i}/{len(todo)}", flush=True)
        time.sleep(0.2)

    if failed:
        print(f"ERROR: {len(failed)} failed after retries:")
        print(pd.Series([e for _, e in failed]).value_counts().to_string())
        print("e.g.", failed[:5])
        sys.exit(1)
    print(f"All {len(hits)} AFDB pLDDT files present in {out_dir}")
