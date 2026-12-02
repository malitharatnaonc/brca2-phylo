"""
Download the AlphaFold DB model and PAE for every homolog with an exact-
sequence AFDB model (foldedness_afdb.tsv), so the PAE packing analysis
(parse_colabfold.py: rigid units) can run on them without any GPU time.

Per accession, in <out_dir>:
    <acc>.pdb.gz       the AFDB model
    <acc>_scores.npz   same layout as compact_colabfold.py writes (one
                       "model"): plddt from the cached confidence JSON
                       (fetch_afdb_plddt.py), PAE as uint8 x PAE_SCALE,
                       ptm NaN (AFDB doesn't publish it), max_pae.
                       AFDB v6 PAE is whole angstroms up to 32, one step
                       past the uint8 range (31.875 A) - capped there,
                       which can't affect the 10/15 A rigid-unit cutoffs
The PAE JSON (~5 MB of text for 1000 aa) is converted in memory and never
written, so the cache stays small. Read the npz with
compact_colabfold.load_scores().

Cached and resumable like the other fetch scripts: retries on transient
errors, explicit per-accession reasons, non-zero exit if anything is still
missing.

Usage:
    python fetch_afdb_structures.py <afdb_hits_lookup_status.tsv> \
        <foldedness_afdb.tsv> <afdb_plddt_dir> <out_dir>
"""
import gzip
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import requests

from compact_colabfold import PAE_SCALE


def get(url: str, retries: int = 6, backoff: float = 2.0) -> tuple[bytes | None, str | None]:
    last_error = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=120)
            if resp.status_code == 200:
                return resp.content, None
            last_error = f"HTTP {resp.status_code}"
            if resp.status_code not in (429, 500, 502, 503, 504):
                break
            if resp.status_code == 429:  # rate limited: back off much harder
                time.sleep(int(resp.headers.get("Retry-After", 0) or 0) or 15 * 2 ** attempt)
                continue
        except Exception as e:
            last_error = f"{type(e).__name__}: {e}"[:200]
        time.sleep(backoff * (attempt + 1))
    return None, last_error


def pae_matrix(raw: bytes) -> tuple[np.ndarray, float]:
    doc = json.loads(raw)
    doc = doc[0] if isinstance(doc, list) else doc
    return (np.asarray(doc["predicted_aligned_error"], dtype=np.float32),
            float(doc.get("max_predicted_aligned_error", np.nan)))


def fetch_one(acc: str, model_url: str, pae_url: str, plddt_dir: str, out_dir: str) -> str | None:
    pdb_path = os.path.join(out_dir, f"{acc}.pdb.gz")
    npz_path = os.path.join(out_dir, f"{acc}_scores.npz")
    plddt = np.asarray(json.load(open(os.path.join(plddt_dir, f"{acc}.json"))), dtype=np.float32)
    if not os.path.exists(npz_path):
        raw, err = get(pae_url)
        if raw is None:
            return f"PAE: {err}"
        pae, max_pae = pae_matrix(raw)
        if pae.shape != (len(plddt), len(plddt)):
            return f"PAE shape {pae.shape} vs {len(plddt)} pLDDT values"
        np.savez_compressed(npz_path, plddt=plddt[None],
                            pae=np.clip(np.round(pae * PAE_SCALE), 0, 255).astype(np.uint8)[None], ptm=np.array([np.nan]),
                            max_pae=np.array([max_pae]), model=np.array(["afdb"]))
    if not os.path.exists(pdb_path):
        raw, err = get(model_url)
        if raw is None:
            return f"model: {err}"
        with gzip.open(pdb_path + ".tmp", "wb") as fh:
            fh.write(raw)
        os.replace(pdb_path + ".tmp", pdb_path)
    return None


if __name__ == "__main__":
    lookup_path, afdb_path, plddt_dir, out_dir = sys.argv[1:5]
    os.makedirs(out_dir, exist_ok=True)
    lookup = pd.read_csv(lookup_path, sep="\t").set_index("uniprot_id")
    accs = pd.read_csv(afdb_path, sep="\t")["uniprot_id"].tolist()
    todo = [a for a in accs if not (os.path.exists(os.path.join(out_dir, f"{a}.pdb.gz"))
                                    and os.path.exists(os.path.join(out_dir, f"{a}_scores.npz")))]
    print(f"{len(accs) - len(todo)} cached, fetching {len(todo)}", flush=True)
    failed = []
    for i, acc in enumerate(todo):
        r = lookup.loc[acc]
        err = fetch_one(acc, r["afdb_model_url"], r["afdb_pae_url"], plddt_dir, out_dir)
        if err:
            failed.append((acc, err))
        if i % 25 == 0:
            print(f"  {i}/{len(todo)}", flush=True)
        time.sleep(0.5)

    if failed:
        print(f"ERROR: {len(failed)} failed after retries:")
        print(pd.Series([e for _, e in failed]).value_counts().head(10).to_string())
        print("e.g.", failed[:5])
        sys.exit(1)
    print(f"All {len(accs)} AFDB models + PAE present in {out_dir}")
