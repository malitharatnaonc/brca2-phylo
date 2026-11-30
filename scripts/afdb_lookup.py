"""
Check AlphaFold DB for each homolog. Free structural data, zero compute -
run locally. Splits the set into "already covered" (just pull pLDDT/PAE)
vs "needs prediction" (write out a fasta for ColabFold on the cluster).

Hardened the same way as filter_hits.py's fetch_sequence: every accession
ends up with an explicit status rather than a silent `except: return None`.
A transient error (timeout, 429, 5xx) used to be indistinguishable from
"not in AFDB", which here would have quietly sent already-modelled
proteins to the GPU queue.

    covered       - 200 with an entry
    not_in_afdb   - 404 (confirmed via a probe on P51587, human BRCA2:
                    AFDB doesn't model >2700 aa proteins as a single entry)
    uniparc_only  - UPI... identifier with no UniProtKB accession, so it
                    can't be in AFDB; not queried
    error         - anything else, after retries; reason recorded

Per-accession statuses are cached in a status TSV next to the covered
output, so a re-run only retries what errored. If any accession is still
in `error` at the end, the script exits non-zero *without* writing the
needs-prediction fasta - an incomplete split is worse than no split.

Usage:
    python afdb_lookup.py <homolog_metrics.tsv> <afdb_hits.tsv> \
        <needs_prediction.fasta> <homologs_filtered.fasta>
"""
import os
import sys
import time
import requests
import pandas as pd
from Bio import SeqIO

AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{}"
RETRYABLE = {429, 500, 502, 503, 504}


def check_afdb(accession: str, retries: int = 4, backoff: float = 2.0) -> dict:
    # UniParc-only UniRef90 representatives (UPI...) have no UniProtKB
    # accession, and AFDB is keyed by UniProtKB accession - the API answers
    # HTTP 400 for these. Not an error, just structurally not in AFDB.
    if accession.startswith("UPI"):
        return {"uniprot_id": accession, "status": "uniparc_only"}
    last_error = None
    for attempt in range(retries):
        try:
            resp = requests.get(AFDB_API.format(accession), timeout=30)
            if resp.status_code == 404:
                return {"uniprot_id": accession, "status": "not_in_afdb"}
            if resp.status_code == 200:
                data = resp.json()
                # Not-found has also been seen as an empty body ({} / []);
                # treat that the same as a 404.
                if not data:
                    return {"uniprot_id": accession, "status": "not_in_afdb"}
                if not isinstance(data, list):
                    raise ValueError(f"unexpected response shape: {type(data).__name__}")
                entry = data[0]
                return {
                    "uniprot_id": accession,
                    "status": "covered",
                    "afdb_entry_id": entry.get("entryId"),
                    "afdb_model_url": entry.get("pdbUrl"),
                    "afdb_pae_url": entry.get("paeDocUrl"),
                    # Current API names this globalMetricValue; the old
                    # confidenceAvgLocalScore field no longer exists, which
                    # would have left every mean_plddt blank.
                    "mean_plddt": entry.get("globalMetricValue",
                                            entry.get("confidenceAvgLocalScore")),
                    "afdb_uniprot_start": entry.get("uniprotStart"),
                    "afdb_uniprot_end": entry.get("uniprotEnd"),
                    "afdb_sequence": entry.get("uniprotSequence") or entry.get("sequence"),
                }
            last_error = f"HTTP {resp.status_code}"
            if resp.status_code not in RETRYABLE:
                break
            retry_after = resp.headers.get("Retry-After")
            if retry_after and retry_after.isdigit():
                time.sleep(int(retry_after))
                continue
        except Exception as e:
            last_error = f"{type(e).__name__}: {e}"[:200]
        if attempt < retries - 1:
            time.sleep(backoff * (attempt + 1))
    return {"uniprot_id": accession, "status": "error", "error": last_error}


def load_status(path: str) -> dict[str, dict]:
    if not os.path.exists(path):
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return {r["uniprot_id"]: r for r in df.to_dict("records") if r["status"] != "error"}


if __name__ == "__main__":
    if "snakemake" in globals():
        metrics_path = snakemake.input[0]
        covered_out = snakemake.output["covered"]
        missing_out = snakemake.output["missing"]
        fasta_path = "data/processed/homologs_filtered.fasta"
    else:
        metrics_path, covered_out, missing_out, fasta_path = sys.argv[1:5]

    status_path = covered_out.rsplit(".", 1)[0] + "_lookup_status.tsv"
    metrics = pd.read_csv(metrics_path, sep="\t")
    sequences = {r.id.split()[0]: r for r in SeqIO.parse(fasta_path, "fasta")}

    results = load_status(status_path)
    if results:
        print(f"Found {len(results)} resolved accessions from a previous run at "
              f"{status_path} - only (re)checking the rest.")
    to_check = [acc for acc in metrics["uniprot_id"] if acc not in results]
    for i, acc in enumerate(to_check):
        results[acc] = check_afdb(acc)
        if i % 50 == 0:
            print(f"  checked {i}/{len(to_check)}")
            # Checkpoint so an interrupted run resumes rather than restarts.
            pd.DataFrame(results.values()).to_csv(status_path, sep="\t", index=False)
        time.sleep(0.2)

    status = pd.DataFrame([results[acc] for acc in metrics["uniprot_id"]])
    for col in ["error", "afdb_sequence"]:
        if col not in status:
            status[col] = None

    # An AFDB model is only a stand-in for our homolog if it was built on the
    # same sequence (UniProt entries get revised) and covers all of it.
    our_seq = status["uniprot_id"].map(lambda a: str(sequences[a].seq) if a in sequences else None)
    status["afdb_seq_matches"] = (status["status"] == "covered") & (status["afdb_sequence"] == our_seq)
    status.to_csv(status_path, sep="\t", index=False)

    counts = status["status"].value_counts().to_dict()
    print(f"AFDB status: {counts}")

    errored = status[status["status"] == "error"]
    if len(errored):
        print(f"ERROR: {len(errored)} accessions still failed after retries - see "
              f"the 'error' column in {status_path}. Reasons:\n"
              f"{errored['error'].value_counts().to_string()}\n"
              f"Not writing {missing_out}: re-run to retry only these.")
        sys.exit(1)

    covered = status[status["status"] == "covered"].drop(columns=["status", "error", "afdb_sequence"])
    covered.to_csv(covered_out, sep="\t", index=False)
    n_mismatch = (~covered["afdb_seq_matches"]).sum()
    if n_mismatch:
        print(f"WARNING: {n_mismatch} covered entries' AFDB sequence differs from "
              f"homologs_filtered.fasta (see afdb_seq_matches) - their AFDB model "
              f"is of a different sequence version than the one in the tree.")

    missing_ids = status.loc[status["status"].isin(["not_in_afdb", "uniparc_only"]), "uniprot_id"]
    no_seq = [a for a in missing_ids if a not in sequences]
    if no_seq:
        print(f"ERROR: {len(no_seq)} not-in-AFDB accessions have no sequence in "
              f"{fasta_path}, e.g. {no_seq[:5]}")
        sys.exit(1)
    with open(missing_out, "w") as fh:
        SeqIO.write([sequences[a] for a in missing_ids], fh, "fasta")

    print(f"AFDB covered: {len(covered)} | needs prediction: {len(missing_ids)} "
          f"-> {missing_out}")
