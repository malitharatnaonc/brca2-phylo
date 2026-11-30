"""
Resolve the actual source organism for each homolog in the filtered set.

Why this exists: parse_domtbl.py took organism/taxon from the UniRef90
header's `Tax=`/`TaxID=` fields, but those are the *lowest common ancestor
of all cluster members*, not the representative's own species - e.g. human
BRCA2 (P51587) came out as "cellular organisms" (131567). ~12% of the 1649
homologs were labelled at genus level or above, and a further ~9% at
strain/subspecies level, which also broke per-species deduplication.

Resolution routes, each recorded in `taxonomy_source`:
    uniprotkb        - active accession, batch lookup
    uniparc_inactive - deleted/merged UniProtKB accession, organism taken
                       from its UniParc entry's cross-reference
    uniparc_upi      - UniParc-only representative (UPI...), organism from
                       its cross-references (flagged if they disagree on
                       species)
Then every resolved taxon is looked up in UniProt taxonomy for its rank and
species-level ancestor (`species_taxon_id`), so strains/subspecies collapse
onto their species for dedup.

Anything unresolved is kept with an explicit `taxonomy_error` rather than
silently dropped; the script exits non-zero if there are any.

Usage:
    python resolve_taxonomy.py <homologs_filtered.tsv> <homolog_taxonomy.tsv>
"""
import io
import sys
import time
from collections import Counter

import pandas as pd
import requests

UNIPROT = "https://rest.uniprot.org"
BATCH = 100


def get(url: str, params: dict | None = None, retries: int = 4, backoff: float = 2.0):
    """GET with retries on transient failures. Returns the response for any
    definitive answer (2xx/4xx other than 429); raises after retries."""
    last_error = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, params=params, timeout=60)
            if resp.status_code == 429 or resp.status_code >= 500:
                last_error = f"HTTP {resp.status_code}"
            else:
                return resp
        except requests.RequestException as e:
            last_error = f"{type(e).__name__}: {e}"[:200]
        time.sleep(backoff * (attempt + 1))
    raise RuntimeError(last_error)


def lookup_active(accessions: list[str]) -> dict[str, tuple[str, int]]:
    out = {}
    for i in range(0, len(accessions), BATCH):
        chunk = accessions[i:i + BATCH]
        resp = get(f"{UNIPROT}/uniprotkb/accessions",
                   {"accessions": ",".join(chunk),
                    "fields": "accession,organism_name,organism_id",
                    "format": "tsv"})
        resp.raise_for_status()
        df = pd.read_csv(io.StringIO(resp.text), sep="\t")
        for r in df.itertuples(index=False):
            out[r[0]] = (r[1], int(r[2]))
        time.sleep(0.5)
    return out


def uniparc_organisms(upi: str, accession: str | None = None) -> list[tuple[str, int]]:
    """Organisms from a UniParc entry's cross-references. If `accession` is
    given and present among them, only that cross-reference's organism."""
    resp = get(f"{UNIPROT}/uniparc/{upi}", {"format": "json"})
    resp.raise_for_status()
    xrefs = resp.json().get("uniParcCrossReferences", [])
    if accession:
        own = [x for x in xrefs if x.get("id", "").split(".")[0] == accession]
        if own:
            xrefs = own
    return [(x["organism"]["scientificName"], int(x["organism"]["taxonId"]))
            for x in xrefs if x.get("organism", {}).get("taxonId")]


def lookup_inactive(accession: str) -> tuple[list[tuple[str, int]], str]:
    resp = get(f"{UNIPROT}/uniprotkb/{accession}.json")
    if resp.status_code != 200:
        raise RuntimeError(f"HTTP {resp.status_code} on uniprotkb/{accession}")
    data = resp.json()
    reason = data.get("inactiveReason", {}).get("inactiveReasonType", "unknown")
    upi = data.get("extraAttributes", {}).get("uniParcId")
    if not upi:
        raise RuntimeError(f"inactive ({reason}) with no uniParcId")
    return uniparc_organisms(upi, accession), f"inactive {reason}, via {upi}"


def lookup_taxa(taxon_ids: list[int]) -> dict[int, dict]:
    """Rank, lineage and species-level ancestor per taxon id."""
    out = {}
    for i in range(0, len(taxon_ids), BATCH):
        chunk = taxon_ids[i:i + BATCH]
        query = " OR ".join(f"(tax_id:{t})" for t in chunk)
        resp = get(f"{UNIPROT}/taxonomy/search",
                   {"query": query, "fields": "id,scientific_name,rank,lineage",
                    "format": "json", "size": 500})
        resp.raise_for_status()
        for r in resp.json()["results"]:
            lineage = r.get("lineage", [])  # root first, nearest ancestor last
            if r.get("rank") == "species":
                species = (r["taxonId"], r["scientificName"])
            else:
                species = next(((n["taxonId"], n["scientificName"])
                                for n in reversed(lineage) if n.get("rank") == "species"),
                               (None, None))
            out[r["taxonId"]] = {
                "taxon_rank": r.get("rank"),
                "species_taxon_id": species[0],
                "species_name": species[1],
                "lineage": ";".join(n["scientificName"] for n in lineage),
            }
        time.sleep(0.5)
    return out


def resolve(filtered: pd.DataFrame) -> pd.DataFrame:
    accs = filtered["uniprot_id"].tolist()
    rows = {a: {"uniprot_id": a, "organism_name": None, "taxon_id": None,
                "taxonomy_source": None, "taxonomy_note": None, "taxonomy_error": None}
            for a in accs}

    upis = [a for a in accs if a.startswith("UPI")]
    active = lookup_active([a for a in accs if not a.startswith("UPI")])
    print(f"Active UniProtKB: {len(active)} | UniParc-only: {len(upis)} | "
          f"inactive/other: {len(accs) - len(active) - len(upis)}")
    for a, (name, tid) in active.items():
        rows[a].update(organism_name=name, taxon_id=tid, taxonomy_source="uniprotkb")

    fallback = [a for a in accs if a not in active]
    xref_orgs: dict[str, list[tuple[str, int]]] = {}
    for i, a in enumerate(fallback):
        try:
            if a.startswith("UPI"):
                orgs, note, source = uniparc_organisms(a), None, "uniparc_upi"
            else:
                (orgs, note), source = lookup_inactive(a), "uniparc_inactive"
            if not orgs:
                raise RuntimeError("UniParc entry has no cross-reference with an organism")
            xref_orgs[a] = orgs
            rows[a].update(taxonomy_source=source, taxonomy_note=note)
        except Exception as e:
            rows[a]["taxonomy_error"] = str(e)[:200]
        if i % 50 == 0:
            print(f"  fallback lookup {i}/{len(fallback)}")
        time.sleep(0.3)

    all_taxa = {r["taxon_id"] for r in rows.values() if r["taxon_id"]}
    all_taxa |= {tid for orgs in xref_orgs.values() for _, tid in orgs}
    taxa = lookup_taxa(sorted(all_taxa))

    # A UniParc sequence can be shared by several organisms' records. Use the
    # most common species among them, and flag when they disagree.
    for a, orgs in xref_orgs.items():
        species = Counter(taxa.get(tid, {}).get("species_taxon_id") or tid for _, tid in orgs)
        top_species, _ = species.most_common(1)[0]
        name, tid = next((n, t) for n, t in orgs
                         if (taxa.get(t, {}).get("species_taxon_id") or t) == top_species)
        rows[a].update(organism_name=name, taxon_id=tid)
        if len(species) > 1:
            extra = f"cross-refs span {len(species)} species, using most common"
            rows[a]["taxonomy_note"] = "; ".join(filter(None, [rows[a]["taxonomy_note"], extra]))

    out = pd.DataFrame(rows.values())
    tax = out["taxon_id"].map(lambda t: taxa.get(t, {}))
    for col in ["taxon_rank", "species_taxon_id", "species_name", "lineage"]:
        out[col] = tax.map(lambda d: d.get(col))
    no_taxon = out["taxon_id"].notna() & out["taxon_rank"].isna()
    out.loc[no_taxon, "taxonomy_error"] = "taxon id not found in UniProt taxonomy"
    return out


if __name__ == "__main__":
    if "snakemake" in globals():
        in_path, out_path = snakemake.input[0], snakemake.output[0]
    else:
        in_path, out_path = sys.argv[1:3]

    filtered = pd.read_csv(in_path, sep="\t")
    out = resolve(filtered)
    out = out.merge(filtered[["uniprot_id", "taxon_id"]].rename(
        columns={"taxon_id": "uniref_lca_taxon_id"}), on="uniprot_id", how="left")
    out["species_taxon_id"] = out["species_taxon_id"].astype("Int64")
    out["taxon_id"] = out["taxon_id"].astype("Int64")
    out.to_csv(out_path, sep="\t", index=False)

    print(f"Resolved taxonomy for {out['taxon_id'].notna().sum()}/{len(out)} -> {out_path}")
    print(f"  by source: {out['taxonomy_source'].value_counts().to_dict()}")
    print(f"  changed from UniRef90 LCA label: "
          f"{(out['taxon_id'] != out['uniref_lca_taxon_id']).sum()}")
    above = out["taxon_id"].notna() & out["species_taxon_id"].isna()
    if above.any():
        print(f"  WARNING: {above.sum()} resolve only above species level "
              f"(kept as their own group for dedup): "
              f"{out.loc[above, 'organism_name'].head(5).tolist()}")
    errors = out[out["taxonomy_error"].notna()]
    if len(errors):
        print(f"ERROR: {len(errors)} unresolved - see 'taxonomy_error':\n"
              f"{errors['taxonomy_error'].value_counts().head(10).to_string()}")
        sys.exit(1)
