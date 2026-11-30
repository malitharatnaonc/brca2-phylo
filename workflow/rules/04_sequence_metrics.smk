# Run on the LAPTOP. CPU-only, seconds per sequence even for hundreds of
# homologs (metapredict/IUPred3 are small models, not deep-learning-heavy).

rule disorder_and_composition:
    input:
        "data/processed/homologs_filtered.fasta"
    output:
        "results/metrics/disorder_composition.tsv"
    script:
        "../../scripts/disorder_composition.py"

rule brc_repeat_scan:
    input:
        fasta="data/processed/homologs_filtered.fasta",
        hmm=config["brc_repeat_hmm"]
    output:
        "results/metrics/brc_repeat_counts.tsv"
    shell:
        # Needs hmmer, so runs wherever hmmer is actually available: on the
        # laptop if installed locally (`mamba install -c bioconda hmmer`), or
        # as a quick interactive job on Nemo's `nint` partition otherwise -
        # a few hundred sequences against one small HMM is seconds of work,
        # not worth a full batch submission.
        """
        ml purge 2>/dev/null || true
        if [ -n "${{HMMER_MODULE:-}}" ]; then ml "${{HMMER_MODULE}}"; fi
        hmmsearch --domtblout results/metrics/brc_scan.domtbl {input.hmm} {input.fasta} > /dev/null
        python scripts/count_brc_repeats.py results/metrics/brc_scan.domtbl {output}
        """

rule resolve_taxonomy:
    # UniRef90 `Tax=` labels are cluster LCAs, not the representative's
    # species - look up the real organism per homolog (REST calls, laptop).
    input:
        "data/processed/homologs_filtered.tsv"
    output:
        "data/processed/homolog_taxonomy.tsv"
    script:
        "../../scripts/resolve_taxonomy.py"

rule dedup_species:
    # Drops same-species duplicates revealed by resolve_taxonomy and prunes
    # them from the existing trees (writes *.dedup.* alongside, originals
    # untouched) - avoids re-running IQ-TREE.
    input:
        tax="data/processed/homolog_taxonomy.tsv",
        filtered="data/processed/homologs_filtered.tsv",
        treefile="results/tree/homologs.treefile",
        contree="results/tree/homologs.contree"
    output:
        dedup="data/processed/species_dedup.tsv",
        treefile="results/tree/homologs.dedup.treefile",
        contree="results/tree/homologs.dedup.contree"
    shell:
        "python scripts/dedup_species.py {input.tax} {input.filtered} {output.dedup} "
        "{input.treefile} {input.contree}"

rule merge_sequence_metrics:
    input:
        disorder="results/metrics/disorder_composition.tsv",
        brc="results/metrics/brc_repeat_counts.tsv",
        tax="data/processed/homolog_taxonomy.tsv",
        dedup="data/processed/species_dedup.tsv"
    output:
        "results/metrics/homolog_metrics.tsv"
    script:
        "../../scripts/merge_metrics.py"
