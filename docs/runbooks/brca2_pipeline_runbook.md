# BRCA2 homolog pipeline - Nemo runbook

Start here. This is the working guide for running the homolog search,
phylogenetics, and structural-amenability screen on the Crick Nemo cluster.
See the top-level `README.md` for the overall project rationale and
what-runs-where split; this doc is the step-by-step "how".

## 0. What's actually on Nemo

Confirmed via `scripts/probe_cluster_environment.sh` on 21 Oct 2026 (lab:
`zhangx`, login node `login006`):

| Tool    | Module found? | Name/version used by this pipeline | Notes |
|---------|---------------|--------------------------------------|-------|
| HMMER   | yes           | `HMMER/3.4-gompi-2023a`               | latest `(D)` default |
| MAFFT   | yes           | `MAFFT/7.526-GCC-14.2.0-with-extensions` | latest `(D)` default |
| IQ-TREE | **no**        | static binary instead                 | see below |
| ESMFold | **no**        | not used - see below                  | ColabFold used directly instead |
| ColabFold | yes         | `ColabFold/1.5.2-foss-2022a-CUDA-11.7.0` | GPU, needs `ga100` |
| AlphaFold | yes         | several versions, incl. a ColabFold-bundled one | not used directly - API/ColabFold cover our needs |
| Singularity/Apptainer | yes | `Singularity/3.11.3` / `Apptainer/1.4.2` | available if ever needed |
| Python  | yes           | `Python/3.11.3-GCCcore-12.3.0`        | used by `setup_cluster_venv.sh` |

These are already set as the defaults in `config/config.yaml` and in each
`slurm_jobs/*.sbatch` header - override with `*_MODULE` env vars at submit
time only if you rerun the probe and something's changed (module systems do
get upgraded).

**Two things this changes from the original plan:**

1. **No IQ-TREE module.** It ships precompiled static Linux binaries that
   need no compilation - run this once:
   ```bash
   bash scripts/install_iqtree_static.sh
   ```
   This installs it to `tools/iqtree-2.4.0/bin/iqtree2` and
   `slurm_jobs/03_iqtree.sbatch` points at it by default.

2. **No ESMFold module**, but **ColabFold is already installed with GPU
   support**. Rather than custom-installing `torch`+`fair-esm` (which also
   needs internet access to pull multi-GB model weights, uncertain on compute
   nodes), the default path skips the ESMFold triage step entirely and runs
   ColabFold directly on everything AlphaFold DB doesn't already cover:
   ```bash
   sbatch slurm_jobs/04_colabfold_direct.sbatch
   ```
   This is the right call as long as the post-filtering homolog set stays in
   the low hundreds (`config.yaml`'s `filtering.max_hits` and
   `min_domain_coverage` control this). If it turns out much larger, the
   original ESMFold-triage + top-N-ColabFold path
   (`slurm_jobs/04_esmfold.sbatch` + `05_colabfold.sbatch`) is still there as
   a fallback, but needs that custom environment built first - not done yet,
   ask if you hit this case.

**Also worth noting from the probe:**
- Your actual home directory is `/camp/home/<username>` (142K, 5GB quota) -
  not `/nemo/homefs/home/<username>` as originally assumed. Same quota
  constraint either way; just use `/camp/home/<username>` when checking
  usage (`du -sh ~`).
- `/nemo/lab` was at 89% full (1.4TB free) when last checked - worth another
  `df -h /nemo/lab` before downloading a large reference database.

## 1. Log in and place the project correctly

```bash
ssh <username>@login.nemo.thecrick.org
```

Your home directory (`/camp/home/<username>` - confirmed via the probe
script, a legacy path still in use post the camp->nemo rename) is a 5GB
landing area only - never put the repo, a venv, or any data there. Clone into
your lab's space instead:

```bash
mkdir -p /nemo/lab/<lab_name>/home/users/<username>
cd /nemo/lab/<lab_name>/home/users/<username>
git clone <your-github-repo-url> brca2-phylo
cd brca2-phylo
```

Everything below assumes you're running from this directory on Nemo (it's
`$PROJECT_DIR` / `$SLURM_SUBMIT_DIR` throughout the job scripts).

## 2. Set up the cluster-side Python environment

```bash
bash scripts/setup_cluster_venv.sh 2>&1 | tee cluster_venv_setup.log
```

This builds a venv under `venvs/brca2phylo` (inside the project, in lab
space - never under `$HOME`) with the handful of packages the cluster-side
scripts need (pandas, biopython, requests). It also redirects `PIP_CACHE_DIR`
and `TMPDIR` into lab space, since pip's defaults land under `$HOME` and will
hit the 5GB quota otherwise.

## 3. Configure the run

Edit `config/config.yaml`:
- `database`: point at an institute-wide UniRef90/UniProtKB copy if one
  exists (ask #hpc or #hpc-beginners before downloading your own multi-GB
  copy) - or your own path under lab space.
- `slurm.account`: your lab/STP Slurm account, if required.
- Leave `slurm.partition`/`gpu_partition` as `ncpu`/`ga100` unless you've
  requested access to `gh100`/`gl40`.

## 4. Stage 1 - jackhmmer search (cluster)

The database is an existing institute copy - nothing to download. See
`docs/runbooks/uniprot_databases_on_nemo.md` for the full survey; the short
version is `config.yaml`'s `database` field already points at
`/flask/reference/Alphafold3_dataset/datasets/uniref90_2022_05.fa`, and
`slurm_jobs/01_jackhmmer.sbatch` defaults to the same path.

```bash
sbatch slurm_jobs/01_jackhmmer.sbatch
squeue -u "$USER"
```

This is the long pole - test first on `nint` with a 2-iteration run against
a small slice of the real database (it's 71.8GB; don't try to load the
whole thing interactively - the login node also caps interactive commands
at 60s, far too short for a real search):

```bash
srun --partition=nint --cpus-per-task=4 --mem=16G --time=00:30:00 --pty /bin/bash
# inside:
ml HMMER/3.4-gompi-2023a
head -c 500M /flask/reference/Alphafold3_dataset/datasets/uniref90_2022_05.fa > /tmp/small_test.fa
jackhmmer -N 2 --cpu 4 data/raw/human_BRCA2.fasta /tmp/small_test.fa
```

Once it finishes:

```bash
sacct -j <jobid> --format=JobID,State,Elapsed,MaxRSS
seff <jobid>
```

## 5. Stages 2 - laptop: parse, annotate, filter

Pull the results back and run the laptop-side steps (see README's
what-runs-where table):

```bash
# from the laptop
rsync -avz <username>@login.nemo.thecrick.org:/nemo/lab/<lab_name>/home/users/<username>/brca2-phylo/results/hits/ ./results/hits/

mamba env create -f environment/environment.yml   # first time only
mamba activate brca2-phylo-laptop
snakemake --profile profiles/local --snakefile workflow/Snakefile \
    data/processed/homologs_filtered.fasta
```

Check `data/processed/homologs_filtered.tsv` before continuing - this is the
cheapest point to catch a bad coverage cutoff.

## 6. Stage 3 - MSA + tree (cluster)

```bash
# from the laptop: push the filtered fasta back up
rsync -avz data/processed/homologs_filtered.fasta <username>@login.nemo.thecrick.org:/nemo/lab/<lab_name>/home/users/<username>/brca2-phylo/data/processed/

# on Nemo
bash scripts/submit_msa_tree_pipeline.sh
squeue -u "$USER"
```

This submits MAFFT, then IQ-TREE chained with `--dependency=afterok` - IQ-TREE
only starts if MAFFT exits cleanly.

## 7. Stage 4 - laptop: sequence metrics + AlphaFold DB lookup

```bash
# pull msa + tree back
rsync -avz <username>@login.nemo.thecrick.org:.../results/msa/ ./results/msa/
rsync -avz <username>@login.nemo.thecrick.org:.../results/tree/ ./results/tree/

snakemake --profile profiles/local --snakefile workflow/Snakefile \
    results/metrics/homolog_metrics.tsv data/external/afdb_hits.tsv
```

## 8. Stage 5 - ColabFold for whatever AlphaFold DB didn't cover (cluster)

Default path on Nemo (see section 0): ColabFold is a ready module, so it runs
directly rather than through an ESMFold triage step.

```bash
rsync -avz data/processed/needs_prediction.fasta <username>@login.nemo.thecrick.org:.../data/processed/

# on Nemo
sbatch slurm_jobs/04_colabfold_direct.sbatch
```

If `needs_prediction.fasta` turns out to be a few hundred sequences or more,
this gets expensive - check in before submitting, since the fallback
(ESMFold triage + shortlist, `slurm_jobs/04_esmfold.sbatch` +
`05_colabfold.sbatch`) needs a custom environment built first.

## 9. Final merge and plots (laptop)

```bash
rsync -avz <username>@login.nemo.thecrick.org:.../results/structures/colabfold/ ./results/structures/colabfold/
mkdir -p results/structures/esmfold   # empty is fine - the compile script handles it

snakemake --profile profiles/local --snakefile workflow/Snakefile \
    results/structures/structure_metrics.tsv

jupyter lab notebooks/analysis.py   # or: jupytext --to notebook && open
```

## Keeping Nemo, the laptop, and GitHub in sync

Edit scripts in exactly one place at a time, commit, then sync the other two
- don't hand-edit the same script independently on Nemo and the laptop:

```bash
git add -A
git commit -m "describe the change"
git push                     # from wherever you made the edit
git pull                     # on the other side, before you next run anything there
```

Generated data (`data/processed/`, `results/*`, `logs/`) is git-ignored by
design - it moves between laptop and Nemo via `rsync`, not git. Only
`data/raw/` (the original query fasta) is tracked.

## Troubleshooting

- **A dependency chain job stays PENDING / `DependencyNeverSatisfied`**: the
  job it depended on failed. Check that job's `.err` log under `logs/<tool>/`,
  fix, and resubmit the wrapper - it's safe to rerun.
- **`Errno 122 Disk quota exceeded`**: something is writing under `$HOME`
  (pip cache, conda cache, or the venv itself). Check `PIP_CACHE_DIR`/
  `TMPDIR` are set to a lab-space path (`setup_cluster_venv.sh` does this
  automatically - if you're pip-installing by hand, set them yourself first).
- **A `*_MODULE`/`*_SETUP` job fails immediately**: you haven't filled in
  section 0 of this runbook yet - the job scripts deliberately exit with an
  error rather than silently guessing a module name.

## Current status (as of late Nov 2026) - read this first

This section exists so a fresh Claude Code session (or anyone else picking
this up) has full context without re-deriving it. Pipeline stages, in order:

### Done
- **jackhmmer search** (Nemo): against `/flask/reference/Alphafold3_dataset/datasets/uniref90_2022_05.fa`. Complete.
- **Parse/taxonomy/filter** (laptop): final filtered set is `data/processed/homologs_filtered.fasta` - **1649 homologs**, one per species (`per_species_top_n=1`), `min_domain_coverage=0.15` against **core-domain coverage** (not naive whole-length coverage - see `CORE_DOMAINS` in `scripts/filter_hits.py`; this metric exists specifically to not penalise divergent partial-domain orthologs, which is most of what this project is actually looking for).
- **MSA** (Nemo, MAFFT `--auto`): `results/msa/homologs_aln.fasta`.
- **Tree** (Nemo, IQ-TREE static binary at `tools/iqtree-2.4.0/bin/iqtree2`, `MSET=LG,WAG,JTT MRATE=G,R CMAX=6`): `results/tree/homologs.*`. **Did not converge** (`bootstrap analysis did not converge`) even after a ~10.5 day run with an HPC-granted time extension - treat bootstrap support values as approximate, not precise, especially on less-certain branches. If ever revisited, `BCOR=0.95` (relaxes the default 0.99 convergence threshold) is wired into `slurm_jobs/03_iqtree.sbatch` but untested.
- **BRC-repeat counts** (via `nint` interactive job on Nemo, not a full module install on the laptop): `results/metrics/brc_repeat_counts.tsv`.
- **Disorder/composition metrics** (laptop): `scripts/disorder_composition.py` just had two bugs fixed - (1) `if scores` on a numpy array raising an ambiguous-truth-value error, (2) sequences containing ambiguous amino acid codes (X/B/Z/U/O - common in lower-confidence gene predictions from non-model organisms) crashing metapredict's one-hot encoder; now caught per-sequence and reported via a `disorder_error` column rather than crashing the whole batch. Run on this Mac with `KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1` (see gotcha below).

- **Disorder/composition** (30 Nov): run, 1649 sequences. 118 have blank disorder metrics - exactly the sequences containing `X`, nothing else failed.
- **Taxonomy fix** (30 Nov): UniRef90 `Tax=`/`TaxID=` is the **cluster LCA, not the representative's species** (human P51587 was labelled "cellular organisms"). `parse_domtbl.py` took it as the species, so ~12% of tips were genus-or-above and per-species dedup was wrong. `scripts/resolve_taxonomy.py` now resolves each homolog's real organism (UniProtKB batch, UniParc for inactive/UPI ids) -> `data/processed/homolog_taxonomy.tsv`: 1649/1649 resolved, 245 labels changed. **`hits_with_taxonomy.tsv` organism/lineage columns are still the wrong LCA values - don't use them downstream.** `parse_domtbl.py` itself is not fixed; a from-scratch rerun would reintroduce the bug.
- **Species dedup by pruning, no IQ-TREE rerun** (30 Nov): `scripts/dedup_species.py` dropped 55 same-species duplicates (51 species; keep = best core-domain coverage, as in `filter_hits.py`) and pruned them from the existing trees -> `results/tree/homologs.dedup.{treefile,contree}` (1594 tips, originals untouched, patristic distances verified unchanged). **Use the `.dedup` trees from here on.** 45/55 dropped tips were sister to the kept one. Exceptions worth a look (far apart in the tree - possible paralogs/contamination rather than duplicates): Rhizopus microsporus (A0A1X0RSA7 vs A0A2G4T0K5, clade of 604), Temnothorax curvispinosus (A0A6J1RH50 vs A0A6J1QBQ7, clade of 193), Micromonas pusilla (A0A7S0GPM7 vs C1N0K9, patristic 3.0). Not checked: species that the old LCA labels may have caused `filter_hits.py` to *drop* (two species' clusters sharing one LCA label kept only one) - would need phylogenetic placement (EPA-ng) to add back without a tree rerun.
- **Merged metrics**: `results/metrics/homolog_metrics.tsv`, 1594 homologs (resolved taxonomy, dedup applied). Open issue: `merge_metrics.py` fills missing `frac_disorder_long_stretch` with 0 (most favourable), inflating `seq_amenability_z` for the 118 X-containing sequences.
- **AFDB lookup**: `afdb_lookup.py` hardened (explicit per-accession status, retries, resumable cache in `data/external/afdb_hits_lookup_status.tsv`, refuses to write the fasta if anything errored; also fixed `mean_plddt` - the API field is now `globalMetricValue`). Result for the 1594: 519 covered, 748 not in AFDB, 327 UniParc-only (`UPI...`, AFDB can't have them) -> **1075 in `needs_prediction.fasta`**.

- **Foldedness screen** (1 Dec): metapredict's sequence-based AF2-pLDDT predictor for all 1594 homologs (`scripts/foldedness_metrics.py`), calibrated on 517 exact-sequence AFDB models: global foldedness r=0.72-0.80 (usable to rule homologs out), disorder placement r~0.2 (not usable). Figures in `results/figures/` (PNG + vector PDF, Arial, journal column widths via `scripts/plot_style.py`; draft legends in `docs/figure_captions.md`).
- **Closeness/completeness** (1 Dec): `scripts/human_similarity.py` (local alignments + shuffle Z-scores; profile-hit region coverage), `scripts/rank_candidates.py` -> `results/metrics/candidates.tsv` (completeness classes, likely-truncated flag, Pareto front, `highlight_no`). Key finding: no full-length vertebrate BRCA2 has >33% of residues confident; the compact complete homologs are insects/plants/fungi at 34-40% DBD identity. `scripts/domain_map.py` maps human domains through the MSA (`results/metrics/domain_mapping.tsv`). Highlights 11/12 (turtle, marmot) lack the PALB2-binding region - likely N-terminally truncated gene models.

### Immediate next steps
1. **ColabFold shortlist (stage 5, decided)**: 45 homologs (`scripts/build_colabfold_shortlist.py` -> `data/processed/colabfold_shortlist/`: shortlist.tsv with reasons, 27 chunk fastas, manifest.tsv) in three length tiers - short <=2000 aa (24, 4 per task), mid <=2700 (7), long >2700 (14, incl. human as reference; unified memory, may fail).
   - rsync `data/processed/colabfold_shortlist/` to Nemo (gitignored).
   - Pre-flight on Nemo: GPU node can reach the ColabFold MSA server. Nemo refuses interactive `srun` outside the interactive partition (`nint`), so test with a batch job: `sbatch -p ga100 --gres=gpu:1 --time=00:05:00 -o logs/colabfold/nettest-%j.out --wrap 'hostname; curl -sS -m 20 -o /dev/null -w "%{http_code}\n" https://api.colabfold.com'`, then read the .out (any HTTP code = reachable; `000`/timeout = blocked -> needs local MSAs via `colabfold_search`, not set up).
   - **Nemo's ColabFold module is broken** (Dec 2026): `ColabFold/1.5.2-foss-2022a-CUDA-11.7.0` depends on `AlphaFold/2.3.4-foss-2022a-CUDA-11.7.0-ColabFold`, which doesn't exist (only the CPU build `AlphaFold/2.3.4-foss-2022a-ColabFold` does) - fails on ga100 nodes too. Reported to #hpc? (fill in). Workaround: official container. One-off setup (pulls `ghcr.io/sokrypton/colabfold:1.5.5-cuda12.2.2` + AF2 weights into `tools/colabfold/`, Apptainer cache redirected off `$HOME`): `sbatch slurm_jobs/00_setup_colabfold_container.sbatch`. The shortlist job uses the container by default (`RUNNER=container`); `RUNNER=module` once the module is fixed.
   - `MODE=pilot bash scripts/submit_colabfold_shortlist.sh` (3 tasks, 1 model: shortest chunk, median mid, human), then `seff` each to size the full run; then `MODE=full`.
   - **Pilot done (1 Dec 2026)**, 1 model, container route works on ga100 (driver 580). Per model at 3 recycles: ~1.5 min at ~900 aa, 14 min at 2391 aa, 32 min for human (3418 aa, fits with unified memory); task 1 used 21 GB RAM. Controls reproduce AFDB (per-residue pLDDT r=0.96, 0.99). Pilot outputs belong in `results/structures/colabfold_pilot/` - **on Nemo, `mv results/structures/colabfold_shortlist results/structures/colabfold_pilot` before the full run** (colabfold_batch skips queries with a .done.txt, so they'd stay at 1 model; `MODE=full` refuses to start while they're there).
   - Full run: `MODE=full bash scripts/submit_colabfold_shortlist.sh` (5 models default; limits short/mid 6h, long 12h).
   - **Full run done (1-2 Dec 2026)**: 27 tasks / 45 homologs / 225 models, all COMPLETED, no errors. Long tier peak 39-44 GB RAM (128 GB requested), 2.5-3.9 h wall (12 h limit).
   - **Compact after rsync** (raw output was 10 GB, ~80% of it PAE matrices as JSON text): `python scripts/compact_colabfold.py results/structures/colabfold_shortlist` (dry run, verifies) then `--delete` -> one `<acc>_scores.npz` per homolog (pLDDT, PAE as uint8 1/8 A, pTM for all 5 models), drops the JSONs and `<acc>_env/` MMseqs2 intermediates; keeps PDBs, `<acc>.a3m`, PNGs, logs. 10 GB -> 1.3 GB; parsed metrics identical before/after. Nemo keeps the uncompacted originals.
   - Parse: `python scripts/parse_colabfold.py results/structures/colabfold_shortlist results/metrics/colabfold_metrics.tsv` - foldedness metrics (same definitions as AFDB/predicted) + PAE packing: largest rigid unit at 10 A and 15 A cutoffs. Reads the npz (or raw JSON if not compacted). Also reports agreement across the 5 models: the 15 A rigid unit is reproducible (Jaccard with rank-1 mostly > 0.85); at 10 A it often switches between models, so downstream uses 15 A.
   - Rank: rerun `scripts/rank_candidates.py` with `results/metrics/colabfold_metrics.tsv` as a 7th argument -> `cf_*` columns + `best_frac_confident`/`best_fold_source` in candidates.tsv. Pareto/`highlight_no` deliberately still come from the screen values (one scale for all 1594; numbering unchanged).
   - Figures: `python scripts/plot_colabfold.py results/metrics/candidates.tsv results/metrics/domain_mapping.tsv results/structures/colabfold_shortlist results/figures` -> colabfold_summary, colabfold_pae.
   - **Findings (2 Dec)**: screen vs ColabFold fraction confident r = 0.82. Top by rigid fraction: Carya illinoinensis (UPI001C7271C6, 774 aa, 75% confident, 577-residue rigid unit = 75% of the protein; only 1 BRC detected and 0.69x its clade's median length - check the gene model), then 1 Ignelater, 4 Gigaspora, 2 Selaginella (63-69%). Downgraded: 3 Nomia (0.62 -> 0.40), 7 Ixodes (0.46 -> 0.32; DBD does not pack as one unit, largest rigid unit ~305 residues). In every homolog the largest rigid unit is ~530-680 residues, i.e. the DBD; compactness 1.4-1.6x globular (the tower protrudes).
2. **AFDB packing (2 Dec, no GPU)**: `python scripts/fetch_afdb_structures.py data/external/afdb_hits_lookup_status.tsv results/metrics/foldedness_afdb.tsv data/external/afdb_plddt data/external/afdb_structures` (model .pdb.gz + PAE as compact npz for the 517 exact-sequence AFDB homologs; resumable), then `python scripts/afdb_packing.py data/external/afdb_structures results/metrics/afdb_packing.tsv` (same rigid-unit metrics as ColabFold), then `rank_candidates.py ... results/metrics/colabfold_metrics.tsv results/metrics/afdb_packing.tsv` -> `afdb_rigid_*` and `best_rigid_*` columns; figure `scripts/plot_packing.py`. **Done (2 Dec)**: 517 fetched (195 MB; AFDB v6 PAE reaches 32 A, capped at 31.875 for uint8; AFDB rate-limits - script backs off on 429), 514 in candidates (3 also have ColabFold, which takes precedence; the two agree at 15 A). New complete homologs with > 60% of the protein in one rigid unit, AFDB only: Mucor circinelloides (836 aa, 0.64, 29% DBD id), Lupinus angustifolius (923 aa, 0.63, 31%), Rhizopus stolonifer (857 aa, 0.62, 35%). Apis mellifera (honeybee, 1128 aa, 0.55, 35%) is in the next tier.
3. **Next: second ColabFold batch** from the predicted-only complete homologs not yet run (64 at predicted >= 0.35, ~30 GPU-h; 23 at >= 0.40). Build it like the first shortlist (`scripts/build_colabfold_shortlist.py`), keep the pilot/full directory rule, and rsync back only what's needed or run `compact_colabfold.py` first.
4. **Decided against AF3 + DSS1** for this project (2 Dec): for single chains AF3 adds little over AF2 for a foldedness screen, and the DSS1 complex isn't the question here. (AF3 weights on Nemo: `/flask/reference/Alphafold3_dataset/model_parameters` - personal terms of use apply.)
5. Paralogue/contamination flags (not done): 51 species had >1 hit before dedup; in 45 the copies are sisters in the full tree (alleles/isoforms/recent duplicates). 6 are not: Rhizopus microsporus (5.6 subs/site apart), Temnothorax curvispinosus (4.2), Micromonas pusilla (3.0), Raphanus sativus (0.51, brassica BRCA2A/B-like), Moesziomyces antarcticus (0.16), Camelus ferus (0.15). Options: reciprocal best hit vs human proteome; tree-neighbour lineage consistency; require DBD architecture.
6. Near-human ~0-foldedness points in distance_foldedness: 73 deleted mammalian UniProt entries (G5CW*/G5CX*, via UniParc), ~1300-1400 aa, no Met, BRC block only (no PALB2/DBD/TR2) - consistent with exon-11 phylogenetics PCR products. All "Partial/no DBD"; `plot_distance_foldedness.py --with-dbd` drops them.
7. Then stage 6 (laptop): final merge + the tree-with-metrics visualization in `notebooks/analysis.py` (point it at `results/tree/homologs.dedup.treefile`).

### Environment gotchas worth knowing
- **This Mac (arm64) needs `KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1`** for anything touching `metapredict`/`torch` - a genuine OpenMP runtime conflict (two copies of `libomp.dylib` loaded), not fixable by reinstalling, single-threading avoids the race entirely.
- **Nemo paths**: project lives at `/nemo/lab/zhangx/home/users/ratnawm/brca2-phylo`. Home dir is `/camp/home/ratnawm` (5GB quota, legacy path from before the camp->nemo rename - never put anything substantial there).
- **Nemo modules** (confirmed, not guessed): `HMMER/3.4-gompi-2023a`, `MAFFT/7.526-GCC-14.2.0-with-extensions`, `ColabFold/1.5.2-foss-2022a-CUDA-11.7.0`. No IQ-TREE or ESMFold module - IQ-TREE uses the static binary; ESMFold isn't used at all, ColabFold covers structure prediction directly instead.
- **Cluster venv** (`venvs/brca2phylo`) needs `ml Python/3.11.3-GCCcore-12.3.0` loaded in the same session to invoke directly - it's a thin wrapper around that module's Python, not a standalone copy.
- **GPU partition**: `ga100` (open access, 4xA100-80GB/node). `gh100`/`gl40` are faster but need an access request first. Never use `vis` for batch work (capped at 1 GPU/user, 16h, meant for visualisation sessions).
- **HPC team does grant manual time extensions** on running jobs (confirmed via #hpc Slack precedent) - email `its-helpdesk@crick.ac.uk` with a subject line that clearly signals "Nemo HPC" so it triages correctly through the general IT inbox, job ID + requested hours, no need to describe the workload.
- **git workflow**: edit in exactly one place at a time (laptop or Nemo), commit, push, then `git pull` on the other side before running anything there - this project got bitten once by IQ-TREE's checkpoint system refusing to redo a run after the input dataset changed under the same output prefix (needs `REDO=1`, not `--redo-tree`/`--undo`, when that happens).
