# Figure legends (drafts)

The figures carry no titles or footnotes (journal style); the explanatory
text that used to sit inside them is here. Each figure is written to
`results/figures/` as a 600 dpi PNG and a vector PDF with editable Arial
text. Shared style: `scripts/plot_style.py`. Numbers quoted below are from
the 1 Dec 2026 run; re-check them if the inputs change.

## plddt_calibration — sequence-predicted vs AlphaFold DB confidence

Per-homolog confidence metrics from AlphaFold DB models (x) against the
same metrics computed from metapredict's sequence-based pLDDT prediction
(y), for the 517 homologs with an exact-sequence, full-length AFDB model.
**a**, mean pLDDT. **b**, fraction of residues with pLDDT ≥ 70.
**c**, fraction confident within the core (first to last residue where
the pLDDT, smoothed over a centred 15-residue window, reaches 70; i.e.
after trimming disordered termini). **d**, residues in internal disordered
runs (stretches of ≥ 30 residues inside the core with smoothed pLDDT
< 50). Dashed line, y = x; *r*, Pearson correlation. The "how much
is folded" metrics (a, b) agree well enough to triage; the "where is the
disorder" metrics (c, d) do not, and need real models.

Script: `scripts/plot_foldedness.py`.

## foldedness_overview — how folded is each homolog?

Fraction of residues with pLDDT ≥ 70 against sequence length for all
1594 homologs: blue, real AF2 values (AFDB model); grey, predicted from
sequence (no AFDB model). Dashed line, the triage cutoff (0.454). Human
BRCA2 (P51587) circled.

Script: `scripts/plot_foldedness.py`.

## candidates_tradeoff — foldedness vs closeness to human

Each homolog's fraction of confident residues (AFDB model where available,
otherwise predicted) against its identity to the human BRCA2 DNA-binding
domain (DBD; local alignment, counted only where the alignment is
unambiguous, shuffle Z > 10). Filled markers, AFDB model; open, predicted
from sequence. Colour, completeness class: *complete* = DBD ≥ 70 % covered,
at least one BRC repeat and not likely truncated (< 60 % of the clade's
median length, or no initial Met). Dashed line, Pareto front of complete
homologs (none of them is both more folded and closer to human). Front
points below 90 % DBD identity are numbered and listed at right; this
numbering is shared by all figures. 138 homologs without an unambiguous
DBD alignment are not shown.

Script: `scripts/rank_candidates.py`.

## tree_candidates — where the candidates sit in the tree

Species-deduplicated IQ-TREE maximum-likelihood tree of the BRCA2 homologs,
midpoint-rooted for display only (the ML tree is unrooted). Rings, inner to
outer: clade; fraction of residues confident (AFDB model where available,
otherwise predicted); identity to the human DBD (light grey, no unambiguous
DBD alignment). Numbered callouts mark the Pareto-front homologs (numbers
as in candidates_tradeoff); H, human BRCA2.

Script: `scripts/plot_tree.py`.

## domains_with_brc / domains_without_brc — domain architecture vs human

Human BRCA2 domains mapped onto each highlighted homolog through the MAFFT
multiple sequence alignment. A domain is drawn where ≥ 50 % of the
alignment columns holding the human domain are occupied in the homolog.
Above each box, percent identity to human over the domain; below, its
first and last residue in the homolog's own numbering. Sequences are
aligned at their C-termini; numbers at right are lengths (aa). Human
domain boundaries (P51587): PALB2-binding 10–40; BRC1–8 (Pfam); helical
2479–2667, OB1 2670–2803, OB2 + tower 2809–3048, OB3 3052–3190 (from the
BRCA2–DSS1–ssDNA structure, approximate); TR2 (C-terminal RAD51 binding)
3265–3330. Faded boxes: a short motif (BRC repeat or PALB2-binding) mapped
at < 25 % identity, so its position is uncertain. *With BRC* only: BRC
repeats drawn at their mapped positions, with per-repeat identity to human
at right (–, repeat not present); in compact homologs the repeats are too
close together for per-box labels, and their coordinates are in
`results/metrics/domain_mapping.tsv`.

Script: `scripts/domain_map.py`.

## domains_tradeoff — foldedness vs closeness to human, per domain

As candidates_tradeoff, with x = identity to human over each BRCA2 domain
(from the MSA domain mapping) instead of the DBD local alignment.
**a**, PALB2-binding region; **b**, BRC repeats (mean identity over the
repeats mapped in that homolog); **c–f**, DBD subdomains (helical, OB1,
OB2 + tower, OB3); **g**, TR2 (C-terminal RAD51-binding); **h**, the whole
DBD (helical to OB3, pooled over aligned positions; MSA-based, so it
differs slightly from the local-alignment DBD identity in
candidates_tradeoff). A homolog appears in a panel only where the domain is
mapped (≥ 50 % of the human domain's alignment columns occupied); *n*,
homologs shown. y, whole-protein fraction of residues with pLDDT ≥ 70 (AFDB
model where available, otherwise predicted). Colours and filled/open
markers as in candidates_tradeoff; ringed and numbered, Pareto-front
homologs (numbering shared by all figures); diamond, human BRCA2.
Identities over the short motifs (PALB2-binding ~30 aa, BRC repeats ~35 aa)
rest on few residues and are indicative only.

Script: `scripts/plot_domain_tradeoff.py`.

## colabfold_summary — ColabFold (AF2, 5 models) on the 45-homolog shortlist

**a**, fraction of residues with pLDDT ≥ 70 from the screen (filled, AFDB
model; open, predicted from sequence) against the ColabFold rank-1 model.
Dashed line, y = x. **b**, ColabFold fraction confident against identity to
the human DBD. **c**, fraction of the protein in the largest rigid unit:
folded segments (≥ 40 residues, smoothed pLDDT ≥ 70) grouped by single
linkage when their mean inter-segment PAE (both directions) is ≤ 15 Å.
At 15 Å the rigid unit is reproducible across the 5 models (median Jaccard
overlap with the rank-1 unit > 0.9); at 10 Å it often switches between
models, so 10 Å is not used. Vertical bars in b and c, range over the 5
models. Colour, clade. Numbers as in candidates_tradeoff; H, human BRCA2.
ColabFold 1.5.5, alphafold2_ptm, 3 recycles, MMseqs2 MSAs.

Script: `scripts/plot_colabfold.py`.

## colabfold_vs_screen — sequence prediction vs ColabFold

Fraction of residues with pLDDT ≥ 70 predicted from sequence (metapredict,
the screen used for homologs without an AFDB model) against the ColabFold
rank-1 model, for all 45 shortlisted homologs. Vertical bars, range over
the 5 ColabFold models; the rank-1 model (highest mean pLDDT) usually sits
at the top of its range. Ringed, homologs that also have an AFDB model
(AFDB vs ColabFold *r* = 0.95, *n* = 3). Dashed line, y = x. Colour,
clade; numbers as in candidates_tradeoff; H, human BRCA2.

Script: `scripts/plot_colabfold.py`.

## colabfold_pae — predicted aligned error maps

Rank-1 PAE maps (ColabFold, alphafold2_ptm) for the numbered homologs that
were in the ColabFold shortlist, the shortlisted homolog with the largest
rigid fraction (*Carya illinoinensis*) and human BRCA2 (H). Dark = low
expected position error between residue pairs (a confidently packed unit).
Green bars, the DBD (start of the helical domain to end of OB3, mapped from
human through the MSA). Axes in residues; panels are not to a common scale.

Script: `scripts/plot_colabfold.py`.

## distance_foldedness — foldedness vs evolutionary distance from human

Each homolog's patristic distance from human BRCA2 in the species-
deduplicated IQ-TREE ML tree (sum of branch lengths, substitutions per site)
against its fraction of residues with pLDDT ≥ 70, using the best available
source: ColabFold (large ringed markers, 45 shortlisted homologs), else the
AFDB model (filled), else the sequence-based prediction (open). Colour,
clade. Line, median in a sliding 0.4-substitution window (drawn where ≥ 15
homologs). Numbers as in candidates_tradeoff; H, human. Spearman ρ = 0.76
over all 1594 homologs (0.80 for complete ones), but mostly between clades:
within fungi, plants, invertebrates and other eukaryotes ρ = 0.18–0.23.
Distance tracks DBD identity closely (ρ = −0.81), so this is largely the
candidates_tradeoff picture on a phylogenetic scale.

Script: `scripts/plot_distance_foldedness.py` (also writes
`results/metrics/distance_to_human.tsv`).

**distance_foldedness_with_dbd**: the same with "Partial/no DBD" homologs
removed (`--with-dbd`; 1106 shown). This removes the near-human cluster at
~0 foldedness: 73 deleted mammalian entries (~1300–1400 aa, no initial
Met) covering only the BRC block, which is disordered without the DBD.

**distance_foldedness_with_dbd_length**: as above, marker area proportional
to sequence length, lower opacity (`--size-by-length`). The near-human
vertebrates at 0.5–0.6 are all short gene models (762–1,208 aa, 0.23–0.48×
their clade's median length, no or one BRC repeat, "DBD, truncated or no
BRC"): essentially the DBD alone, so most of what remains is folded. The
full-length vertebrates (large markers) sit at 0.15–0.2.

## packing — largest rigid unit across all real AF2 models

Every homolog with a real AF2 model: ColabFold (large ringed, 45, rank-1
model) or AlphaFold DB (small, 514). Largest rigid unit = folded segments
(≥ 40 residues, smoothed pLDDT ≥ 70) grouped by single linkage at mean
inter-segment PAE ≤ 15 Å (the cutoff reproducible across ColabFold's 5
models; where a homolog has both AFDB and ColabFold models the units agree,
e.g. 666 vs 663 residues, same spans). **a**, identity to the human DBD
against the fraction of the protein in that unit. **b**, length against
residues in that unit; shaded, human DBD size (helical–OB3, 712 aa) ±20 %;
dashed, the whole protein. Colour, completeness class as in
candidates_tradeoff; numbers as there; H, human BRCA2. In complete
homologs the largest rigid unit is ~500–680 residues whatever the length:
the DBD. Partial/no-DBD homologs reach high fractions only by being short
fragments.

Script: `scripts/plot_packing.py`.
