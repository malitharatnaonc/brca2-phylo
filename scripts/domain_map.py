"""
Map each human BRCA2 domain onto every homolog through the MAFFT MSA
(results/msa/homologs_aln.fasta - the alignment the tree was built from),
and draw a domain-architecture plot for selected homologs.

For each domain (human residue range) the MSA columns holding those human
residues are found, then for each homolog:
    start, end   first/last homolog residue in those columns (homolog numbering)
    coverage     fraction of those columns where the homolog has a residue
    identity     identical residues / columns where both have a residue
A domain is drawn when coverage >= MIN_COVERAGE. Identities over short
motifs (BRC repeats ~35 aa, PALB2-binding ~30 aa) rest on few residues, and
in divergent homologs MAFFT's placement of a short motif can be uncertain,
so treat those numbers as indicative.

Human coordinates are set in DOMAINS below; the DBD subdomain boundaries are
approximate (from the BRCA2-DSS1-ssDNA crystal structure literature) - edit
them there if you use different ones.

Usage:
    python domain_map.py <homologs_aln.fasta> <candidates.tsv> <domain_mapping.tsv> \
        <with_brc.png> <without_brc.png>
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from matplotlib.colors import LinearSegmentedColormap

HUMAN = "P51587"
MIN_COVERAGE = 0.5
# Short motifs (BRC repeats, PALB2-binding) mapped below this identity are
# drawn faded: ~what a misplaced alignment of a 30-35 aa motif gives.
SHORT_MOTIF_FAINT_BELOW = 0.25
SHORT_MOTIFS = {"BRC repeats", "PALB2-binding"}

BRC = [(1002, 1036), (1212, 1246), (1421, 1454), (1517, 1550),
       (1664, 1696), (1837, 1869), (1972, 2005), (2051, 2084)]
# (name, group, start, end) in human P51587 numbering. Groups set colour.
DOMAINS = (
    [("PALB2-binding", "PALB2-binding", 10, 40)]
    + [(f"BRC{i}", "BRC repeats", a, b) for i, (a, b) in enumerate(BRC, 1)]
    + [("Helical", "Helical", 2479, 2667),
       ("OB1", "OB1", 2670, 2803),
       ("OB2 + tower", "OB2 + tower", 2809, 3048),
       ("OB3", "OB3", 3052, 3190),
       ("TR2 (C-term RAD51)", "TR2", 3265, 3330)]
)
GROUP_COLOURS = {  # fixed palette order, N- to C-terminal
    "PALB2-binding": "#2a78d6", "BRC repeats": "#eb6834", "Helical": "#1baf7a",
    "OB1": "#eda100", "OB2 + tower": "#e87ba4", "OB3": "#008300", "TR2": "#6250d6",
}
INK, INK_2 = "#0b0b0b", "#52514e"
IDENTITY_CMAP = LinearSegmentedColormap.from_list("identity", ["#cde2fb", "#3987e5", "#0d366b"])


def read_alignment(aln_path: str) -> dict[str, str]:
    return {r.id: str(r.seq) for r in SeqIO.parse(aln_path, "fasta")}


def map_domains(rows: dict[str, str]) -> pd.DataFrame:
    human = np.frombuffer(rows[HUMAN].encode(), dtype="S1")
    h_pos = np.cumsum(human != b"-")  # human residue number at each column
    domain_cols = {name: np.flatnonzero((human != b"-") & (h_pos >= a) & (h_pos <= b))
                   for name, _, a, b in DOMAINS}
    out = []
    for acc, aligned in rows.items():
        seq = np.frombuffer(aligned.encode(), dtype="S1")
        present = seq != b"-"
        pos = np.cumsum(present)  # homolog residue number at each column
        for name, group, a, b in DOMAINS:
            cols = domain_cols[name]
            has = present[cols]
            hit = cols[has]
            out.append({
                "uniprot_id": acc, "domain": name, "group": group,
                "human_start": a, "human_end": b,
                "start": int(pos[hit[0]]) if len(hit) else np.nan,
                "end": int(pos[hit[-1]]) if len(hit) else np.nan,
                "coverage": has.mean(),
                "identity": (seq[hit] == human[hit]).mean() if len(hit) else np.nan,
            })
    return pd.DataFrame(out)


def plot(mapping: pd.DataFrame, cand: pd.DataFrame, rows: dict[str, str], out_path: str,
         show_brc: bool):
    """show_brc=True draws each BRC repeat at its mapped position and adds a
    B1-B8 identity grid at the right of every row (in compact homologs the
    repeats sit too close together for per-box labels; exact coordinates are
    in the mapping table). False leaves the BRC repeats out entirely."""
    chosen = cand[cand["highlight_no"].notna()].sort_values("highlight_no")
    order = [HUMAN] + chosen["uniprot_id"].tolist()
    info = cand.set_index("uniprot_id")
    lengths = {a: len(rows[a].replace("-", "")) for a in order}
    bad = {a: (lengths[a], int(info.loc[a, "length"])) for a in order
           if lengths[a] != info.loc[a, "length"]}
    if bad:
        sys.exit(f"MSA sequence lengths differ from homologs_filtered.fasta (msa, fasta): {bad}")
    max_len = max(lengths.values())

    row_h = 1.25 if show_brc else 1.0
    if not show_brc:
        mapping = mapping[mapping["group"] != "BRC repeats"]
    grid_x0, cell_w = max_len * 0.17, max_len * 0.075
    right = grid_x0 + 8 * cell_w + max_len * 0.02 if show_brc else max_len * 0.09
    fig, ax = plt.subplots(figsize=(17 + (5 if show_brc else 0), 1.05 * row_h * len(order) + 1.6))
    name_x = -max_len * 1.33
    ax.set_xlim(name_x, right)
    ax.set_ylim(-(len(order) - 0.4) * row_h, 1.25)
    ax.axis("off")

    for i, acc in enumerate(order):
        y = -i * row_h
        L = lengths[acc]
        x0 = -L  # C-termini aligned at x = 0, as in the reference figure
        ax.plot([x0, 0], [y, y], color=INK, lw=2.2, solid_capstyle="butt", zorder=1)
        name = info.loc[acc, "species_name"]
        no = "H" if acc == HUMAN else int(info.loc[acc, "highlight_no"])
        ax.text(name_x, y + 0.12, f"{no}  {name}", fontsize=9, style="italic",
                color=INK, ha="left", va="center")
        ax.text(name_x, y - 0.12, f"{info.loc[acc, 'kingdom']}, "
                f"DBD id {100 * info.loc[acc, 'closeness_dbd']:.0f}%",
                fontsize=7, color=INK_2, ha="left", va="center")
        ax.text(max_len * 0.012, y, f"{L}", fontsize=10, color=INK, va="center")

        d = mapping[(mapping["uniprot_id"] == acc) & (mapping["coverage"] >= MIN_COVERAGE)]
        for r in d.itertuples():
            faint = r.group in SHORT_MOTIFS and r.identity < SHORT_MOTIF_FAINT_BELOW
            ax.add_patch(plt.Rectangle((x0 + r.start - 1, y - 0.17), r.end - r.start + 1, 0.34,
                                       facecolor=GROUP_COLOURS[r.group], edgecolor="white",
                                       lw=0.4, zorder=2, alpha=0.3 if faint else 1.0))
            mid = x0 + (r.start + r.end) / 2
            if r.group == "BRC repeats":
                if acc == HUMAN:
                    k = int(r.domain.removeprefix("BRC"))
                    ax.text(mid, y + 0.22 + 0.16 * (k % 2), f"B{k}", fontsize=6.5, color=INK,
                            ha="center", va="bottom")
                continue
            if acc != HUMAN:
                ax.text(mid, y + 0.22, f"{100 * r.identity:.0f}%", fontsize=6.5, color=INK,
                        ha="center", va="bottom")
            ax.text(mid, y - 0.22, f"{int(r.start)}–{int(r.end)}", fontsize=5.5, color=INK_2,
                    ha="right", va="top", rotation=40, rotation_mode="anchor")

        if show_brc:
            all_brc = mapping[(mapping["uniprot_id"] == acc) & (mapping["group"] == "BRC repeats")]
            for k in range(1, 9):
                r = all_brc[all_brc["domain"] == f"BRC{k}"].iloc[0]
                cx = grid_x0 + (k - 1) * cell_w
                present = r["coverage"] >= MIN_COVERAGE
                ident = r["identity"] if present else np.nan
                face = IDENTITY_CMAP(ident) if present else "white"
                ax.add_patch(plt.Rectangle((cx, y - 0.2), cell_w * 0.94, 0.4, facecolor=face,
                                           edgecolor=INK_2 if not present else "white", lw=0.5,
                                           alpha=0.35 if present and ident < SHORT_MOTIF_FAINT_BELOW
                                           else 1.0))
                text = f"{100 * ident:.0f}" if present else "–"
                dark = present and ident >= 0.55
                ax.text(cx + cell_w * 0.47, y, text, fontsize=7, ha="center", va="center",
                        color="white" if dark else INK)

    # Domain names above the human row (direct labels; colours alone aren't enough).
    h = mapping[mapping["uniprot_id"] == HUMAN]
    L = lengths[HUMAN]
    for group, colour in GROUP_COLOURS.items():
        g = h[h["group"] == group]
        if g.empty:
            continue
        mid = -L + (g["start"].min() + g["end"].max()) / 2
        ax.text(mid, 0.62, group, fontsize=8.5, color=INK, ha="left", va="bottom",
                rotation=30, rotation_mode="anchor")
        ax.plot([mid, mid], [0.4, 0.58], color=colour, lw=2)

    if show_brc:
        for k in range(1, 9):
            ax.text(grid_x0 + (k - 0.53) * cell_w, 0.32, f"B{k}", fontsize=8, color=INK,
                    ha="center", va="bottom")
        ax.text(grid_x0, 0.62, "BRC repeat identity to human (%)", fontsize=8.5, color=INK,
                ha="left", va="bottom")

    fig.text(0.01, 0.005, "Domains mapped from human BRCA2 (P51587) through the MAFFT MSA; "
             f"drawn where ≥{100 * MIN_COVERAGE:.0f}% of the human domain's columns are "
             "occupied. Percent = identity to human over the domain. C-termini aligned; "
             "numbers right = length (aa). Faded: BRC/PALB2 motif mapped at <25% identity "
             "(position uncertain). –: repeat not present.", fontsize=7, color=INK_2)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    aln_path, cand_path, table_path, fig_brc, fig_no_brc = sys.argv[1:6]
    rows = read_alignment(aln_path)
    mapping = map_domains(rows)
    cand = pd.read_csv(cand_path, sep="\t")
    mapping = mapping[mapping["uniprot_id"].isin(cand["uniprot_id"])]
    mapping.to_csv(table_path, sep="\t", index=False, float_format="%.4f")
    plot(mapping, cand, rows, fig_brc, show_brc=True)
    plot(mapping, cand, rows, fig_no_brc, show_brc=False)
    print(f"Domain mapping for {mapping['uniprot_id'].nunique()} homologs -> {table_path}; "
          f"figures -> {fig_brc}, {fig_no_brc}")
