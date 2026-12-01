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

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from matplotlib.colors import LinearSegmentedColormap

import plot_style as ps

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
GROUP_COLOURS = dict(zip(  # fixed palette order, N- to C-terminal
    ["PALB2-binding", "BRC repeats", "Helical", "OB1", "OB2 + tower", "OB3", "TR2"],
    ps.PALETTE))
INK, INK_2 = ps.INK, ps.INK_2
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


def spread(xs: list[float], min_gap: float) -> list[float]:
    """Nudge sorted label positions apart (symmetrically) so neighbours are
    at least min_gap apart; labels stay as close to their boxes as possible."""
    out = list(xs)
    for _ in range(100):
        moved = False
        for i in range(1, len(out)):
            if out[i] - out[i - 1] < min_gap - 1e-9:
                mid = (out[i] + out[i - 1]) / 2
                out[i - 1], out[i] = mid - min_gap / 2, mid + min_gap / 2
                moved = True
        if not moved:
            break
    return out


def plot(mapping: pd.DataFrame, cand: pd.DataFrame, rows: dict[str, str], out_path: str,
         show_brc: bool):
    """show_brc=True draws each BRC repeat at its mapped position and adds a
    B1-B8 identity grid at the right of every row (in compact homologs the
    repeats sit too close together for per-box labels; exact coordinates are
    in the mapping table). False leaves the BRC repeats out entirely.

    Laid out in physical units at double-column width: x in residues, y in
    inches, with fixed inch widths for the name column, length column and
    BRC grid, so label spacing holds whatever the sequence lengths."""
    chosen = cand[cand["highlight_no"].notna()].sort_values("highlight_no")
    order = [HUMAN] + chosen["uniprot_id"].tolist()
    info = cand.set_index("uniprot_id")
    lengths = {a: len(rows[a].replace("-", "")) for a in order}
    bad = {a: (lengths[a], int(info.loc[a, "length"])) for a in order
           if lengths[a] != info.loc[a, "length"]}
    if bad:
        sys.exit(f"MSA sequence lengths differ from homologs_filtered.fasta (msa, fasta): {bad}")
    max_len = max(lengths.values())
    if not show_brc:
        mapping = mapping[mapping["group"] != "BRC repeats"]

    ps.apply()
    width = ps.DOUBLE
    name_w, len_w, cell_w = 1.3, 0.32, 0.16          # inches
    grid_w = 8 * cell_w + 0.05 if show_brc else 0.0
    bars_w = width - name_w - len_w - grid_w
    aa = max_len / bars_w                             # residues per inch
    row_h, header_h, bar_h = 0.42, 1.0 if show_brc else 0.85, 0.09
    height = header_h + row_h * len(order)

    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-(name_w + bars_w) * aa, (len_w + grid_w) * aa)
    ax.set_ylim(-row_h * len(order) + 0.12, header_h)
    ax.axis("off")
    name_x = -(name_w + bars_w) * aa
    grid_x0 = (len_w + 0.05) * aa

    for i, acc in enumerate(order):
        y = -i * row_h
        L = lengths[acc]
        x0 = -L  # C-termini aligned at x = 0
        ax.plot([x0, 0], [y, y], color=INK, lw=1.0, solid_capstyle="butt", zorder=1)
        name = info.loc[acc, "species_name"]
        no = "H" if acc == HUMAN else str(int(info.loc[acc, "highlight_no"]))
        ax.text(name_x + 0.13 * aa, y + 0.045, no, fontweight="bold", fontsize=ps.SMALL,
                ha="right", va="center")
        ax.text(name_x + 0.18 * aa, y + 0.045, name, style="italic", fontsize=ps.SMALL,
                va="center")
        ax.text(name_x + 0.18 * aa, y - 0.06, f"{info.loc[acc, 'kingdom']} · "
                f"DBD {100 * info.loc[acc, 'closeness_dbd']:.0f}% identity",
                fontsize=ps.TINY, color=INK_2, va="center")
        ax.text(0.06 * aa, y, f"{L}", fontsize=ps.SMALL, va="center")

        d = mapping[(mapping["uniprot_id"] == acc) & (mapping["coverage"] >= MIN_COVERAGE)]
        labelled = d[d["group"] != "BRC repeats"].sort_values("start")
        label_x = dict(zip(labelled["domain"], spread(
            (x0 + (labelled["start"] + labelled["end"]) / 2).tolist(), 0.2 * aa)))
        for r in d.itertuples():
            faint = r.group in SHORT_MOTIFS and r.identity < SHORT_MOTIF_FAINT_BELOW
            ax.add_patch(plt.Rectangle((x0 + r.start - 1, y - bar_h / 2), r.end - r.start + 1,
                                       bar_h, facecolor=GROUP_COLOURS[r.group],
                                       edgecolor="white", lw=0.3, zorder=2,
                                       alpha=0.3 if faint else 1.0))
            mid = x0 + (r.start + r.end) / 2
            if r.group == "BRC repeats":
                if acc == HUMAN:
                    k = int(r.domain.removeprefix("BRC"))
                    ax.text(mid, y + bar_h / 2 + 0.02 + 0.07 * (k % 2), f"B{k}",
                            fontsize=ps.TINY, ha="center", va="bottom")
                continue
            lx = label_x[r.domain]
            if acc != HUMAN:
                ax.text(lx, y + bar_h / 2 + 0.015, f"{100 * r.identity:.0f}%",
                        fontsize=ps.TINY, ha="center", va="bottom")
            ax.text(lx, y - bar_h / 2 - 0.015, f"{int(r.start)}\n{int(r.end)}",
                    fontsize=ps.TINY, color=INK_2, ha="center", va="top", linespacing=0.95)

        if show_brc:
            all_brc = mapping[(mapping["uniprot_id"] == acc) & (mapping["group"] == "BRC repeats")]
            for k in range(1, 9):
                r = all_brc[all_brc["domain"] == f"BRC{k}"].iloc[0]
                cx = grid_x0 + (k - 1) * cell_w * aa
                present = r["coverage"] >= MIN_COVERAGE
                ident = r["identity"] if present else np.nan
                face = IDENTITY_CMAP(ident) if present else "white"
                ax.add_patch(plt.Rectangle((cx, y - 0.075), cell_w * aa * 0.92, 0.15,
                                           facecolor=face, lw=0.4,
                                           edgecolor=INK_2 if not present else "white",
                                           alpha=0.35 if present and ident < SHORT_MOTIF_FAINT_BELOW
                                           else 1.0))
                text = f"{100 * ident:.0f}" if present else "–"
                dark = present and ident >= 0.55
                ax.text(cx + cell_w * aa * 0.46, y, text, fontsize=ps.TINY, ha="center",
                        va="center", color="white" if dark else INK)

    # Domain names above the human row (direct labels; colours alone aren't enough).
    h = mapping[mapping["uniprot_id"] == HUMAN]
    L = lengths[HUMAN]
    label_y = 0.3 if show_brc else 0.16
    for group, colour in GROUP_COLOURS.items():
        g = h[h["group"] == group]
        if g.empty:
            continue
        mid = -L + (g["start"].min() + g["end"].max()) / 2
        ax.plot([mid, mid], [label_y - 0.06, label_y], color=colour, lw=1.2,
                solid_capstyle="butt")
        ax.text(mid, label_y + 0.03, group, fontsize=ps.SMALL, ha="left", va="center",
                rotation=55, rotation_mode="anchor")
    ax.text(0.06 * aa, label_y + 0.03, "Length (aa)", fontsize=ps.SMALL, ha="left",
            va="center", rotation=55, rotation_mode="anchor")

    if show_brc:
        for k in range(1, 9):
            ax.text(grid_x0 + (k - 0.54) * cell_w * aa, 0.11, f"B{k}", fontsize=ps.TINY,
                    ha="center", va="bottom")
        ax.text(grid_x0, 0.25, "BRC identity to human (%)", fontsize=ps.SMALL,
                ha="left", va="bottom")
    ps.save(fig, out_path)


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
