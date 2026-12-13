#!/usr/bin/env python3
"""Presence heatmap of gene sets across species, with species groups collapsed.

Rows come from a TSV (columns: name, pfam_ids "PF1|PF2"; extra columns are ignored; rows
with no pfam_ids are skipped). A cell is filled when the species has at least one protein
annotated with any Pfam of the row. Source: <study>/annotations/<name>.tsv.gz, column
pfam_ids (UniProt-derived or hmmsearch-derived). Pfam presence is not an orthology call.

Collapsing (--collapse profile, default): species are grouped by the first word of species.csv TaxonGroup
(Metazoa_early and Metazoa_bilateria -> Metazoa; Zoosporic_* -> Zoosporic). In each group, the species whose
row profile equals the most common profile are merged into one column labelled
"<group> (n)", or "Other <group> (n)" when some species differ. A merged cell shows "k of n" when it is a count of fewer than n.
A species with a different profile keeps its own column. A group with no repeated profile
is fully expanded. With many rows, few species share a full profile, so little collapses.
--collapse taxon merges every species of a TaxonGroup instead; a cell is then shaded by
the fraction of species with the domain and shows "k of n". --no-collapse draws every species.

Usage:
  collapsed_heatmap.py --study-dir studies/<domain>/<set> --rows rows.tsv --out PREFIX
Writes PREFIX.png, PREFIX.svg and PREFIX.cells.tsv (protein counts per species and row).
"""
import argparse, csv, gzip, sys
from collections import Counter, OrderedDict
from pathlib import Path

NII_ROOT = Path("/bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations")
sys.path.insert(0, str(NII_ROOT))
from lib.annotation_names import annotation_names  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.colors import to_rgb

ap = argparse.ArgumentParser()
ap.add_argument("--study-dir", required=True, type=Path)
ap.add_argument("--rows", required=True, type=Path)
ap.add_argument("--out", required=True, type=Path)
ap.add_argument("--no-collapse", action="store_true")
ap.add_argument("--collapse", choices=["profile", "taxon"], default="profile",
                help="profile: merge species with the same row profile within a clade (default). "
                     "taxon: merge every species of a TaxonGroup; cells are shaded by the fraction present.")
ap.add_argument("--font", default="Nimbus Sans")
ap.add_argument("--cell-h", type=float, default=0.36, help="inches per row")
ap.add_argument("--fontsize", type=float, default=15)
ap.add_argument("--width", type=float, default=16.64)
a = ap.parse_args()

IN_C, OUT_C, BG, GREY, DARK = "#1F6FB2", "#B04E12", "#FBFBF8", "#DDE1E7", "#16202E"
have = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams["font.family"] = a.font if a.font in have else "DejaVu Sans"

sp = list(csv.DictReader(open(a.study_dir / "species.csv")))
names = annotation_names(sp)
rows = []
for r in csv.DictReader(open(a.rows), delimiter="\t"):
    key = next(iter(r))
    ids = [p for p in (r.get("pfam_ids") or "").split("|") if p]
    if ids:
        rows.append((r[key], set(ids)))
if not rows:
    sys.exit("no rows with pfam_ids")

counts = {}  # short -> [n proteins per row]
for s in sp:
    f = a.study_dir / "annotations" / (names[s["Short"]] + ".tsv.gz")
    c = [0] * len(rows)
    with gzip.open(f, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            have_p = set((r.get("pfam_ids") or "").split("|"))
            for i, (_, ids) in enumerate(rows):
                if have_p & ids:
                    c[i] += 1
    counts[s["Short"]] = c

with open(str(a.out) + ".cells.tsv", "w") as fh:
    fh.write("species\tgroup\ttaxon_group\t" + "\t".join(n for n, _ in rows) + "\n")
    for s in sp:
        fh.write(f'{s["Short"]}\t{s["Group"]}\t{s["TaxonGroup"]}\t' + "\t".join(map(str, counts[s["Short"]])) + "\n")

def abbr(name):
    g, _, e = name.partition(" ")
    return f"{g[0]}. {e}"

def profile(short):
    return tuple(int(x > 0) for x in counts[short])

def clade(tg):
    return tg.split("_")[0]  # Metazoa_early -> Metazoa; Zoosporic_Chytridiomycota -> Zoosporic

groups = OrderedDict()
for s in sp:
    groups.setdefault(s["TaxonGroup"] if a.collapse == "taxon" else clade(s["TaxonGroup"]), []).append(s)

cols = []  # (label, [shorts], IN/OUT, taxon group)
for tg, members in groups.items():
    side = members[0]["Group"]
    lab = tg
    if a.no_collapse or len(members) == 1:
        cols += [(abbr(m["Species"]), [m["Short"]], side, tg) for m in members]
        continue
    if a.collapse == "taxon":
        cols.append((f"{lab.replace('_', ' ')} ({len(members)})", [m["Short"] for m in members], side, tg))
        continue
    prof = Counter(profile(m["Short"]) for m in members)
    top, ntop = prof.most_common(1)[0]
    if ntop < 2:
        cols += [(abbr(m["Species"]), [m["Short"]], side, tg) for m in members]
        continue
    merged = [m for m in members if profile(m["Short"]) == top]
    rest = [m for m in members if profile(m["Short"]) != top]
    cols.append((f"{lab} ({len(merged)})" if not rest else f"Other {lab} ({len(merged)})",
                 [m["Short"] for m in merged], side, tg))
    cols += [(abbr(m["Species"]), [m["Short"]], side, tg) for m in rest]

nr, nc = len(rows), len(cols)
fig_h = max(3.0, nr * a.cell_h + 2.2)
fig, ax = plt.subplots(figsize=(a.width, fig_h), facecolor=BG)
ax.set_facecolor(BG)
for j, (lab, ss, side, tg) in enumerate(cols):
    base = to_rgb(IN_C if side == "IN" else OUT_C)
    for i in range(nr):
        k = sum(1 for s in ss if counts[s][i] > 0)
        frac = k / len(ss)
        col = np.array(to_rgb(GREY)) if k == 0 else np.array(base) * (0.45 + 0.55 * frac) + np.array([1, 1, 1]) * 0.55 * (1 - frac) * 0.0
        if 0 < frac < 1:
            col = np.array(base) * frac + np.array(to_rgb(GREY)) * (1 - frac)
        ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=col, edgecolor=BG, lw=1.5))
        if len(ss) > 1:
            ax.text(j, i, f"{k} of {len(ss)}", ha="center", va="center", fontsize=a.fontsize * 0.8,
                    color="white" if frac >= 0.5 else DARK)
ax.set_xlim(-0.5, nc - 0.5); ax.set_ylim(nr - 0.5, -0.5)
ax.set_xticks(range(nc))
ax.set_xticklabels([c[0] for c in cols], rotation=40, ha="right", rotation_mode="anchor",
                   fontsize=a.fontsize, style="normal")
for t, c in zip(ax.get_xticklabels(), cols):
    t.set_color(IN_C if c[2] == "IN" else OUT_C)
    if len(c[1]) == 1:
        t.set_style("italic")
ax.set_yticks(range(nr)); ax.set_yticklabels([r[0] for r in rows], fontsize=a.fontsize)
ax.tick_params(length=0)
for sp_ in ax.spines.values():
    sp_.set_visible(False)
# vertical separators between taxon groups
for j in range(1, nc):
    if cols[j][3] != cols[j - 1][3]:
        ax.axvline(j - 0.5, color=DARK, lw=0.8)
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=IN_C), plt.Rectangle((0, 0), 1, 1, color=OUT_C),
                    plt.Rectangle((0, 0), 1, 1, color=GREY)],
           labels=["IN: domain present", "OUT: domain present", "none"], loc="lower left",
           bbox_to_anchor=(0.01, 0.0), ncol=3, frameon=False, fontsize=a.fontsize)
fig.subplots_adjust(left=min(0.45, 0.012 * max(len(r[0]) for r in rows) + 0.06), right=0.995, top=0.99, bottom=2.2 / fig_h)
fig.savefig(str(a.out) + ".png", dpi=100, facecolor=BG)
fig.savefig(str(a.out) + ".svg", facecolor=BG)
print(nr, "rows;", nc, "columns")
