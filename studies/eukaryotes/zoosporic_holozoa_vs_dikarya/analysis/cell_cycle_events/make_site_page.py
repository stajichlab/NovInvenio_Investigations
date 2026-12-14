#!/usr/bin/env python3
"""Write docs/eukaryotes/zoosporic_holozoa_vs_dikarya/pairwise-diamond/cell_cycle.html.

Reads only tracked tables in analysis/ (count_verification, busco_check, cell_cycle_events)
and copies three small figures next to the page. No candidate sequences are included.
Absolute paths: this script lives outside bin/, so it does not derive paths from __file__.
"""
import csv
import hashlib
import json
import shutil
from html import escape
from pathlib import Path

NII = Path("/bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations")
STUDY = NII / "studies/eukaryotes/zoosporic_holozoa_vs_dikarya"
A = STUDY / "analysis"
CC = A / "cell_cycle_events"
OUT = NII / "docs/eukaryotes/zoosporic_holozoa_vs_dikarya/pairwise-diamond"

FIGS = {
    "cell_cycle_tree.png": CC / "cartoon_tree.png",
    "cell_cycle_dash.png": CC / "collapsed_heatmaps/dash_profile.png",
    "cell_cycle_controls.png": CC / "collapsed_heatmaps/controls_taxon.png",
}


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def table(headers, rows, cls=""):
    head = "".join(f"<th>{escape(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<div class="scroll"><table class="{cls}"><tr>{head}</tr>{body}</table></div>'


def main():
    counts = json.loads((A / "count_verification/counts.json").read_text())
    small = json.loads((NII / "studies/fungi/zoosporic_dikarya/analysis/count_verification/counts.json").read_text())
    busco = sorted(tsv(A / "busco_check/busco_summary.tsv"), key=lambda r: float(r["C_pct"]))

    # 1. counts
    rows = []
    for label, c, d in (("Large study, gain", counts, counts["gain"]), ("Large study, loss", counts, counts["loss"]),
                        ("Small study, gain", small, small["gain"]), ("Small study, loss", small, small["loss"])):
        ok = "yes" if d["only_recomputed"] == 0 and d["only_listed"] == 0 and d["recomputed"] == d["listed"] else "NO"
        rows.append([escape(label), f"{d['recomputed']:,}", f"{d['listed']:,}", ok, str(d["distinct_patterns"])])
    t_counts = table(["Set", "Recomputed proteins", "Pipeline list", "Same set", "Distinct presence patterns"], rows)

    # 2. BUSCO
    brows = [[escape(r["species"]), escape(r["group"]), escape(r["taxon_group"]), r["C_pct"], r["S_pct"],
              r["D_pct"], r["F_pct"], r["M_pct"]] for r in busco]
    t_busco = table(["Species", "Group", "Taxon group", "Complete %", "Single %", "Duplicated %", "Fragmented %",
                     "Missing %"], brows)

    # 3. branch test, main run
    br = tsv(CC / "outputs/gain3/branch_celldiv_vs_other.tsv")
    sig = [r for r in br if float(r["fdr_bh"]) < 0.05]
    sig.sort(key=lambda r: float(r["fdr_bh"]))
    t_branch = table(
        ["Branch", "Tips", "Cell-division families with a loss", "Other families with a loss", "Odds ratio", "FDR (BH)"],
        [[escape(r["branch"]), r["n_tips"], f"{r['celldiv_lost']} of {r['celldiv_total']}",
          f"{r['other_lost']} of {r['other_total']}", f"{float(r['odds_ratio']):.2f}", f"{float(r['fdr_bh']):.1e}"]
         for r in sig])
    nsig = {}
    for run in ("gain3", "gain1", "gain3_nocapsph"):
        rr = tsv(CC / f"outputs/{run}/branch_celldiv_vs_other.tsv")
        nsig[run] = (len(rr), sum(float(x["fdr_bh"]) < 0.05 for x in rr))

    # 4. pair test
    prow = []
    for run, label in (("gain3", "Main (gain cost 3)"), ("gain1", "Sensitivity (gain cost 1)"),
                       ("gain3_nocapsph", "Capsaspora and Sphaeroforma treated as missing (gain cost 3)")):
        s = json.loads((CC / f"outputs/{run}/summary_gain{'1' if run == 'gain1' else '3'}.json").read_text())
        p = s["pairs"]
        prow.append([escape(label), str(p["n_informative_families"]), f"{p['n_pairs_sharing_a_loss']:,}",
                     f"{p['perm']:,}", f"{p['min_possible_p']:.1e}", str(p["n_pairs_fdr_lt_0_05"])])
    t_pairs = table(["Run", "Informative families", "Pairs sharing a loss", "Permutations", "Smallest possible p",
                     "Pairs at FDR < 0.05"], prow)

    # 5. controls
    def ctrl(direction):
        return [r for r in tsv(CC / f"outputs/controls_{direction}/controls.tsv")]
    cg = ctrl("gain")
    cl = ctrl("loss")
    gain_hits = [r for r in cg if r["candidates"] != "0"]
    t_gain_ctrl = table(["Control (Pfam set)", "Gain candidate proteins"],
                        [[escape(r["control"]), r["candidates"]] for r in gain_hits])
    loss_hits = [r for r in cl if r["candidates"] != "0"]
    t_loss_ctrl = table(["Control (Pfam set)", "Loss candidate proteins"],
                        [[escape(r["control"]), r["candidates"]] for r in loss_hits])
    dash = tsv(CC / "collapsed_heatmaps/dash_rows.tsv")
    t_dash = table(["DASH subunit", "Pfam"], [[escape(r["name"]), escape(r["pfam_ids"])] for r in dash])

    for name, src in FIGS.items():
        shutil.copyfile(src, OUT / name)

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>zoosporic_holozoa_vs_dikarya cell-cycle gains and losses</title>
<style>
:root {{ color-scheme: light dark;
  --bg: #f7f7f5; --fg: #1a1a1a; --muted: #666; --line: #d8d8d4; --card: #ffffff;
  --link: #0b5cad; --warn-bg: #fff6e0; --warn-line: #e0b84c; --head: #efefeb; }}
@media (prefers-color-scheme: dark) {{ :root {{
  --bg: #16181c; --fg: #e6e6e6; --muted: #a0a4ab; --line: #33373f; --card: #22252b;
  --link: #7db4ff; --warn-bg: #2e2716; --warn-line: #8a6d1f; --head: #2a2e35; }} }}
body {{ margin: 0; padding: 1.5rem 1rem 3rem; background: var(--bg); color: var(--fg);
       font-family: system-ui, -apple-system, sans-serif; line-height: 1.45; }}
main {{ max-width: 1100px; margin: 0 auto; }}
a {{ color: var(--link); }}
h1 {{ font-size: 1.5rem; margin: 0.2rem 0; }}
h2 {{ font-size: 1.15rem; margin: 2rem 0 0.5rem; }}
.crumbs, .note {{ font-size: 0.88rem; color: var(--muted); }}
.scroll {{ overflow-x: auto; }}
table {{ border-collapse: collapse; font-size: 0.82rem; background: var(--card); }}
th, td {{ border: 1px solid var(--line); padding: 0.25rem 0.5rem; text-align: left; vertical-align: top; }}
th {{ background: var(--head); }}
td {{ font-variant-numeric: tabular-nums; }}
.caveats {{ background: var(--warn-bg); border: 1px solid var(--warn-line); border-radius: 8px;
           padding: 0.6rem 1rem; margin: 1rem 0; font-size: 0.9rem; }}
.caveats ul {{ margin: 0.3rem 0; padding-left: 1.2rem; }}
img.fig {{ max-width: 100%; height: auto; background: #fff; border: 1px solid var(--line); border-radius: 6px; }}
</style>
</head>
<body>
<main>
<div class="crumbs"><a href="../../../index.html">gallery</a> / <a href="../../index.html">domain</a> /
<a href="../report.html">zoosporic_holozoa_vs_dikarya</a> / <a href="report.html">pairwise-diamond</a> / cell-cycle gains and losses</div>
<h1>Cell-cycle gains and losses: zoosporic fungi and Holozoa (IN) vs Dikarya (OUT)</h1>
<p>This page reports an analysis of the existing candidate lists. It adds no new pipeline run. The study has 25 IN
species (11 Holozoa, 11 Chytridiomycota, 2 Blastocladiomycota, 1 Neocallimastigomycota) and 7 Dikarya OUT species.
Gain candidates are present in at least 19 of 25 IN species and absent from all OUT species. Loss candidates are
present in at least 6 of 7 Dikarya and absent from all 25 IN species.</p>
<div class="caveats"><b>Caveats</b><ul>
<li>Gain candidates are grouped into {counts['gain']['mmseqs_clusters_in_clusters_cluster.tsv']:,} mmseqs clusters (0.3 identity, 0.8 coverage). These are not orthogroups.</li>
<li>Gain and loss events come from Sankoff parsimony on the NCBI-taxonomy cladogram. The tree has no branch lengths. The tree is a taxonomy, not a gene-based phylogeny.</li>
<li>The data cannot separate a gain on the Dikarya stem from a gain in a wider fungal clade. No Mucoromycota or Zoopagomycota species are sampled.</li>
<li>The five spindle and kinetochore GO terms of the loss direction come from the 20 DASH/Dam1 proteins. They count as one complex.</li>
<li>BUSCO (eukaryota_odb10, 255 genes) measures completeness of the proteome files. It does not measure the quality of the candidate calls.</li>
</ul></div>

<h2>1. Candidate counts recomputed from the presence matrices</h2>
<p>A script recounted the candidates from the presence matrices with the rules above. The result equals the pipeline lists in every case.
The thresholds of the small study (gain at least 3 of 4 IN, loss at least 4 of 5 OUT) were inferred from this match. They were not read from the run parameters.</p>
{t_counts}

<h2>2. Proteome completeness (BUSCO)</h2>
<p>BUSCO 5.8.0, protein mode, lineage eukaryota_odb10 (255 genes), sorted by complete %. Allomyces (Allomacr) has a high duplicated %. The cause was not checked.
Capsaspora (Capsowcz) is 93.7% complete, so missing genes do not explain its high loss rate. The reason for that rate was not tested.</p>
{t_busco}

<h2>3. Species tree used for the event counts</h2>
<p>A cartoon of the NCBI taxonomy with group names. It is not a gene-based tree and has no branch lengths.</p>
<img class="fig" src="cell_cycle_tree.png" alt="Cartoon taxonomy tree of the 32 species">

<h2>4. Cell-division families and branch-wise losses (gain direction)</h2>
<p>Of {counts['gain']['mmseqs_clusters_in_clusters_cluster.tsv']:,} gain families, 134 are in the main cell-division set (definition in <code>cell_cycle_events.py</code>).
For each branch, a Fisher test compares the share of cell-division families with a loss on that branch with the share of other families. BH correction runs across the branches.
Main run (gain cost 3): {nsig['gain3'][1]} of {nsig['gain3'][0]} branches pass FDR 0.05. The table lists them.</p>
{t_branch}
<p class="note">Sensitivity runs: gain cost 1 gives {nsig['gain1'][1]} of {nsig['gain1'][0]} branches at FDR 0.05.
With Capsaspora and Sphaeroforma treated as missing data, {nsig['gain3_nocapsph'][1]} of {nsig['gain3_nocapsph'][0]} branches pass.
The branch sets differ between runs. See <code>analysis/cell_cycle_events/outputs/</code>.</p>

<h2>5. Co-loss of cell-division families</h2>
<p>A Curveball permutation test asks if two cell-division families lose together more often than their individual loss counts predict. No pair passes FDR 0.05 in any run.
With the number of pairs tested, the permutation count limits the smallest possible p-value. These data give no evidence of gene-gene interaction from co-loss.</p>
{t_pairs}

<h2>6. Cell-cycle control gene sets</h2>
<p>{len(cg)} control gene sets (Pfam-defined, listed in <code>cell_cycle_controls.tsv</code>) were run through the same candidate rules.
In the gain direction, {len(gain_hits)} sets have candidate proteins:</p>
{t_gain_ctrl}
<p>In the loss direction, {len(loss_hits)} set has candidates:</p>
{t_loss_ctrl}
<img class="fig" src="cell_cycle_controls.png" alt="Presence of control gene sets by taxon group">
<p class="note">Cells show the fraction of species in a taxon group that have the Pfam domain set. Labels give "k of n" species.</p>

<h2>7. DASH/Dam1 complex</h2>
<p>The DASH complex is a yeast kinetochore complex. The control set uses the 10 Pfam families below.
In the loss run, 65 Dikarya proteins carry one of these families. 57 of them are in the presence matrix and 24 pass the Dikarya rule.
20 of the 24 are loss candidates: they are absent from all 25 IN species. The other 4 have one IN hit (near misses).</p>
{t_dash}
<img class="fig" src="cell_cycle_dash.png" alt="DASH complex Pfam presence by clade">
<p class="note">Species with the same presence profile inside a clade are merged. Exceptions keep their own column.
The data show that these proteins are absent from the IN species. They do not show if the absence is a loss in the IN lineage or a gain in Dikarya.</p>

<p class="note">Sources: <code>studies/eukaryotes/zoosporic_holozoa_vs_dikarya/analysis/{{count_verification,busco_check,cell_cycle_events}}</code>.
Each folder has a PROVENANCE.yaml. Back to <a href="report.html">run report</a>.</p>
</main>
</body>
</html>
"""
    out = OUT / "cell_cycle.html"
    out.write_text(html, encoding="utf-8")
    print(f"wrote {out} ({len(html.encode()):,} bytes; sha256 {hashlib.sha256(html.encode()).hexdigest()[:12]})")


if __name__ == "__main__":
    main()
