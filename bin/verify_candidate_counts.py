#!/usr/bin/env python3
"""Recount gain and loss candidates from a study's presence matrices and compare them with
the pipeline's candidate lists. Independent check: it does not read any enrichment output.

Rules (same as the enrichment run flags):
  gain: protein from an IN proteome; present in >= ceil(in_min_frac * nIN) IN species;
        present in at most out_max_frac of OUT species (0.0 = none).
  loss: protein from an OUT proteome; present in >= ceil(out_min_frac * nOUT) OUT species;
        present in at most in_max_frac of IN species (0.0 = none).
Presence cell: 1/0 in <results>/presence_matrix.uniprot.tsv and
<results>/loss_presence_matrix.uniprot.tsv (columns = species Short names).
Writes a JSON summary and prints it. Exit code 1 if a recomputed set differs from the list.
"""
import argparse, csv, json, math, sys
from collections import Counter
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True, type=Path)
ap.add_argument("--species-csv", required=True, type=Path)
ap.add_argument("--in-min-frac", type=float, default=0.75)
ap.add_argument("--out-min-frac", type=float, default=0.75)
ap.add_argument("--out-max-frac", type=float, default=0.0)
ap.add_argument("--in-max-frac", type=float, default=0.0)
ap.add_argument("--json-out", type=Path)
a = ap.parse_args()

grp = {r["Short"]: r["Group"] for r in csv.DictReader(open(a.species_csv))}
n_in = sum(1 for g in grp.values() if g == "IN")
n_out = sum(1 for g in grp.values() if g == "OUT")

def run(matrix, listfile, src_group, same_min, other_max):
    ins = [] ; outs = []
    cand, patterns, per_src = set(), Counter(), Counter()
    with open(matrix) as fh:
        rd = csv.reader(fh, delimiter="\t")
        head = next(rd)
        cols = [i for i, h in enumerate(head) if h in grp]
        same = [i for i in cols if grp[head[i]] == src_group]
        other = [i for i in cols if grp[head[i]] != src_group]
        need = math.ceil(a.in_min_frac * len(same) - 1e-9) if src_group == "IN" else math.ceil(a.out_min_frac * len(same) - 1e-9)
        omax = math.floor(other_max * len(other) + 1e-9)
        src_i = head.index("source_proteome")
        for row in rd:
            if grp.get(row[src_i]) != src_group:
                continue
            ns = sum(1 for i in same if row[i] == "1")
            no = sum(1 for i in other if row[i] == "1")
            if ns >= need and no <= omax:
                cand.add(row[src_i] + "::" + row[0]); per_src[row[src_i]] += 1
                patterns[tuple(row[i] for i in cols)] += 1
    listed = {l.strip() for l in open(listfile) if l.strip()}
    return {"n_columns": len(cols), "min_same": need, "max_other": omax,
            "recomputed": len(cand), "listed": len(listed),
            "only_recomputed": len(cand - listed), "only_listed": len(listed - cand),
            "distinct_patterns": len(patterns), "per_source_proteome": dict(per_src)}

res = {"results": str(a.results), "n_IN": n_in, "n_OUT": n_out,
       "gain": run(a.results / "presence_matrix.uniprot.tsv", a.results / "candidates.txt", "IN", a.in_min_frac, a.out_max_frac),
       "loss": run(a.results / "loss_presence_matrix.uniprot.tsv", a.results / "loss_candidates.txt", "OUT", a.out_min_frac, a.in_max_frac)}
cl = a.results / "clusters" / "clusters_cluster.tsv"
if cl.exists():
    reps = {l.split("\t")[0] for l in open(cl) if l.strip()}
    res["gain"]["mmseqs_clusters_in_clusters_cluster.tsv"] = len(reps)
txt = json.dumps(res, indent=1)
print(txt)
if a.json_out:
    a.json_out.write_text(txt + "\n")
bad = any(res[k][f] for k in ("gain", "loss") for f in ("only_recomputed", "only_listed"))
sys.exit(1 if bad else 0)
