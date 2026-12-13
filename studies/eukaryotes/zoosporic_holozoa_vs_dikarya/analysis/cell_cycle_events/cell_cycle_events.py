#!/usr/bin/env python3
"""Tree-aware gain/loss events for zoosporic_holozoa_vs_dikarya, with a cell-division co-loss test.

Steps
1. Read the NCBI-taxonomy cladogram (taxonomy_tree.nwk, made by bin/taxonomy_tree.py). It has polytomies.
2. Collapse candidate proteins to families = mmseqs clusters from the pipeline (0.3 id, 0.8 cov).
   Family presence in a species = OR over the cluster members' presence rows.
3. Sankoff parsimony on the tree (handles polytomies). Loss cost 1, gain cost G (default 1 and 3).
   Ties: a child keeps its parent's state. At the root a tie goes to "present".
4. Cell-division families = families with a member annotated to a descendant of the GO terms in CELLDIV_ROOTS.
5. Tests (gain candidates):
   a. per branch: Fisher exact, cell-division families vs the other families, BH across branches.
   b. pairs of cell-division families: shared loss branches, empirical p from a curveball
      permutation that keeps every family's number of events and every branch's number of events.
The Dikarya stem branch carries the loss for every candidate by definition and is left out of the tests.
Absolute paths only (no BASH_SOURCE; see ~/.claude/CLAUDE.md).
"""
import argparse, csv, collections, gzip, json, itertools, sys
import numpy as np
from scipy.stats import fisher_exact
from Bio import Phylo

csv.field_size_limit(10**9)
NII = "/bigdata/stajichlab/jstajich/projects/NovInvenio_Investigations/"
RES = NII + "results/zoosporic_holozoa_vs_dikarya/"
STUDY = NII + "studies/eukaryotes/zoosporic_holozoa_vs_dikarya/"
CELLDIV_ROOTS = {  # GO terms; a protein counts if annotated to the term or a descendant
    "GO:0007049": "cell cycle", "GO:0051301": "cell division", "GO:0000776": "kinetochore",
    "GO:0005813": "centrosome", "GO:0005814": "centriole", "GO:0005819": "spindle",
    "GO:0000922": "spindle pole", "GO:0007059": "chromosome segregation", "GO:0000910": "cytokinesis",
    "GO:0000281": "mitotic cytokinesis", "GO:0007017": "microtubule-based process"}
# microtubule-based process also holds cilium/flagellum transport; it is reported separately, not used for the main set
MAIN_ROOTS = [g for g in CELLDIV_ROOTS if g != "GO:0007017"]


def sankoff(tree_children, leaf_state, root, gain_cost, nodes):
    INF = 10**6
    trans = {(1, 1): 0, (0, 0): 0, (1, 0): 1, (0, 1): gain_cost}  # (parent, child)
    cost = {}
    for n in reversed(nodes):  # nodes in preorder -> reversed = children first
        ch = tree_children[n]
        if not ch:
            s = leaf_state[n]
            cost[n] = {0: 0, 1: 0} if s is None else {s: 0, 1 - s: INF}  # None = species treated as missing data
        else:
            cost[n] = {s: sum(min(trans[(s, t)] + cost[c][t] for t in (0, 1)) for c in ch) for s in (0, 1)}
    state = {root: 1 if cost[root][1] <= cost[root][0] else 0}
    ev_loss, ev_gain = [], []
    for n in nodes:
        for c in tree_children[n]:
            p = state[n]
            best = min((trans[(p, t)] + cost[c][t], 0 if t == p else 1, t) for t in (0, 1))
            state[c] = best[2]
            if p == 1 and state[c] == 0: ev_loss.append(c)
            if p == 0 and state[c] == 1: ev_gain.append(c)
    return ev_loss, ev_gain, min(cost[root].values())


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    prev = 1.0
    for rank, i in zip(range(n, 0, -1), o[::-1]):
        prev = min(prev, p[i] * n / rank); q[i] = prev
    return q


def curveball(M, rng, n_iter):
    """Row-preserving, column-preserving randomisation of a binary matrix (rows = families)."""
    rows = [set(np.flatnonzero(r)) for r in M]
    idx = np.arange(len(rows))
    for _ in range(n_iter):
        a, b = rng.choice(idx, 2, replace=False)
        ra, rb = rows[a], rows[b]
        only_a, only_b = list(ra - rb), list(rb - ra)
        if not only_a or not only_b: continue
        k = min(len(only_a), len(only_b))
        pool = only_a + only_b; rng.shuffle(pool)
        na = set(pool[:len(only_a)]); nb = set(pool[len(only_a):])
        rows[a] = (ra & rb) | na; rows[b] = (ra & rb) | nb
    out = np.zeros_like(M)
    for i, r in enumerate(rows): out[i, list(r)] = 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=STUDY + "analysis/cell_cycle_events/outputs/")
    ap.add_argument("--gain-cost", type=int, default=3)
    ap.add_argument("--perm", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--missing", default="", help="comma list of Short names treated as missing data (e.g. incomplete proteomes)")
    a = ap.parse_args()
    out = a.out; rng = np.random.default_rng(a.seed)

    # --- tree
    t = Phylo.read(STUDY + "analysis/cell_cycle_events/taxonomy_tree.nwk", "newick")
    sp2short = {r["Species"]: r["Short"] for r in csv.DictReader(open(STUDY + "species.csv"))}
    nodes = list(t.find_clades(order="preorder")); nid = {id(c): i for i, c in enumerate(nodes)}
    children = {nid[id(c)]: [nid[id(x)] for x in c.clades] for c in nodes}
    parent = {}
    for p, chs in children.items():
        for c in chs: parent[c] = p
    leafshort = {}
    for c in nodes:
        if not c.clades:
            nm = c.name.rsplit(" [", 1)[0].strip("'")
            leafshort[nid[id(c)]] = sp2short[nm]  # KeyError = a species name did not match: fix, do not guess
    short2leaf = {v: k for k, v in leafshort.items()}
    tips = {}
    def tipset(n): return [leafshort[n]] if not children[n] else [s for c in children[n] for s in tipset(c)]
    label = {}
    for c in nodes:
        n = nid[id(c)]
        label[n] = leafshort[n] if not children[n] else ((c.name or "").strip("'") or "node%d(%s..)" % (n, tipset(n)[0]))
    dik = [n for n in label if label[n] == "Dikarya"]; assert len(dik) == 1
    DIK_STEM = dik[0]
    assert len(leafshort) == 32

    # --- GO ancestry
    from goatools.obo_parser import GODag
    dag = GODag(NII + "data/go/go-basic.obo", optional_attrs=[], prt=None)
    def desc(go):
        return {go} | set(dag[go].get_all_children())
    main_set = set().union(*[desc(g) for g in MAIN_ROOTS if g in dag])
    mt_set = desc("GO:0007017")

    # --- families
    def load(direction):
        lst = RES + ("candidates.txt" if direction == "gain" else "loss_candidates.txt")
        mat = RES + ("presence_matrix.uniprot.tsv" if direction == "gain" else "loss_presence_matrix.uniprot.tsv")
        cl = RES + ("clusters/clusters_cluster.tsv" if direction == "gain" else "clusters/loss_clusters_cluster.tsv")
        cands = set(l.strip().split("::", 1)[1] for l in open(lst) if l.strip())
        fam = {}
        for l in open(cl):
            r, m = l.rstrip("\n").split("\t"); fam.setdefault(r, []).append(m)
        rows = {}
        for r in csv.DictReader(open(mat), delimiter="\t"):
            if r["protein_id"] in cands: rows[r["protein_id"]] = r
        return cands, fam, rows
    out_json = {"params": vars(a)}
    cands, fam, rows = load("gain")
    species = [c for c in next(iter(rows.values())) if c in short2leaf]
    assert set(species) == set(short2leaf), set(short2leaf) ^ set(species)
    fam_members = {r: [m for m in ms if m in rows] for r, ms in fam.items()}
    fam_members = {r: ms for r, ms in fam_members.items() if ms}
    n_prot_in_fam = sum(len(v) for v in fam_members.values())
    assert n_prot_in_fam == len(rows), (n_prot_in_fam, len(rows))
    fams = {}
    homog = 0
    for r, ms in fam_members.items():
        pats = {tuple(int(rows[m][s]) for s in species) for m in ms}
        homog += len(pats) == 1
        vec = np.max(np.array(list(pats)), axis=0)
        gos = set()
        for m in ms:
            gos |= {g.split(":")[0] + ":" + g.split(":")[1] for g in rows[m]["uniprot_go_ids"].split("|") if g.startswith("GO:")}
        names = [rows[m]["uniprot_gene_name"] or rows[m]["uniprot_description"] or m for m in ms]
        fams[r] = dict(vec=vec, n=len(ms), main=bool(gos & main_set), mt=bool(gos & mt_set), name=sorted(set(names), key=lambda x: (len(x) > 12, x))[0], members=ms)
    out_json["families"] = dict(n_candidate_proteins=len(rows), n_families=len(fams), n_families_homogeneous_pattern=homog,
                                n_main_celldiv=sum(f["main"] for f in fams.values()), n_microtubule_only=sum(f["mt"] and not f["main"] for f in fams.values()))

    # --- parsimony
    root = nid[id(t.root)]
    branches = [n for n in label if n != root]
    bidx = {n: i for i, n in enumerate(branches)}
    pre = sorted(label)
    cache = {}
    for r, f in fams.items():
        key = tuple(f["vec"])
        if key not in cache:
            miss = set(x for x in a.missing.split(",") if x)
            ls = {short2leaf[s]: (None if s in miss else int(v)) for s, v in zip(species, key)}
            lo, ga, c = sankoff(children, ls, root, a.gain_cost, pre)
            cache[key] = (lo, ga, c)
        f["loss"], f["gain"], f["cost"] = cache[key]
    names_n = len(fams)
    E = np.zeros((names_n, len(branches)), int); G = np.zeros_like(E)
    fl = list(fams)
    for i, r in enumerate(fl):
        for b in fams[r]["loss"]: E[i, bidx[b]] = 1
        for b in fams[r]["gain"]: G[i, bidx[b]] = 1
    main = np.array([fams[r]["main"] for r in fl])
    out_json["events"] = dict(
        families_with_dikarya_stem_loss=int(E[:, bidx[DIK_STEM]].sum()),
        families_with_any_gain_event=int((G.sum(1) > 0).sum()),
        mean_losses_per_family=float(E.sum(1).mean()), mean_gains_per_family=float(G.sum(1).mean()))
    keep = [i for b, i in bidx.items() if b != DIK_STEM]

    # --- a. per-branch Fisher
    res = []
    for b, i in bidx.items():
        if b == DIK_STEM: continue
        a1, a0 = int(E[main, i].sum()), int(main.sum() - E[main, i].sum())
        b1, b0 = int(E[~main, i].sum()), int((~main).sum() - E[~main, i].sum())
        if a1 + b1 == 0: continue
        OR, p = fisher_exact([[a1, a0], [b1, b0]], alternative="two-sided")
        res.append(dict(branch=label[b], n_tips=len(tipset(b)), celldiv_lost=a1, celldiv_total=int(main.sum()),
                        other_lost=b1, other_total=int((~main).sum()),
                        frac_celldiv=a1 / main.sum(), frac_other=b1 / (~main).sum(), odds_ratio=OR, p=p))
    q = bh([r["p"] for r in res])
    for r, qq in zip(res, q): r["fdr_bh"] = qq
    res.sort(key=lambda r: r["p"])
    with open(out + "branch_celldiv_vs_other.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0]), delimiter="\t"); w.writeheader(); w.writerows(res)

    # --- b. pairs within the main cell-division set
    idxs = np.flatnonzero(main)
    nonstem = [b for b in bidx if b != DIK_STEM]
    cols = [bidx[b] for b in nonstem]
    Mc = E[np.ix_(idxs, cols)]
    informative = Mc.sum(1) > 0
    Mi = Mc[informative]; fam_i = [fl[i] for i in idxs[informative]]
    obs = Mi @ Mi.T
    ge = np.zeros_like(obs)
    for _ in range(a.perm):
        P = curveball(Mi, rng, 10 * len(Mi))
        ge += (P @ P.T >= obs)
    pv = (ge + 1) / (a.perm + 1)
    pairs = []
    for i, j in itertools.combinations(range(len(Mi)), 2):
        if obs[i, j] >= 1:
            shared = [label[nonstem[k]] for k in np.flatnonzero(Mi[i] & Mi[j])]
            pairs.append(dict(fam_a=fams[fam_i[i]]["name"], fam_b=fams[fam_i[j]]["name"], rep_a=fam_i[i], rep_b=fam_i[j],
                              n_loss_a=int(Mi[i].sum()), n_loss_b=int(Mi[j].sum()), shared=int(obs[i, j]),
                              shared_branches=";".join(shared), p_emp=float(pv[i, j])))
    qq = bh([p["p_emp"] for p in pairs]) if pairs else []
    for p, q_ in zip(pairs, qq): p["fdr_bh"] = float(q_)
    pairs.sort(key=lambda p: (p["p_emp"], -p["shared"]))
    with open(out + "pairs_celldiv_coloss.tsv", "w") as fh:
        if pairs:
            w = csv.DictWriter(fh, fieldnames=list(pairs[0]), delimiter="\t"); w.writeheader(); w.writerows(pairs)
    out_json["pairs"] = dict(n_informative_families=int(informative.sum()), n_pairs_sharing_a_loss=len(pairs),
                             n_pairs_fdr_lt_0_05=int(sum(p["fdr_bh"] < 0.05 for p in pairs)), perm=a.perm,
                             min_possible_p=1 / (a.perm + 1))
    # --- family table
    with open(out + "families.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["rep", "name", "n_members", "celldiv_main", "microtubule_process", "n_species_present", "pattern", "loss_branches", "gain_branches", "parsimony_cost"])
        for r in fl:
            f = fams[r]
            w.writerow([r, f["name"], f["n"], int(f["main"]), int(f["mt"]), int(f["vec"].sum()), "".join(map(str, f["vec"])),
                        ";".join(label[b] for b in f["loss"]), ";".join(label[b] for b in f["gain"]), f["cost"]])
    out_json["species_order"] = species
    out_json["branch_labels"] = {str(b): label[b] for b in branches}
    json.dump(out_json, open(out + f"summary_gain{a.gain_cost}.json", "w"), indent=1, default=int)
    print(json.dumps({k: v for k, v in out_json.items() if k not in ("branch_labels",)}, indent=1, default=int))
    print("top branches:"); [print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}) for r in res[:12]]
    print("top pairs:"); [print(p["fam_a"], "|", p["fam_b"], p["shared"], p["shared_branches"], p["p_emp"], p.get("fdr_bh")) for p in pairs[:10]]


if __name__ == "__main__":
    main()
