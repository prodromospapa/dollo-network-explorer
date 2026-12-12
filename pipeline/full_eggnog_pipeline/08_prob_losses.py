#!/usr/bin/env python3
"""Probabilistic gain/loss reconstruction with genome-quality-aware absences (pilot).

Per gene, a two-state model (absent/present) on the eggNOG species tree:
  * gain rate g (0->1) and loss rate l (1->0), each branch of length 1 (the tree is a
    taxonomy cladogram), root prior 0.5/0.5;
  * observation error per species: an observed absence of a gene that is really there
    has probability eps_i = eps0 + (1 - BUSCO_complete_i/100) (capped at 0.95), and an
    observed presence of a gene that is not there has probability delta (contamination,
    HGT, mis-assignment).
g, l, delta are fitted per gene by maximum likelihood on a grid; eps0 is one global
value fitted on near-universal genes (the genes present in most species of the raw
eggNOG orthogroup table), so the BUSCO link is not hand-tuned.

Output per gene and presence set (homologs = raw orthogroup members + orthologs,
orthologs = eggNOG pairwise orthologs), added to hmm_scores_eggnog/<GENE>.json as
  "prob": {"homologs": {...}, "orthologs": {...}, "eps0": ...}
with
  params  {g, l, delta, logL}
  loss    [[node_id, P(parent present, node absent | data)], ...]   P >= 0.05
  gain    [[node_id, P(parent absent, node present | data)], ...]   P >= 0.05
  missed  [[leaf_idx, P(really present | observed absent)], ...]     P >= 0.05
  root    P(present at the root | data)
Node ids are those of tree_layout_eggnog.json.

Usage (repo root, in a job):
  python3 pipeline/full_eggnog_pipeline/08_prob_losses.py --genes SCAPER,TTC5,CNOT11 --threads 8
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = ROOT / "tree_layout_eggnog.json"
BUSCO = ROOT / "busco_eggnog.json"
RAW = ROOT / "data" / "eggnog_dataset" / "eggnog_presence.csv"
WEB = ROOT / "hmm_scores_eggnog"

G_GRID = np.logspace(-5, -0.5, 14)
L_GRID = np.logspace(-4, 0, 14)
D_GRID = np.array([1e-4, 1e-3, 1e-2])
EPS0_GRID = [0.0, 0.005, 0.01, 0.02, 0.04, 0.08]
P_MIN = 0.05

TREE = None  # set in init()


def init():
    global TREE
    lay = json.loads(LAYOUT.read_text())
    nodes = lay["nodes"]
    n = len(nodes)
    parent = np.full(n, -1, dtype=np.int64)
    leaf_idx = np.full(n, -1, dtype=np.int64)
    children = [[] for _ in range(n)]
    depth = np.zeros(n, dtype=np.int64)
    for nd in nodes:
        i = nd["id"]
        if nd["p"] is not None:
            parent[i] = nd["p"]
        if nd["leaf"]:
            leaf_idx[i] = nd["leaf_idx"]
        children[i] = list(nd["c"] or [])
    # Human genes: model the eukaryote subtree only (prokaryote leaves are left out)
    euk = [nd["id"] for nd in nodes if nd.get("name") == "Eukaryota"]
    root = euk[0] if euk else int(np.where(parent < 0)[0][0])
    parent[root] = -1
    order = [root]
    for i in order:  # BFS
        for c in children[i]:
            depth[c] = depth[i] + 1
            order.append(c)
    busco = json.loads(BUSCO.read_text())
    species = lay["leaf_species"]
    comp = np.array([busco[s][0] if s in busco else np.nan for s in species], dtype=float)
    comp = np.where(np.isnan(comp), np.nanmedian(comp), comp)
    TREE = dict(n=n, parent=parent, children=children, leaf_idx=leaf_idx, root=root,
                pre=order, post=order[::-1], inside=set(order), n_leaves=lay["n_leaves"], species=species,
                busco=comp, names={nd["id"]: nd.get("name") or nd.get("sp") for nd in nodes})
    return TREE


def trans(g, l):
    s = g + l
    e = np.exp(-s)
    return (l / s + g / s * e, g / s * (1 - e), l / s * (1 - e), g / s + l / s * e)  # P00 P01 P10 P11


def grid():
    G, L, D = np.meshgrid(G_GRID, L_GRID, D_GRID, indexing="ij")
    return G.ravel(), L.ravel(), D.ravel()


def upward(pres, eps, g, l, d):
    """Scaled partial likelihoods for K parameter columns. Returns (L0, L1, logscale, logLik)."""
    T = TREE
    K = len(g)
    P00, P01, P10, P11 = trans(g, l)
    L0 = np.empty((T["n"], K))
    L1 = np.empty((T["n"], K))
    ls = np.zeros((T["n"], K))
    for i in T["post"]:
        li = T["leaf_idx"][i]
        if li >= 0:
            if pres[li]:
                L0[i], L1[i] = d, 1 - eps[li]
            else:
                L0[i], L1[i] = 1 - d, eps[li]
            continue
        a0 = np.ones(K)
        a1 = np.ones(K)
        s = np.zeros(K)
        for c in T["children"][i]:
            a0 = a0 * (P00 * L0[c] + P01 * L1[c])
            a1 = a1 * (P10 * L0[c] + P11 * L1[c])
            s += ls[c]
            m = np.maximum(a0, a1)
            a0 /= m
            a1 /= m
            s += np.log(m)
        L0[i], L1[i], ls[i] = a0, a1, s
    r = T["root"]
    logL = ls[r] + np.log(0.5 * L0[r] + 0.5 * L1[r])
    return L0, L1, ls, logL


def eps_vec(eps0):
    return np.minimum(eps0 + (1 - TREE["busco"] / 100.0), 0.95)


def fit(pres, eps0):
    g, l, d = grid()
    *_, logL = upward(pres, eps_vec(eps0), g, l, d)
    k = int(np.argmax(logL))
    return float(logL[k]), float(g[k]), float(l[k]), float(d[k])


def posterior(pres, eps0, g, l, d):
    """Branch-wise joint posteriors with one parameter set (log space)."""
    T = TREE
    eps = eps_vec(eps0)
    L0, L1, ls, logL = upward(pres, eps, np.array([g]), np.array([l]), np.array([d]))
    lL = np.log(np.stack([L0[:, 0], L1[:, 0]], 1)) + ls[:, :1]  # log partial lik per node, state
    P = np.array(trans(g, l)).reshape(2, 2)  # [[P00,P01],[P10,P11]]
    lP = np.log(P)
    lm = np.full((T["n"], 2), 0.0)  # log message child->parent, indexed by parent state
    for i in range(T["n"]):
        if T["parent"][i] >= 0 and i in T["inside"]:
            lm[i] = np.logaddexp(lP[:, 0] + lL[i, 0], lP[:, 1] + lL[i, 1])
    lsum = np.zeros((T["n"], 2))
    for i in T["pre"]:
        for c in T["children"][i]:
            lsum[i] += lm[c]
    up = np.full((T["n"], 2), -np.inf)  # log P(data outside subtree, node state)
    r = T["root"]
    up[r] = np.log(0.5)
    total = float(logL[0])
    loss, gain = [], []
    for i in T["pre"]:
        for c in T["children"][i]:
            out = up[i] + lsum[i] - lm[c]  # parent state, data outside c's subtree
            up[c] = np.logaddexp(out[0] + lP[0], out[1] + lP[1])
            p_loss = np.exp(out[1] + lP[1, 0] + lL[c, 0] - total)
            p_gain = np.exp(out[0] + lP[0, 1] + lL[c, 1] - total)
            if p_loss >= P_MIN:
                loss.append([int(c), round(float(p_loss), 3)])
            if p_gain >= P_MIN:
                gain.append([int(c), round(float(p_gain), 3)])
    missed = []
    for i in T["pre"]:
        li = T["leaf_idx"][i]
        if li >= 0 and not pres[li]:
            a = up[i, 1] + np.log(eps[li])
            b = up[i, 0] + np.log(1 - d)
            p = float(np.exp(a - np.logaddexp(a, b)))
            if p >= P_MIN:
                missed.append([int(li), round(p, 3)])
    root_p = float(np.exp(np.log(0.5) + lL[r, 1] - total))
    return dict(params=dict(g=g, l=l, delta=d, logL=round(total, 2)), loss=loss, gain=gain,
                missed=missed, root=round(root_p, 3))


def _fit_task(a):
    pres, eps0 = a
    return fit(pres, eps0)[0]


def universal_sets(n_genes):
    import pandas as pd
    T = TREE
    idx = {s: i for i, s in enumerate(T["species"])}
    df = pd.read_csv(RAW, index_col=0)
    cols = [c for c in df.columns if str(c) in idx]
    top = df[cols].sum(axis=1).sort_values(ascending=False).index[:n_genes]
    out = []
    for gname in top:
        pres = np.zeros(T["n_leaves"], dtype=bool)
        row = df.loc[gname, cols].to_numpy() > 0
        pres[[idx[str(c)] for c in np.array(cols)[row]]] = True
        out.append(pres)
    print(f"near-universal genes: {n_genes}, present in {np.mean([p.mean() for p in out]):.1%} of species on average", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--n-universal", type=int, default=60)
    args = ap.parse_args()
    init()
    T = TREE

    # 1. global eps0 on near-universal genes
    uni = universal_sets(args.n_universal)
    with ProcessPoolExecutor(args.threads) as ex:
        tot = {}
        for e0 in EPS0_GRID:
            tot[e0] = sum(ex.map(_fit_task, [(p, e0) for p in uni]))
            print(f"  eps0={e0:<6} summed logL={tot[e0]:.1f}", flush=True)
    eps0 = max(tot, key=tot.get)
    print(f"eps0 = {eps0}", flush=True)

    # 2. per gene, two presence sets
    for g in args.genes.split(","):
        path = WEB / f"{g}.json"
        doc = json.loads(path.read_text())
        ortho = np.zeros(T["n_leaves"], dtype=bool)
        ortho[doc.get("ortho") or []] = True
        ortho[T["species"].index("9606")] = True  # the query species (not in its own ortholog list)
        hom = ortho.copy()
        for row in doc["p"]:
            if row[0] >= 0:
                hom[row[0]] = True
        res = {"eps0": eps0}
        for name, pres in (("homologs", hom), ("orthologs", ortho)):
            ll, gg, l, d = fit(pres, eps0)
            r = posterior(pres, eps0, gg, l, d)
            res[name] = r
            n_loss = sum(p for _, p in r["loss"])
            strong = sorted(r["loss"], key=lambda x: -x[1])
            print(f"{g} {name}: {pres.sum()} species present; g={gg:.2g} l={l:.2g} delta={d:g}; "
                  f"root P={r['root']}; expected losses (P>=0.05) {n_loss:.1f}, "
                  f"{sum(1 for _, p in r['loss'] if p >= 0.5)} with P>=0.5; "
                  f"{sum(1 for _, p in r['missed'] if p >= 0.5)} absent species probably missed", flush=True)
            for nid, p in strong[:12]:
                print(f"    loss P={p:.2f}  node {nid} {T['names'].get(nid)}", flush=True)
            for tx in ("34690", "41427", "36166", "77166"):
                if tx in T["species"]:
                    li = T["species"].index(tx)
                    leaf_node = int(np.where(T["leaf_idx"] == li)[0][0])
                    pl = dict((n, p) for n, p in r["loss"]).get(leaf_node, 0)
                    pm = dict((n, p) for n, p in r["missed"]).get(li, 0)
                    print(f"    taxid {tx}: observed {'present' if pres[li] else 'absent'}, "
                          f"loss on own branch P={pl:.2f}, probably-missed P={pm:.2f}", flush=True)
        doc["prob"] = res
        path.write_text(json.dumps(doc, separators=(",", ":")))


if __name__ == "__main__":
    main()
