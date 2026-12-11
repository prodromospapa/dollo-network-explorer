#!/usr/bin/env python3
"""Build a BUSCO-filtered variant of the EggNOG dataset.

A species whose proteome is incomplete "misses" genes it really has. Its
absence calls are therefore not trusted for eukaryotes with BUSCO
completeness (eukaryota_odb10, data/busco/eggnog_busco.tsv) below --busco-min
AND more than --phylum-margin points below the median of its phylum. The
second condition keeps lineages that score low as a whole because they
really lost "universal" genes (all 18 Microsporidia score 15-30%,
Apicomplexa ~50%, Giardia 24%); phyla with < 3 scored species are never
filtered. --phylum-margin -1 turns it off (plain cutoff).

  * Dollo loss Jaccard (Leiden modules, per-gene loss counts): the terminal
    branch loss bit of each such species is cleared for every gene. The
    species stays on the tree, so losses on internal branches (shared by a
    whole clade, hence not explained by one bad proteome) still count.
  * Presence Jaccard (network partners shown in eggnog.html, see
    build_presence_partners.py): the species' columns are left out.

Species without a BUSCO score (all prokaryotes, a few eukaryotes) are kept.
Everything else is built exactly as for the unmasked dataset:

  cache_<name>/jaccard_matrix.npy, jaccard_genes.tsv, loss_counts.npy  (loss Jaccard)
  data/<name>_dataset/leiden_clusters.tsv, leiden_summary.tsv, masked_species.tsv
  network_partners_<name>.bin, data_<name>.json        (repo root, read by eggnog.html)

The tree files (tree_layout/presence/events_eggnog.*) are shared with the
unmasked dataset; eggnog.html applies the same mask to the loss events
in the browser. Gene order (data_<name>.json "names") is that of
data_eggnog.json, so those files keep lining up.

--busco-min 0 masks nothing and reproduces network_partners_eggnog.bin
byte for byte (regression check).

Usage (repo root):
    python3 pipeline/helpers/build_eggnog_busco_dataset.py --busco-min 80
"""
import argparse
import csv
import importlib.util
import json
import math
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from count_bits import load_npz, unpack  # noqa: E402

TOP_K, PARTNER_FLOOR = 500, 0.08  # as build_presence_partners.py


def load_n6():
    spec = importlib.util.spec_from_file_location("n6", ROOT / "pipeline" / "N6_build_html_explorer.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def jaccard(M):
    """Row-wise Jaccard of a 0/1 float32 matrix (in place, low memory)."""
    J = M @ M.T
    s = M.sum(axis=1)
    union = s[:, None] + s[None, :] - J
    with np.errstate(divide="ignore", invalid="ignore"):
        J /= union
    del union
    J[~np.isfinite(J)] = 0.0
    return J, s


def masked_species(busco_tsv, cutoff, margin, leaves):
    """Same rule as buscoHidden() in eggnog.html."""
    rows = {}
    with open(busco_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["busco_C"] == "" or r["taxid"] not in leaves:
                continue
            c = float(r["busco_C"])
            if c >= cutoff:
                continue
            if margin >= 0:
                med = r.get("phylum_median_C", "")
                if med == "" or c >= float(med) - margin:
                    continue
            rows[r["taxid"]] = r
    return sorted(rows.values(), key=lambda r: float(r["busco_C"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--busco-min", type=float, required=True, help="Filter species with BUSCO C%% below this")
    ap.add_argument("--phylum-margin", type=float, default=15,
                    help="Also require C below its phylum median minus this (-1 = plain cutoff)")
    ap.add_argument("--busco-tsv", default=str(ROOT / "data" / "busco" / "eggnog_busco.tsv"))
    ap.add_argument("--name", default=None, help="Dataset name (default <base>_busco<min>)")
    ap.add_argument("--base", default="eggnog",
                    help="Unmasked dataset to start from: eggnog (orthogroup homologs, "
                         "cache_eggnog_full) or eggnog_ortho (pairwise orthologs, cache_eggnog_ortho). "
                         "Its history_bits.npz and tree_presence_<base>.bin are used.")
    ap.add_argument("--skip-leiden", action="store_true")
    args = ap.parse_args()
    name = args.name or f"{args.base}_busco{args.busco_min:g}"
    base_cache = ROOT / ("cache_eggnog_full" if args.base == "eggnog" else f"cache_{args.base}")
    cache = ROOT / f"cache_{name}"
    ddir = ROOT / "data" / f"{name}_dataset"
    cache.mkdir(exist_ok=True)
    ddir.mkdir(parents=True, exist_ok=True)

    layout = json.loads((ROOT / "tree_layout_eggnog.json").read_text())
    leaves = {nd["sp"]: nd for nd in layout["nodes"] if nd["leaf"]}
    masked = masked_species(args.busco_tsv, args.busco_min, args.phylum_margin, leaves)
    with open(ddir / "masked_species.tsv", "w") as fh:
        fh.write("taxid\tname\tkingdom\tphylum\tbusco_C\tphylum_median_C\n")
        for r in masked:
            fh.write(f"{r['taxid']}\t{r['name']}\t{r['kingdom']}\t{r['phylum']}\t{r['busco_C']}\t{r.get('phylum_median_C', '')}\n")
    rule = f" and > {args.phylum_margin:g} below their phylum median" if args.phylum_margin >= 0 else ""
    print(f"Filtering {len(masked)} species with BUSCO < {args.busco_min:g}%{rule}")

    # ---- Dollo loss Jaccard with the masked terminal branches cleared ----
    hist_genes, n_nodes, bits = load_npz(str(base_cache / "history_bits.npz"))
    order = sorted(range(len(hist_genes)), key=hist_genes.__getitem__)
    genes = [hist_genes[i] for i in order]
    L = unpack(bits["loss"], n_nodes)[order]
    cols = [leaves[r["taxid"]]["ci"] for r in masked]
    removed, total = int(L[:, cols].sum()), int(L.sum())
    L[:, cols] = False
    print(f"  removed {removed:,} of {total:,} Dollo losses ({removed / total:.1%})")
    M = L.astype(np.float32)
    del L
    J, loss_counts = jaccard(M)
    del M
    np.save(cache / "jaccard_matrix.npy", J)
    np.save(cache / "loss_counts.npy", loss_counts)
    with open(cache / "jaccard_genes.tsv", "w") as fh:
        fh.write("idx\tfid\tname\n")
        for i, g in enumerate(genes):
            fh.write(f"{i}\t{g}\t{g}\n")
    del J

    if not args.skip_leiden:
        subprocess.run([sys.executable, str(ROOT / "pipeline" / "N5_leiden_cluster.py"),
                        "--matrix", str(cache / "jaccard_matrix.npy"),
                        "--index", str(cache / "jaccard_genes.tsv"),
                        "--loss-counts", str(cache / "loss_counts.npy"),
                        "--out-dir", str(ddir)], check=True)

    # ---- Presence Jaccard without the masked species (network partners) ----
    base = json.loads((ROOT / "data_eggnog.json").read_text())
    names = base["names"]
    raw = (ROOT / f"tree_presence_{args.base}.bin").read_bytes()
    assert raw[:4] == b"DLTP"
    n_genes, n_leaves = struct.unpack("<IH", raw[4:10])
    assert n_genes == len(names)
    packed = np.frombuffer(raw, dtype=np.uint8, offset=10).reshape(n_genes, math.ceil(n_leaves / 8))
    keep = np.ones(n_leaves, dtype=bool)
    keep[[leaves[r["taxid"]]["leaf_idx"] for r in masked]] = False
    P = np.unpackbits(packed, axis=1, count=n_leaves, bitorder="little")[:, keep].astype(np.float32)
    print(f"  presence Jaccard over {int(keep.sum())} of {n_leaves} species")
    PJ, _ = jaccard(P)
    del P
    gi = {g: i for i, g in enumerate(genes)}
    losses = np.array([loss_counts[gi[g]] for g in names])
    name_to_id = {g: i for i, g in enumerate(names)}
    bin_path = ROOT / f"network_partners_{name}.bin"
    load_n6().generate_partners_binary(bin_path, PJ, names, name_to_id, name_to_id,
                                       dict(enumerate(names)), losses, TOP_K, PARTNER_FLOOR)
    del PJ

    # ---- data_<name>.json ----
    clusters = {}
    lc = ddir / "leiden_clusters.tsv"
    if lc.exists() and not args.skip_leiden:
        with open(lc) as fh:
            next(fh)
            for line in fh:
                g, cid = line.rstrip("\n").split("\t")[:2]
                if g in name_to_id:
                    clusters.setdefault(int(cid), []).append(g)
    sorted_cids = sorted(clusters, key=lambda c: len(clusters[c]), reverse=True)
    n6 = load_n6()
    colors = {c: n6.hsl_to_hex((i * 360.0 / max(1, len(sorted_cids)) + 15.0) % 360.0, 75, 60)
              for i, c in enumerate(sorted_cids)}
    blob = dict(base)
    blob.update({
        "clusters": clusters,
        "cluster_names": {c: f"Cluster {c}" for c in clusters},
        "cluster_colors": colors,
        "busco_min": args.busco_min,
        "busco_phylum_margin": args.phylum_margin,
        "busco_filtered": [r["taxid"] for r in masked],
        "members": "orthologs" if args.base == "eggnog_ortho" else "homologs",
    })
    out = ROOT / f"data_{name}.json"
    out.write_text(json.dumps(blob, separators=(",", ":")))
    print(f"Wrote {out.name} ({len(clusters)} clusters) and {bin_path.name}")


if __name__ == "__main__":
    main()
