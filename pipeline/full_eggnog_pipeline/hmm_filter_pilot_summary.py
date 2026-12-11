#!/usr/bin/env python3
"""Compare HMM filter settings for a few genes (pilot before the full rerun).

For every gene and setting: species with the gene, eukaryotes with it, and
Dollo losses (COUNT, same parameters as the full pipeline). Plus one row per
species and gene with all scores, to see exactly who a setting drops.

Usage (repo root, inside a job, after 05_hmm_scores.py for both profiles):
  python3 pipeline/full_eggnog_pipeline/hmm_filter_pilot_summary.py \
      --genes TTC5,SCAPER,CNOT11 --out-dir results/hmm_filter_pilot_YYYYMMDD
"""
import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SCORES = ROOT / "pipeline" / "full_eggnog_pipeline" / "data" / "hmm_scores"
sys.path.insert(0, str(ROOT / "pipeline" / "helpers"))
from count_bits import load_npz  # noqa: E402

SETTINGS = [  # (label, 06 arguments)
    ("off", ["--hmm-filter", "off"]),
    ("panther_1e-3 (old filter)", ["--hmm-filter", "on", "--profile", "panther", "--evalue", "1e-3"]),
    ("panther_1e-1", ["--hmm-filter", "on", "--profile", "panther", "--evalue", "1e-1"]),
    ("panther_1e-10", ["--hmm-filter", "on", "--profile", "panther", "--evalue", "1e-10"]),
    ("pfam_all_1e-3", ["--hmm-filter", "on", "--profile", "pfam", "--pfam-require", "all", "--evalue", "1e-3"]),
    ("pfam_any_1e-3", ["--hmm-filter", "on", "--profile", "pfam", "--pfam-require", "any", "--evalue", "1e-3"]),
]


def read(path):
    meta, rows = [], {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                meta.append(line[1:].strip())
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] == "prot_id":
                cols = p
                continue
            rows.setdefault(p[1], []).append(dict(zip(cols, p)))
    return meta, rows


def best(rows, key):
    vals = [float(r[key]) for r in rows if key in r and not math.isnan(float(r[key]))]
    return min(vals) if vals else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    genes = [g.strip() for g in args.genes.split(",")]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    layout = json.loads((ROOT / "tree_layout_eggnog.json").read_text())
    tax = {t["sp"]: t for t in layout["leaf_taxonomies"]}

    # per-setting matrices + COUNT
    summary = []
    for label, opts in SETTINGS:
        d = out / "work" / label.split()[0]
        subprocess.run([sys.executable, str(ROOT / "pipeline/full_eggnog_pipeline/06_build_matrix_from_scores.py"),
                        *opts, "--genes", ",".join(genes), "--out-dir", str(d)], check=True)
        env = dict(os.environ, COUNT_CHUNKS="1", COUNT_WORKERS="1")
        subprocess.run([sys.executable, str(ROOT / "pipeline/helpers/parallel_count.py"),
                        str(d / "table.tsv"), str(d / "tree.newick"), str(d / "history.npz")],
                       check=True, env=env, cwd=ROOT)
        g_hist, _, bits = load_npz(str(d / "history.npz"))
        losses = {g: int(np.unpackbits(bits["loss"][i]).sum()) for i, g in enumerate(g_hist)}
        with open(d / "table.tsv") as f:
            header = next(f).rstrip("\n").split("\t")[1:]
            pres = {p[0]: {sp for sp, v in zip(header, p[1:]) if v == "1"}
                    for p in (l.rstrip("\n").split("\t") for l in f)}
        for g in genes:
            sp = pres.get(g, set())
            summary.append([g, label, len(sp), sum(tax.get(s, {}).get("domain") == "Eukaryota" for s in sp),
                            losses.get(g, "")])

    with open(out / "summary.tsv", "w") as f:
        f.write("gene\tsetting\tspecies_present\teukaryotes_present\tdollo_losses\n")
        for r in summary:
            f.write("\t".join(map(str, r)) + "\n")

    # per-species detail
    with open(out / "species_scores.tsv", "w") as f:
        f.write("gene\ttaxid\tsci_name\tdomain\tkingdom\tphylum\tclass\tn_members\t"
                "panther_best_E\tpfam_best_any_E\tpfam_best_all_E\tpfam_domains_hit\n")
        for g in genes:
            _, pan = read(SCORES / "panther" / f"{g}.tsv")
            pmeta, pf = read(SCORES / "pfam" / f"{g}.tsv")
            for sp in sorted(pan, key=lambda s: (tax.get(s, {}).get("domain", "~"), tax.get(s, {}).get("phylum", ""), s)):
                t = tax.get(sp, {})
                pr = pf.get(sp, [])
                ndom = max((int(r["n_dom"]) for r in pr), default=0)
                nreq = pr[0]["n_req"] if pr else "0"
                f.write("\t".join(map(str, [g, sp, t.get("sci_name", ""), t.get("domain", ""), t.get("kingdom", ""),
                                            t.get("phylum", ""), t.get("class", ""), len(pan[sp]),
                                            f"{best(pan[sp], 'evalue'):.3g}", f"{best(pr, 'e_any'):.3g}",
                                            f"{best(pr, 'e_all'):.3g}", f"{ndom}/{nreq}"])) + "\n")
    with open(out / "profiles.txt", "w") as f:
        for g in genes:
            for prof in ("panther", "pfam"):
                meta, _ = read(SCORES / prof / f"{g}.tsv")
                f.write(f"{g}\t{prof}\t{' '.join(meta)}\n")
    print(open(out / "summary.tsv").read())


if __name__ == "__main__":
    main()
