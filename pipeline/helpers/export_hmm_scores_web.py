#!/usr/bin/env python3
"""Per-gene HMM scores for eggnog.html's HMM filter control.

Reads data/hmm_scores/{panther,pfam}/<GENE>.tsv (05_hmm_scores.py) and writes
hmm_scores_eggnog/<GENE>.json (repo root):
  {"g": gene, "panther": model or null, "pfam": [domains] or null,
   "p": [[leaf_idx, prot_id, panther_E, pfam_any_E, pfam_all_E], ...]}
leaf_idx = position in tree_layout_eggnog.json leaf_species (-1 = not on the tree);
E = null when hmmsearch did not report the protein (or no scores for that profile).

Usage (repo root): python3 pipeline/helpers/export_hmm_scores_web.py [--genes A,B]
"""
import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCORES = ROOT / "pipeline" / "full_eggnog_pipeline" / "data" / "hmm_scores"
OUT = ROOT / "hmm_scores_eggnog"


def read(path):
    meta, rows = {}, {}
    if not path.exists():
        return None, rows
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                for kv in line[1:].split():
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        meta[k] = v
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] == "prot_id":
                cols = p
                continue
            rows[p[0]] = dict(zip(cols, p))
    return meta, rows


def num(v):
    if v is None:
        return None
    x = float(v)
    return None if (math.isnan(x) or math.isinf(x)) else float(f"{x:.3g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes")
    args = ap.parse_args()
    leaves = json.loads((ROOT / "tree_layout_eggnog.json").read_text())["leaf_species"]
    leaf_idx = {str(s): i for i, s in enumerate(leaves)}
    if args.genes:
        genes = [g.strip() for g in args.genes.split(",")]
    else:
        genes = sorted({p.stem for d in ("panther", "pfam") for p in (SCORES / d).glob("*.tsv")})
    OUT.mkdir(exist_ok=True)
    for g in genes:
        fname = g.replace("/", "_")
        pm, pan = read(SCORES / "panther" / f"{fname}.tsv")
        fm, pf = read(SCORES / "pfam" / f"{fname}.tsv")
        model = pm.get("model") if pm else None
        doms = fm.get("domains") if fm else None
        rows = []
        for pid in sorted(set(pan) | set(pf)):
            a, b = pan.get(pid, {}), pf.get(pid, {})
            rows.append([leaf_idx.get(pid.split(".")[0], -1), pid,
                         num(a.get("evalue")), num(b.get("e_any")), num(b.get("e_all"))])
        doc = {"g": g,
               "panther": model if model and model != "none" else None,
               "pfam": doms.split(",") if doms and doms != "none" else None,
               "p": rows}
        (OUT / f"{fname}.json").write_text(json.dumps(doc, separators=(",", ":")))
        print(f"{g}: {len(rows)} proteins, panther={doc['panther']}, pfam={doc['pfam']}")


if __name__ == "__main__":
    main()
