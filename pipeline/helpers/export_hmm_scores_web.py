#!/usr/bin/env python3
"""Per-gene HMM scores for eggnog.html's HMM filter control.

Reads data/hmm_scores/{panther,pfam}/<GENE>.tsv (05_hmm_scores.py) and writes
hmm_scores_eggnog/<GENE>.json (repo root):
  {"g": gene, "panther": model or null, "pfam": [domains] or null,
   "p": [[leaf_idx, prot_id, panther_E, pfam_any_E, pfam_all_E(, length, [[dom_i, from, to, iE], ...])], ...]}
  (length + domain hits when the Pfam scores carry coordinates; dom_i indexes "pfam")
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
CLANS_TSV = Path.home() / "cilia2027" / "cache_alignments" / "Pfam-A.clans.tsv.gz"


def read_clans():
    """Pfam model name -> (clan id or the model name itself, description)."""
    out = {}
    if CLANS_TSV.exists():
        import gzip
        with gzip.open(CLANS_TSV, "rt") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 5:
                    out[p[3]] = (p[2] or p[3], p[4])
    return out


CLANS = read_clans()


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
            row = [leaf_idx.get(pid.split(".")[0], -1), pid,
                   num(a.get("evalue")), num(b.get("e_any")), num(b.get("e_all"))]
            if "length" in b:  # domain architecture (05_hmm_scores.py with domain coordinates)
                arch = []
                for d in filter(None, b.get("domains", "").split(";")):
                    m, span, e = d.split(":")
                    lo, hi = span.split("-")
                    arch.append([int(m), int(lo), int(hi), num(e)])
                row += [int(b["length"]), arch]
            rows.append(row)
        doc = {"g": g,
               "panther": model if model and model != "none" else None,
               "pfam": doms.split(",") if doms and doms != "none" else None,
               "p": rows}
        if doc["pfam"]:
            # Pfam clan per domain model (domain ring colours alike models, e.g. C2H2 zinc fingers, as one)
            doc["pfam_clan"] = [CLANS.get(m, (m, ""))[0] for m in doc["pfam"]]
            doc["pfam_desc"] = [CLANS.get(m, ("", ""))[1] for m in doc["pfam"]]
        old = OUT / f"{fname}.json"
        if old.exists():  # keep fields other exporters added (e.g. "ortho" leaf lists)
            prev = json.loads(old.read_text())
            for k, v in prev.items():
                doc.setdefault(k, v)
        (OUT / f"{fname}.json").write_text(json.dumps(doc, separators=(",", ":")))
        print(f"{g}: {len(rows)} proteins, panther={doc['panther']}, pfam={doc['pfam']}")


if __name__ == "__main__":
    main()
