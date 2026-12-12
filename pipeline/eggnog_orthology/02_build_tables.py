#!/usr/bin/env python3
"""Pairwise-ortholog presence table for the EggNOG dataset.

Reads 01_extract.py's JSONL and writes cache_eggnog_ortho/table.tsv with the
same genes (rows, in order) and species (columns) as the orthogroup table
cache_eggnog_full/table.tsv, so both datasets share the species tree, layout
and gene order.

Gene-level rule (--rule):
  any  (default) a species is present if it holds a pairwise ortholog of the
       human protein in ANY of the gene's eggNOG families. Matches the
       ortholog counts on the eggNOG 7 website (SCAPER 559 vs 562 there).
  all  ortho_all_families: one protein must be an ortholog in every family.

Genes absent from the JSONL (no human protein mapped) get an all-zero row and
are listed in cache_eggnog_ortho/missing_genes.txt. A summary of species per
gene for both tables goes to cache_eggnog_ortho/ortho_vs_og.tsv.

Usage (repo root):
  python3 pipeline/eggnog_orthology/02_build_tables.py cache_eggnog_v7/orthology_all.jsonl
"""
import argparse
import json
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OG_DIR = ROOT / "cache_eggnog_full"
OUT_DIR = ROOT / "cache_eggnog_ortho"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("jsonl")
    ap.add_argument("--rule", choices=["any", "all"], default="any")
    args = ap.parse_args()

    calls = {}
    with open(args.jsonl) as fh:
        for line in fh:
            r = json.loads(line)
            if args.rule == "all":
                s = set(r.get("ortho_all_families") or [])
            else:
                s = set()
                for f in r["families"].values():
                    s.update(f["ortho"])
            # eggNOG lists the orthologs OF the human protein, so human itself is not among
            # them (only human in-paralogs are); the query species has the gene by definition
            calls[r["gene"]] = {str(t) for t in s} | {"9606"}
    print(f"{len(calls)} genes in {args.jsonl}")

    OUT_DIR.mkdir(exist_ok=True)
    src = OG_DIR / "table.tsv"
    tmp = OUT_DIR / "table.tsv.part"
    missing, outside, summary = [], 0, []
    with open(src) as fin, open(tmp, "w") as fout:
        header = fin.readline()
        fout.write(header)
        cols = header.rstrip("\n").split("\t")[1:]
        col_idx = {t: i for i, t in enumerate(cols)}
        for line in fin:
            gene, rest = line.rstrip("\n").split("\t", 1)
            og = np.array(rest.split("\t")) != "0"
            assert og.size == len(cols), gene
            row = np.zeros(len(cols), dtype=bool)
            s = calls.get(gene)
            if s is None:
                missing.append(gene)
            else:
                idx = [col_idx[t] for t in s if t in col_idx]
                row[idx] = True
                outside += int((row & ~og).sum())
            summary.append((gene, int(og.sum()), int(row.sum()), int((row & og).sum())))
            fout.write(gene + "\t" + "\t".join(np.where(row, "1", "0")) + "\n")
    tmp.replace(OUT_DIR / "table.tsv")
    shutil.copyfile(OG_DIR / "tree.newick", OUT_DIR / "tree.newick")
    (OUT_DIR / "missing_genes.txt").write_text("".join(g + "\n" for g in missing))
    with open(OUT_DIR / "ortho_vs_og.tsv", "w") as fh:
        fh.write("gene\tspecies_orthogroup\tspecies_ortholog\tspecies_both\n")
        for r in summary:
            fh.write("\t".join(map(str, r)) + "\n")
    og_tot = sum(r[1] for r in summary)
    or_tot = sum(r[2] for r in summary)
    print(f"Wrote {OUT_DIR / 'table.tsv'}: {len(summary)} genes x {len(cols)} species "
          f"(rule {args.rule}); presence calls orthogroup {og_tot:,}, ortholog {or_tot:,} "
          f"({or_tot / max(og_tot, 1):.1%}); ortholog calls outside the orthogroup table {outside:,}; "
          f"{len(missing)} genes without ortholog data (all-zero rows)")


if __name__ == "__main__":
    main()
