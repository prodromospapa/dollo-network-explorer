#!/usr/bin/env python3
"""Presence/absence matrix (COUNT input) from the per-gene HMM scores of step 05.

This is where the HMM filter is switched on or off:

  --hmm-filter off           a species has the gene if it has ANY eggNOG member
  --hmm-filter on            ... and at least one member passes the profile:
      --profile panther|pfam   which scores (05_hmm_scores.py --profile ...)
      --evalue 1e-3            full-sequence E-value cutoff (pass: E <= cutoff)
      --pfam-require all|any   pfam: every domain of the human member must hit
                               (all) or one is enough (any)
      --no-profile keep|drop   genes without a profile (no PANTHER family / no
                               Pfam domain): keep unfiltered, or drop the gene
                               (old step 05 dropped them)

Writes <out-dir>/table.tsv, <out-dir>/tree.newick and <out-dir>/filter.json
(the settings, so every dataset records how it was made).

Usage (repo root):
  python3 pipeline/full_eggnog_pipeline/06_build_matrix_from_scores.py \
      --hmm-filter on --profile panther --evalue 1e-3 --out-dir cache_eggnog_hmm_panther_1e-3
"""
import argparse
import json
import math
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "pipeline" / "full_eggnog_pipeline" / "data"


def read_scores(path, args):
    """-> (set of passing taxids, n members, had_profile)."""
    passed, n, has_profile = set(), 0, True
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                if line.startswith("#no_profile"):
                    has_profile = False
                continue
            if line.startswith("prot_id"):
                cols = line.rstrip("\n").split("\t")
                ix = cols.index("e_all" if (args.profile == "pfam" and args.pfam_require == "all") else "evalue")
                continue
            p = line.rstrip("\n").split("\t")
            n += 1
            if args.hmm_filter == "off" or not has_profile:
                passed.add(p[1])
            else:
                e = float(p[ix])
                if not math.isnan(e) and e <= args.evalue:
                    passed.add(p[1])
    return passed, n, has_profile


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hmm-filter", choices=["on", "off"], required=True)
    ap.add_argument("--profile", choices=["panther", "pfam"], default="panther")
    ap.add_argument("--evalue", type=float, default=1e-3)
    ap.add_argument("--pfam-require", choices=["all", "any"], default="all")
    ap.add_argument("--no-profile", choices=["keep", "drop"], default="keep")
    ap.add_argument("--scores-dir", help="default data/hmm_scores/<profile>")
    ap.add_argument("--genes", help="comma-separated subset (default: every gene with a scores file)")
    ap.add_argument("--tree", default=str(ROOT / "data" / "eggnog_dataset" / "eggnog_tree.newick"))
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    scores_dir = Path(args.scores_dir or DATA / "hmm_scores" / args.profile)
    if args.genes:
        files = [scores_dir / f"{g.strip().replace('/', '_')}.tsv" for g in args.genes.split(",")]
        missing = [str(f) for f in files if not f.exists()]
        if missing:
            sys.exit(f"No scores for: {', '.join(missing)} (run 05_hmm_scores.py first)")
    else:
        files = sorted(scores_dir.glob("*.tsv"))
    if not files:
        sys.exit(f"No scores in {scores_dir}")

    from ete3 import Tree
    tree = Tree(args.tree, format=1)
    species = [leaf.name for leaf in tree.get_leaves()]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    tree.write(format=1, outfile=str(out / "tree.newick"))

    n_rows = n_noprof = n_dropped = n_empty = 0
    with open(out / "table.tsv", "w") as f:
        f.write("\t".join(["Family"] + species) + "\n")
        for path in files:
            gene = path.stem
            passed, n, has_profile = read_scores(path, args)
            if not has_profile:
                n_noprof += 1
                if args.hmm_filter == "on" and args.no_profile == "drop":
                    n_dropped += 1
                    continue
            if not passed:
                n_empty += 1
                continue
            f.write("\t".join([gene] + ["1" if sp in passed else "0" for sp in species]) + "\n")
            n_rows += 1

    settings = {k: getattr(args, k) for k in ("hmm_filter", "profile", "evalue", "pfam_require", "no_profile")}
    if args.hmm_filter == "off":
        settings = {"hmm_filter": "off"}
    settings.update(genes=n_rows, species=len(species), genes_without_profile=n_noprof,
                    dropped_no_profile=n_dropped, dropped_empty=n_empty, scores_dir=str(scores_dir))
    (out / "filter.json").write_text(json.dumps(settings, indent=1) + "\n")
    print(f"{out}/table.tsv: {n_rows} genes x {len(species)} species  {settings}")


if __name__ == "__main__":
    main()
