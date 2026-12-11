#!/usr/bin/env python3
"""Pick one BUSCO score per EggNOG eukaryote and write the files the pipeline and page use.

Sources, in order of preference:
  1. Our BUSCO run (eukaryota_odb10) on the eggNOG proteome itself
     (run_busco_eggnog.sh): exact proteome, one scale for every species,
     the same lineage set TCS was selected with.
  2. UniProt's precomputed BUSCO (fetch_uniprot_busco.py), only if (1) is
     missing AND UniProt's proteome is the same size as eggNOG's (protein
     counts within --max-ratio). Its lineage set is species-specific, so the
     number is on a different scale; the source column says so.
  3. Otherwise no score: the species is never filtered.

Outputs:
  data/busco/eggnog_busco.tsv  one row per eukaryote; uniprot_C kept alongside for comparison
  busco_eggnog.json            {taxid: [C, F, M, lineage, source, phylum median C or null]} for eggnog.html

Usage (repo root):
    python3 pipeline/helpers/merge_busco_scores.py [--max-ratio 1.25]
"""
import argparse
import csv
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BDIR = ROOT / "data" / "busco"
MIN_PHYLUM = 3  # phyla with fewer scored species get no median (never filtered in relative mode)
SCORE_COLS = ("busco_C", "busco_S", "busco_D", "busco_F", "busco_M", "busco_n", "lineage")


def own_scores(run_dir):
    """taxid -> scores from BUSCO 5 short_summary.*.json files in run_dir/<taxid>/."""
    out = {}
    for f in run_dir.glob("*/short_summary.*.json"):
        d = json.loads(f.read_text())
        r = d["results"]
        n = int(r["n_markers"])
        pct = lambda k: round(100.0 * int(r[k]) / n, 1)
        out[f.parent.name] = {
            "busco_C": pct("Complete BUSCOs"), "busco_S": pct("Single copy BUSCOs"),
            "busco_D": pct("Multi copy BUSCOs"), "busco_F": pct("Fragmented BUSCOs"),
            "busco_M": pct("Missing BUSCOs"), "busco_n": n,
            "lineage": d["lineage_dataset"]["name"],
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-ratio", type=float, default=1.25,
                    help="Max ratio of UniProt to eggNOG protein counts for the UniProt fallback")
    args = ap.parse_args()

    counts = {}
    with open(BDIR / "eggnog_protein_counts.tsv") as fh:
        for line in fh:
            t, n = line.split()
            counts[t] = int(n)
    own = own_scores(BDIR / "runs")

    rows = []
    with open(BDIR / "eggnog_uniprot_busco.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            t = r["taxid"]
            r["eggnog_proteins"] = counts.get(t, "")
            r["uniprot_C"], r["uniprot_lineage"] = r["busco_C"], r["lineage"]
            up, eg = r["uniprot_proteins"], counts.get(t)
            same_size = bool(r["busco_C"] and up and eg) and \
                max(int(up), eg) / max(1, min(int(up), eg)) <= args.max_ratio
            if t in own:
                r.update(own[t])
                r["source"] = "eggnog_busco"
            elif same_size:
                r["source"] = "uniprot"
            else:
                for k in SCORE_COLS:
                    r[k] = ""
                r["source"] = ""
            rows.append(r)

    cols = ["taxid", "name", "kingdom", "phylum", "source", *SCORE_COLS, "eggnog_proteins",
            "uniprot_C", "uniprot_lineage", "upid", "proteome_type", "uniprot_proteins"]
    # Median completeness of each phylum (>= MIN_PHYLUM scored species): lets the filter
    # tell a broken proteome (far below its relatives) from a lineage that really lost
    # "universal" genes (Microsporidia, Apicomplexa, Giardia... score low as a whole).
    by_phylum = {}
    for r in rows:
        if r["busco_C"] != "":
            by_phylum.setdefault(r["phylum"], []).append(float(r["busco_C"]))
    med = {p: round(statistics.median(v), 1) for p, v in by_phylum.items() if len(v) >= MIN_PHYLUM}
    for r in rows:
        r["phylum_median_C"] = med.get(r["phylum"], "")
    with open(BDIR / "eggnog_busco.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols + ["phylum_median_C"], delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    label = {"eggnog_busco": "eggNOG proteome", "uniprot": "UniProt"}
    page = {r["taxid"]: [float(r["busco_C"]), float(r["busco_F"]), float(r["busco_M"]),
                         r["lineage"], label[r["source"]], med.get(r["phylum"])]
            for r in rows if r["busco_C"] != ""}
    (ROOT / "busco_eggnog.json").write_text(json.dumps(page, separators=(",", ":")))

    by = {}
    for r in rows:
        by[r["source"] or "no score"] = by.get(r["source"] or "no score", 0) + 1
    print(f"{len(rows)} eukaryotes: " + ", ".join(f"{k} {v}" for k, v in sorted(by.items())))


if __name__ == "__main__":
    main()
