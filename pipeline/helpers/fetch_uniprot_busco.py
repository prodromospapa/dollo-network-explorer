#!/usr/bin/env python3
"""Fetch UniProt's precomputed BUSCO scores for the eukaryotes in the EggNOG tree.

UniProt runs BUSCO on every proteome it hosts (against the most specific
OrthoDB lineage for that species, so scores are not on one common scale).
eggNOG 6 took its eukaryotic proteomes from Ensembl / UniProt reference
proteomes but did not filter them on completeness, so these scores are the
cheapest way to flag broken proteomes.

UniProt's *current* proteome can differ from the one eggNOG froze in 2022
(e.g. Parus major: 13 proteins in UniProt today vs 15,003 in eggNOG). The
protein count of both is written out so such cases can be spotted; see
merge_busco_scores.py, which replaces them with our own BUSCO run.

Output columns: taxid, name, kingdom, phylum, upid, proteome_type,
uniprot_proteins, busco_C, busco_S, busco_D, busco_F, busco_M, busco_n, lineage

Usage (repo root):
    python3 pipeline/helpers/fetch_uniprot_busco.py [tree_layout_eggnog.json] [out.tsv]
"""
import csv
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "tree_layout_eggnog.json"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "data" / "busco" / "eggnog_uniprot_busco.tsv"
API = "https://rest.uniprot.org/proteomes/stream?"
BATCH = 40
# Prefer the proteome UniProt itself vouches for.
TYPE_RANK = {"Reference and representative proteome": 0, "Reference proteome": 0,
             "Representative proteome": 1, "Non Reference proteome": 2,
             "Redundant proteome": 3, "Excluded": 4}


def fetch(taxids):
    q = " OR ".join(f"organism_id:{t}" for t in taxids)
    url = API + urllib.parse.urlencode({"query": q, "format": "json",
                                        "fields": "upid,busco,organism_id,protein_count"})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)["results"]
        except Exception as e:  # 429 / transient network errors
            wait = 5 * (attempt + 1)
            print(f"  retry in {wait}s ({e})", file=sys.stderr)
            time.sleep(wait)
    raise SystemExit(f"UniProt query failed for {taxids[:3]}...")


def main():
    layout = json.loads(LAYOUT.read_text())
    euk = {x["sp"]: x for x in layout["leaf_taxonomies"] if x["domain"] == "Eukaryota"}
    best = {}
    ids = list(euk)
    for i in range(0, len(ids), BATCH):
        for p in fetch(ids[i:i + BATCH]):
            t = str(p.get("taxonomy", {}).get("taxonId"))
            b = p.get("proteomeCompletenessReport", {}).get("buscoReport")
            if t not in euk or not b or not b.get("total"):
                continue
            key = (TYPE_RANK.get(p.get("proteomeType"), 5), -b["complete"])
            if t not in best or key < best[t][0]:
                best[t] = (key, p, b)
        time.sleep(1)
        print(f"  {min(i + BATCH, len(ids))}/{len(ids)}", file=sys.stderr)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    cols = ["taxid", "name", "kingdom", "phylum", "upid", "proteome_type", "uniprot_proteins",
            "busco_C", "busco_S", "busco_D", "busco_F", "busco_M", "busco_n", "lineage"]
    pct = lambda k, b: round(100.0 * b[k] / b["total"], 1)
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for t, x in euk.items():
            row = [t, x["sci_name"], x["kingdom"], x["phylum"]]
            if t in best:
                _, p, b = best[t]
                row += [p["id"], p.get("proteomeType", ""), p.get("proteinCount", ""),
                        pct("complete", b), pct("completeSingle", b), pct("completeDuplicated", b),
                        pct("fragmented", b), pct("missing", b), b["total"],
                        b.get("lineageDb", "").split(" ")[0]]
            else:
                row += [""] * (len(cols) - 4)
            w.writerow(row)
    print(f"Wrote {OUT}: {len(best)}/{len(euk)} eukaryotes with a UniProt BUSCO score")


if __name__ == "__main__":
    main()
