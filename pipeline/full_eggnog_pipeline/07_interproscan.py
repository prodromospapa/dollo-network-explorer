#!/usr/bin/env python3
"""InterProScan domain annotation of every eggNOG member of a gene, for the
domain-architecture ring in eggnog.html.

  fasta   write the members of --genes as one FASTA (unique protein ids)
  web     read InterProScan's TSV and add the features to
          hmm_scores_eggnog/<GENE>.json (export_hmm_scores_web.py output):
            "ipr_feats": [[label, kind], ...]       kind: domain | coil | disorder
            row[7] (per protein): [[feat_index, start, end, E-value or null], ...]
          Feature label: the InterPro entry name when the signature is integrated
          (so a Pfam, SMART and PROSITE hit on the same domain become one feature),
          else the signature's own name; Coils -> "Coiled coil", MobiDB-lite -> "Disorder".
          Overlapping hits of the same feature are merged.

Usage (repo root, inside a job):
  python3 pipeline/full_eggnog_pipeline/07_interproscan.py fasta --genes A,B --out members.fa
  python3 pipeline/full_eggnog_pipeline/07_interproscan.py web --genes A,B --tsv ips.tsv
"""
import argparse
import importlib.util
import json
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WEB = ROOT / "hmm_scores_eggnog"


def load05():
    spec = importlib.util.spec_from_file_location("s05", Path(__file__).with_name("05_hmm_scores.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cmd_fasta(args):
    s05 = load05()
    seen = set()
    n = 0
    with open(args.out, "w") as f:
        for g in args.genes.split(","):
            for pid, seq in s05.members(args.db or str(s05.DEFAULT_DB), g.strip()):
                if pid in seen:
                    continue
                seen.add(pid)
                seq = re.sub(r"[^A-Za-z]", "", seq).upper()  # InterProScan rejects '*' and gaps
                f.write(f">{pid}\n{seq}\n")
                n += 1
    print(f"{n} unique proteins -> {args.out}")


def cmd_web(args):
    feats = defaultdict(list)  # prot -> [(label, kind, start, end)]
    with open(args.tsv) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            prot, analysis, acc, desc, start, end = p[0], p[3], p[4], p[5], int(p[6]), int(p[7])
            ipr_name = p[12] if len(p) > 12 and p[12] not in ("", "-") else ""
            if analysis == "Coils":
                label, kind = "Coiled coil", "coil"
            elif analysis.startswith("MobiDB"):
                label, kind = "Disorder", "disorder"
            else:
                label, kind = (ipr_name or (desc if desc not in ("", "-") else acc)), "domain"
            try:  # column 9: E-value (Pfam, SMART, CDD, ...) or "-" (PROSITE patterns, Coils, MobiDB)
                ev = float(p[8])
            except ValueError:
                ev = None
            feats[prot].append((label, kind, start, end, ev))
    print(f"InterProScan features for {len(feats)} proteins")
    # Pfam families newer than InterProScan's Pfam (hmmsearch --domtblout of the current release)
    for dt in (args.extra_domtbl or []):
        n = 0
        with open(dt) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.split(None, 22)
                desc = p[22].strip() if len(p) > 22 else ""
                label = desc if desc and desc != "-" else p[3]
                feats[p[0]].append((label, "domain", int(p[19]), int(p[20]), float(p[12])))
                n += 1
        print(f"{dt}: {n} extra Pfam domain hits")

    for g in args.genes.split(","):
        g = g.strip()
        path = WEB / f"{g.replace('/', '_')}.json"
        doc = json.loads(path.read_text())
        index, labels = {}, []
        for row in doc["p"]:
            merged = defaultdict(list)
            for label, kind, a, b, ev in sorted(feats.get(row[1], []), key=lambda x: x[2]):
                spans = merged[(label, kind)]
                if spans and a <= spans[-1][1]:
                    spans[-1][1] = max(spans[-1][1], b)
                    if ev is not None and (spans[-1][2] is None or ev < spans[-1][2]):
                        spans[-1][2] = ev
                else:
                    spans.append([a, b, ev])
            out = []
            for (label, kind), spans in merged.items():
                if (label, kind) not in index:
                    index[(label, kind)] = len(labels)
                    labels.append([label, kind])
                out += [[index[(label, kind)], a, b, ev] for a, b, ev in spans]
            out.sort(key=lambda x: x[1])
            while len(row) < 7:
                row.append(None)
            if len(row) == 7:
                row.append(out)
            else:
                row[7] = out
        doc["ipr_feats"] = labels
        path.write_text(json.dumps(doc, separators=(",", ":")))
        n_annot = sum(1 for r in doc["p"] if r[7])
        print(f"{g}: {n_annot}/{len(doc['p'])} proteins annotated, {len(labels)} feature types")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("fasta")
    a.add_argument("--genes", required=True)
    a.add_argument("--out", required=True)
    a.add_argument("--db")
    b = sub.add_parser("web")
    b.add_argument("--genes", required=True)
    b.add_argument("--tsv", required=True)
    b.add_argument("--extra-domtbl", action="append", help="hmmsearch --domtblout of extra Pfam families (repeatable)")
    args = ap.parse_args()
    {"fasta": cmd_fasta, "web": cmd_web}[args.cmd](args)


if __name__ == "__main__":
    main()
