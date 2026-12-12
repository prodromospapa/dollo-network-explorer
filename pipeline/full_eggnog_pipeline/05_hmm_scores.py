#!/usr/bin/env python3
"""HMM scores for every eggNOG member of each gene, with NO threshold applied.

Replaces the fixed filter of 05_hmmsearch_filter_parallel.py (PANTHER, E < 1e-3,
only passing taxids kept). Here every protein's score is stored, so the filter
can be switched on/off and its threshold changed later in step 06 without
searching again.

Profiles (--profile):
  panther  the gene's PANTHER family HMM (gene_to_pthr.json), as the old step 05
  pfam     the Pfam-A domains of the gene's human (9606) member, found with
           hmmscan --cut_ga; every eggNOG member is then searched with those
           domain models. Per protein both the best (any) and the worst (all)
           domain E-value are stored, so step 06 can require any or all domains.

Output: one TSV per gene in --out-dir (resumable: genes with a file are skipped)
  prot_id  taxid  evalue  bitscore  [e_any  e_all  n_dom  n_req  length  domains]   (pfam only)
  domains = "model_index:env_from-env_to:i_evalue;..." (domain hits with i-E <= 1, by
  position; model_index into the header's domains= list), for the domain-architecture ring.
  evalue/bitscore = full-sequence values (pfam: of the best domain model).
  A protein hmmsearch did not report gets evalue "inf" (it is still an eggNOG
  member, so "filter off" keeps it). Genes without a profile get a header line
  "#no_profile" and evalue "nan" for every member; step 06 decides what to do.

Note on E-values: each gene is searched against its own members only, so the
database size (Z) differs per gene, exactly as in the old step 05. Pass -Z to
fix it (makes E-values comparable across genes); bit scores are stored too.

Usage (repo root, inside a job):
  python3 pipeline/full_eggnog_pipeline/05_hmm_scores.py --profile panther \
      --genes TTC5,SCAPER,CNOT11 --threads $NSLOTS
  python3 ... --gene-list genes.txt --chunk 3/30   # array task 3 of 30
"""
import argparse
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import zlib
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "pipeline" / "full_eggnog_pipeline" / "data"
DEFAULT_DB = DATA / "fastas.db"
PANTHER_HMM = next((ROOT / "junk" / "panther_eggnog_pipeline" / "hmms").rglob("binHmm.h3m"), None)
PFAM_HMM = Path.home() / "cilia2027" / "cache_alignments" / "Pfam-A.hmm"
BIN = Path.home() / "miniconda3" / "bin"


def hmm(tool):
    p = BIN / tool
    return str(p) if p.exists() else tool


def members(db, gene):
    conn = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    rows = conn.execute(
        "SELECT s.prot_id, s.seq FROM seqs s JOIN gene_map g ON s.prot_id = g.prot_id WHERE g.gene = ?",
        (gene,)).fetchall()
    conn.close()
    return [(pid, zlib.decompress(seq).decode()) for pid, seq in rows]


def write_fasta(path, recs):
    with open(path, "w") as f:
        for pid, seq in recs:
            f.write(f">{pid}\n{seq}\n")


def fetch_models(hmm_db, names, out):
    """hmmfetch each model into one file; returns the names fetched."""
    got = []
    with open(out, "w") as f:
        for n in names:
            r = subprocess.run([hmm("hmmfetch"), str(hmm_db), n], stdout=subprocess.PIPE,
                               stderr=subprocess.DEVNULL, text=True)
            if r.returncode == 0 and r.stdout.strip():
                f.write(r.stdout)
                got.append(n)
    return got


DOM_MAX_E = 1.0  # domain hits kept for the architecture view (independent E); the page thresholds further


def read_domtbl(domtbl, models):
    """Domain hits per protein: {prot_id: [(model_index, env_from, env_to, i_evalue), ...]} by position."""
    midx = {m: i for i, m in enumerate(models)}
    doms = {}
    with open(domtbl) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split()
            # domtblout: target acc tlen query acc qlen E score bias # of c-E i-E dscore dbias
            #            hmm_from hmm_to ali_from ali_to env_from env_to acc ...
            ie = float(p[12])
            if ie <= DOM_MAX_E and p[3] in midx:
                doms.setdefault(p[0], []).append((midx[p[3]], int(p[19]), int(p[20]), ie))
    for v in doms.values():
        v.sort(key=lambda d: d[1])
    return doms


def hmmsearch_tbl(models, fasta, tbl, z=None, domtbl=None):
    """Full-sequence hits: {(prot_id, model): (evalue, bitscore)}."""
    cmd = [hmm("hmmsearch"), "--cpu", "1", "--noali", "-E", "1000", "--tblout", tbl]
    if domtbl:
        cmd += ["--domtblout", domtbl]
    if z:
        cmd += ["-Z", str(z)]
    subprocess.run(cmd + [models, fasta], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    hits = {}
    with open(tbl) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split()
            # tblout: target, acc, query, acc, E-value, score, ...
            key = (p[0], p[2])
            e, s = float(p[4]), float(p[5])
            if key not in hits or e < hits[key][0]:
                hits[key] = (e, s)
    return hits


def pfam_domains(human_seq, tmp):
    """Pfam-A models (names) the human member hits at the gathering threshold."""
    fa = os.path.join(tmp, "human.fa")
    write_fasta(fa, [("human", human_seq)])
    tbl = os.path.join(tmp, "human.tbl")
    subprocess.run([hmm("hmmscan"), "--cpu", "1", "--cut_ga", "--noali", "--tblout", tbl, str(PFAM_HMM), fa],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    names = []
    with open(tbl) as f:
        for line in f:
            if not line.startswith("#"):
                n = line.split()[0]
                if n not in names:
                    names.append(n)
    return names


def human_reference(gene, recs, out_dir):
    """The gene's own human protein among its eggNOG members: (prot_id, seq) or None.

    A gene's member set can hold many human paralogs (SCAPER: 32 human proteins, mostly
    C2H2 zinc-finger proteins), so "the longest human member" can be another gene. Prefer
    the human member with the best bit score against the gene's PANTHER family (scores
    from 05_hmm_scores.py --profile panther, run first); fall back to the longest."""
    human = [(p, s) for p, s in recs if p.startswith("9606.")]
    if not human:
        return None
    pan = Path(out_dir).parent / "panther" / f"{gene.replace('/', '_')}.tsv"
    if pan.exists():
        bits = {}
        with open(pan) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if line.startswith("#") or p[0] == "prot_id" or not p[0].startswith("9606."):
                    continue
                try:
                    b = float(p[3])
                except ValueError:
                    continue
                if b == b:  # not nan
                    bits[p[0]] = b
        if bits:
            best = max(bits, key=bits.get)
            return next((p, s) for p, s in human if p == best)
    return max(human, key=lambda r: len(r[1]))


def score_gene(gene, args, gene_to_pthr):
    out = Path(args.out_dir) / f"{gene.replace('/', '_')}.tsv"
    recs = members(args.db, gene)
    tmp = tempfile.mkdtemp(prefix=f"hmm_{os.getpid()}_", dir=args.tmp)
    try:
        fa = os.path.join(tmp, "members.fa")
        write_fasta(fa, recs)
        models, header = [], ""
        if args.profile == "panther":
            pthr = gene_to_pthr.get(gene)
            if pthr:
                mf = os.path.join(tmp, "models.hmm")
                # same model choice as the old step 05
                models = fetch_models(PANTHER_HMM.with_suffix(""), [f"{pthr}.orig.30.pir"], mf) or \
                         fetch_models(PANTHER_HMM.with_suffix(""), [f"{pthr}.mag.pir"], mf)
            header = f"#profile=panther model={','.join(models) or 'none'}"
        else:
            human = human_reference(gene, recs, args.out_dir)
            if human:
                header_ref = f" ref={human[0]}"
                names = pfam_domains(human[1], tmp)
                if names:
                    models = fetch_models(PFAM_HMM, names, os.path.join(tmp, "models.hmm"))
            header = f"#profile=pfam domains={','.join(models) or 'none'}" + (header_ref if human else "")
        pf_cols = ["e_any", "e_all", "n_dom", "n_req", "length", "domains"]
        cols = ["prot_id", "taxid", "evalue", "bitscore"] + (pf_cols if args.profile == "pfam" else [])
        lines = []
        if not models:
            header += "\n#no_profile"
            for pid, seq in recs:
                lines.append([pid, pid.split(".")[0], "nan", "nan"] +
                             (["nan", "nan", "0", "0", str(len(seq)), ""] if args.profile == "pfam" else []))
        else:
            domtbl = os.path.join(tmp, "hits.domtbl") if args.profile == "pfam" else None
            hits = hmmsearch_tbl(os.path.join(tmp, "models.hmm"), fa, os.path.join(tmp, "hits.tbl"), args.z, domtbl)
            doms = read_domtbl(domtbl, models) if domtbl else {}
            for pid, seq in recs:
                per = [hits.get((pid, m)) for m in models]
                found = [h for h in per if h]
                best = min(found) if found else None
                row = [pid, pid.split(".")[0],
                       f"{best[0]:.3g}" if best else "inf", f"{best[1]:.1f}" if best else "nan"]
                if args.profile == "pfam":
                    e_all = max(h[0] for h in found) if len(found) == len(models) else float("inf")
                    row += [f"{best[0]:.3g}" if best else "inf", f"{e_all:.3g}", str(len(found)), str(len(models)),
                            str(len(seq)),
                            # model_index:env_from-env_to:i_evalue;... (models in header order)
                            ";".join(f"{m}:{a}-{b}:{e:.2g}" for m, a, b, e in doms.get(pid, []))]
                lines.append(row)
        part = out.with_suffix(".tsv.part")
        with open(part, "w") as f:
            f.write(header + "\n" + "\t".join(cols) + "\n")
            for r in lines:
                f.write("\t".join(r) + "\n")
        part.rename(out)  # atomic: a killed task never leaves a half file
        return gene, len(recs), len(models)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profile", choices=["panther", "pfam"], required=True)
    ap.add_argument("--genes", help="comma-separated gene names")
    ap.add_argument("--gene-list", help="file with one gene per line (default: all genes in the DB)")
    ap.add_argument("--chunk", help="i/n: only the i-th of n slices of the gene list (1-based, for array jobs)")
    ap.add_argument("--out-dir", help="default pipeline/full_eggnog_pipeline/data/hmm_scores/<profile>")
    ap.add_argument("--db", default=str(DEFAULT_DB))
    ap.add_argument("--threads", type=int, default=int(os.environ.get("NSLOTS", 1)))
    ap.add_argument("-Z", dest="z", type=float, default=None, help="fixed database size for E-values")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", "/tmp"))
    args = ap.parse_args()
    args.out_dir = args.out_dir or str(DATA / "hmm_scores" / args.profile)
    Path(args.out_dir).mkdir(parents=True, exist_ok=True)

    if args.genes:
        genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    elif args.gene_list:
        genes = [l.strip() for l in open(args.gene_list) if l.strip()]
    else:
        conn = sqlite3.connect(f"file:{args.db}?mode=ro", uri=True)
        genes = sorted(r[0] for r in conn.execute("SELECT DISTINCT gene FROM gene_map"))
        conn.close()
    if args.chunk:
        i, n = map(int, args.chunk.split("/"))
        genes = genes[i - 1::n]  # interleaved: big and small genes spread over tasks
    todo = [g for g in genes if not (Path(args.out_dir) / f"{g.replace('/', '_')}.tsv").exists()]
    print(f"{args.profile}: {len(genes)} genes, {len(todo)} to score, {args.threads} threads", flush=True)

    gene_to_pthr = json.load(open(DATA / "gene_to_pthr.json"))
    failed = 0
    with ThreadPoolExecutor(max_workers=max(1, args.threads)) as ex:
        futs = {ex.submit(score_gene, g, args, gene_to_pthr): g for g in todo}
        for k, f in enumerate(as_completed(futs), 1):
            try:
                g, n, m = f.result()
                print(f"[{k}/{len(todo)}] {g}: {n} members, {m} model(s)", flush=True)
            except Exception as e:  # keep going; rerun picks up what is missing
                failed += 1
                print(f"[{k}/{len(todo)}] {futs[f]} FAILED: {e}", file=sys.stderr, flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
