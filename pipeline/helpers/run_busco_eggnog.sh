#!/usr/bin/env bash
# ==============================================================================
# BUSCO on the eggNOG eukaryotic proteomes themselves.
#
# UniProt's precomputed scores (fetch_uniprot_busco.py) are on a different
# OrthoDB lineage per species and on UniProt's *current* proteome, which for
# ~1/4 of the species is not the one eggNOG 6 used. This runs BUSCO 5 in
# protein mode with eukaryota_odb10 (the yardstick TCS was selected with) on
# the exact proteomes in data/e7.proteins.fa.gz, so every species is scored
# on one scale.
#
#   1. one FASTA per eukaryotic taxid  -> data/busco/proteomes/<taxid>.fa
#   2. busco -m proteins per taxid     -> data/busco/runs/<taxid>/short_summary.*.json
#
# Then: python3 pipeline/helpers/merge_busco_scores.py
#
# Usage (repo root): bash pipeline/helpers/run_busco_eggnog.sh [parallel_jobs=32] [cpus_per_job=4]
# ==============================================================================
set -euo pipefail

JOBS="${1:-32}"
CPUS="${2:-4}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
BDIR="$ROOT/data/busco"
BUSCO_ENV="${BUSCO_ENV:-$HOME/miniconda3/envs/busco}"
export PATH="$BUSCO_ENV/bin:$PATH"   # busco's shebang is plain python3
LINEAGE=eukaryota_odb10

mkdir -p "$BDIR/proteomes" "$BDIR/runs" "$BDIR/busco_downloads"

if [[ ! -f "$BDIR/proteomes/.done" ]]; then
  echo "[1/2] Splitting eggNOG proteomes by eukaryotic taxid..."
  python3 - "$ROOT" <<'PY'
import gzip, json, sys
from pathlib import Path
root = Path(sys.argv[1]); out = root / "data/busco/proteomes"
lay = json.loads((root / "tree_layout_eggnog.json").read_text())
euk = {x["sp"] for x in lay["leaf_taxonomies"] if x["domain"] == "Eukaryota"}
leaves = set(lay["leaf_species"])
# Some proteins still carry a taxid NCBI has since merged into the one the tree uses
from ete3 import NCBITaxa
ncbi, alias = NCBITaxa(), {}
def tree_taxid(t):
    if t in leaves or not t.isdigit():
        return t
    if t not in alias:
        alias[t] = str(ncbi._translate_merged([int(t)])[1].get(int(t), t))
    return alias[t]
fh, cur = {}, None
with gzip.open(root / "data/e7.proteins.fa.gz", "rt") as f:
    for line in f:
        if line[0] == ">":
            t = tree_taxid(line[1:].split(".", 1)[0])
            cur = None
            if t in euk:
                cur = fh.get(t) or fh.setdefault(t, open(out / f"{t}.fa", "w"))
        if cur is not None:
            cur.write(line)
for h in fh.values():
    h.close()
print(f"  {len(fh)} / {len(euk)} eukaryotic proteomes written")
(out / ".done").touch()
PY
fi

echo "[2/2] BUSCO ($LINEAGE, $JOBS jobs x $CPUS cpus)..."
if [[ ! -d "$BDIR/busco_downloads/lineages/$LINEAGE" ]]; then
  # busco --download hangs on the ezlab redirect here, so fetch the tarball directly
  ver="$(curl -sSL https://busco-data.ezlab.org/v5/data/file_versions.tsv | awk -v l="$LINEAGE" '$1==l && $5=="lineages"{print $2}')"
  mkdir -p "$BDIR/busco_downloads/lineages"
  curl -sSL "https://busco-data.ezlab.org/v5/data/lineages/$LINEAGE.$ver.tar.gz" | tar -xz -C "$BDIR/busco_downloads/lineages"
fi

run_one() {
  local fa="$1" t
  t="$(basename "$fa" .fa)"
  ls "$BDIR/runs/$t"/short_summary.*.json >/dev/null 2>&1 && return 0
  local tmp="$BDIR/runs/tmp_$t"
  rm -rf "$tmp"
  if busco -m proteins -i "$fa" -l "$BDIR/busco_downloads/lineages/$LINEAGE" --offline \
        -c "$CPUS" -o "$t" --out_path "$tmp" -f >"$BDIR/runs/$t.log" 2>&1; then
    mkdir -p "$BDIR/runs/$t"
    cp "$tmp/$t"/short_summary.*.json "$tmp/$t"/short_summary.*.txt "$BDIR/runs/$t/"
    rm -rf "$tmp" "$BDIR/runs/$t.log"
  else
    echo "  BUSCO failed for $t (see $BDIR/runs/$t.log)" >&2
  fi
}
export -f run_one
export BDIR LINEAGE CPUS

ls "$BDIR"/proteomes/*.fa | parallel -j "$JOBS" run_one {}
echo "Done: $(ls -d "$BDIR"/runs/*/ 2>/dev/null | grep -vc tmp_) proteomes scored"
