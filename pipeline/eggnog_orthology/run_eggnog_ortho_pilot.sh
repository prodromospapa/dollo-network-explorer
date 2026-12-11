#!/bin/bash
#$ -N egg_ortho_pilot
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 2
#$ -l h_rt=06:00:00
#$ -cwd
#$ -o logs/
#$ -e logs/
# 1) Restore the local eggNOG 7 SQLite DB (pairwise orthologs = speciation events) from
#    ~/old/duplications_new.tar.gz (only the eggnog_db/ folder; the archive is left untouched).
# 2) Pilot: pairwise orthologs + eukaryote orthogroup for TTC5, SCAPER, CNOT11
#    (pipeline/eggnog_orthology/01_extract.py) -> results/eggnog_ortho_pilot_<date>/
set -euo pipefail
export OMP_NUM_THREADS=$NSLOTS MKL_NUM_THREADS=$NSLOTS OPENBLAS_NUM_THREADS=$NSLOTS
export PATH=$HOME/miniconda3/bin:$PATH
cd /home/prodromosp/dollo-network-explorer
DBDIR=/home/prodromosp/old/duplications_new/eggnog_db
date
if [ ! -s "$DBDIR/eggnog.db" ]; then
    mkdir -p /home/prodromosp/old/duplications_new
    # member path inside the archive (top folder name may differ): find it first
    MEMBER=$(set +o pipefail; tar -tzf ~/old/duplications_new.tar.gz 2>/dev/null | grep -m1 -E '(^|/)eggnog_db/eggnog\.db$')
    echo "extracting $MEMBER"
    STRIP=$(( $(echo "$MEMBER" | tr -cd '/' | wc -c) - 1 ))
    tar -xzf ~/old/duplications_new.tar.gz -C /home/prodromosp/old/duplications_new \
        --strip-components=$STRIP --wildcards "${MEMBER%/eggnog.db}/*"
fi
ls -la "$DBDIR"
date
OUT=results/eggnog_ortho_pilot_$(date +%Y%m%d)
mkdir -p $OUT
python3 pipeline/eggnog_orthology/01_extract.py $OUT/pilot.jsonl --genes TTC5,SCAPER,CNOT11 --workers $NSLOTS
python3 - "$OUT/pilot.jsonl" > $OUT/summary.tsv <<'PY'
import json, sys
print("gene\tfamily\tfamily_size\torthogroup\torthogroup_species\tpairwise_ortholog_species")
for line in open(sys.argv[1]):
    d = json.loads(line)
    union = set()
    for fam, f in d["families"].items():
        union |= set(f["ortho"])
        print(f'{d["gene"]}\t{fam}\t{f["size"]}\t{f["og_name"]}\t{len(f["og"])}\t{len(f["ortho"])}')
    print(f'{d["gene"]}\tANY_FAMILY\t\t\t\t{len(union)}')
    print(f'{d["gene"]}\tALL_FAMILIES\t\t\t\t{len(d["ortho_all_families"])}')
PY
cat $OUT/summary.tsv
date
