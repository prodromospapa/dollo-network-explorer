#!/bin/bash
#$ -N egg_ortho_build
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 24
#$ -l h_rt=48:00:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# EggNOG "Orthologs" dataset (pairwise orthologs, any family) from
# cache_eggnog_v7/orthology_all.jsonl (run_eggnog_ortho_all.sh):
#   table -> COUNT Dollo -> tree presence/events -> loss Jaccard + Leiden
#   -> presence partners + data json, unmasked and BUSCO-filtered (80 / phylum-15).
# Every step resumes or is cheap to redo. Web files (repo root):
#   data_eggnog_ortho{,_busco80}.json  network_partners_eggnog_ortho{,_busco80}.bin
#   tree_presence_eggnog_ortho.bin     tree_events_eggnog_ortho.bin
set -euo pipefail
export OMP_NUM_THREADS=$NSLOTS MKL_NUM_THREADS=$NSLOTS OPENBLAS_NUM_THREADS=$NSLOTS
export COUNT_WORKERS=$NSLOTS COUNT_CHUNKS=100
export PATH=$HOME/miniconda3/bin:$PATH
cd /home/prodromosp/dollo-network-explorer
date
echo "[1/5] ortholog presence table"
python3 pipeline/eggnog_orthology/02_build_tables.py cache_eggnog_v7/orthology_all.jsonl
date
echo "[2/5] COUNT Dollo"
python3 pipeline/helpers/parallel_count.py cache_eggnog_ortho/table.tsv cache_eggnog_ortho/tree.newick cache_eggnog_ortho/history_bits.npz
date
echo "[3/5] tree presence + events"
python3 pipeline/helpers/export_eggnog_circular_layout.py --base eggnog_ortho
date
echo "[4/5] loss Jaccard, Leiden, partners, data json"
python3 pipeline/helpers/build_eggnog_busco_dataset.py --base eggnog_ortho --busco-min 0 --name eggnog_ortho
date
echo "[5/5] same, BUSCO-filtered"
python3 pipeline/helpers/build_eggnog_busco_dataset.py --base eggnog_ortho --busco-min 80
date
echo done
