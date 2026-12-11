#!/bin/bash
#$ -N egg_ortho_all
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 8
#$ -p -1
#$ -l h_rt=08:00:00
#$ -cwd
#$ -o logs/
#$ -e logs/
# eggNOG 7 pairwise orthologs + eukaryote orthogroup for every gene (01_extract.py, resumable).
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PATH=$HOME/miniconda3/bin:$PATH
cd /home/prodromosp/dollo-network-explorer
mkdir -p cache_eggnog_v7
date
python3 pipeline/eggnog_orthology/01_extract.py cache_eggnog_v7/orthology_all.jsonl --workers $NSLOTS
date
