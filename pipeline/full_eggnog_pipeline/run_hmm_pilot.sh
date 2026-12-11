#!/bin/bash
#$ -N hmm_pilot
#$ -q all.q
#$ -pe smp 4
#$ -l h_rt=02:00:00
#$ -cwd
#$ -o logs/
#$ -e logs/
# HMM filter pilot: score every eggNOG member of TTC5, SCAPER, CNOT11 against
# PANTHER and Pfam (no threshold), then compare filter settings (presence,
# eukaryotes, Dollo losses) -> results/hmm_filter_pilot_<date>/
set -euo pipefail
export OMP_NUM_THREADS=$NSLOTS MKL_NUM_THREADS=$NSLOTS OPENBLAS_NUM_THREADS=$NSLOTS
export PATH=$HOME/miniconda3/bin:$PATH
export TMPDIR=${TMPDIR:-/tmp}
cd /home/prodromosp/dollo-network-explorer
GENES=TTC5,SCAPER,CNOT11
OUT=results/hmm_filter_pilot_$(date +%Y%m%d)
date
python3 pipeline/full_eggnog_pipeline/05_hmm_scores.py --profile panther --genes $GENES --threads $NSLOTS
date
python3 pipeline/full_eggnog_pipeline/05_hmm_scores.py --profile pfam --genes $GENES --threads $NSLOTS
date
python3 pipeline/helpers/export_hmm_scores_web.py --genes $GENES
python3 pipeline/full_eggnog_pipeline/hmm_filter_pilot_summary.py --genes $GENES --out-dir $OUT
date
