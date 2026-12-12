#!/bin/bash
#$ -N prob_loss
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 8
#$ -l h_rt=02:00:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# Probabilistic gain/loss pilot (BUSCO-aware absences) for SCAPER, TTC5, CNOT11. User-approved 2026-12-12.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH=$HOME/miniconda3/bin:$PATH
cd /home/prodromosp/dollo-network-explorer
date
python3 pipeline/full_eggnog_pipeline/08_prob_losses.py --genes SCAPER,TTC5,CNOT11 --threads $NSLOTS
date