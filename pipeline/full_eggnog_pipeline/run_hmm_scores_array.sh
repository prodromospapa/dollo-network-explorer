#!/bin/bash
#$ -N hmm_scores
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 1
#$ -p -1
#$ -l h_rt=24:00:00
#$ -t 1-60
#$ -tc 30
#$ -cwd
#$ -o logs/
#$ -e logs/
# Full HMM scoring (no threshold) for every eggNOG gene, PANTHER then Pfam.
# Task i scores genes i, i+60, i+120, ... Restart-safe: genes with a scores file are skipped.
set -uo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PATH=$HOME/miniconda3/bin:$PATH
cd /home/prodromosp/dollo-network-explorer
rc=0
for prof in panther pfam; do
    python3 pipeline/full_eggnog_pipeline/05_hmm_scores.py --profile $prof \
        --chunk ${SGE_TASK_ID}/60 --threads 1 || rc=1
done
exit $rc
