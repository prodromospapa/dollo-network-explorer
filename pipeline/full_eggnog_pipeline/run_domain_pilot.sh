#!/bin/bash
#$ -N dom_pilot
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 4
#$ -l h_rt=02:00:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# Domain-architecture pilot: rescore TTC5, SCAPER, CNOT11 against their human Pfam
# domains, now keeping domain coordinates + protein lengths, and re-export the
# per-gene web files (hmm_scores_eggnog/<GENE>.json). The previous Pfam TSVs are
# kept in data/hmm_scores/pfam_prev_longest_human_20261211/ (reference was the longest human member).
set -euo pipefail
export OMP_NUM_THREADS=$NSLOTS
export PATH=$HOME/miniconda3/bin:$PATH
export TMPDIR=${TMPDIR:-/tmp}
cd /home/prodromosp/dollo-network-explorer
GENES=TTC5,SCAPER,CNOT11
S=pipeline/full_eggnog_pipeline/data/hmm_scores
mkdir -p $S/pfam_prev_longest_human_20261211
for g in ${GENES//,/ }; do
    [ -f $S/pfam/$g.tsv ] && mv $S/pfam/$g.tsv $S/pfam_prev_longest_human_20261211/
done
date
python3 pipeline/full_eggnog_pipeline/05_hmm_scores.py --profile pfam --genes $GENES --threads $NSLOTS
python3 pipeline/helpers/export_hmm_scores_web.py --genes $GENES
date
