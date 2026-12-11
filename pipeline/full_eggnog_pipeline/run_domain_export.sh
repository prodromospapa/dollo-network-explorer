#!/bin/bash
#$ -N dom_export
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 1
#$ -l h_rt=00:20:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# Re-export the domain pilot web files with Pfam clans + descriptions (part of the approved domain pilot).
set -euo pipefail
export PATH=$HOME/miniconda3/bin:$PATH
cd /home/prodromosp/dollo-network-explorer
python3 pipeline/helpers/export_hmm_scores_web.py --genes TTC5,SCAPER,CNOT11