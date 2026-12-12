#!/bin/bash
#$ -N ips_web
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 1
#$ -l h_rt=00:30:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# Re-export the InterProScan pilot features with E-values (for "most confident domain per region").
set -euo pipefail
export PATH=$HOME/miniconda3/bin:$PATH
cd /home/prodromosp/dollo-network-explorer
python3 pipeline/full_eggnog_pipeline/07_interproscan.py web --genes TTC5,SCAPER,CNOT11 --tsv pipeline/full_eggnog_pipeline/data/interproscan/pilot.tsv --extra-domtbl pipeline/full_eggnog_pipeline/data/interproscan/pilot_pfam_new.domtbl