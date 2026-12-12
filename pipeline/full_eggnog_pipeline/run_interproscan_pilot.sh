#!/bin/bash
#$ -N ips_pilot
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 16
#$ -l h_rt=06:00:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# Domain ring pilot, general annotation: InterProScan (Pfam, SMART, CDD, PROSITE, Coils,
# MobiDB-lite) on every eggNOG member of TTC5, SCAPER, CNOT11. Also reruns the Pfam
# scores with the fixed human reference (best PANTHER match, not the longest human member).
# User-approved 2026-12-11. Needs ips_install (~/tools/interproscan) first.
set -euo pipefail
export PATH=$HOME/miniconda3/bin:$PATH
export TMPDIR=${TMPDIR:-/tmp}
cd /home/prodromosp/dollo-network-explorer
GENES=TTC5,SCAPER,CNOT11
S=pipeline/full_eggnog_pipeline/data/hmm_scores
OUT=pipeline/full_eggnog_pipeline/data/interproscan
mkdir -p $OUT $S/pfam_prev_longest_human_20261211
date
# 1. Pfam scores with the corrected human reference, re-export the web files
for g in ${GENES//,/ }; do
    [ -f $S/pfam/$g.tsv ] && mv $S/pfam/$g.tsv $S/pfam_prev_longest_human_20261211/
done
python3 pipeline/full_eggnog_pipeline/05_hmm_scores.py --profile pfam --genes $GENES --threads $NSLOTS
python3 pipeline/helpers/export_hmm_scores_web.py --genes $GENES
# 2. InterProScan on all members
python3 pipeline/full_eggnog_pipeline/07_interproscan.py fasta --genes $GENES --out $OUT/pilot_members.fa
source ~/miniconda3/bin/activate ~/miniconda3/envs/iprscan
date
~/tools/interproscan/interproscan.sh -i $OUT/pilot_members.fa -f tsv -o $OUT/pilot.tsv -dp -cpu $NSLOTS \
    -T $TMPDIR/ips_$JOB_ID -appl Pfam,SMART,CDD,ProSitePatterns,ProSiteProfiles,Coils,MobiDBLite
conda deactivate
date
# 3. Features into hmm_scores_eggnog/<GENE>.json
python3 pipeline/full_eggnog_pipeline/07_interproscan.py web --genes $GENES --tsv $OUT/pilot.tsv
rm -rf $TMPDIR/ips_$JOB_ID
date
