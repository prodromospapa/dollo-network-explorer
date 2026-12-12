#!/bin/bash
#$ -N pfam_new
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 4
#$ -l h_rt=03:00:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# Download the current Pfam-A release, find the families missing from InterProScan's Pfam
# (e.g. TPR_SCAPER_C) and search those against the pilot genes' proteins.
set -euo pipefail
export PATH=$HOME/miniconda3/bin:$PATH
D=$HOME/tools/pfam_current; mkdir -p $D; cd $D
B=https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release
for x in Pfam-A.hmm.gz Pfam.version.gz Pfam-A.hmm.gz.md5 md5_checksums; do wget -q -c --tries=5 --waitretry=20 $B/$x || echo "could not get $x"; done
gzip -t Pfam-A.hmm.gz && echo "Pfam-A.hmm.gz ok"
[ -f Pfam-A.hmm ] || gunzip -kf Pfam-A.hmm.gz
zcat Pfam.version.gz 2>/dev/null || head -3 Pfam-A.hmm
[ -f Pfam-A.hmm.h3p ] || hmmpress -f Pfam-A.hmm > /dev/null
grep '^ACC' Pfam-A.hmm | awk '{sub(/\..*/,"",$2); print $2}' | sort -u > acc_current.txt
grep '^ACC' $(ls $HOME/tools/interproscan/data/pfam/*/pfam_a.hmm | head -1) | awk '{sub(/\..*/,"",$2); print $2}' | sort -u > acc_ips.txt
comm -23 acc_current.txt acc_ips.txt > acc_new.txt
echo "families: current $(wc -l < acc_current.txt), InterProScan $(wc -l < acc_ips.txt), new $(wc -l < acc_new.txt)"
grep '^ACC' Pfam-A.hmm | awk '{print $2}' | grep -F -f <(sed 's/$/./' acc_new.txt) > keys_new.txt
hmmfetch -f Pfam-A.hmm keys_new.txt > new_models.hmm
grep -A1 'PF47724' <(grep -B1 '^ACC' Pfam-A.hmm) || true
R=/home/prodromosp/dollo-network-explorer/pipeline/full_eggnog_pipeline/data/interproscan
hmmsearch --cpu 4 --cut_ga --noali --domtblout $R/pilot_pfam_new.domtbl -o /dev/null new_models.hmm $R/pilot_members.fa
echo "new-family domain hits: $(grep -vc '^#' $R/pilot_pfam_new.domtbl)"
grep -v '^#' $R/pilot_pfam_new.domtbl | awk '{print $4}' | sort | uniq -c | sort -rn | head -20