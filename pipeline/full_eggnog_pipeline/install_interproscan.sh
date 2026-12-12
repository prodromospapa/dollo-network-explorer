#!/bin/bash
#$ -N ips_install
#$ -q all.q@narrativum.umcn.nl,all.q@noggo.umcn.nl,all.q@surprise.umcn.nl
#$ -pe smp 4
#$ -l h_rt=06:00:00
#$ -p -1
#$ -cwd
#$ -o logs/
#$ -e logs/
# One-time install of InterProScan 5 (latest release on the EBI FTP) into ~/tools,
# with Java 11 + Python 3 in a conda env ~/miniconda3/envs/iprscan. User-approved 2026-12-11.
set -euo pipefail
export PATH=$HOME/miniconda3/bin:$PATH
BASE=https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5
mkdir -p ~/tools && cd ~/tools
V=$(curl -fsSL $BASE/ | grep -oE '5\.[0-9]+-[0-9]+\.[0-9]+/' | tr -d / | sort -V | tail -1)
echo "InterProScan version: $V"
T=interproscan-$V-64-bit.tar.gz
[ -f $T ] || wget -q $BASE/$V/$T
wget -q -O $T.md5 $BASE/$V/$T.md5
md5sum -c $T.md5
[ -d interproscan-$V ] || tar -xzf $T
rm -f $T   # ~15 GB; the extracted copy is what we keep
ln -sfn interproscan-$V interproscan

[ -d ~/miniconda3/envs/iprscan ] || conda create -y -q -p ~/miniconda3/envs/iprscan -c conda-forge openjdk=11 python=3.11 perl
source ~/miniconda3/bin/activate ~/miniconda3/envs/iprscan
java -version
cd interproscan
python3 setup.py -f interproscan.properties   # index the HMM databases (one time)
# smoke test on the bundled example, the analyses the pilot uses
./interproscan.sh -i test_all_appl.fasta -f tsv -o /tmp/ips_test_$JOB_ID.tsv -dp -cpu $NSLOTS \
    -appl Pfam,SMART,CDD,ProSitePatterns,ProSiteProfiles,Coils,MobiDBLite
cut -f4 /tmp/ips_test_$JOB_ID.tsv | sort | uniq -c
rm -f /tmp/ips_test_$JOB_ID.tsv
echo installed ~/tools/interproscan "($V)"
