#!/usr/bin/env bash
## Split the QC'd fileset into one PLINK fileset per chromosome.
##
## inferRecom's functions read one chromosome per call (the chromosome comes from
## the genetic map), so the genome-wide analysis loops over chr1-22.
##
## Output: data/chr/chr<N>.{bed,bim,fam}, N = 1..22
## Run from anywhere:  bash 02_recombination_detection/02_split_by_chromosome.sh

set -euo pipefail
cd "$(dirname "$0")/.."
source config.sh

SRC=data/plink/qc/ceph1463_truthset.qc
mkdir -p data/chr

seq 1 22 | xargs -P "$JOBS" -I{} \
    plink2 --bfile "$SRC" --chr {} --make-bed --out data/chr/chr{} > /dev/null

# PLINK writes tab-separated .fam files, which snpStats reads without trouble.
echo "variants over chr1-22: $(cat data/chr/chr*.bim | wc -l)"
