#!/usr/bin/env bash
## Quality control of the PLINK fileset, adapted to a single family.
##
## Hardy-Weinberg and heterozygosity-outlier filters assume many unrelated
## people, and pruning relatives would remove the family, so they are not used.
## The sex check needs chrX, which is excluded. Mendelian-error and kinship
## checks are not run either: the data are the consortium's curated truthset for
## this pedigree. What is run:
##   1. missingness per sample
##   2. filters: --mind, --geno and --maf (thresholds in config.sh)
##
## Output: data/plink/qc/ceph1463_truthset.qc.{bed,bim,fam}, and in results/01_quality_control/:
## raw.smiss, qc_summary.tsv
## Run from anywhere:  bash 01_data_preparation/03_quality_control.sh

set -euo pipefail
cd "$(dirname "$0")/.."
source config.sh

IN=data/plink/ceph1463_truthset
QC=data/plink/qc
OUT=$QC/ceph1463_truthset.qc
RES=results/01_quality_control
mkdir -p "$QC" "$RES"

# 1. Missingness per sample. --nonfounders counts all samples, not just founders.
plink2 --bfile "$IN" --nonfounders --missing sample-only --out "$RES/raw" > /dev/null
rm -f "$RES/raw.log"

# 2. Filters
plink2 --bfile "$IN" --nonfounders --mind "$MIND" --geno "$GENO" --maf "$MAF" \
    --make-bed --out "$OUT" > /dev/null

# Summary of what each step removed, from the PLINK log
removed() { # removed <log> <regex>: the number in the first matching line, or 0
    local n
    n=$(tr '\r' '\n' < "$1" | grep -E "$2" | head -n 1 | grep -oE '[0-9]+' | head -n 1 || true)
    echo "${n:-0}"
}
LOG=$OUT.log
nSamples=$(wc -l < "$IN.fam")
nVariants=$(wc -l < "$IN.bim")
mindRemoved=$(removed "$LOG" 'samples removed due to missing genotype data \(--mind\)')
genoRemoved=$(removed "$LOG" '^--geno: [0-9]+ variants removed')
mafRemoved=$(removed "$LOG" 'variants removed due to allele frequency')
{
    printf 'step\tremoved\tsamples\tvariants\n'
    printf 'converted\t0\t%d\t%d\n' "$nSamples" "$nVariants"
    printf 'mind\t%d\t%d\t%d\n' "$mindRemoved" "$((nSamples - mindRemoved))" "$nVariants"
    printf 'geno\t%d\t%d\t%d\n' "$genoRemoved" "$((nSamples - mindRemoved))" "$((nVariants - genoRemoved))"
    printf 'maf\t%d\t%d\t%d\n' "$mafRemoved" "$(wc -l < "$OUT.fam")" "$(wc -l < "$OUT.bim")"
} > "$RES/qc_summary.tsv"
cat "$RES/qc_summary.tsv"
