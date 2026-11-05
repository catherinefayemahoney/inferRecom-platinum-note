#!/usr/bin/env bash
## Convert the truthset VCF to PLINK binary files with the pedigree.
##
## Choices:
##   - biallelic SNVs and indels only (multiallelic records are dropped)
##   - inside the consortium's high-quality regions
##   - autosomes only (chr1-22)
##   - phase is lost, because the PLINK .bed format cannot store it
##
## The truthset ID column is unusable ("0"), so IDs are rebuilt as
## chr:pos:ref:alt. The .fam is rewritten from 01_data_preparation/pedigree.tsv,
## because PLINK writes every parent as unknown.
##
## Output: data/plink/ceph1463_truthset.{bed,bim,fam}
## Run from anywhere:  bash 01_data_preparation/02_convert_to_plink.sh

set -euo pipefail
cd "$(dirname "$0")/.."
source config.sh

VCF=data/raw/$TRUTHSET_VCF
BED=data/raw/$HQ_BED
OUT=data/plink
mkdir -p "$OUT"

# (a) Filter the VCF
bcftools view -m2 -M2 -v snps,indels -R "$BED" "$VCF" \
    -Oz -o "$OUT/truthset.hq.biallelic.vcf.gz"

# (b) Convert to PLINK. --const-fid sets the family ID for everyone.
plink2 --vcf "$OUT/truthset.hq.biallelic.vcf.gz" \
    --const-fid "$FID" --chr 1-22 \
    --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 20 truncate \
    --rm-dup force-first \
    --make-bed --out "$OUT/ceph1463_truthset" > /dev/null

# (c) Put the pedigree into the .fam, keeping the row order of the .bed
F=$OUT/ceph1463_truthset.fam
cp "$F" "$F.plink"
awk -v fid="$FID" 'FNR==NR{ if (FNR>1) {f[$1]=$2; m[$1]=$3; s[$1]=$4}; next }
     { if (!($2 in s)) { print "ERROR: " $2 " is not in pedigree.tsv" > "/dev/stderr"; exit 1 }
       print fid, $2, f[$2], m[$2], s[$2], -9 }' \
    01_data_preparation/pedigree.tsv "$F.plink" > "$F"

echo "samples:  $(wc -l < "$F")"
echo "variants: $(wc -l < "$OUT/ceph1463_truthset.bim")"
