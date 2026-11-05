# Shared settings for the bash scripts. Sourced by each script; edit here.

# Source of the data: the Platinum Pedigree Consortium's public S3 bucket,
# read over HTTPS so that no AWS account or CLI is needed.
# https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets
S3_URL="https://platinum-pedigree-data.s3.amazonaws.com"
TRUTHSET_PATH="variants/small_variant_truthset/GRCh38"
TRUTHSET_VCF="CEPH1463.GRCh38.family-truthset.ov.vcf.gz"
HQ_BED="hq_regions_final.bed.gz"

# PLINK family ID given to the family (CEPH-1463, family A)
FID="1463"

# Quality-control thresholds
MIND=0.02   # maximum missing genotypes per sample
GENO=0.02   # maximum missing genotypes per variant
MAF=0.01    # minimum minor allele frequency

# Parallel jobs for the per-chromosome steps
JOBS="${JOBS:-4}"
