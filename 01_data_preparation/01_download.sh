#!/usr/bin/env bash
## Download the Platinum Pedigree small-variant truthset for CEPH-1463.
##
## Files (about 58 MB in all):
##   - the family truthset VCF and its index: 7 people (the parents NA12877 and
##     NA12878 and five of their children), phased, GRCh38
##   - the high-quality regions BED, which marks where the truthset is trusted
##
## Output: data/raw/. Each file is checked against the size the server reports.
## Run from anywhere:  bash 01_data_preparation/01_download.sh

set -euo pipefail
cd "$(dirname "$0")/.."
source config.sh

mkdir -p data/raw

fetch() {
    local file=$1
    local url="$S3_URL/$TRUTHSET_PATH/$file"
    local expected
    expected=$(curl -fsSI "$url" | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
    # -C - resumes an interrupted download
    curl -fsSL --retry 3 -C - -o "data/raw/$file" "$url"
    local actual
    actual=$(stat -c %s "data/raw/$file")
    if [ "$actual" != "$expected" ]; then
        echo "ERROR: $file is $actual bytes, expected $expected" >&2
        exit 1
    fi
    echo "ok  $file  $actual bytes"
}

fetch "$TRUTHSET_VCF"
fetch "$TRUTHSET_VCF.tbi"
fetch "$HQ_BED"

# Record checksums so that a later download can be compared with this one
(cd data/raw && md5sum "$TRUTHSET_VCF" "$TRUTHSET_VCF.tbi" "$HQ_BED") > data/raw/md5sums.txt
mkdir -p results/download
cp data/raw/md5sums.txt results/download/download_md5sums.txt
