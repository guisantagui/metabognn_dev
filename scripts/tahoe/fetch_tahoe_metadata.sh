#!/bin/bash
# Download the small Tahoe-100M metadata tables (CC0; huggingface.co/datasets/tahoebio/Tahoe-100M).
# The per-cell obs_metadata.parquet (2.3 GB) goes to scratch; the pseudobulk DE shards (~92 GB) are not fetched.
# Usage: bash fetch_tahoe_metadata.sh [out_dir] [scratch_out_dir]
#   defaults: data/tahoe/metadata and <scratch>/data/tahoe/metadata
set -eo pipefail
out="${1:-/home/users/gsantamaria/projects/metabognn_dev/data/tahoe/metadata}"
mkdir -p "$out"
base="https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main"
for f in metadata/drug_metadata.parquet metadata/cell_line_metadata.parquet metadata/sample_metadata.parquet \
         metadata/gene_metadata.parquet README.md LICENSE.md; do
    curl -sfL --retry 3 -o "${out}/$(basename "$f")" "${base}/${f}"
    echo "downloaded $(basename "$f") ($(stat -c %s "${out}/$(basename "$f")") bytes)"
done
scr="${2:-/scratch/users/gsantamaria/test_large_files/metabognn_dev/data/tahoe/metadata}"
mkdir -p "$scr"
curl -sfL --retry 3 -o "${scr}/obs_metadata.parquet" "${base}/metadata/obs_metadata.parquet"
echo "downloaded obs_metadata.parquet ($(stat -c %s "${scr}/obs_metadata.parquet") bytes) to ${scr}"
date -u +"fetched %Y-%m-%dT%H:%M:%SZ from ${base}" > "${out}/FETCHED.txt"
