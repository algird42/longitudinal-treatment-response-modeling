#!/usr/bin/env bash
# Download the bulk training cohort (GSE73661, ~95 MB) from GEO into the paths config/config.yaml expects,
# and check it against the SHA-256 manifest. Run from the repository root:  bash workflow/fetch_bulk_data.sh
set -euo pipefail
dest=data/raw/GSE73661_bulk
base=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73661
mkdir -p "$dest"
[ -s "$dest/GSE73661_series_matrix.txt.gz" ] || curl -fL -o "$dest/GSE73661_series_matrix.txt.gz" "$base/matrix/GSE73661_series_matrix.txt.gz"
[ -s "$dest/GSE73661_family.soft.gz" ]      || curl -fL -o "$dest/GSE73661_family.soft.gz"      "$base/soft/GSE73661_family.soft.gz"
if [ -f config/data_sha256.txt ]; then
  grep GSE73661_bulk config/data_sha256.txt | sha256sum -c -
else
  echo "config/data_sha256.txt not found: integrity not checked" >&2
fi
