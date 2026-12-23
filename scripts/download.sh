#!/usr/bin/env bash
# Fetch the public input files (about 2.7 GB) into data/raw.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/raw/pools
geo=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297594/suppl
pride=https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/09/PXD013327
get() { curl -fSL --retry 5 --retry-all-errors -C - -o "data/raw/$2" "$1/$2"; }
get "$geo" GSE297594_RAW.tar
get "$pride" combined.sequesthumanswissprot.xlsx
tar -xf data/raw/GSE297594_RAW.tar -C data/raw/pools
