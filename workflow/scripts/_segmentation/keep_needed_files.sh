#!/usr/bin/env bash
# Delete the files of an imported segmentation (outs/ of xeniumranger import-segmentation) that no later step reads.
# Symlinks to morphology images take no space and stay.
#
# Usage: keep_needed_files.sh <outs_dir> <file or folder to keep> [...]
set -euo pipefail

cd "$1"
shift
ls experiment.xenium cell_feature_matrix.h5 cells.parquet > /dev/null # stop if this is not a complete import

keep=()
for name in "$@"; do keep+=(! -path "./$name" ! -path "./$name/*"); done

before=$(du -sm . | cut -f1)
find . -type f "${keep[@]}" -delete
find . -mindepth 1 -type d -empty -delete
echo "keep_needed_files: $before MB before, $(du -sm . | cut -f1) MB after"
