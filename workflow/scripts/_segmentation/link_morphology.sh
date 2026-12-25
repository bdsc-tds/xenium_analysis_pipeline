#!/usr/bin/env bash
# Replace the copies of the morphology images that xeniumranger writes into outs/ (morphology*.ome.tif and
# morphology_focus/*) with symlinks to the byte-identical image in the raw Xenium folder (also for reprocessed samples)
# or, if given, in the bundle xeniumranger read. Images without an identical original keep their copy.
#
# Usage: link_morphology.sh <raw_xenium_dir> <outs_dir> [<input_bundle_dir>]
set -euo pipefail

outs_dir=$(realpath "$2")

for copy in "$outs_dir"/morphology*.ome.tif "$outs_dir"/morphology_focus/*; do
    if [ ! -f "$copy" ] || [ -L "$copy" ]; then continue; fi

    # xeniumranger versions name the focus images differently, so all images of the same size are compared
    for img in "$1"/morphology*.ome.tif "$1"/morphology_focus/* ${3:+"$3"/morphology*.ome.tif "$3"/morphology_focus/*}; do
        if [ ! -f "$img" ] || [ "$(stat -Lc %s "$img")" != "$(stat -c %s "$copy")" ] || ! cmp -s "$img" "$copy"; then continue; fi

        # Relative link, so it stays valid when the output path is itself a symlink; absolute when the two only share
        # the filesystem root (e.g. /scratch vs /work)
        dir=$(dirname "$copy")
        target=$(realpath "$img")
        if [ "$(cut -d/ -f2 <<< "$dir")" = "$(cut -d/ -f2 <<< "$target")" ]; then
            target=$(realpath --relative-to="$dir" "$target")
        fi

        # Check that the link resolves before swapping it in
        ln -sfn "$target" "$dir/.tmp_link"
        if [ "$dir/.tmp_link" -ef "$img" ]; then
            mv -T "$dir/.tmp_link" "$copy"
            echo "link_morphology: $copy -> $target"
        fi
        rm -f "$dir/.tmp_link"
        break
    done

    [ -L "$copy" ] || echo "link_morphology: kept the copy, no identical original: $copy"
done
