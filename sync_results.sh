#!/usr/bin/env bash
# Pull bad_metal_dmft results from a cluster node to data/ in this repository,
# without the NRG/ directories.
#   ./sync_results.sh l22        # host as in ~/.ssh/config
#   ./sync_results.sh l07 -n     # extra arguments go to rsync (-n: dry run)
set -euo pipefail

if [ $# -lt 1 ]; then echo "usage: $0 HOST [rsync options]" >&2; exit 1; fi
host=$1; shift

# --update: files that are newer here (e.g. after trim_results) are not overwritten
rsync -avz --update --progress --partial --exclude='NRG/' "$@" \
    "$host:/tmp/jwattend/data/scratch/bad_metal_dmft_*" "$(dirname "$0")/data/"
