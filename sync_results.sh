#!/usr/bin/env bash
# Pull bad_metal_dmft results from data/ of the repository on a cluster node
# (/home/jwattend/Dev/bad_metal) to data/ here, without the NRG/ directories.
#   ./sync_results.sh l22        # host as in ~/.ssh/config
#   ./sync_results.sh l07 -n     # extra arguments go to rsync (-n: dry run)
set -euo pipefail

if [ $# -lt 1 ]; then echo "usage: $0 HOST [rsync options]" >&2; exit 1; fi
host=$1; shift
here=$(cd "$(dirname "$0")" && pwd)

# --update: files that are newer here (e.g. after trim_results) are not overwritten
rsync -avz --update --progress --partial --exclude='NRG/' "$@" \
    "$host:/home/jwattend/Dev/bad_metal/data/bad_metal_dmft_*" "$here/data/"
