#!/usr/bin/env bash
# Pull bad_metal_dmft results from l22 to the local scratch folder, without the
# NRG/ directories. Extra arguments go to rsync (e.g. -n for a dry run).
set -euo pipefail

rsync -avz --progress --partial --exclude='NRG/' "$@" \
    'l22:/tmp/jwattend/data/scratch/bad_metal_dmft_*' "$HOME/data/scratch/"
