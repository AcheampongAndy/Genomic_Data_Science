#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p results/runs
while IFS=$'\t' read -r sample condition replicate; do
    outdir="results/runs/$sample"
    mkdir -p "$outdir"
    printf 'sample=%s condition=%s replicate=%s\n' "$sample" "$condition" "$replicate" > "$outdir/run.log"
    cat "$outdir/run.log"
done < demo_data/samples.tsv
