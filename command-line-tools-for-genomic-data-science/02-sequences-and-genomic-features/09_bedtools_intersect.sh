#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in bedtools; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
printf 'Intersecting pairs:\n'
bedtools intersect -a demo_data/exons.bed -b demo_data/regions.bed -wa -wb
printf 'Unique overlapping exons:\n'; bedtools intersect -a demo_data/exons.bed -b demo_data/regions.bed -u
printf 'Non-overlapping exons:\n'; bedtools intersect -a demo_data/exons.bed -b demo_data/regions.bed -v
printf 'Merged intervals:\n'; sort -k1,1 -k2,2n demo_data/merge.bed | bedtools merge -i -
