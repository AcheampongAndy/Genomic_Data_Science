#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p results
for condition in A B C; do
    cut -f1 "demo_data/condition${condition}.tsv" | sort -u > "results/${condition}.ids"
done
printf 'A and B: '; comm -12 results/A.ids results/B.ids | wc -l
printf 'A but not B: '; comm -23 results/A.ids results/B.ids | wc -l
printf 'All three:\n'; comm -12 results/A.ids results/B.ids | comm -12 - results/C.ids
printf 'All three count: '; comm -12 results/A.ids results/B.ids | comm -12 - results/C.ids | wc -l
printf 'Only A across three:\n'; comm -23 results/A.ids results/B.ids | comm -23 - results/C.ids
printf 'Union count: '; cat results/{A,B,C}.ids | sort -u | wc -l
