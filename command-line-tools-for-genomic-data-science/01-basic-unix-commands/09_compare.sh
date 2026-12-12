#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p results
cut -f1 demo_data/conditionA.tsv | sort -u > results/A.ids
cut -f1 demo_data/conditionB.tsv | sort -u > results/B.ids
printf 'Common:\n'; comm -12 results/A.ids results/B.ids
printf 'A only:\n'; comm -23 results/A.ids results/B.ids
printf 'B only:\n'; comm -13 results/A.ids results/B.ids
printf 'diff changes:\n'; diff results/A.ids results/B.ids || test "$?" -eq 1
