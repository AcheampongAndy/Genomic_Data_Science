#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p results
cut -f1 demo_data/toy.genes > results/raw_genes.txt
sort -u results/raw_genes.txt -o results/unique_genes.txt
wc -l < results/unique_genes.txt
printf 'A\n' > results/append_demo.txt
printf 'B\n' >> results/append_demo.txt
cat results/append_demo.txt
