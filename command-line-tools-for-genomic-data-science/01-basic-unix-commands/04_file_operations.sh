#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p results/file_demo
cp demo_data/samples.tsv results/file_demo/copy.tsv
mv results/file_demo/copy.tsv results/file_demo/renamed.tsv
touch results/file_demo/temporary.txt
rm results/file_demo/temporary.txt
ls -1 results/file_demo
