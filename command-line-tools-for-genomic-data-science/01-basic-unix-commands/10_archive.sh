#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p results/archive_demo
 tar -czf results/archive_demo/metadata.tar.gz -C demo_data samples.tsv toy.genes
 tar -tzf results/archive_demo/metadata.tar.gz
 gzip -c demo_data/samples.tsv > results/archive_demo/samples.tsv.gz
 gzip -dc results/archive_demo/samples.tsv.gz | wc -l
