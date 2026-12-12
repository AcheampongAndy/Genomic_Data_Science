#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
awk -F '\t' '$2=="G01" {print "Gene:", $1, "strand:", $4, "span:", $6-$5+1, "exons:", $7}' demo_data/toy.genes
