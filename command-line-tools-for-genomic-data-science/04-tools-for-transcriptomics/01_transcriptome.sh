#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Two annotated transcript models of G01:\n'
awk -F '\t' '$1=="G01" {print $2,$7}' demo_data/toy.genes
printf 'Splice-junction read:\n'; awk -F '\t' '$0 !~ /^@/ && $6 ~ /N/ {print $1,$6}' demo_data/toy.sam
