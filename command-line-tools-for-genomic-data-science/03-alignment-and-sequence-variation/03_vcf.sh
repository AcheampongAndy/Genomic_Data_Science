#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Variant rows (without headers):\n'; grep -v '^#' demo_data/toy.vcf
printf 'PASS records: '; awk -F '\t' '$0 !~ /^#/ && $7=="PASS" {n++} END {print n+0}' demo_data/toy.vcf
printf 'Position, REF, ALT, genotype:\n'; awk -F '\t' '$0 !~ /^#/ {print $2,$4,$5,$10}' demo_data/toy.vcf
