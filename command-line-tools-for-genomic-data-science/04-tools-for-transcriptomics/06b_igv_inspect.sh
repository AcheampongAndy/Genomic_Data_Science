#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Expected genomic blocks for the artificial splice read:\n'
printf 'chrToy1:191-200 and chrToy1:301-310\n'
printf 'Find the evidence in the original SAM:\n'
awk -F '\t' '$1=="r2" {print $1,$3,$4,$6}' demo_data/toy.sam
