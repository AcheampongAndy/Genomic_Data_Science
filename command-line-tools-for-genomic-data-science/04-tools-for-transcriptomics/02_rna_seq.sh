#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Design table:\n'; cat demo_data/samples.tsv
printf 'Replicates by condition:\n'; cut -f2 demo_data/samples.tsv | sort | uniq -c
awk 'BEGIN {C=200;N=1000000;L=1000; print "Illustrative RPKM:",10^9*C/(N*L)}'
