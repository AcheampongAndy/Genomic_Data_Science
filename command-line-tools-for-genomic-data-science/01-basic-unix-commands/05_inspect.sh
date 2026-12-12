#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
cat demo_data/samples.tsv
printf '\nFirst annotation record with visible tabs:\n'
head -n 1 demo_data/toy.genes | cat -T
