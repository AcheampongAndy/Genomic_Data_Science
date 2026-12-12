#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Columns 1 and 2:\n'
cut -f1,2 demo_data/toy.genes
printf '\nTranscript IDs ending in .2:\n'
cut -f2 demo_data/toy.genes | grep '\.2$'
printf '\nTranscript records per gene:\n'
cut -f1 demo_data/toy.genes | sort | uniq -c
printf '\nUnique negative-strand genes:\n'
awk -F '\t' '$4=="-" {print $1}' demo_data/toy.genes | sort -u
