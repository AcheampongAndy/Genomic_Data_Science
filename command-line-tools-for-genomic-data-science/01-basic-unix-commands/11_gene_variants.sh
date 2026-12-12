#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Chromosomes: '; grep -c '^>' demo_data/reference.fa
printf 'Unique genes: '; cut -f1 demo_data/toy.genes | sort -u | wc -l
printf 'Unique transcripts: '; cut -f2 demo_data/toy.genes | sort -u | wc -l
printf 'Single-variant genes:\n'
cut -f1,2 demo_data/toy.genes | sort -u | cut -f1 | sort | uniq -c | awk '$1==1'
printf 'Multi-variant genes:\n'
cut -f1,2 demo_data/toy.genes | sort -u | cut -f1 | sort | uniq -c | awk '$1>1'
