#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'FASTA headers:\n'; grep '^>' demo_data/reference.fa
printf 'One FASTQ record:\n'; head -n 4 demo_data/dna.fq
awk 'END {print "Reads:", NR/4}' demo_data/dna.fq
awk 'NR%4==2 {n+=length($0);r++} END {print "Mean read length:",n/r}' demo_data/dna.fq
python3 -c 'q=ord("I")-33; print("Q:", q, "error probability:", 10**(-q/10))'
