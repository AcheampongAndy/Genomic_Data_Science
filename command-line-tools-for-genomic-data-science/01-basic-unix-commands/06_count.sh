#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
head -n 2 demo_data/toy.genes
tail -n 1 demo_data/toy.genes
printf 'Annotation lines: '; wc -l < demo_data/toy.genes
printf 'FASTA records: '; grep -c '^>' demo_data/reference.fa
printf 'FASTQ lines: '; wc -l < demo_data/dna.fq
