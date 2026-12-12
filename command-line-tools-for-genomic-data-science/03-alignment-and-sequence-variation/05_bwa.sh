#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in bwa samtools; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results/bwa
bwa index -p results/bwa/toy demo_data/reference.fa 2> results/bwa/build.log
bwa mem -t 1 -R '@RG\tID:toy\tSM:Toy' results/bwa/toy demo_data/dna.fq > results/bwa/dna.sam 2> results/bwa/align.log
samtools sort -o results/bwa/dna.sorted.bam results/bwa/dna.sam
samtools index results/bwa/dna.sorted.bam
samtools flagstat results/bwa/dna.sorted.bam
