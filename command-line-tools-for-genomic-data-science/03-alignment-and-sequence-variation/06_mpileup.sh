#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in samtools; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results
samtools faidx demo_data/reference.fa
samtools sort -o results/toy.sorted.bam demo_data/toy.sam
samtools index results/toy.sorted.bam
samtools mpileup -f demo_data/reference.fa -r chrToy1:101-110 results/toy.sorted.bam > results/toy.pileup
head -n 3 results/toy.pileup
