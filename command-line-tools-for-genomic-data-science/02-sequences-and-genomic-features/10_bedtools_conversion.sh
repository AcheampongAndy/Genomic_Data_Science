#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in bedtools samtools; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results
bedtools getfasta -fi demo_data/reference.fa -bed demo_data/exons.bed -name > results/exons.fa
printf 'Extracted headers:\n'; grep '^>' results/exons.fa
printf 'Coverage by artificial regions:\n'; bedtools coverage -a demo_data/exons.bed -b demo_data/regions.bed
samtools sort -o results/toy.sorted.bam demo_data/toy.sam
printf 'Split alignments in BED:\n'; bedtools bamtobed -split -i results/toy.sorted.bam
