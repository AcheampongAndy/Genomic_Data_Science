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
samtools view -b -o results/toy.bam demo_data/toy.sam
samtools sort -o results/toy.sorted.bam results/toy.bam
samtools index results/toy.sorted.bam
samtools quickcheck results/toy.sorted.bam
samtools flagstat results/toy.sorted.bam
samtools idxstats results/toy.sorted.bam
