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
samtools sort -o results/toy.sorted.bam demo_data/toy.sam
samtools index results/toy.sorted.bam
printf 'Mapped: '; samtools view -c -F 4 results/toy.sorted.bam
printf 'Unmapped: '; samtools view -c -f 4 results/toy.sorted.bam
printf 'Region query:\n'; samtools view results/toy.sorted.bam chrToy1:101-120
