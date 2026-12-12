#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in samtools stringtie; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results/stringtie
samtools sort -o results/stringtie/toy.bam demo_data/toy.sam
stringtie results/stringtie/toy.bam -G demo_data/annotation.gtf -o results/stringtie/transcripts.gtf -p 1
head -n 8 results/stringtie/transcripts.gtf
