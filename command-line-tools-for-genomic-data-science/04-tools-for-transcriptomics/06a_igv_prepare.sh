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
mkdir -p results/igv
samtools faidx demo_data/reference.fa
samtools sort -o results/igv/toy.bam demo_data/toy.sam
samtools index results/igv/toy.bam
cp demo_data/annotation.gtf results/igv/annotation.gtf
cp demo_data/reference.fa results/igv/reference.fa
cp demo_data/reference.fa.fai results/igv/reference.fa.fai
ls -1 results/igv
