#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in hisat2-build hisat2 samtools; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results/rna
hisat2-build demo_data/reference.fa results/rna/ref > results/rna/build.log 2>&1
hisat2 --dta -x results/rna/ref -U demo_data/rna.fq -S results/rna/rna.sam 2> results/rna/map.log
samtools sort -o results/rna/rna.bam results/rna/rna.sam
samtools index results/rna/rna.bam
cat results/rna/map.log
samtools view results/rna/rna.bam | awk '$6 ~ /N/ {print $1,$4,$6}' | head -n 5
