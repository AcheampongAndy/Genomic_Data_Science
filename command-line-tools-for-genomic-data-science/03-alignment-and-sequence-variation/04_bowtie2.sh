#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in bowtie2-build bowtie2; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results/bowtie
bowtie2-build demo_data/reference.fa results/bowtie/toy > results/bowtie/build.log 2>&1
bowtie2 -x results/bowtie/toy -U demo_data/dna.fq -S results/bowtie/dna.sam 2> results/bowtie/align.log
cat results/bowtie/align.log
