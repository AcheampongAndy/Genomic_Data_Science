#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in bwa samtools bcftools; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results/variant
bwa index -p results/variant/ref demo_data/reference.fa 2> results/variant/index.log
samtools faidx demo_data/reference.fa
bwa mem -R '@RG\tID:toy\tSM:Toy' results/variant/ref demo_data/dna.fq 2> results/variant/map.log | samtools sort -o results/variant/aln.bam -
samtools index results/variant/aln.bam
bcftools mpileup -Ou -f demo_data/reference.fa results/variant/aln.bam | bcftools call -mv -Ov -o results/variant/raw.vcf
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' results/variant/raw.vcf
samtools mpileup -f demo_data/reference.fa -r chrToy1:251-251 results/variant/aln.bam
