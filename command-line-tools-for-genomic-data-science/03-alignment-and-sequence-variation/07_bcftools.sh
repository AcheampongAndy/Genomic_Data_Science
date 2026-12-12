#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in bcftools; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Missing tool: $tool. See the setup guide." >&2
        exit 2
    fi
done
mkdir -p results
printf 'PASS records:\n'; bcftools view -H -f PASS demo_data/toy.vcf
printf 'Extract fields:\n'; bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' demo_data/toy.vcf
bcftools view -Oz -o results/toy.vcf.gz demo_data/toy.vcf
bcftools index -f results/toy.vcf.gz
