#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'GFF3 annotation:\n'; cat demo_data/annotation.gff3
printf 'GTF exons converted to BED:\n'
awk -F '\t' 'BEGIN{OFS="\t"} $3=="exon" {print $1,$4-1,$5}' demo_data/annotation.gtf
