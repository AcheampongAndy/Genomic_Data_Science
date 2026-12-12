#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
awk -F '\t' 'BEGIN{OFS="\t";print "gene","control_mean","treated_mean","raw_ratio"} NR>1 {a=($2+$3+$4)/3;b=($5+$6+$7)/3;if(a==0)r="NA";else r=b/a;print $1,a,b,r}' demo_data/counts.tsv
