#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
python3 - <<'EOF'
flag = 99
for bit, name in [(1,'paired'),(2,'properly paired'),(4,'unmapped'),(16,'reverse'),(32,'mate reverse'),(64,'first mate')]:
    if flag & bit:
        print(name)
EOF
printf '\nSpliced alignments:\n'
awk -F '\t' '$0 !~ /^@/ && $6 ~ /N/ {print $1,$4,$6}' demo_data/toy.sam
