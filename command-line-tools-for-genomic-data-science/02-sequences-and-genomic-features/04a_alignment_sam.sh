#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'SAM headers:\n'; grep '^@' demo_data/toy.sam
printf 'Read, flag, chromosome, position, MAPQ, CIGAR:\n'
grep -v '^@' demo_data/toy.sam | cut -f1-6
