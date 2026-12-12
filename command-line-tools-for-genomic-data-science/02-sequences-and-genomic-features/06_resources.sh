#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Reference checksum:\n'; sha256sum demo_data/reference.fa
printf 'Reference names:\n'; grep '^>' demo_data/reference.fa
printf 'Annotated chromosomes:\n'; cut -f3 demo_data/toy.genes | sort -u
