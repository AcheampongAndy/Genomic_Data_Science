#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
cd demo_data
printf '%s\n' condition?.tsv
printf '%s\n' condition[AB].tsv
printf '%s\n' condition{A,C}.tsv
