#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
awk 'BEGIN {alt=16; depth=24; print "Alternative observations:",alt; print "Depth:",depth; printf "Alternate fraction: %.3f\n",alt/depth}'
