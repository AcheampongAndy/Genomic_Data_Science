#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'chrToy1\t251\tA\t5\t.,GG,\tIIIII\n' | awk -F '\t' '{print "Chromosome:",$1; print "Position:",$2; print "Reference:",$3; print "Depth:",$4; print "Read bases:",$5; print "Qualities:",$6}'
