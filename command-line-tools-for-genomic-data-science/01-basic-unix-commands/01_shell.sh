#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
echo 'Hello, genomic data science'
printf '%s\n' 'Two words stay together when quoted.'
command -v cut | sed 's|.*/|Installed command: |'
