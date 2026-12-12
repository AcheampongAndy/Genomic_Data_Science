#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p results/path_demo/sub
cd results/path_demo/sub
printf 'Current directory name: '; basename "$PWD"
cd ..
printf 'Parent directory name: '; basename "$PWD"
ls -1
