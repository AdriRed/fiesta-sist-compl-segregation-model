#!/usr/bin/env bash
set -euo pipefail

mkdir -p data
./build.sh main

VALUES=(0.0001 0.2 0.4 0.6 0.8 1.0)

for temp in "${VALUES[@]}"; do
  for rho in "${VALUES[@]}"; do
    for alpha in "${VALUES[@]}"; do
      ./builds/main.out \
        -T         "$temp" \
        -r0        "$rho"  \
        -a         "$alpha" \
        -s         12 \
        -t         10000
    done
  done
done