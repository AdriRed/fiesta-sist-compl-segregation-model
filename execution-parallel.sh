#!/usr/bin/env bash
set -euo pipefail

mkdir -p data
./build-parallel.sh main_parallel

# VALUES=(0. 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0)
TEMP=(0. 0.2 0.4 0.6 0.8 1.0)
VALUES=(0.1 0.125 0.15 0.175 0.2 0.225 0.25 0.275 0.3 0.325 0.35 0.375 0.4 0.425 0.45 0.475 0.5 0.525 0.55 0.575 0.6 0.625 0.65 0.675 0.7 0.725 0.75 0.775 0.8 0.825 0.85 0.875 0.9)

for temp in "${TEMP[@]}"; do
  for rho in "${VALUES[@]}"; do
    for alpha in "${VALUES[@]}"; do
      ./builds/main_parallel.out \
        -T         "$temp" \
        -r0        "$rho"  \
        -a         "$alpha" \
        -s         12 \
        -t         10000 \
        -m         0.8
    done
  done
done