#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
bin=$(mktemp)
trap 'rm -f "$bin"' EXIT
g++ -O3 -std=c++17 -fopenmp code/phylo_d.cpp -o "$bin"
export OMP_NUM_THREADS=5
for tree in bac120_direct ar53_direct bac120_quality90 ar53_quality90;do
 "$bin" "trees/$tree.txt" "data/D_$tree.tsv" 999
 echo "Finished $tree"
done
