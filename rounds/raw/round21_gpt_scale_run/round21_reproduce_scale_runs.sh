#!/usr/bin/env bash
set -euo pipefail

# Stand-alone GPT C++ implementation. Does not import repository code.
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="${1:-$HERE/round21_scale_refit.cpp}"
BIN="${2:-$HERE/round21_scale_refit}"
g++ -O3 -std=c++17 -march=native -pthread "$SRC" -o "$BIN"

# Independent-error sets: rate 0.005 (one K=10 batch).
"$BIN" --N 500000 --K 10 --B 1000 --seed 20261217 \
  --mode independent --rate 0.005 --threads 3

# Rate 0.02 and 0.05: each set was run as K=1 with explicit data and Null seeds.
while read -r RATE DATA_SEED NULL_SEED; do
  "$BIN" --N 500000 --K 1 --B 1000 \
    --seed "$DATA_SEED" --null-seed "$NULL_SEED" \
    --mode independent --rate "$RATE" --threads 3
done <<'ROWS'
0.02 20262217 21262217
0.02 20262318 21262530
0.02 20262419 21262843
0.02 20262520 21262520
0.02 20263621 21263621
0.02 20263722 21263722
0.02 20263823 21263823
0.02 20263924 21263924
0.02 20264025 21264025
0.02 20264126 21264126
0.05 20264217 21264217
0.05 20264318 21264318
0.05 20264419 21264419
0.05 20264520 21264520
0.05 20264621 21264621
0.05 20264722 21264722
0.05 20264823 21264823
0.05 20264924 21264924
0.05 20265025 21265025
0.05 20265126 21265126
ROWS

# One 500,000-read parity matrix, generated with the same data seed in every batch.
# Ten independent B=100 Null batches combine to B=1,000. Each batch has its own Null seed.
mkdir -p round21_parity_batches
for NULL_SEED in 21365217 21365317 21365417 21365517 21365617 \
                 21365717 21365817 21365917 21366017 21366117; do
  "$BIN" --N 500000 --K 1 --B 100 \
    --seed 20265217 --null-seed "$NULL_SEED" \
    --mode parity --threads 3 \
    --null-out "round21_parity_batches/null_${NULL_SEED}.txt" \
    --matrix-out "round21_parity_batches/matrix_seed_20265217.bin"
done
