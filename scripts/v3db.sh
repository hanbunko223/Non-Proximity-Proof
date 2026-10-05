#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 0 ]]; then
  echo "v3db.sh takes no arguments; the benchmark profile is fixed." >&2
  exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
DATA="${ROOT}/data/sift_100k_1k"
OUT="${ROOT}/artifacts/v3db"

if [[ -x /opt/anaconda3/bin/python3 ]]; then
  PYTHON=/opt/anaconda3/bin/python3
else
  PYTHON="$(command -v python3)"
fi
[[ -f "${DATA}/database_centered.txt" ]] || { echo "Missing ${DATA}/database_centered.txt" >&2; exit 1; }

if [[ ! -f "${ROOT}/v3db/target/release/libzk_IVF_PQ.dylib" ]]; then
  (cd "${ROOT}/v3db" && PYO3_PYTHON="${PYTHON}" cargo build --release --locked)
fi

mkdir -p "${OUT}"
rm -f "${OUT}/benchmark.jsonl"
"${PYTHON}" "${ROOT}/v3db/run.py" \
  --n 100000 --dimension 128 --queries 1000 --seed 7 --coord-bits 8 \
  --radius-percentile 50 --radius-squared 49460 --query-index 574 \
  --database-file "${DATA}/database_centered.txt" \
  --queries-file "${DATA}/queries_centered.txt" \
  --database-original-indices-file "${DATA}/database_original_indices.npy" \
  --query-original-indices-file "${DATA}/query_original_indices.npy" \
  --dataset-name sift_100k_1k_centered \
  --output-dir "${OUT}" --json-log "${OUT}/benchmark.jsonl" \
  --n-list 2048 --n-probe 16 --segments 8 --pq-codewords 256 --top-k 1
