#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 0 ]]; then
  echo "lsh.sh takes no arguments; the benchmark profile is fixed." >&2
  exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
DATA="${ROOT}/data/sift_100k_1k"
OUT="${ROOT}/artifacts/lsh"
SNARKPEG="${ROOT}/SNARKPEG_Commit"
KZH_BIN="${SNARKPEG}/kzh_gnark/zkcnn_kzh_cli"

if [[ -x /opt/anaconda3/bin/python3 ]]; then
  PYTHON=/opt/anaconda3/bin/python3
else
  PYTHON="$(command -v python3)"
fi
[[ -f "${DATA}/database_centered.txt" ]] || { echo "Missing ${DATA}/database_centered.txt" >&2; exit 1; }

# Go's build cache makes this inexpensive and picks up source changes.
(cd "${SNARKPEG}/kzh_gnark" && go build -o zkcnn_kzh_cli .)

mkdir -p "${OUT}" "${ROOT}/artifacts/kzh_srs"
rm -f "${OUT}/benchmark.jsonl"
export ZKCNN_KZH_BIN="${KZH_BIN}"
export ZKCNN_KZH_SRS_DIR="${ROOT}/artifacts/kzh_srs"

"${PYTHON}" "${ROOT}/lsh/run.py" \
  --n 100000 --dimension 128 --queries 1000 --seed 7 --coord-bits 8 \
  --radius-percentile 50 --radius-squared 49460 --query-index 574 \
  --database-file "${DATA}/database_centered.txt" \
  --queries-file "${DATA}/queries_centered.txt" \
  --database-original-indices-file "${DATA}/database_original_indices.npy" \
  --query-original-indices-file "${DATA}/query_original_indices.npy" \
  --dataset-name sift_100k_1k_centered \
  --output-dir "${OUT}" --json-log "${OUT}/benchmark.jsonl" \
  --tables 16 --hashes-per-table 16 --bucket-width 32768 \
  --projection-bits 8 --snapshot-dir "${OUT}/snapshot_sift100k_T16_k16_w32768_p8" \
  --max-local-setup-n 100000
