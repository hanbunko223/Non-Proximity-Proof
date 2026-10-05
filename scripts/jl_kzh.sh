#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 0 ]]; then
  echo "jl_kzh.sh takes no arguments; the benchmark profile is fixed." >&2
  exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
DATA="${ROOT}/data/sift_100k_1k"
OUT="${ROOT}/artifacts/jl_kzh"
SNARKPEG="${ROOT}/SNARKPEG_Commit"
BUILD="${SNARKPEG}/cmake-build-release"
KZH_BIN="${SNARKPEG}/kzh_gnark/zkcnn_kzh_cli"

if [[ -x /opt/anaconda3/bin/python3 ]]; then
  PYTHON=/opt/anaconda3/bin/python3
else
  PYTHON="$(command -v python3)"
fi
[[ -f "${DATA}/database_centered.txt" ]] || { echo "Missing ${DATA}/database_centered.txt" >&2; exit 1; }

if [[ ! -x "${KZH_BIN}" ]]; then
  (cd "${SNARKPEG}/kzh_gnark" && go build -o zkcnn_kzh_cli .)
fi
if [[ ! -f "${BUILD}/CMakeCache.txt" ]]; then
  cmake -S "${SNARKPEG}" -B "${BUILD}" -DCMAKE_BUILD_TYPE=Release
fi
cmake --build "${BUILD}" --target jl_kzh_bench --parallel 6

mkdir -p "${OUT}" "${ROOT}/artifacts/kzh_srs"
rm -f "${OUT}/benchmark.jsonl"
export ZKCNN_KZH_BIN="${KZH_BIN}"
export ZKCNN_KZH_SRS_DIR="${ROOT}/artifacts/kzh_srs"

"${PYTHON}" "${ROOT}/jl_kzh/run.py" \
  --n 100000 --dimension 128 --queries 1000 --seed 7 --coord-bits 8 \
  --radius-percentile 50 --radius-squared 49460 --query-index 574 \
  --database-file "${DATA}/database_centered.txt" \
  --queries-file "${DATA}/queries_centered.txt" \
  --database-original-indices-file "${DATA}/database_original_indices.npy" \
  --query-original-indices-file "${DATA}/query_original_indices.npy" \
  --dataset-name sift_100k_1k_centered \
  --output-dir "${OUT}" --json-log "${OUT}/benchmark.jsonl" \
  --projected-dim 32 --jl-seed 7 --quantization-divisor 462 \
  --projected-coord-bits 8 --slack-bits 21

