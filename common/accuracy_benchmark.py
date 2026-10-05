#!/usr/bin/env python3
"""Recompute the five fixed SIFT-p50 accuracy results without proving."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from common.far_common import jl_sign


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "sift_100k_1k"
RADIUS_SQUARED = 49_460
MASK64 = (1 << 64) - 1
EXPECTED = {
    "LSH": {"TP": 364, "FP": 171, "TN": 330, "FN": 135},
    "V3DB": {"TP": 499, "FP": 335, "TN": 166, "FN": 0},
    "JL_KZH": {"TP": 354, "FP": 103, "TN": 398, "FN": 145},
    "JL_Flock": {"TP": 354, "FP": 103, "TN": 398, "FN": 145},
    "Exact_Flock": {"TP": 499, "FP": 0, "TN": 501, "FN": 0},
}


def splitmix64_next(state: int) -> tuple[int, int]:
    state = (state + 0x9E3779B97F4A7C15) & MASK64
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return state, (z ^ (z >> 31)) & MASK64


def sample_signed(state: int, bits: int) -> tuple[int, int]:
    state, raw = splitmix64_next(state)
    span = 1 << bits
    return state, -(1 << (bits - 1)) + int(raw % span)


def confusion(exact_far: np.ndarray, predicted_far: np.ndarray) -> dict[str, int]:
    exact = np.asarray(exact_far, dtype=bool)
    predicted = np.asarray(predicted_far, dtype=bool)
    return {
        "TP": int(np.sum(predicted & exact)),
        "FP": int(np.sum(predicted & ~exact)),
        "TN": int(np.sum(~predicted & ~exact)),
        "FN": int(np.sum(~predicted & exact)),
    }


def metrics(counts: dict[str, int]) -> dict[str, float]:
    tp, fp, tn, fn = (counts[key] for key in ("TP", "FP", "TN", "FN"))
    recall = tp / (tp + fn)
    specificity = tn / (tn + fp)
    return {
        "accuracy": (tp + tn) / (tp + fp + tn + fn),
        "far_recall": recall,
        "false_positive_rate": fp / (fp + tn),
        "balanced_accuracy": (recall + specificity) / 2,
    }


def lsh_bounds(
    dimension: int,
    coordinate_bits: int,
    projection_bits: int,
    bucket_width: int,
    hashes_per_table: int,
) -> tuple[int, int]:
    coordinate_min = -(1 << (coordinate_bits - 1))
    coordinate_max = (1 << (coordinate_bits - 1)) - 1
    projection_min = -(1 << (projection_bits - 1))
    projection_max = (1 << (projection_bits - 1)) - 1
    products = (
        coordinate_min * projection_min,
        coordinate_min * projection_max,
        coordinate_max * projection_min,
        coordinate_max * projection_max,
    )
    inner_min = min(products) * dimension
    inner_max = max(products) * dimension
    bucket_min = inner_min // bucket_width
    bucket_max = (inner_max + bucket_width - 1) // bucket_width
    bucket_bits = math.ceil(math.log2(bucket_max - bucket_min + 1))
    if bucket_bits * hashes_per_table >= 240:
        raise ValueError("LSH packed label exceeds the supported 240-bit bound")
    return -bucket_min, bucket_bits


def make_lsh_projection_stream(
    count: int, dimension: int, seed: int, projection_bits: int
) -> tuple[np.ndarray, np.ndarray]:
    state = seed ^ 0x4C53484641524E45
    projections = np.empty((dimension, count), dtype=np.int64)
    shifts = np.empty(count, dtype=np.uint64)
    for column in range(count):
        for row in range(dimension):
            state, projections[row, column] = sample_signed(state, projection_bits)
        state, raw = splitmix64_next(state)
        shifts[column] = np.uint64(raw)
    return projections, shifts


def pack_lsh_labels(
    inner_products: np.ndarray,
    shift_random: np.ndarray,
    bucket_width: int,
    bucket_offset: int,
    component_bits: int,
) -> np.ndarray:
    shifts = (shift_random % np.uint64(bucket_width)).astype(np.int64)
    buckets = (
        (inner_products + shifts[None, :]) // bucket_width + bucket_offset
    ).astype(np.uint64)
    keys = np.zeros((len(inner_products), 4), dtype=np.uint64)
    for column in range(inner_products.shape[1]):
        bit = column * component_bits
        limb, offset = divmod(bit, 64)
        keys[:, limb] |= buckets[:, column] << np.uint64(offset)
        if offset + component_bits > 64:
            keys[:, limb + 1] |= buckets[:, column] >> np.uint64(64 - offset)
    return keys


def row_membership(database_keys: np.ndarray, query_keys: np.ndarray) -> np.ndarray:
    item_bytes = database_keys.dtype.itemsize * database_keys.shape[1]
    key_dtype = np.dtype((np.void, item_bytes))
    database_view = np.ascontiguousarray(database_keys).view(key_dtype).reshape(-1)
    query_view = np.ascontiguousarray(query_keys).view(key_dtype).reshape(-1)
    return np.isin(query_view, database_view)


def evaluate_lsh(database: np.ndarray, queries: np.ndarray) -> np.ndarray:
    tables, hashes, width, bits, seed = 16, 16, 32_768, 8, 7
    projections, shifts = make_lsh_projection_stream(
        tables * hashes, database.shape[1], seed, bits
    )
    database_inner = database.astype(np.int64) @ projections
    query_inner = queries.astype(np.int64) @ projections
    offset, component_bits = lsh_bounds(128, 8, bits, width, hashes)
    collided = np.zeros(len(queries), dtype=bool)
    for table in range(tables):
        lo, hi = table * hashes, (table + 1) * hashes
        database_keys = pack_lsh_labels(
            database_inner[:, lo:hi], shifts[lo:hi], width, offset, component_bits
        )
        query_keys = pack_lsh_labels(
            query_inner[:, lo:hi], shifts[lo:hi], width, offset, component_bits
        )
        collided |= row_membership(database_keys, query_keys)
    return ~collided


def next_power_of_two(value: int) -> int:
    result = 1
    while result < value:
        result <<= 1
    return result


def build_codebooks(segments: int, codewords: int, subdimension: int) -> np.ndarray:
    step = max(1, 256 // codewords)
    values = (np.arange(codewords, dtype=np.int64) - codewords // 2) * step
    return np.broadcast_to(
        values[None, :, None], (segments, codewords, subdimension)
    ).copy()


def quantize_v3db_database(
    database: np.ndarray, centers: np.ndarray, n_list: int, segments: int, codewords: int
) -> tuple[np.ndarray, np.ndarray]:
    capacity = next_power_of_two((len(database) + n_list - 1) // n_list)
    subdimension = database.shape[1] // segments
    step = max(1, 256 // codewords)
    codes = np.zeros((n_list, capacity, segments), dtype=np.int16)
    valid_counts = np.zeros(n_list, dtype=np.int64)
    for index, vector in enumerate(database):
        cluster = index % n_list
        position = int(valid_counts[cluster])
        valid_counts[cluster] += 1
        if position >= capacity:
            continue
        residual = vector.astype(np.int64) - centers[cluster]
        for segment in range(segments):
            block = residual[
                segment * subdimension : (segment + 1) * subdimension
            ]
            average = int(np.sum(block, dtype=np.int64)) // len(block)
            code = int(round(average / step)) + codewords // 2
            codes[cluster, position, segment] = max(0, min(codewords - 1, code))
    return codes, np.minimum(valid_counts, capacity)


def evaluate_v3db(database: np.ndarray, queries: np.ndarray) -> np.ndarray:
    n_list, n_probe, segments, codewords = 2048, 16, 8, 256
    centers = database[:n_list].astype(np.int64)
    center_indices = np.arange(n_list)
    subdimension = database.shape[1] // segments
    codebooks = build_codebooks(segments, codewords, subdimension)
    cluster_codes, valid_counts = quantize_v3db_database(
        database, centers, n_list, segments, codewords
    )
    nearest = np.empty(len(queries), dtype=np.int64)
    for query_index, query_raw in enumerate(queries):
        query = query_raw.astype(np.int64)
        center_delta = centers - query
        center_distances = np.sum(center_delta * center_delta, axis=1, dtype=np.int64)
        selected = np.lexsort((center_indices, center_distances))[:n_probe]
        best = (1 << 62) - 1
        for cluster in selected:
            count = int(valid_counts[cluster])
            if count == 0:
                continue
            residual_query = query - centers[cluster]
            lookup = np.empty((segments, codewords), dtype=np.int64)
            for segment in range(segments):
                block = residual_query[
                    segment * subdimension : (segment + 1) * subdimension
                ]
                delta = codebooks[segment] - block[None, :]
                lookup[segment] = np.sum(delta * delta, axis=1, dtype=np.int64)
            codes = cluster_codes[cluster, :count].astype(np.int64)
            distances = np.zeros(count, dtype=np.int64)
            for segment in range(segments):
                distances += lookup[segment, codes[:, segment]]
            best = min(best, int(np.min(distances)))
        nearest[query_index] = best
    return nearest > RADIUS_SQUARED


def round_half_away_from_zero(values: np.ndarray, divisor: int) -> np.ndarray:
    values = np.asarray(values, dtype=np.int64)
    magnitude = (np.abs(values) + divisor // 2) // divisor
    return np.where(values < 0, -magnitude, magnitude)


def nearest_squared_distances(
    database: np.ndarray, queries: np.ndarray, query_block: int = 50
) -> np.ndarray:
    database_i32 = database.astype(np.int32)
    queries_i32 = queries.astype(np.int32)
    database_norm = np.sum(database_i32 * database_i32, axis=1, dtype=np.int32)
    query_norm = np.sum(queries_i32 * queries_i32, axis=1, dtype=np.int32)
    database_float = database_i32.astype(np.float32)
    nearest = np.empty(len(queries), dtype=np.int64)
    for lo in range(0, len(queries), query_block):
        hi = min(len(queries), lo + query_block)
        dots = queries_i32[lo:hi].astype(np.float32) @ database_float.T
        distances = (
            query_norm[lo:hi, None].astype(np.float32)
            + database_norm[None, :].astype(np.float32)
            - 2.0 * dots
        )
        nearest[lo:hi] = np.min(distances, axis=1).astype(np.int64)
    return nearest


def evaluate_quantized_jl(database: np.ndarray, queries: np.ndarray) -> np.ndarray:
    dimension, divisor, seed = 32, 462, 7
    signs = np.asarray(
        [[jl_sign(seed, row, column) for row in range(dimension)] for column in range(128)],
        dtype=np.int32,
    )
    projected_database = database.astype(np.int32) @ signs
    projected_queries = queries.astype(np.int32) @ signs
    quantized_database = np.clip(
        round_half_away_from_zero(projected_database, divisor), -128, 127
    ).astype(np.int8)
    quantized_queries = np.clip(
        round_half_away_from_zero(projected_queries, divisor), -128, 127
    ).astype(np.int8)
    nearest = nearest_squared_distances(quantized_database, quantized_queries)
    threshold = (dimension * RADIUS_SQUARED + divisor * divisor // 2) // (
        divisor * divisor
    )
    if threshold != 7:
        raise RuntimeError(f"unexpected quantized JL threshold: {threshold}")
    return nearest > threshold


def load_inputs() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    database = np.load(DATA / "database_centered_int16.npy")
    queries = np.load(DATA / "queries_centered_int16.npy")
    nearest = np.load(DATA / "nearest_distance_squared.npy").astype(np.int64)
    if database.shape != (100_000, 128) or queries.shape != (1_000, 128):
        raise RuntimeError(
            f"unexpected SIFT shapes: database={database.shape}, queries={queries.shape}"
        )
    if nearest.shape != (1_000,):
        raise RuntimeError(f"unexpected nearest-distance shape: {nearest.shape}")
    if (
        np.min(database) < -128
        or np.max(database) > 127
        or np.min(queries) < -128
        or np.max(queries) > 127
    ):
        raise RuntimeError("SIFT coordinates are outside signed 8-bit range")
    return database, queries, nearest


def main() -> int:
    database, queries, nearest = load_inputs()
    exact_far = nearest > RADIUS_SQUARED
    if (int(np.sum(exact_far)), int(np.sum(~exact_far))) != (499, 501):
        raise RuntimeError("unexpected exact SIFT p50 class counts")

    lsh_far = evaluate_lsh(database, queries)
    v3db_far = evaluate_v3db(database, queries)
    quantized_jl_far = evaluate_quantized_jl(database, queries)
    rows = {
        "LSH": confusion(exact_far, lsh_far),
        "V3DB": confusion(exact_far, v3db_far),
        "JL_KZH": confusion(exact_far, quantized_jl_far),
        "JL_Flock": confusion(exact_far, quantized_jl_far),
        "Exact_Flock": confusion(exact_far, exact_far),
    }
    for method, expected in EXPECTED.items():
        if rows[method] != expected:
            raise RuntimeError(
                f"{method} accuracy regression: expected {expected}, got {rows[method]}"
            )

    print("SIFT 100k/1k accuracy at r^2=49,460")
    print(
        f"{'Method':<14} {'Accuracy':>10} {'TP':>6} {'FP':>6} {'TN':>6} "
        f"{'FN':>6} {'Recall':>10} {'FPR':>10} {'Balanced':>10}"
    )
    for method, counts in rows.items():
        result = metrics(counts)
        print(
            f"{method:<14} {result['accuracy']:>9.1%} "
            f"{counts['TP']:>6} {counts['FP']:>6} {counts['TN']:>6} {counts['FN']:>6} "
            f"{result['far_recall']:>9.2%} {result['false_positive_rate']:>9.2%} "
            f"{result['balanced_accuracy']:>9.2%}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
