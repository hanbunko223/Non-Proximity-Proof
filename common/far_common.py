#!/usr/bin/env python3
"""Shared deterministic data and reporting helpers for far benchmarks."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable


MASK64 = (1 << 64) - 1


def splitmix64_next(state: int) -> tuple[int, int]:
    state = (state + 0x9E3779B97F4A7C15) & MASK64
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return state, (z ^ (z >> 31)) & MASK64


def sample_signed(state: int, bits: int) -> tuple[int, int]:
    if bits <= 0:
        return state, 0
    bits = min(bits, 62)
    state, raw = splitmix64_next(state)
    span = 1 << bits
    return state, -(1 << (bits - 1)) + int(raw % span)


def generate_database(n: int, d: int, seed: int, coord_bits: int = 8) -> list[list[int]]:
    state = (seed ^ 0x44425441424C4555) & MASK64
    out: list[list[int]] = []
    for _ in range(n):
        row: list[int] = []
        for _ in range(d):
            state, value = sample_signed(state, coord_bits)
            row.append(value)
        out.append(row)
    return out


def generate_queries(count: int, d: int, seed: int, coord_bits: int = 8) -> list[list[int]]:
    state = (seed ^ 0x51554552594D4F44) & MASK64
    queries: list[list[int]] = []
    for _ in range(count):
        row: list[int] = []
        for _ in range(d):
            state, value = sample_signed(state, coord_bits)
            row.append(value)
        queries.append(row)
    return queries


def squared_l2(a: list[int], b: list[int]) -> int:
    return sum((x - y) * (x - y) for x, y in zip(a, b))


def nearest_distance(db: list[list[int]], query: list[int]) -> tuple[int, int]:
    best_i = 0
    best = squared_l2(db[0], query)
    for i, row in enumerate(db[1:], start=1):
        cur = squared_l2(row, query)
        if cur < best:
            best = cur
            best_i = i
    return best_i, best


def percentile(values: list[int], pct: float) -> int:
    if not values:
        raise ValueError("cannot choose a percentile from an empty list")
    vals = sorted(values)
    if len(vals) == 1:
        return vals[0]
    pct = max(0.0, min(100.0, pct))
    rank = pct / 100.0 * (len(vals) - 1)
    lo = int(math.floor(rank))
    hi = int(math.ceil(rank))
    if lo == hi:
        return vals[lo]
    frac = rank - lo
    return int(round(vals[lo] * (1.0 - frac) + vals[hi] * frac))


def choose_radius_squared(db: list[list[int]], queries: list[list[int]], percentile_value: float = 50.0) -> tuple[int, list[dict[str, Any]]]:
    info: list[dict[str, Any]] = []
    nearest_values: list[int] = []
    for qi, query in enumerate(queries):
        idx, dist_sq = nearest_distance(db, query)
        nearest_values.append(dist_sq)
        info.append({
            "query_index": qi,
            "nearest_index": idx,
            "nearest_distance_squared": dist_sq,
        })
    radius_sq = percentile(nearest_values, percentile_value)
    for item in info:
        item["radius_squared"] = radius_sq
        item["actual_exact_far"] = item["nearest_distance_squared"] > radius_sq
    return radius_sq, info


def jl_sign(seed: int, row: int, col: int) -> int:
    state = (seed ^ 0x4A4C50524F4A4543 ^ ((row + 1) * 0x9E3779B97F4A7C15) ^ ((col + 1) * 0xBF58476D1CE4E5B9)) & MASK64
    _, raw = splitmix64_next(state)
    return 1 if (raw & 1) else -1


def jl_project_vector(vec: list[int], m: int, seed: int) -> list[int]:
    try:
        import numpy as np
    except Exception:
        return [sum(jl_sign(seed, r, c) * vec[c] for c in range(len(vec))) for r in range(m)]

    signs = np.array(
        [[jl_sign(seed, r, c) for r in range(m)] for c in range(len(vec))],
        dtype=np.int64,
    )
    projected = np.asarray(vec, dtype=np.int64) @ signs
    return [int(x) for x in projected.tolist()]


def jl_project_vector_slow(vec: list[int], m: int, seed: int) -> list[int]:
    return [sum(jl_sign(seed, r, c) * vec[c] for c in range(len(vec))) for r in range(m)]


def jl_project_database(db: list[list[int]], m: int, seed: int) -> list[list[int]]:
    try:
        import numpy as np
    except Exception:
        return [jl_project_vector_slow(row, m, seed) for row in db]

    if not db:
        return []
    signs = np.array(
        [[jl_sign(seed, r, c) for r in range(m)] for c in range(len(db[0]))],
        dtype=np.int64,
    )
    projected = np.asarray(db, dtype=np.int64) @ signs
    return [[int(x) for x in row] for row in projected.tolist()]


def jl_projected_nearest_distance(db: list[list[int]], query: list[int], m: int, seed: int) -> tuple[int, int]:
    try:
        import numpy as np
    except Exception:
        projected_query = jl_project_vector(query, m, seed)
        best_i = 0
        best = squared_l2(jl_project_vector(db[0], m, seed), projected_query)
        for i, row in enumerate(db[1:], start=1):
            cur = squared_l2(jl_project_vector(row, m, seed), projected_query)
            if cur < best:
                best = cur
                best_i = i
        return best_i, best

    signs = np.array(
        [[jl_sign(seed, r, c) for r in range(m)] for c in range(len(query))],
        dtype=np.int64,
    )
    projected_db = np.asarray(db, dtype=np.int64) @ signs
    projected_query = np.asarray(query, dtype=np.int64) @ signs
    diff = projected_db - projected_query
    distances = np.sum(diff * diff, axis=1, dtype=np.int64)
    idx = int(np.argmin(distances))
    return idx, int(distances[idx])


def round_half_away_from_zero(value: int, divisor: int) -> int:
    """Round the exact rational ``value / divisor`` without floating point."""
    if divisor <= 0:
        raise ValueError("quantization divisor must be positive")
    magnitude = (abs(int(value)) + divisor // 2) // divisor
    return -magnitude if value < 0 else magnitude


def quantize_signed(value: int, divisor: int, bits: int = 8) -> tuple[int, bool]:
    if bits < 2 or bits > 62:
        raise ValueError("quantized coordinate bits must be in [2, 62]")
    rounded = round_half_away_from_zero(value, divisor)
    low = -(1 << (bits - 1))
    high = (1 << (bits - 1)) - 1
    return max(low, min(high, rounded)), rounded < low or rounded > high


def quantized_jl_threshold(radius_squared: int, m: int, divisor: int) -> int:
    """Nearest-integer transformed squared radius, using integer arithmetic."""
    if radius_squared < 0 or m <= 0 or divisor <= 0:
        raise ValueError("radius_squared must be nonnegative and m/divisor positive")
    denominator = divisor * divisor
    return (m * radius_squared + denominator // 2) // denominator


def jl_quantized_project_vector(
    vec: list[int], m: int, seed: int, divisor: int, bits: int = 8
) -> tuple[list[int], int]:
    projected = jl_project_vector(vec, m, seed)
    out: list[int] = []
    clipped = 0
    for value in projected:
        quantized, did_clip = quantize_signed(value, divisor, bits)
        out.append(quantized)
        clipped += int(did_clip)
    return out, clipped


def jl_quantized_project_database(
    db: list[list[int]], m: int, seed: int, divisor: int, bits: int = 8
) -> tuple[list[list[int]], int]:
    projected = jl_project_database(db, m, seed)
    out: list[list[int]] = []
    clipped = 0
    for row in projected:
        quantized_row: list[int] = []
        for value in row:
            quantized, did_clip = quantize_signed(value, divisor, bits)
            quantized_row.append(quantized)
            clipped += int(did_clip)
        out.append(quantized_row)
    return out, clipped


def jl_quantized_nearest_distance(
    db: list[list[int]],
    query: list[int],
    m: int,
    seed: int,
    divisor: int,
    bits: int = 8,
) -> tuple[int, int, list[list[int]], list[int], int, int]:
    projected_db, clipped_db = jl_quantized_project_database(db, m, seed, divisor, bits)
    projected_query, clipped_query = jl_quantized_project_vector(query, m, seed, divisor, bits)
    nearest_index, nearest_squared = nearest_distance(projected_db, projected_query)
    return (
        nearest_index,
        nearest_squared,
        projected_db,
        projected_query,
        clipped_db,
        clipped_query,
    )


def write_vectors(path: Path, rows: Iterable[Iterable[int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as out:
        for row in rows:
            out.write(" ".join(str(x) for x in row))
            out.write("\n")


def vectors_sha256(rows: Iterable[Iterable[int]]) -> str:
    """Digest the canonical whitespace-delimited representation used by benchmarks."""
    digest = hashlib.sha256()
    for row in rows:
        digest.update(" ".join(str(int(value)) for value in row).encode("utf-8"))
        digest.update(b"\n")
    return digest.hexdigest()


def read_vectors(path: Path) -> list[list[int]]:
    if path.suffix == ".npy":
        import numpy as np

        values = np.load(path)
        if values.ndim != 2:
            raise ValueError(f"{path} must contain a two-dimensional array")
        return [[int(x) for x in row] for row in values.tolist()]
    rows: list[list[int]] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                rows.append([int(x) for x in line.split()])
    return rows


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _load_indices(path: Path | None, expected: int, label: str) -> list[int] | None:
    if path is None:
        return None
    import numpy as np

    values = np.load(path)
    if values.ndim != 1 or len(values) != expected:
        raise ValueError(f"{label} index file {path} must contain exactly {expected} entries")
    return [int(x) for x in values.tolist()]


def read_last_json_line(path: Path) -> dict[str, Any]:
    last = ""
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                last = line.strip()
    if not last:
        return {}
    return json.loads(last)


def file_size(path: Path) -> int:
    return path.stat().st_size if path.exists() else 0


def dir_size(path: Path) -> int:
    if path.is_file():
        return file_size(path)
    total = 0
    if path.exists():
        for root, _, files in os.walk(path):
            for name in files:
                total += file_size(Path(root) / name)
    return total


def peak_rss_gib() -> float:
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return ru / (1024.0 ** 3)
    return ru / (1024.0 ** 2)


def command_output(cmd: list[str], cwd: Path | None = None) -> str:
    proc = subprocess.run(cmd, cwd=str(cwd) if cwd else None, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}): {' '.join(cmd)}\n{proc.stdout}")
    return proc.stdout


def append_jsonl(path: Path, obj: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as out:
        out.write(json.dumps(obj, sort_keys=True))
        out.write("\n")


def print_summary(method: str, params: dict[str, Any], metrics: dict[str, Any], valid: bool, claim: str) -> None:
    print(f"=== {method} ===")
    print("Parameters:")
    print(f"  N:                 {params.get('N')}")
    print(f"  d:                 {params.get('d')}")
    method_params = ", ".join(f"{k}={v}" for k, v in params.items() if k not in {"N", "d", "radius_squared"})
    print(f"  method params:     {method_params}")
    print(f"  radius squared:    {params.get('radius_squared')}")
    print("")
    print("Performance:")
    print(f"  Prover time:       {metrics.get('prover_time_sec', 0.0):.6f} s")
    print(f"  Peak RAM:          {metrics.get('peak_ram_gib', 0.0):.6f} GiB")
    print(f"  Proof size:        {metrics.get('proof_size_kb', 0.0):.6f} KB")
    print(f"  Verifier time:     {metrics.get('verifier_time_sec', 0.0):.6f} s")
    if "main_proof_size_kb" in metrics:
        print(f"  Main proof file:   {metrics['main_proof_size_kb']:.6f} KB")
    print("")
    print("Verification:")
    print(f"  Proof valid:       {'true' if valid else 'false'}")
    print(f"  Claimed result:    {claim}")


def default_arg_parser(description: str) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--n", type=int, default=100000)
    parser.add_argument("--dimension", "--d", dest="d", type=int, default=128)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--coord-bits", type=int, default=8)
    parser.add_argument("--queries", type=int, default=5)
    parser.add_argument("--query-index", type=int, default=-1)
    parser.add_argument("--radius-percentile", type=float, default=50.0)
    parser.add_argument("--radius-squared", type=int, default=None)
    parser.add_argument("--output-dir", type=Path, default=Path("artifacts/farness_run"))
    parser.add_argument("--json-log", type=Path, default=None)
    parser.add_argument("--database-file", type=Path, default=None)
    parser.add_argument("--queries-file", type=Path, default=None)
    parser.add_argument("--database-original-indices-file", type=Path, default=None)
    parser.add_argument("--query-original-indices-file", type=Path, default=None)
    parser.add_argument("--dataset-name", default="synthetic")
    return parser


def prepare_shared_inputs(args: argparse.Namespace) -> dict[str, Any]:
    database_file = getattr(args, "database_file", None)
    queries_file = getattr(args, "queries_file", None)
    if (database_file is None) != (queries_file is None):
        raise ValueError("--database-file and --queries-file must be supplied together")

    if database_file is None:
        db = generate_database(args.n, args.d, args.seed, args.coord_bits)
        queries = generate_queries(args.queries, args.d, args.seed, args.coord_bits)
        radius_sq, exact_info = choose_radius_squared(db, queries, args.radius_percentile)
        input_metadata: dict[str, Any] = {
            "dataset_name": "synthetic",
            "input_source": "deterministic_generator",
        }
    else:
        database_file = database_file.resolve()
        queries_file = queries_file.resolve()
        db = read_vectors(database_file)
        queries = read_vectors(queries_file)
        if len(db) != args.n or len(queries) != args.queries:
            raise ValueError(
                f"external input shape mismatch: database rows={len(db)} (expected {args.n}), "
                f"query rows={len(queries)} (expected {args.queries})"
            )
        if any(len(row) != args.d for row in db) or any(len(row) != args.d for row in queries):
            raise ValueError(f"all external vectors must have dimension {args.d}")
        coord_min = -(1 << (args.coord_bits - 1))
        coord_max = (1 << (args.coord_bits - 1)) - 1
        if any(value < coord_min or value > coord_max for row in db for value in row):
            raise ValueError(f"database coordinates must be in [{coord_min},{coord_max}]")
        if any(value < coord_min or value > coord_max for row in queries for value in row):
            raise ValueError(f"query coordinates must be in [{coord_min},{coord_max}]")
        if args.query_index < 0:
            raise ValueError("external inputs require an explicit --query-index")
        qi = max(0, min(args.query_index, len(queries) - 1))
        nearest_idx, nearest_sq = nearest_distance(db, queries[qi])
        radius_sq = int(args.radius_squared) if args.radius_squared is not None else nearest_sq
        exact_info = [{
            "query_index": qi,
            "nearest_index": nearest_idx,
            "nearest_distance_squared": nearest_sq,
            "radius_squared": radius_sq,
            "actual_exact_far": nearest_sq > radius_sq,
        }]
        database_indices = _load_indices(
            getattr(args, "database_original_indices_file", None), len(db), "database"
        )
        query_indices = _load_indices(
            getattr(args, "query_original_indices_file", None), len(queries), "query"
        )
        input_metadata = {
            "dataset_name": str(getattr(args, "dataset_name", "external")),
            "input_source": "external_files",
            "database_file": str(database_file),
            "queries_file": str(queries_file),
            "database_sha256": file_sha256(database_file),
            "queries_sha256": file_sha256(queries_file),
            "query_original_index": query_indices[qi] if query_indices is not None else None,
            "nearest_original_index": database_indices[nearest_idx] if database_indices is not None else None,
        }
    radius_override = getattr(args, "radius_squared", None)
    if radius_override is not None:
        radius_sq = int(radius_override)
        for item in exact_info:
            item["radius_squared"] = radius_sq
            item["actual_exact_far"] = item["nearest_distance_squared"] > radius_sq
    if args.query_index < 0:
        qi = 0
        for item in exact_info:
            if item["actual_exact_far"]:
                qi = int(item["query_index"])
                break
    else:
        qi = max(0, min(args.query_index, len(queries) - 1))
    selected_exact = exact_info[0] if database_file is not None else exact_info[qi]
    return {
        "database": db,
        "queries": queries,
        "query": queries[qi],
        "query_index": qi,
        "radius_squared": radius_sq,
        "exact_info": selected_exact,
        **input_metadata,
    }


def exact_log_fields(args: argparse.Namespace, shared: dict[str, Any]) -> dict[str, Any]:
    exact = shared["exact_info"]
    fields = {
        "seed": int(args.seed),
        "coord_bits": int(args.coord_bits),
        "query_count": int(args.queries),
        "query_index": int(shared["query_index"]),
        "radius_percentile": float(args.radius_percentile),
        "radius_squared": int(shared["radius_squared"]),
        "nearest_index": int(exact["nearest_index"]),
        "nearest_distance_squared": int(exact["nearest_distance_squared"]),
        "actual_exact_far": bool(exact["actual_exact_far"]),
    }
    for key in (
        "dataset_name",
        "input_source",
        "database_sha256",
        "queries_sha256",
        "query_original_index",
        "nearest_original_index",
    ):
        if shared.get(key) is not None:
            fields[key] = shared[key]
    return fields


def common_benchmark_record(
    method: str,
    backend: str,
    params: dict[str, Any],
    metrics: dict[str, Any],
    valid: bool,
    claim: str,
    args: argparse.Namespace,
    shared: dict[str, Any],
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    record = {
        **environment(method, backend),
        **params,
        **exact_log_fields(args, shared),
        **metrics,
        "proof_valid": bool(valid),
        "claim": claim,
    }
    if extra:
        record.update(extra)
    return record


def environment(method: str, backend: str) -> dict[str, Any]:
    return {
        "method": method,
        "backend": backend,
        "timestamp_unix": time.time(),
        "python": platform.python_version(),
        "platform": platform.platform(),
    }
