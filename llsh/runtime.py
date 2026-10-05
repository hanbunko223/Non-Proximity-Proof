"""Shared native E8-product index for the frozen LLSH and LFP profiles.

The entire database index is prepared before queries. Query results are lattice
classifier decisions, not exact distance claims or cryptographic certificates.
"""
from __future__ import annotations

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PTR = ct.c_void_p
VERSION = "e8-product-empty-score-v1"


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def native():
    source = Path(__file__).with_name("lattice.cpp")
    directory = ROOT / "artifacts/llsh_build"
    directory.mkdir(parents=True, exist_ok=True)
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    path = directory / ("lattice_" + sha256(source)[:16] + suffix)
    if not path.exists():
        temporary = path.with_name(path.name + f".{os.getpid()}.tmp")
        subprocess.run(["c++", "-std=c++17", "-O3", "-fPIC", "-shared", str(source), "-o", str(temporary)], check=True)
        temporary.replace(path)
    lib = ct.CDLL(str(path))
    lib.lattice_index_new.argtypes = [ct.c_int, ct.c_int]
    lib.lattice_index_new.restype = PTR
    lib.lattice_index_free.argtypes = [PTR]
    lib.lattice_index_free.restype = None
    lib.lattice_index_add.argtypes = [PTR, PTR, ct.c_int, ct.c_double, PTR, ct.c_int64, ct.c_int]
    lib.lattice_index_query.argtypes = [PTR, PTR, PTR]
    lib.lattice_coordinates.argtypes = [PTR, ct.c_int, ct.c_int, ct.c_int, PTR]
    lib.lattice_keys.argtypes = [PTR, ct.c_int, ct.c_int, ct.c_int, ct.c_double, PTR, ct.c_int64, ct.c_int, PTR]
    return lib


def pointer(array):
    return array.ctypes.data_as(PTR)


def encoding(coefficients, shifts, dimension, alpha, radius_squared):
    # Frozen manifest covers 128 tables. Conservative bounds hold for every
    # signed-int8 input vector, including previously unseen queries.
    matrix = coefficients[:, :128 * dimension]
    scale = alpha * math.sqrt(radius_squared)
    lower = np.where(matrix >= 0, -128 * matrix, 127 * matrix).sum(axis=0)
    upper = np.where(matrix >= 0, 127 * matrix, -128 * matrix).sum(axis=0)
    low = math.floor(float(np.min(lower / scale + shifts[:128 * dimension])) - 2)
    high = math.ceil(float(np.max(upper / scale + shifts[:128 * dimension])) + 2)
    bits = (high - low).bit_length()
    return {"coordinate_low": low, "coordinate_high": high, "component_bits": bits,
            "packed_bits": bits * dimension + dimension // 8, "coset_bits": dimension // 8}


def vectors(value, rows=None):
    array = np.asarray(value)
    shape_ok = array.ndim == 2 and array.shape[1] == 128 and len(array) > 0
    if not shape_ok or (rows is not None and len(array) != rows):
        raise ValueError("Expected a nonempty (N, 128) vector array")
    if array.dtype.kind not in "iuf" or not np.isfinite(array).all():
        raise ValueError("Coordinates must be finite numbers")
    if (array < -128).any() or (array > 127).any() or (array != np.floor(array)).any():
        raise ValueError("Coordinates must be signed 8-bit integers")
    return np.ascontiguousarray(array, dtype=np.float64)


def profile_arrays(profile, coefficients, shifts):
    if profile["version"] != VERSION or profile["family"] != "E8_product":
        raise ValueError("Unsupported classifier profile")
    dimension, tables = profile["dimension"], profile["tables"]
    if type(dimension) is not int or dimension not in (8, 16, 24, 32):
        raise ValueError("Invalid E8 product dimension")
    if type(tables) is not int or not 1 <= tables <= 128:
        raise ValueError("Invalid table count")
    if coefficients.shape != (128, 4096) or shifts.shape != (4096,):
        raise ValueError("Unexpected projection manifest shape")
    if coefficients.dtype != np.float64 or shifts.dtype != np.float64:
        raise ValueError("Projection manifest must use float64")
    if not np.isfinite(coefficients).all() or not np.isfinite(shifts).all():
        raise ValueError("Nonfinite projections")
    if profile["radius_squared"] != 49460 or profile["seed"] != 7:
        raise ValueError("Frozen SIFT profiles require radius squared 49460 and seed 7")
    weights = np.empty(tables, dtype=np.int64)
    alphas = np.empty(tables)
    encodings = []
    next_table = 0
    for group in profile["groups"]:
        lo, hi, weight = group["start_table"], group["end_table"], group["weight"]
        if any(type(x) is not int for x in (lo, hi, weight)) or lo != next_table or not lo < hi <= tables or not 1 <= weight <= 32767:
            raise ValueError("Groups must partition table IDs in order with positive integer weights")
        alpha = group["alpha"]
        if not math.isfinite(alpha) or alpha <= 0:
            raise ValueError("Widths must be finite and positive")
        enc = encoding(coefficients, shifts, dimension, alpha, profile["radius_squared"])
        if enc != group["encoding"] or enc["packed_bits"] >= 240 or not 1 <= enc["component_bits"] <= 31:
            raise ValueError("Invalid or noninjective declared encoding")
        encodings.extend([enc] * (hi - lo))
        weights[lo:hi] = weight
        alphas[lo:hi] = alpha
        next_table = hi
    if next_table != tables or type(profile["threshold"]) is not int or not 1 <= profile["threshold"] <= int(weights.sum()):
        raise ValueError("Invalid table coverage or threshold")
    return weights, alphas, encodings


class PreparedIndex:
    """In-memory database preprocessing followed by uncached single queries.

    Instances use a reusable output buffer and are not thread-safe.
    """

    def __init__(self, profile_path, database_path, lib=None):
        self.lib = native() if lib is None else lib
        self.handle = None
        profile_path = Path(profile_path).resolve()
        self.profile = json.loads(profile_path.read_text())
        self.profile_sha256 = sha256(profile_path)
        projection_path = profile_path.parent / self.profile["projection_file"]
        if sha256(projection_path) != self.profile["projection_sha256"]:
            raise ValueError("Projection digest mismatch")
        with np.load(projection_path, allow_pickle=False) as saved:
            coefficients, shifts = saved["coefficients"], saved["shifts"]
        self.weights, alphas, encodings = profile_arrays(self.profile, coefficients, shifts)
        self.dimension, self.tables = self.profile["dimension"], self.profile["tables"]
        self.matrix = np.ascontiguousarray(coefficients[:, :self.tables * self.dimension])
        if sha256(database_path) != self.profile["dataset_sha256"]["database_centered_int16.npy"]:
            raise ValueError("Database differs from this frozen profile's benchmark snapshot")
        database = vectors(np.load(database_path, allow_pickle=False), self.profile["database_rows"])
        self.empty = np.empty(self.tables, dtype=np.uint8)
        self.unique_buckets = []
        self.handle = self.lib.lattice_index_new(self.dimension, 2)
        if not self.handle:
            raise MemoryError("Could not allocate lattice index")
        try:
            for table in range(self.tables):
                lo, hi = table * self.dimension, (table + 1) * self.dimension
                projected = np.ascontiguousarray(database @ self.matrix[:, lo:hi])
                shift = np.ascontiguousarray(shifts[lo:hi])
                enc = encodings[table]
                size = self.lib.lattice_index_add(self.handle, pointer(projected), len(database),
                    float(alphas[table]) * math.sqrt(self.profile["radius_squared"]), pointer(shift),
                    enc["coordinate_low"], enc["component_bits"])
                if size < 0:
                    raise ValueError(f"Table {table}: lattice label outside declared bounds")
                self.unique_buckets.append(size)
        except BaseException:
            self.close()
            raise

    def query(self, query):
        if self.handle is None:
            raise RuntimeError("Index is closed")
        query = np.asarray(query)
        if query.shape != (128,):
            raise ValueError("Query must have exactly 128 coordinates")
        q = vectors(query[None, :], 1)[0]
        projected = np.ascontiguousarray(q @ self.matrix)
        count = self.lib.lattice_index_query(self.handle, pointer(projected), pointer(self.empty))
        if count < 0:
            raise ValueError("Query label outside declared bounds")
        score = int(self.weights @ self.empty)
        return {"method": self.profile["method"], "classified_far": score >= self.profile["threshold"],
                "weighted_empty_score": score, "empty_tables": int(count), "empty_by_table": self.empty.copy()}

    def close(self):
        if self.handle is not None:
            self.lib.lattice_index_free(self.handle)
            self.handle = None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


def confusion(truth, prediction):
    return {"TP": int((truth & prediction).sum()), "FP": int((~truth & prediction).sum()),
            "TN": int((~truth & ~prediction).sum()), "FN": int((truth & ~prediction).sum())}


def cli(profile_path):
    profile_path = Path(profile_path).resolve()
    profile = json.loads(profile_path.read_text())
    parser = argparse.ArgumentParser(description=f"Evaluate and benchmark {profile['method']} (classifier only).")
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data/sift_100k_1k")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "artifacts" / profile["method"].lower())
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("--rounds must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    # Compilation and library initialization complete before timing database setup.
    lib = native()
    start = time.perf_counter()
    with PreparedIndex(profile_path, args.data_dir / "database_centered_int16.npy", lib) as index:
        preprocessing = time.perf_counter() - start
        for name in ("queries_centered_int16.npy", "nearest_distance_squared.npy"):
            if sha256(args.data_dir / name) != profile["dataset_sha256"][name]:
                raise ValueError(f"Benchmark data digest mismatch: {name}")
        queries = np.load(args.data_dir / "queries_centered_int16.npy", allow_pickle=False)
        truth = np.load(args.data_dir / "nearest_distance_squared.npy", allow_pickle=False) > profile["radius_squared"]
        predictions = np.empty(len(queries), dtype=bool)
        scores = np.empty(len(queries), dtype=np.int64)
        empties = np.empty((index.tables, len(queries)), dtype=np.uint8)
        latencies = []
        for repeat in range(args.rounds):
            for i, query in enumerate(queries):
                tick = time.perf_counter_ns()
                answer = index.query(query)
                latencies.append((time.perf_counter_ns() - tick) / 1e9)
                if repeat > 0 and (answer["weighted_empty_score"] != scores[i] or not np.array_equal(empties[:, i], answer["empty_by_table"])):
                    raise RuntimeError("Unstable query result across repetitions")
                predictions[i] = answer["classified_far"]
                scores[i] = answer["weighted_empty_score"]
                empties[:, i] = answer["empty_by_table"]
        cm = confusion(truth, predictions)
        if cm != profile["tuning_result"]["confusion"]:
            raise RuntimeError(f"Results differ from frozen profile: {cm}")
        steady = latencies[1:] if len(latencies) > 1 else latencies
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
        result = {"method": profile["method"], "profile_sha256": index.profile_sha256,
            "database_rows": profile["database_rows"], "queries": len(queries), "radius_squared": profile["radius_squared"],
            "confusion": cm, "accuracy": (cm["TP"] + cm["TN"]) / len(queries),
            "false_positive_rate": cm["FP"] / int((~truth).sum()), "true_far_recall": cm["TP"] / int(truth.sum()),
            "index_preprocessing_seconds": preprocessing, "first_query_seconds": latencies[0],
            "query_median_seconds": float(np.median(steady)), "query_p95_seconds": float(np.quantile(steady, .95)),
            "peak_RSS_bytes": int(rss), "rounds": args.rounds, "query_measurements": len(latencies),
            "total_unique_bucket_labels": sum(index.unique_buckets), "tables": index.tables,
            "timing_scope": "Hash index only: preprocessing includes profile/data checks and index construction; query includes validation, projection, E8 decoding, bucket lookup, weighted score, and result construction. Compilation excluded. No PCS or proof verification.",
            "evaluation": "Same 1000 tuning queries; no held-out generalization guarantee.",
            "proof_system_benchmarked": False, "BLAS_threads_requested": os.environ["OPENBLAS_NUM_THREADS"]}
        np.savez_compressed(args.output_dir / "predictions.npz", scores=scores, predicted_far=predictions,
                            exact_far=truth, empty_by_table=empties)
        write_json(args.output_dir / "benchmark.json", result)
        print(json.dumps(result, indent=2))
