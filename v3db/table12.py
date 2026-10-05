#!/usr/bin/env python3
"""Portable entry point for Table 12's trained, capacity-64 V3DB implementation."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_index(path):
    import numpy as np
    with np.load(path) as saved:
        index = {name: saved[name].copy() for name in
                 ("centers", "codebooks", "codes", "list_order", "list_offsets", "counts")}
    assert index["centers"].shape == (2048, 128)
    assert index["codebooks"].shape == (8, 256, 16)
    assert index["codes"].shape == (100000, 8)
    assert index["list_offsets"].shape == (2049,)
    assert index["counts"].max() <= 64 and index["counts"].sum() == 100000
    assert np.array_equal(np.diff(index["list_offsets"]), index["counts"])
    assert index["list_offsets"][0] == 0
    assert np.array_equal(np.sort(index["list_order"]), np.arange(100000))
    return index


def selected_lists(index, query):
    import numpy as np
    distances = ((index["centers"] - query) ** 2).sum(axis=1)
    return np.lexsort((np.arange(2048), distances))[:16]


def list_rows(index, cluster):
    offsets = index["list_offsets"]
    return index["list_order"][offsets[cluster]:offsets[cluster + 1]]


def approximate_distance(index, query, selected):
    import numpy as np
    best = None
    segments = np.arange(8)
    for cluster in selected:
        rows = list_rows(index, cluster)
        if not len(rows):
            continue
        residual = (query - index["centers"][cluster]).reshape(8, 16)
        lookup = ((index["codebooks"] - residual[:, None, :]) ** 2).sum(axis=2)
        value = int(lookup[segments[None, :], index["codes"][rows]].sum(axis=1).min())
        best = value if best is None else min(best, value)
    if best is None:
        raise ValueError("No valid candidates in the probed lists")
    return best


def list_payload(index, cluster):
    rows = list_rows(index, cluster)
    padding = 64 - len(rows)
    return ([1] * len(rows) + [0] * padding,
            rows.tolist() + [0] * padding,
            index["codes"][rows].tolist() + [[0] * 8 for _ in range(padding)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("accuracy", "inspect", "prove"))
    parser.add_argument("--query-index", type=int, default=574)
    parser.add_argument("--index", type=Path, help="Use an explicitly supplied retrained index instead of the frozen one")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "artifacts/v3db_table12")
    args = parser.parse_args()
    if not 0 <= args.query_index < 1000:
        parser.error("query index must be between 0 and 999")
    import numpy as np
    from common.accuracy_benchmark import confusion, metrics

    profile = json.loads((ROOT / "v3db/trained_profile.json").read_text())
    path = args.index or ROOT / "v3db/trained_index.npz"
    if args.index is None and digest(path) != profile["index_sha256"]:
        raise ValueError("Frozen trained V3DB index changed")
    data = ROOT / "data/sift_100k_1k"
    expected_data = json.loads((ROOT / "llsh/profile.json").read_text())["dataset_sha256"]
    for name, expected in expected_data.items():
        if digest(data / name) != expected:
            raise ValueError(f"Frozen data changed: {name}")
    index = load_index(path)
    queries = np.load(data / "queries_centered_int16.npy").astype(np.int64)
    exact = np.load(data / "nearest_distance_squared.npy")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.command == "accuracy":
        predictions = np.array([approximate_distance(index, q, selected_lists(index, q)) > 49460 for q in queries])
        cm = confusion(exact > 49460, predictions)
        result = {"confusion": cm, **metrics(cm), "frozen_index": args.index is None}
        if args.index is None:
            assert cm == {"TP": 413, "FP": 26, "TN": 475, "FN": 86}
    else:
        query = queries[args.query_index]
        selected = selected_lists(index, query)
        approximate = approximate_distance(index, query, selected)
        result = {"query_index": args.query_index, "approximate_nearest_squared": approximate,
                  "exact_nearest_squared": int(exact[args.query_index]),
                  "classifier_accepted": approximate > 49460, "selected_lists": selected.tolist(),
                  "list_capacity": 64, "frozen_index": args.index is None}
        if args.command == "prove" and result["classifier_accepted"]:
            env = {**os.environ, "PYO3_PYTHON": sys.executable,
                   "RAYON_NUM_THREADS": os.environ.get("RAYON_NUM_THREADS", "8")}
            os.environ["RAYON_NUM_THREADS"] = env["RAYON_NUM_THREADS"]
            subprocess.run(["cargo", "build", "--release", "--locked"], cwd=ROOT / "v3db", env=env, check=True)
            from zk_IVF_PQ.zk_IVF_PQ import py_circuit_ivf_pq_radius_proof, py_merkle_cluster_i64
            started = time.perf_counter()
            # Roots cover all lists, independently of which query was selected.
            roots = [int(py_merkle_cluster_i64(c, *list_payload(index, c))) for c in range(2048)]
            snapshot_seconds = time.perf_counter() - started
            payloads = [list_payload(index, c) for c in selected]
            started = time.perf_counter()
            build, prove, verify, size, rss, gates, root, book = py_circuit_ivf_pq_radius_proof(
                query.tolist(), index["centers"].tolist(), selected.tolist(),
                [p[2] for p in payloads], [p[0] for p in payloads], [p[1] for p in payloads],
                index["codebooks"].tolist(), roots, 49460)
            result.update({"proof_valid": True, "native_circuit_build_seconds": build,
                "prover_seconds": prove, "verifier_seconds": verify, "compressed_proof_bytes": size,
                "native_call_wall_seconds": time.perf_counter() - started,
                "list_commitment_seconds": snapshot_seconds,
                "sampled_peak_rss_bytes": rss, "gate_count": gates,
                "global_ivf_root": root, "codebooks_root": book,
                "whole_process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
                    (1 if sys.platform == "darwin" else 1024),
                "timing_scope": "Native prover excludes compilation, circuit construction, outer witness assignment and compression; verification uses the uncompressed proof; reported size is compressed."})
        elif args.command == "prove":
            result["proof_valid"] = False
            result["reason"] = "Not proven far: trained IVF-PQ minimum does not exceed the radius"
    (args.output_dir / (args.command + ".json")).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
