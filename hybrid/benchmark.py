#!/usr/bin/env python3
"""Measure only genuinely far SIFT queries; final reporting is means only."""
import argparse
import json
import math
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hybrid.runtime import BINARY, ROOT, OUT, VERSION, HybridProver, HybridVerifier, build_backend, setup_snapshot
from llsh.runtime import sha256, write_json
import numpy as np


def data_and_fingerprint(method, snapshot):
    data = ROOT / "data/sift_100k_1k"
    profile = json.loads((ROOT / method.lower() / "profile.json").read_text())
    for name, digest in profile["dataset_sha256"].items():
        if sha256(data / name) != digest:
            raise ValueError(f"Frozen input changed: {name}")
    distances = np.load(data / "nearest_distance_squared.npy")
    if not np.array_equal(distances, np.load(ROOT / "artifacts/thresh_accuracy/verified_nearest_distance_squared.npy")):
        raise ValueError("Labels differ from prior integer-distance verification")
    ids = np.flatnonzero(distances > 49460).tolist()
    assert len(ids) == 499
    queries = np.load(data / "queries_centered_int16.npy")
    model = np.load(ROOT / f"artifacts/lfp_tuning/{method}_predictions.npz")
    expected_route = {i: "lattice" if model["predicted_far"][i] else "exact_flock" for i in ids}
    sources = [*list((ROOT / "hybrid").rglob("*.rs")), *list((ROOT / "hybrid").glob("*.py")),
        ROOT / "hybrid/exact_flock/Cargo.toml", ROOT / "hybrid/exact_flock/Cargo.lock",
        ROOT / "llsh/proof.py", *list((ROOT / "llsh/kzh_gnark").glob("*.go"))]
    fingerprint = {"version": VERSION, "method": method, "queries": ids, "workers": 8,
        "radius_squared": 49460, "profile_sha256": sha256(ROOT / method.lower() / "profile.json"),
        "snapshot_metadata_sha256": sha256(snapshot / "metadata.json"),
        "dataset_sha256": profile["dataset_sha256"], "exact_binary_sha256": sha256(BINARY),
        "source_sha256": {str(p.relative_to(ROOT)): sha256(p) for p in sources}}
    return queries, ids, expected_route, fingerprint


def records(path):
    if not path.exists():
        return []
    # Each record is appended only after a certificate has verified. Reject
    # partial/corrupt lines rather than silently counting an incomplete query.
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def run(method):
    build_backend()
    snapshot = setup_snapshot(method, workers=8)
    queries, ids, expected, fingerprint = data_and_fingerprint(method, snapshot)
    directory = OUT / method.lower()
    directory.mkdir(parents=True, exist_ok=True)
    fp = directory / "fingerprint.json"
    if fp.exists():
        if json.loads(fp.read_text()) != fingerprint:
            raise ValueError("Cannot resume a benchmark with different code, profile, or inputs")
    else:
        write_json(fp, fingerprint)
    journal = directory / "queries.jsonl"
    previous = records(journal)
    if [r["query_index"] for r in previous] != ids[:len(previous)]:
        raise ValueError("Checkpoint is not an ordered prefix of the 499 far queries")
    if any(not r["verified"] or not r["accepted"] or r["backend"] != expected[r["query_index"]] for r in previous):
        raise ValueError("Invalid checkpoint record")
    if len(previous) < len(ids):
        segment = len(list(directory.glob("initialization_*.json")))
        with HybridProver(method, snapshot=snapshot, log_dir=directory) as prover, HybridVerifier(method, snapshot=snapshot, log_dir=directory) as verifier:
            write_json(directory / f"initialization_{segment}.json", {"prover": prover.ready, "verifier": verifier.ready})
            if prover.lattice.ready["snapshot_id"] != verifier.lattice.ready["snapshot_id"]:
                raise ValueError("Prover/verifier snapshots differ")
            with journal.open("a") as log:
                for position in range(len(previous), len(ids)):
                    qi = ids[position]
                    query = queries[qi].tolist()
                    # All preprocessing has finished. HybridProver has no access
                    # to truth labels, expected routes, or this benchmark's IDs.
                    result = prover.prove(query, directory / "proofs" / str(qi))
                    assert result["accepted"] and result["backend"] == expected[qi], (method, qi)
                    verifier.verify(query, result["certificate"])
                    record = {"query_index": qi, "segment": segment, "verified": True, **result}
                    log.write(json.dumps(record, separators=(",", ":")) + "\n")
                    log.flush()
                    previous.append(record)
                    write_json(directory / "progress.json", {"method": method, "completed": position + 1,
                        "total": len(ids), "last_query_index": qi, "last_backend": result["backend"],
                        "updated_unix": time.time()})
                    print(f"{method}+Exact-Flock: {position + 1}/499 verified (query {qi}, {result['backend']})", flush=True)
    assert len(previous) == 499
    counts = {backend: sum(r["backend"] == backend for r in previous) for backend in ("lattice", "exact_flock")}
    assert counts == ({"lattice": 434, "exact_flock": 65} if method == "LLSH" else {"lattice": 315, "exact_flock": 184}), counts
    mean = math.fsum(r["prover_seconds"] for r in previous) / 499
    summary = {"method": method + "+Exact-Flock", "far_queries": 499, "verified_certificates": 499,
        "route_counts": counts, "mean_prover_seconds": mean,
        "timing_scope": "Full hybrid response, including failed lattice classification on fallback, exact scan, witness/proof generation, serialization, file output and IPC. Preprocessing, initialization, compilation and verification excluded.",
        "false_positive_queries_proved": 0, "prior_database_binding_added": False}
    write_json(directory / "summary.json", summary)
    return summary


def preserve_sources():
    original = json.loads((OUT / "preserved_sources.json").read_text())
    changed = [p for p, digest in original.items() if sha256(ROOT / p) != digest]
    if changed:
        raise ValueError(f"Original source changed: {changed}")
    data_hashes = json.loads((ROOT / "llsh/profile.json").read_text())["dataset_sha256"]
    for name, digest in data_hashes.items():
        if sha256(ROOT / "data/sift_100k_1k" / name) != digest:
            raise ValueError(f"Original dataset changed: {name}")
    frozen_profiles = []
    for method in ("llsh", "lfp"):
        fingerprint = OUT / method / "fingerprint.json"
        if fingerprint.exists():
            expected = json.loads(fingerprint.read_text())
            profile_path = ROOT / method / "profile.json"
            if sha256(profile_path) != expected["profile_sha256"]:
                raise ValueError(f"Frozen {method} profile changed")
            profile = json.loads(profile_path.read_text())
            if sha256(profile_path.parent / profile["projection_file"]) != profile["projection_sha256"]:
                raise ValueError("Frozen projection coefficients changed")
            frozen_profiles.append(method)
    write_json(OUT / "preservation.json", {"original_source_files_checked": len(original),
        "dataset_files_checked": list(data_hashes), "frozen_profiles_checked": frozen_profiles,
        "all_unchanged": True})


def main(default_method="both"):
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--method", choices=("LLSH", "LFP", "both"), default=default_method)
    args = parser.parse_args()
    methods = ("LLSH", "LFP") if args.method == "both" else (args.method,)
    result = [run(method) for method in methods]
    preserve_sources()
    for row in result:
        print(f"{row['method']}: mean prover time {row['mean_prover_seconds']:.6f} s over 499 actually far queries", flush=True)


if __name__ == "__main__":
    main()
