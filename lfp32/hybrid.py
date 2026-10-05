#!/usr/bin/env python3
"""Measure 32-table E=24/E=27 hybrids on the 499 genuinely far queries."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from hybrid.runtime import BINARY as EXACT_BINARY, HybridProver, HybridVerifier, build_backend as build_exact
from llsh.proof import (BINARY as LATTICE_BINARY, DEFAULT_SRS, ROOT, build_backend,
                        environment, prepare_inputs, setup_snapshot)
from llsh.runtime import confusion, sha256, write_json

OUT = ROOT / "artifacts/hybrid32"
EXPECTED = {24: {"lattice": 387, "exact_flock": 112},
            27: {"lattice": 254, "exact_flock": 245}}


def profile_path(threshold):
    if threshold not in EXPECTED:
        raise ValueError("Only frozen E=24 and E=27 profiles are supported")
    return ROOT / "lfp32" / ("profile_e24.json" if threshold == 24 else "profile.json")


def prepare_snapshot(threshold):
    if threshold == 27:
        return setup_snapshot("LFP32", workers=8)
    build_backend()
    projections, database, conversion = prepare_inputs()
    profile = profile_path(threshold)
    directory = OUT / "e24"
    directory.mkdir(parents=True, exist_ok=True)
    snapshot = directory / "snapshot"
    if not snapshot.exists():
        started = time.perf_counter()
        with (directory / "setup.log").open("w") as log:
            subprocess.run([str(LATTICE_BINARY), "lattice-setup", "--snapshot", str(snapshot),
                "--srs", str(DEFAULT_SRS), "--profile", str(profile), "--projections", str(projections),
                "--database", str(database), "--workers", "8"], env=environment(8), stdout=log, stderr=log, check=True)
        write_json(directory / "setup_client.json", {"process_wall_seconds": time.perf_counter()-started,
            "input_export": conversion, "common_SRS_path": str(DEFAULT_SRS)})
    meta = json.loads((snapshot / "metadata.json").read_text())
    for key, path in [("profile_sha256", profile), ("projections_binary_sha256", projections),
                      ("database_int16_sha256", database), ("srs_sha256", DEFAULT_SRS)]:
        if meta[key] != sha256(path):
            raise ValueError("Snapshot differs from frozen inputs: " + key)
    return snapshot


def inputs(threshold):
    profile = json.loads(profile_path(threshold).read_text())
    assert profile["tables"] == 32 and profile["threshold"] == threshold
    assert len(profile["groups"]) == 1 and profile["groups"][0]["alpha"] == 4.6 and profile["groups"][0]["weight"] == 1
    data = ROOT / "data/sift_100k_1k"
    for name, digest in profile["dataset_sha256"].items():
        assert sha256(data / name) == digest, name
    assert sha256(profile_path(threshold).parent / profile["projection_file"]) == profile["projection_sha256"]
    distances = np.load(data / "nearest_distance_squared.npy")
    verified = np.load(ROOT / "artifacts/thresh_accuracy/verified_nearest_distance_squared.npy")
    assert np.array_equal(distances, verified)
    queries = np.load(data / "queries_centered_int16.npy")
    far = distances > 49460
    ids = np.flatnonzero(far).tolist()
    assert len(ids) == 499
    flags = np.load(ROOT / "artifacts/lattice_compact/lfp32/predictions.npz")["empty_by_table"]
    assert flags.shape == (32, 1000)
    scores = flags.sum(axis=0)
    accepted = scores >= threshold
    assert confusion(far, accepted) == profile["tuning_result"]["confusion"]
    routes = {i: "lattice" if accepted[i] else "exact_flock" for i in ids}
    assert {k: sum(r == k for r in routes.values()) for k in EXPECTED[threshold]} == EXPECTED[threshold]
    return queries, ids, scores, flags, routes


def fingerprint(threshold, snapshot, ids):
    paths = [Path(__file__).resolve(), ROOT / "hybrid/runtime.py", ROOT / "llsh/proof.py",
             ROOT / "hybrid/exact_flock/Cargo.toml", ROOT / "hybrid/exact_flock/Cargo.lock",
             *sorted((ROOT / "hybrid/exact_flock").rglob("*.rs")),
             *sorted((ROOT / "llsh/kzh_gnark").glob("*.go"))]
    return {"version": "compact-32table-hybrid-benchmark-v1", "threshold": threshold,
            "workers": 8, "radius_squared": 49460, "query_indices": ids,
            "profile_sha256": sha256(profile_path(threshold)),
            "snapshot_metadata_sha256": sha256(snapshot / "metadata.json"),
            "exact_binary_sha256": sha256(EXACT_BINARY), "lattice_binary_sha256": sha256(LATTICE_BINARY),
            "dataset_sha256": json.loads(profile_path(threshold).read_text())["dataset_sha256"],
            "source_sha256": {str(p.relative_to(ROOT)): sha256(p) for p in paths}}


def run(threshold):
    build_exact()
    snapshot = prepare_snapshot(threshold)
    queries, ids, scores, flags, routes = inputs(threshold)
    directory = OUT / f"e{threshold}"
    directory.mkdir(parents=True, exist_ok=True)
    expected = fingerprint(threshold, snapshot, ids)
    fp = directory / "fingerprint.json"
    if fp.exists():
        assert json.loads(fp.read_text()) == expected, "Cannot resume different implementation or inputs"
    else:
        write_json(fp, expected)
    journal = directory / "queries.jsonl"
    rows = [json.loads(line) for line in journal.read_text().splitlines()] if journal.exists() else []
    assert [r["query_index"] for r in rows] == ids[:len(rows)]
    assert all(r["verified"] and r["accepted"] and r["backend"] == routes[r["query_index"]] for r in rows)
    if len(rows) < 499:
        segment = len(list(directory.glob("initialization_*.json")))
        with HybridProver("LFP32", snapshot=snapshot, profile=profile_path(threshold), log_dir=directory) as prover, \
             HybridVerifier("LFP32", snapshot=snapshot, profile=profile_path(threshold), log_dir=directory) as verifier:
            assert prover.lattice.ready["snapshot_id"] == verifier.lattice.ready["snapshot_id"]
            write_json(directory / f"initialization_{segment}.json", {"prover": prover.ready, "verifier": verifier.ready})
            # Check the full classifier before timing; this does not cache any
            # query result in the services, and generates no proofs for near queries.
            for qi, q in enumerate(queries):
                c = prover.lattice.request("classify", q.tolist())
                assert c["weighted_empty_score"] == int(scores[qi])
                assert c["classifier_accepted"] == bool(scores[qi] >= threshold)
                assert c["empty_by_table"] == flags[:, qi].tolist()
            write_json(directory / "classification_validation.json", {"queries_checked": 1000,
                "table_flags_checked": 32000, "all_match": True})
            print(f"E={threshold}: services ready; all 1000 classifications validated", flush=True)
            with journal.open("a") as log:
                for position in range(len(rows), len(ids)):
                    qi = ids[position]
                    query = queries[qi].tolist()
                    # Only the query enters routing. Labels select this workload
                    # and audit it, never influence the hybrid's branch selection.
                    result = prover.prove(query, directory / "proofs" / str(qi))
                    assert result["accepted"] and result["backend"] == routes[qi]
                    if result["backend"] == "lattice":
                        assert result["lattice"]["opening_count"] == threshold
                    else:
                        assert result["lattice"]["opening_count"] == 0
                    verifier.verify(query, result["certificate"])
                    row = {"query_index": qi, "segment": segment, "verified": True, **result}
                    log.write(json.dumps(row, separators=(",", ":")) + "\n")
                    log.flush()
                    rows.append(row)
                    write_json(directory / "progress.json", {"threshold": threshold, "completed": len(rows),
                        "total": 499, "last_query_index": qi, "last_backend": result["backend"], "updated_unix": time.time()})
                    print(f"E={threshold}: {len(rows)}/499 verified (query {qi}, {result['backend']})", flush=True)
    assert len(rows) == 499
    counts = {k: sum(r["backend"] == k for r in rows) for k in EXPECTED[threshold]}
    assert counts == EXPECTED[threshold]
    result = {"method": f"32-table LSH E={threshold}+Exact-Flock", "threshold": threshold,
              "far_queries": 499, "verified_certificates": 499, "route_counts": counts,
              "mean_prover_seconds": math.fsum(r["prover_seconds"] for r in rows)/499,
              "false_positive_queries_proved": 0, "prior_database_binding_added": False,
              "timing_scope": "Full hybrid response: classification/routing, fallback distance scan, witness generation, commitments/openings, serialization, file output and IPC. Excludes preprocessing, initialization, compilation and verification. Fresh proofs for every query and each hybrid."}
    write_json(directory / "summary.json", result)
    print(f"E={threshold}: mean prover time {result['mean_prover_seconds']:.6f} s", flush=True)
    return result


def preserve():
    original = json.loads((OUT / "preserved_sha256.json").read_text())
    assert all(sha256(ROOT / name) == digest for name, digest in original.items())
    write_json(OUT / "preservation.json", {"files_checked": len(original), "all_unchanged": True})


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--threshold", choices=("24", "27", "both"), default="both")
    args = parser.parse_args()
    for threshold in ((24,27) if args.threshold == "both" else (int(args.threshold),)):
        run(threshold)
    preserve()


if __name__ == "__main__":
    main()
