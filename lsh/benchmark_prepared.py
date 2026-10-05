#!/usr/bin/env python3
"""Reproducible before/after benchmark against one fixed trusted LSH snapshot."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lsh.prepared import PreparedLSH, build_backend
from common.accuracy_benchmark import make_lsh_projection_stream, pack_lsh_labels


def summarize(rows, key):
    values = [r[key] for r in rows]
    return {"median": statistics.median(values), "min": min(values), "max": max(values)}


def validate(prover, verifier, queries, snapshot, srs, out):
    report = {}
    proof = out / "validation/query_proof.json"
    q = queries[574].tolist()
    assert prover.request("prove", q, proof)["classifier_accepted"]
    assert verifier.request("verify", q, proof)["valid"]
    original = proof.read_bytes()
    for field in ("query_labels", "evaluation_values", "opening_values"):
        p = json.loads(original)
        p[field][0] = str(int(p[field][0]) + 1)
        proof.write_text(json.dumps(p))
        assert not verifier.request("verify", q, proof, check=False)["ok"], field
        report[f"altered_{field}_rejected"] = True
    p = json.loads(original)
    p["evaluation_values"][0] = "0"
    proof.write_text(json.dumps(p))
    assert not verifier.request("verify", q, proof, check=False)["ok"]
    report["zero_evaluation_rejected"] = True
    for mapping in (p["opening_artifacts"][:-1], [p["opening_artifacts"][0]] * 16):
        p = json.loads(original)
        p["opening_artifacts"] = mapping
        proof.write_text(json.dumps(p))
        assert not verifier.request("verify", q, proof, check=False)["ok"]
    report["missing_duplicate_tables_rejected"] = True
    proof.write_bytes(original)
    assert not verifier.request("verify", queries[0].tolist(), proof, check=False)["ok"]
    report["wrong_query_rejected"] = True
    artifact = proof.parent / "openings/C_L_0.query.artifact"
    raw = artifact.read_bytes()
    for offset in (16, 64, 1600, len(raw) - 1):
        bad = bytearray(raw)
        bad[offset] ^= 1
        artifact.write_bytes(bad)
        assert not verifier.request("verify", q, proof, check=False)["ok"]
    artifact.write_bytes(raw)
    report["altered_commitment_and_opening_rejected"] = True
    artifact.write_bytes(raw[:-1])
    assert not verifier.request("verify", q, proof, check=False)["ok"]
    artifact.write_bytes(raw)
    report["truncated_opening_rejected"] = True
    database = np.load(ROOT / "data/sift_100k_1k/database_centered_int16.npy", mmap_mode="r")
    for i in (0, 123, 99999):
        result = prover.request("prove", database[i].tolist(), out / f"collision_{i}/query_proof.json")
        assert not result["classifier_accepted"] and result["opening_count"] == 0
    report["database_member_queries_rejected"] = True
    # Independent Python label arithmetic, including negative floor division.
    projections, shifts = make_lsh_projection_stream(256, 128, 7, 8)
    inner = queries.astype(np.int64) @ projections
    expected = np.empty((1000, 16), dtype=object)
    for t in range(16):
        packed = pack_lsh_labels(inner[:, t*16:(t+1)*16], shifts[t*16:(t+1)*16], 32768, 64, 8)
        expected[:, t] = [str(int(a) | (int(b) << 64)) for a, b in packed[:, :2]]
    for qi, query in enumerate(queries):
        assert prover.request("labels", query.tolist())["labels"] == expected[qi].tolist()
    report["all_1000_query_labels_match_python"] = True
    # At least five different query points exercise the same prepared state.
    accepted = []
    for qi in range(30):
        path = out / f"distinct/{qi}/query_proof.json"
        result = prover.request("prove", queries[qi].tolist(), path)
        if result["classifier_accepted"]:
            assert verifier.request("verify", queries[qi].tolist(), path)["valid"]
            accepted.append(qi)
        if len(accepted) == 5:
            break
    assert len(accepted) == 5
    report["distinct_accepted_queries_verified"] = accepted
    legacy = ROOT / "SNARKPEG_Commit/cmake-build-release/VICsrc/lsh_verify_query"
    if legacy.exists():
        env = {**os.environ, "ZKCNN_KZH_BIN": str(out / "baseline/zkcnn_kzh_cli"), "ZKCNN_KZH_SRS_DIR": str(out / "legacy_srs")}
        if not Path(env["ZKCNN_KZH_BIN"]).exists():
            env["ZKCNN_KZH_BIN"] = str(ROOT / "SNARKPEG_Commit/kzh_gnark/zkcnn_kzh_cli")
        result = subprocess.run([str(legacy), "--snapshot-dir", str(snapshot), "--query", str(out / "query574.txt"), "--proof", str(proof)], cwd=ROOT / "SNARKPEG_Commit", env=env, capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        report["original_native_verifier_accepts_new_proof"] = True
    return report


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "artifacts/lsh_optimized")
    parser.add_argument("--snapshot", type=Path)
    parser.add_argument("--srs", type=Path)
    parser.add_argument("--repeats", type=int, default=20)
    parser.add_argument("--baseline-repeats", type=int, default=3)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    snapshot = (args.snapshot or out / "snapshot_sift100k_T16_k16_w32768_p8").resolve()
    srs = (args.srs or out / "kzh_n17.srs").resolve()
    build_backend()
    queries = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")
    q = queries[574].tolist()
    (out / "query574.txt").write_text(" ".join(map(str, q)) + "\n")
    (out / "legacy_srs").mkdir(exist_ok=True)
    link = out / "legacy_srs/bls12_381_KZH4_gnark_n17.srs"
    if not link.exists():
        link.symlink_to(srs)
    results = {"environment": {"platform": platform.platform(), "logical_cpus": os.cpu_count(), "go": subprocess.check_output(["go", "version"], text=True).strip()},
               "profile": json.loads((snapshot / "metadata.json").read_text()), "query_index": 574,
               "preprocessing": json.loads((snapshot / "preprocessing_metrics.json").read_text()),
               "worker_trials": {}, "baseline": []}
    # A bounded worker-count sweep, followed by a fresh service for final measurements.
    for workers in (1, 2, 4, 6, 8):
        with PreparedLSH(snapshot, srs, workers=workers) as p:
            rows = [p.request("prove", q, out / f"workers_{workers}/query_proof.json") for _ in range(6)]
            assert all(r["classifier_accepted"] for r in rows)
            results["worker_trials"][str(workers)] = {"initialization": p.ready, "rows": rows, "warm_response": summarize(rows[1:], "client_roundtrip_sec")}
    workers = min(results["worker_trials"], key=lambda w: results["worker_trials"][w]["warm_response"]["median"])
    results["selected_workers"] = int(workers)
    with PreparedLSH(snapshot, srs, workers=int(workers)) as p, PreparedLSH(snapshot, srs, mode="verifier", workers=int(workers)) as v:
        results["prover_initialization"], results["verifier_initialization"] = p.ready, v.ready
        rows, verify_rows = [], []
        for i in range(args.repeats + 1):
            proof = out / "measured/query_proof.json"
            rows.append(p.request("prove", q, proof))
            verify_rows.append(v.request("verify", q, proof))
            assert rows[-1]["classifier_accepted"] and verify_rows[-1]["valid"]
        results["first_proof"], results["first_verification"] = rows[0], verify_rows[0]
        results["prover_rows"], results["verifier_rows"] = rows[1:], verify_rows[1:]
        results["prover_response"] = summarize(rows[1:], "client_roundtrip_sec")
        results["prover_compute"] = summarize(rows[1:], "compute_sec")
        results["verification"] = summarize(verify_rows[1:], "client_roundtrip_sec")
        results["validation"] = validate(p, v, queries, snapshot, srs, out)
    print(json.dumps({k: results[k] for k in ("selected_workers", "prover_response", "verification", "validation")}, indent=2), flush=True)
    legacy_query = ROOT / "SNARKPEG_Commit/cmake-build-release/VICsrc/lsh_query_p"
    baseline_bin = out / "baseline/zkcnn_kzh_cli"
    if not baseline_bin.exists():
        baseline_bin = ROOT / "SNARKPEG_Commit/kzh_gnark/zkcnn_kzh_cli"
    env = {**os.environ, "ZKCNN_KZH_BIN": str(baseline_bin), "ZKCNN_KZH_SRS_DIR": str(out / "legacy_srs")}
    for i in range(args.baseline_repeats):
        proof = out / "baseline" / f"run_{i}/query_proof.json"
        log = out / "baseline" / f"run_{i}.json"
        started = time.perf_counter()
        run = subprocess.run([str(legacy_query), "--snapshot-dir", str(snapshot), "--query", str(out / "query574.txt"), "--proof-out", str(proof), "--json-log", str(log)], cwd=ROOT / "SNARKPEG_Commit", env=env, capture_output=True, text=True)
        (out / "baseline" / f"run_{i}.log").write_text(run.stdout + run.stderr)
        assert run.returncode == 0, run.stdout + run.stderr
        baseline = json.loads(log.read_text().splitlines()[-1])
        baseline["process_wall_including_self_verification_sec"] = time.perf_counter() - started
        baseline["actual_proof_size_bytes"] = proof.stat().st_size + sum(p.stat().st_size for p in (proof.parent / "openings").iterdir())
        for t in range(16):
            filename = f"openings/C_L_{t}.query.artifact"
            assert (proof.parent / filename).read_bytes() == (out / "measured" / filename).read_bytes(), t
        results["baseline"].append(baseline)
        print(f"Baseline {i}: {baseline['query_proving_time_sec']:.6f} s", flush=True)
    results["validation"]["all_16_opening_artifacts_byte_identical_to_original"] = bool(results["baseline"])
    if results["baseline"]:
        results["baseline_prover"] = summarize(results["baseline"], "query_proving_time_sec")
        results["baseline_verifier"] = summarize(results["baseline"], "query_verifying_time_sec")
        results["prover_speedup"] = results["baseline_prover"]["median"] / results["prover_response"]["median"]
    (out / "benchmark.json").write_text(json.dumps(results, indent=2) + "\n")
    print(f"Results: {out / 'benchmark.json'}", flush=True)


if __name__ == "__main__":
    main()
