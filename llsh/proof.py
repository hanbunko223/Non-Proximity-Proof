#!/usr/bin/env python3
"""Persistent compact lattice KZH proofs for LLSH, LFP and LFP32.

All query-dependent hashing, classification and KZH work runs in the measured
Go process. Frozen classifier profiles remain unchanged.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.runtime import ROOT, profile_arrays, sha256, vectors, write_json
import numpy as np

OUT = ROOT / "artifacts/lattice_proofs"
BACKEND = ROOT / "llsh/kzh_gnark"
BINARY = OUT / "lattice_kzh"
DEFAULT_SRS = ROOT / "artifacts/lsh_optimized/kzh_n17.srs"


def environment(workers=8):
    return {**os.environ, "GOMAXPROCS": str(workers),
            "GOCACHE": str(ROOT / "artifacts/lsh_optimized/go-cache")}


def build_backend():
    OUT.mkdir(parents=True, exist_ok=True)
    sources = [*BACKEND.glob("*.go"), BACKEND / "go.mod", BACKEND / "go.sum"]
    if not BINARY.exists() or any(p.stat().st_mtime_ns > BINARY.stat().st_mtime_ns for p in sources):
        subprocess.run(["go", "build", "-o", str(BINARY), "."], cwd=BACKEND, env=environment(), check=True)


def prepare_inputs():
    """Export the unchanged coefficients and int16 vectors without rounding."""
    start = time.perf_counter()
    directory = OUT / "inputs"
    directory.mkdir(parents=True, exist_ok=True)
    p = json.loads((ROOT / "llsh/profile.json").read_text())
    projection_path = ROOT / "llsh/projections.npz"
    if sha256(projection_path) != p["projection_sha256"]:
        raise ValueError("Frozen projection file changed")
    with np.load(projection_path) as saved:
        matrix, shifts = saved["coefficients"], saved["shifts"]
    for method in ("llsh", "lfp"):
        profile_arrays(json.loads((ROOT / method / "profile.json").read_text()), matrix, shifts)
    raw = b"LPROJ001" + struct.pack("<II", 128, 4096) + np.ascontiguousarray(matrix.T, dtype="<f8").tobytes() + shifts.astype("<f8").tobytes()
    projection = directory / "projections.bin"
    if not projection.exists():
        projection.write_bytes(raw)
    elif projection.read_bytes() != raw:
        raise ValueError("Converted projection file differs from frozen coefficients")
    database_path = ROOT / "data/sift_100k_1k/database_centered_int16.npy"
    if sha256(database_path) != p["dataset_sha256"][database_path.name]:
        raise ValueError("Frozen database changed")
    database = np.load(database_path)
    vectors(database, 100000)
    raw = np.ascontiguousarray(database, dtype="<i2").tobytes()
    target = directory / "database.i16"
    if not target.exists():
        target.write_bytes(raw)
    elif target.read_bytes() != raw:
        raise ValueError("Converted database differs from original")
    info = {"export_and_validation_seconds": time.perf_counter() - start,
            "projections_sha256": sha256(projection), "database_sha256": sha256(target),
            "projection_npz_sha256": sha256(projection_path), "database_npy_sha256": sha256(database_path)}
    write_json(directory / "manifest.json", info)
    return projection, target, info


def setup_snapshot(method, snapshot=None, *, workers=8, srs=DEFAULT_SRS):
    build_backend()
    projection, database, conversion = prepare_inputs()
    profile = ROOT / method.lower() / "profile.json"
    snapshot = snapshot or OUT / method.lower() / "snapshot"
    snapshot.parent.mkdir(parents=True, exist_ok=True)
    if not snapshot.exists():
        with (snapshot.parent / "setup.log").open("w") as log:
            started = time.perf_counter()
            subprocess.run([str(BINARY), "lattice-setup", "--snapshot", str(snapshot), "--srs", str(srs),
                "--profile", str(profile), "--projections", str(projection), "--database", str(database),
                "--workers", str(workers)], check=True, env=environment(workers), stdout=log)
            wall = time.perf_counter() - started
        write_json(snapshot.parent / "setup_client.json", {"process_wall_seconds": wall,
            "input_export": conversion, "common_SRS_path": str(srs),
            "note": "Existing n17 KZH SRS reused; database commitments and all caches constructed from raw vectors before queries."})
    metadata = json.loads((snapshot / "metadata.json").read_text())
    if metadata["profile_sha256"] != sha256(profile) or metadata["projections_binary_sha256"] != sha256(projection) or metadata["database_int16_sha256"] != sha256(database):
        raise ValueError("Existing snapshot differs from expected frozen inputs")
    return snapshot


class PreparedLattice:
    def __init__(self, method, snapshot=None, *, srs=DEFAULT_SRS, mode="prover", workers=8,
                 profile=None, label_only=False):
        started = time.perf_counter()
        profile = profile or ROOT / method.lower() / "profile.json"
        snapshot = snapshot or OUT / method.lower() / "snapshot"
        command = [str(BINARY), "lattice-labels" if label_only else "lattice-serve", "--profile", str(profile),
                   "--workers", str(workers)]
        if label_only:
            command += ["--projections", str(OUT / "inputs/projections.bin")]
        else:
            command += ["--snapshot", str(snapshot), "--srs", str(srs), "--mode", mode]
        self.process = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.PIPE, text=True, bufsize=1, env=environment(workers))
        try:
            self.ready = self._receive()
            if not self.ready.get("ready"):
                raise RuntimeError(str(self.ready))
        except BaseException:
            self.close()
            raise
        self.ready["initialization_wall_sec"] = time.perf_counter() - started

    def _receive(self):
        line = self.process.stdout.readline()
        if not line:
            error = self.process.stderr.read()
            self.process.wait()
            raise RuntimeError(f"Lattice backend exited ({self.process.returncode}): {error}")
        return json.loads(line)

    def request(self, op, query, proof=None, *, check=True):
        message = {"op": op, "query": query}
        if proof is not None:
            message["proof"] = str(Path(proof).resolve())
        start = time.perf_counter()
        self.process.stdin.write(json.dumps(message, separators=(",", ":")) + "\n")
        self.process.stdin.flush()
        result = self._receive()
        result["client_roundtrip_sec"] = time.perf_counter() - start
        if check and not result.get("ok"):
            raise RuntimeError(result.get("error", str(result)))
        return result

    def close(self):
        if self.process.poll() is None:
            self.process.stdin.close()
            self.process.wait(timeout=30)
        for stream in (self.process.stdin, self.process.stdout, self.process.stderr):
            stream.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


def main(default_method="LLSH"):
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--method", choices=("LLSH", "LFP", "LFP32"), default=default_method)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--query-index", type=int, default=574)
    parser.add_argument("--setup-only", action="store_true")
    args = parser.parse_args()
    snapshot = setup_snapshot(args.method, workers=args.workers)
    if args.setup_only:
        print(snapshot)
        return
    queries = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")
    if not 0 <= args.query_index < len(queries):
        parser.error("query index outside dataset")
    query = queries[args.query_index].tolist()
    proof = OUT / args.method.lower() / "query" / "proof.json"
    with PreparedLattice(args.method, snapshot, workers=args.workers) as prover:
        result = prover.request("prove", query, proof)
        init = prover.ready
    with PreparedLattice(args.method, snapshot, mode="verifier", workers=args.workers) as verifier:
        verified = verifier.request("verify", query, proof) if result["classifier_accepted"] else {"valid": False}
        vinit = verifier.ready
    report = {"method": args.method, "query_index": args.query_index, "prover_initialization": init,
        "verifier_initialization": vinit, "prover": result, "verifier": verified,
        "exact_far": bool(np.load(ROOT / "data/sift_100k_1k/nearest_distance_squared.npy")[args.query_index] > 49460)}
    write_json(OUT / args.method.lower() / "query_result.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
