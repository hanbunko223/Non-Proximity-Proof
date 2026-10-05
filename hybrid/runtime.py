"""Persistent hybrid proof services; no benchmark labels are used for routing."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import time

from llsh.proof import PreparedLattice, ROOT, setup_snapshot
from llsh.runtime import sha256, write_json

OUT = ROOT / "artifacts/hybrid_farness"
MANIFEST = ROOT / "hybrid/exact_flock/Cargo.toml"
# Reuse the existing dependency compilation cache without editing its sources.
TARGET = ROOT / "proximity_flock/target"
BINARY = TARGET / "release/hybrid_exact_flock"
VERSION = "lattice-exact-flock-hybrid-v1"


def build_backend():
    OUT.mkdir(parents=True, exist_ok=True)
    sources = [*MANIFEST.parent.rglob("*.rs"), MANIFEST, MANIFEST.with_name("Cargo.lock")]
    if not BINARY.exists() or any(p.stat().st_mtime_ns > BINARY.stat().st_mtime_ns for p in sources):
        with (OUT / "build.log").open("w") as log:
            subprocess.run(["cargo", "build", "--release", "--offline", "--manifest-path", str(MANIFEST)],
                env={**os.environ, "CARGO_TARGET_DIR": str(TARGET)}, stdout=log, stderr=subprocess.STDOUT, check=True)


class PreparedExact:
    def __init__(self, *, mode="prover", rows=100000, database=None, log_dir=None):
        started = time.perf_counter()
        database = database or ROOT / "artifacts/lattice_proofs/inputs/database.i16"
        log_dir = Path(log_dir or OUT)
        log_dir.mkdir(parents=True, exist_ok=True)
        self.stderr = (log_dir / f"exact_{mode}.stderr.log").open("a")
        self.process = subprocess.Popen([str(BINARY), "--mode", mode, "--database", str(database), "--logical-n", str(rows)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=self.stderr, text=True, bufsize=1,
            env={**os.environ, "RAYON_NUM_THREADS": "8"})
        try:
            self.ready = self._receive()
            if not self.ready.get("ready") or self.ready.get("workers") != 8:
                raise RuntimeError(f"Invalid Exact-Flock readiness: {self.ready}")
        except BaseException:
            self.close()
            raise
        self.ready["initialization_wall_seconds"] = time.perf_counter() - started

    def _receive(self):
        line = self.process.stdout.readline()
        if not line:
            self.process.wait()
            raise RuntimeError(f"Exact-Flock exited ({self.process.returncode}); see {self.stderr.name}")
        return json.loads(line)

    def request(self, op, query, proof, *, radius_squared=49460, check=True):
        start = time.perf_counter()
        self.process.stdin.write(json.dumps({"op": op, "query": query, "proof": str(Path(proof).resolve()),
            "radius_squared": radius_squared}, separators=(",", ":")) + "\n")
        self.process.stdin.flush()
        response = self._receive()
        response["client_roundtrip_seconds"] = time.perf_counter() - start
        if check and not response.get("ok"):
            raise RuntimeError(response.get("error", str(response)))
        return response

    def close(self):
        if self.process.poll() is None:
            self.process.stdin.close()
            self.process.wait(timeout=30)
        self.process.stdin.close()
        self.process.stdout.close()
        self.stderr.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


class HybridProver:
    def __init__(self, method, *, snapshot=None, log_dir=None, profile=None):
        if method not in ("LLSH", "LFP", "LFP32"):
            raise ValueError("Invalid hybrid method")
        self.method = method
        self.lattice = PreparedLattice(method, snapshot, workers=8, profile=profile)
        try:
            self.exact = PreparedExact(log_dir=log_dir)
        except BaseException:
            self.lattice.close()
            raise
        self.ready = {"lattice": self.lattice.ready, "exact": self.exact.ready}

    def prove(self, query, directory):
        """The full query response is timed, including both service calls on fallback."""
        started = time.perf_counter()
        directory = Path(directory)
        lattice_path = directory / "lattice/proof.json"
        lattice = self.lattice.request("prove", query, lattice_path)
        exact = None
        if lattice["classifier_accepted"]:
            backend, relative, accepted = "lattice", "lattice/proof.json", True
        else:
            if lattice["opening_count"] != 0:
                raise RuntimeError("Rejected lattice query generated openings")
            backend, relative = "exact_flock", "exact/proof.bin"
            exact = self.exact.request("prove", query, directory / relative)
            accepted = exact["accepted"]
        envelope = {"version": VERSION, "method": self.method + "+Exact-Flock", "backend": backend,
            "query": query, "radius_squared": 49460, "accepted": accepted, "proof": relative,
            "lattice_snapshot_id": self.lattice.ready["snapshot_id"]}
        write_json(directory / "certificate.json", envelope)
        response = {"accepted": accepted, "backend": backend, "lattice": lattice,
            "exact": exact, "certificate": str(directory / "certificate.json")}
        response["prover_seconds"] = time.perf_counter() - started
        return response

    def close(self):
        self.lattice.close()
        self.exact.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


class HybridVerifier:
    def __init__(self, method, *, snapshot=None, log_dir=None, profile=None):
        self.method = method
        self.lattice = PreparedLattice(method, snapshot, mode="verifier", workers=8, profile=profile)
        try:
            self.exact = PreparedExact(mode="verifier", log_dir=log_dir)
        except BaseException:
            self.lattice.close()
            raise
        self.ready = {"lattice": self.lattice.ready, "exact": self.exact.ready}

    def verify(self, query, certificate):
        certificate = Path(certificate)
        envelope = json.loads(certificate.read_text())
        backend = envelope.get("backend")
        if (envelope.get("version") != VERSION or envelope.get("method") != self.method + "+Exact-Flock"
                or envelope.get("query") != query or envelope.get("radius_squared") != 49460
                or envelope.get("accepted") is not True
                or envelope.get("lattice_snapshot_id") != self.lattice.ready["snapshot_id"]):
            raise ValueError("Wrong hybrid statement or rejected query")
        paths = {"lattice": "lattice/proof.json", "exact_flock": "exact/proof.bin"}
        if backend not in paths or envelope.get("proof") != paths[backend]:
            raise ValueError("Invalid backend or artifact mapping")
        service = self.lattice if backend == "lattice" else self.exact
        result = service.request("verify", query, certificate.parent / paths[backend])
        if not result.get("valid"):
            raise ValueError("Certificate verification failed")
        return result

    def close(self):
        self.lattice.close()
        self.exact.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
