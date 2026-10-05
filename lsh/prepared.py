"""Persistent KZH LSH client. Initialization completes before requests are sent."""
from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BACKEND = ROOT / "SNARKPEG_Commit/kzh_gnark"
BINARY = BACKEND / "zkcnn_kzh_cli"


def build_backend() -> None:
    sources = [*BACKEND.glob("*.go"), BACKEND / "go.mod", BACKEND / "go.sum"]
    if not BINARY.exists() or any(p.stat().st_mtime_ns > BINARY.stat().st_mtime_ns for p in sources):
        subprocess.run(["go", "build", "-o", str(BINARY), "."], cwd=BACKEND, check=True)


class PreparedLSH:
    def __init__(self, snapshot: Path, srs: Path, *, mode: str = "prover", workers: int = 8):
        started = time.perf_counter()
        self.process = subprocess.Popen(
            [str(BINARY), "lsh-serve", "--snapshot", str(snapshot.resolve()),
             "--srs", str(srs.resolve()), "--mode", mode, "--workers", str(workers)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            text=True, bufsize=1, env={**os.environ, "GOMAXPROCS": str(workers)},
        )
        self.ready = self._receive()
        if not self.ready.get("ready"):
            self.close()
            raise RuntimeError(f"LSH service failed to initialize: {self.ready}")
        self.ready["initialization_wall_sec"] = time.perf_counter() - started

    def _receive(self) -> dict:
        line = self.process.stdout.readline()
        if not line:
            error = self.process.stderr.read()
            self.process.wait()
            raise RuntimeError(f"LSH service exited ({self.process.returncode}): {error}")
        return json.loads(line)

    def request(self, op: str, query: list[int], proof: Path | None = None, *, check: bool = True) -> dict:
        request = {"op": op, "query": query}
        if proof is not None:
            request["proof"] = str(proof.resolve())
        started = time.perf_counter()
        self.process.stdin.write(json.dumps(request, separators=(",", ":")) + "\n")
        self.process.stdin.flush()
        result = self._receive()
        result["client_roundtrip_sec"] = time.perf_counter() - started
        if check and not result.get("ok"):
            raise RuntimeError(result.get("error", str(result)))
        return result

    def close(self) -> None:
        if self.process.poll() is None:
            self.process.stdin.close()
            self.process.wait(timeout=30)
        self.process.stdout.close()
        self.process.stderr.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def run_prepared(args) -> int:
    from common.far_common import prepare_shared_inputs, append_jsonl, file_sha256, read_vectors
    from lsh.run import validate_snapshot_input, validate_snapshot_metadata

    build_backend()
    out = args.output_dir.resolve() / "lsh"
    out.mkdir(parents=True, exist_ok=True)
    snapshot = args.snapshot_dir.resolve() if args.snapshot_dir else out / "snapshot"
    padded = 1 << args.n.bit_length()
    srs_dir = Path(os.environ.get("ZKCNN_KZH_SRS_DIR", ROOT / "artifacts/kzh_srs"))
    srs = srs_dir / f"bls12_381_KZH4_gnark_n{padded.bit_length()-1}.srs"
    workers = args.kzh_gomaxprocs or min(8, os.cpu_count() or 1)
    # An exact nearest-neighbor scan is unnecessary for the LSH proof. The
    # external query is client input; the database digest is checked before serving.
    if args.database_file is not None:
        if args.queries_file is None or args.query_index < 0:
            raise ValueError("external inputs require --queries-file and --query-index")
        queries = read_vectors(args.queries_file.resolve())
        if len(queries) != args.queries or not 0 <= args.query_index < len(queries):
            raise ValueError("query count or index mismatch")
        shared = {"input_source": "external_files", "dataset_name": args.dataset_name,
                  "database_file": str(args.database_file.resolve()),
                  "database_sha256": file_sha256(args.database_file.resolve()),
                  "query": queries[args.query_index], "query_index": args.query_index,
                  "radius_squared": args.radius_squared}
    else:
        shared = prepare_shared_inputs(args)
    if args.coord_bits != 8 or args.projection_bits != 8:
        raise ValueError("prepared snapshot setup currently uses signed 8-bit coordinates and projections")
    if not (snapshot / "metadata.json").exists():
        if shared.get("input_source") != "external_files":
            from common.far_common import write_vectors
            database = out / "database.txt"
            write_vectors(database, shared["database"])
        else:
            database = Path(shared["database_file"])
        subprocess.run(
            [str(BINARY), "lsh-setup", "--snapshot", str(snapshot), "--srs", str(srs),
             "--database", str(database), "--n", str(args.n), "--dimension", str(args.d),
             "--tables", str(args.tables), "--hashes", str(args.hashes_per_table),
             "--width", str(args.bucket_width), "--seed", str(args.seed), "--workers", str(workers)],
            check=True, env={**os.environ, "GOMAXPROCS": str(workers)}, stdout=subprocess.DEVNULL,
        )
        if shared.get("input_source") == "external_files":
            (snapshot / "input_manifest.json").write_text(json.dumps({k: shared[k] for k in ("dataset_name", "database_sha256", "database_file")}, indent=2) + "\n")
    validate_snapshot_metadata(snapshot, {
        "protocol_version": "lsh-farness-v1", "N": args.n, "dimension": args.d,
        "tables": args.tables, "hashes_per_table": args.hashes_per_table,
        "bucket_width": args.bucket_width, "seed": args.seed,
        "coordinate_bit_width": args.coord_bits, "projection_coefficient_bit_width": args.projection_bits,
    })
    validate_snapshot_input(snapshot, shared)
    cache_preprocessing = None
    if any(not (snapshot / "prover_state" / f"kzh_{t}.cache").exists() for t in range(args.tables)):
        result = subprocess.run([str(BINARY), "lsh-prepare", "--snapshot", str(snapshot), "--srs", str(srs), "--workers", str(workers)], check=True, text=True, capture_output=True, env={**os.environ, "GOMAXPROCS": str(workers)})
        cache_preprocessing = json.loads(result.stdout)
    proof = out / "proof/query_proof.json"
    with PreparedLSH(snapshot, srs, workers=workers) as prover, PreparedLSH(snapshot, srs, mode="verifier", workers=workers) as verifier:
        result = prover.request("prove", shared["query"], proof)
        verified = verifier.request("verify", shared["query"], proof) if result["classifier_accepted"] else {"valid": False}
        setup_file = snapshot / "preprocessing_metrics.json"
        setup = json.loads(setup_file.read_text()) if setup_file.exists() else None
        record = {"method": "lsh_prepared", "database_preprocessing": setup,
                  "cache_preprocessing": cache_preprocessing, "prover_initialization": prover.ready,
                  "verifier_initialization": verifier.ready, "prover": result, "verifier": verified,
                  "query_index": shared["query_index"], "exact_far": shared.get("exact_info", {}).get("actual_exact_far"),
                  "radius_squared": shared["radius_squared"], "snapshot": str(snapshot)}
    append_jsonl(args.json_log.resolve() if args.json_log else out / "benchmark.jsonl", record)
    print(f"LSH: {args.n:,} vectors, {args.tables} KZH openings, query {args.query_index}")
    if setup:
        print(f"Database preprocessing: {setup['preprocessing_sec']:.6f} s (once per snapshot)")
    print(f"Prover initialization: {record['prover_initialization']['initialization_wall_sec']:.6f} s (before queries)")
    print(f"Query response: {result['client_roundtrip_sec']:.6f} s (includes serialization and local IPC)")
    print(f"Classifier accepted: {result['classifier_accepted']}; proof valid: {verified['valid']}")
    if result["classifier_accepted"]:
        print(f"Verifier time: {verified['client_roundtrip_sec']:.6f} s; proof size: {result['proof_size_bytes']/1024:.3f} KiB")
    print(f"Prover peak RAM: {result['peak_rss_bytes']/2**20:.2f} MiB")
    return 0 if verified["valid"] else 1
