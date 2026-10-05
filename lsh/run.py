#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from common.far_common import (  # noqa: E402
    append_jsonl,
    common_benchmark_record,
    default_arg_parser,
    dir_size,
    file_size,
    prepare_shared_inputs,
    print_summary,
    read_last_json_line,
    write_vectors,
)


def run_cmd(cmd: list[str], cwd: Path, extra_env: dict[str, str] | None = None) -> str:
    env = None
    if extra_env:
        env = os.environ.copy()
        env.update(extra_env)
    proc = subprocess.run(cmd, cwd=str(cwd), text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}): {' '.join(cmd)}\n{proc.stdout}")
    return proc.stdout


def validate_snapshot_metadata(snapshot_dir: Path, expected: dict[str, int | str]) -> None:
    metadata_path = snapshot_dir / "metadata.json"
    with metadata_path.open("r", encoding="utf-8") as fh:
        metadata = json.load(fh)
    mismatches = [
        f"{key}: expected {value!r}, found {metadata.get(key)!r}"
        for key, value in expected.items()
        if metadata.get(key) != value
    ]
    if mismatches:
        details = "; ".join(mismatches)
        raise RuntimeError(
            f"trusted LSH snapshot at {snapshot_dir} is incompatible with the requested parameters ({details}); "
            "use a different --snapshot-dir or generate a matching snapshot"
        )


def validate_snapshot_input(snapshot_dir: Path, shared: dict[str, object]) -> None:
    if shared.get("input_source") != "external_files":
        return
    manifest_path = snapshot_dir / "input_manifest.json"
    if not manifest_path.exists():
        raise RuntimeError(
            f"trusted LSH snapshot at {snapshot_dir} has no external-input manifest; "
            "do not reuse a synthetic or unidentified snapshot"
        )
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for key in ("dataset_name", "database_sha256"):
        if manifest.get(key) != shared.get(key):
            raise RuntimeError(
                f"trusted LSH snapshot at {snapshot_dir} has incompatible {key}: "
                f"expected {shared.get(key)!r}, found {manifest.get(key)!r}"
            )


def main() -> int:
    parser = default_arg_parser("Run the trusted-snapshot LSH query-only benchmark.")
    parser.add_argument("--tables", type=int, default=16)
    parser.add_argument("--hashes-per-table", type=int, default=16)
    parser.add_argument("--bucket-width", type=int, default=32768)
    parser.add_argument("--projection-bits", type=int, default=8)
    parser.add_argument("--snapshot-dir", type=Path, default=None)
    parser.add_argument("--max-local-setup-n", type=int, default=4096)
    parser.add_argument("--legacy", action="store_true", help="Use the original per-table subprocess implementation.")
    parser.add_argument(
        "--kzh-gomaxprocs",
        type=int,
        default=0,
        help="Prepared-service workers; in --legacy mode, GOMAXPROCS per sidecar. 0 uses the default.",
    )
    args = parser.parse_args()

    if not args.legacy:
        from lsh.prepared import run_prepared
        return run_prepared(args)

    shared = prepare_shared_inputs(args)
    out_dir = args.output_dir.resolve()
    data_dir = out_dir / "data"
    method_dir = out_dir / "lsh"
    snapshot_dir = args.snapshot_dir.resolve() if args.snapshot_dir else method_dir / "snapshot"
    proof_dir = method_dir / "proof"
    data_dir.mkdir(parents=True, exist_ok=True)
    proof_dir.mkdir(parents=True, exist_ok=True)

    db_path = Path(str(shared["database_file"])) if shared.get("input_source") == "external_files" else data_dir / "database.txt"
    query_path = data_dir / "query.txt"
    if shared.get("input_source") != "external_files":
        write_vectors(db_path, shared["database"])
    write_vectors(query_path, [shared["query"]])

    snarkpeg = ROOT / "SNARKPEG_Commit"
    build = snarkpeg / "cmake-build-release" / "VICsrc"
    setup_bin = build / "lsh_setup"
    query_bin = build / "lsh_query_p"
    verify_bin = build / "lsh_verify_query"
    if not setup_bin.exists() or not query_bin.exists() or not verify_bin.exists():
        raise RuntimeError("LSH binaries are missing; build SNARKPEG_Commit release targets including lsh_query_p first")

    if not (snapshot_dir / "metadata.json").exists():
        if args.n > args.max_local_setup_n:
            raise RuntimeError(
                f"no trusted LSH snapshot found at {snapshot_dir}; refusing local setup for N={args.n} "
                f"because current coefficient construction is for smoke runs. Provide --snapshot-dir."
            )
        setup_log = method_dir / "setup.jsonl"
        setup_cmd = [
            str(setup_bin),
            "--database", str(db_path),
            "--n", str(args.n),
            "--dimension", str(args.d),
            "--tables", str(args.tables),
            "--hashes-per-table", str(args.hashes_per_table),
            "--bucket-width", str(args.bucket_width),
            "--seed", str(args.seed),
            "--coord-bits", str(args.coord_bits),
            "--projection-bits", str(args.projection_bits),
            "--output-dir", str(snapshot_dir),
            "--json-log", str(setup_log),
        ]
        run_cmd(setup_cmd, snarkpeg)
        if shared.get("input_source") == "external_files":
            (snapshot_dir / "input_manifest.json").write_text(
                json.dumps(
                    {
                        "dataset_name": shared["dataset_name"],
                        "database_sha256": shared["database_sha256"],
                        "database_file": shared["database_file"],
                    },
                    indent=2,
                    sort_keys=True,
                )
                + "\n",
                encoding="utf-8",
            )

    validate_snapshot_metadata(snapshot_dir, {
        "protocol_version": "lsh-farness-v1",
        "N": args.n,
        "dimension": args.d,
        "tables": args.tables,
        "hashes_per_table": args.hashes_per_table,
        "bucket_width": args.bucket_width,
        "seed": args.seed,
        "coordinate_bit_width": args.coord_bits,
        "projection_coefficient_bit_width": args.projection_bits,
    })
    validate_snapshot_input(snapshot_dir, shared)

    query_log = method_dir / "query.jsonl"
    proof_path = proof_dir / "query_proof.json"
    kzh_env = {}
    if args.kzh_gomaxprocs > 0:
        kzh_env["GOMAXPROCS"] = str(args.kzh_gomaxprocs)
    started = time.perf_counter()
    run_cmd([
        str(query_bin),
        "--snapshot-dir", str(snapshot_dir),
        "--query", str(query_path),
        "--proof-out", str(proof_path),
        "--json-log", str(query_log),
    ], snarkpeg, kzh_env)
    wall = time.perf_counter() - started

    run_cmd([
        str(verify_bin),
        "--snapshot-dir", str(snapshot_dir),
        "--query", str(query_path),
        "--proof", str(proof_path),
    ], snarkpeg, kzh_env)

    qlog = read_last_json_line(query_log)
    opening_dir = proof_path.parent / "openings"
    payload_bytes = file_size(proof_path) + dir_size(opening_dir)
    metrics = {
        "prover_time_sec": float(qlog.get("query_proving_time_sec", wall)),
        "verifier_time_sec": float(qlog.get("query_verifying_time_sec", 0.0)),
        "proof_size_kb": payload_bytes / 1024.0,
        "query_proof_json_size_kb": file_size(proof_path) / 1024.0,
        "peak_ram_gib": float(qlog.get("peak_query_memory_gib", 0.0)),
    }
    all_nonzero = bool(qlog.get("all_polynomial_evaluations_nonzero", qlog.get("all_nonzero", False)))
    valid = bool(qlog.get("valid", True))
    claim = "NO LSH COLLISION" if valid and all_nonzero else "NOT PROVEN FAR"
    params = {
        "N": args.n,
        "d": args.d,
        "T": args.tables,
        "k": args.hashes_per_table,
        "w": args.bucket_width,
        "projection_bits": args.projection_bits,
        "parallel_openings": args.tables,
        "kzh_gomaxprocs": args.kzh_gomaxprocs if args.kzh_gomaxprocs > 0 else "default",
        "radius_squared": shared["radius_squared"],
    }
    print_summary("LSH QUERY ONLY", params, metrics, valid, claim)
    record = common_benchmark_record(
        "lsh_query_only",
        "KZH opening",
        params,
        metrics,
        valid,
        claim,
        args,
        shared,
        {
            "commitment_type": "trusted KZH C_L,t commitments",
            "all_polynomial_evaluations_nonzero": all_nonzero,
            "query_proof_json_bytes": file_size(proof_path),
            "verifier_payload_bytes": payload_bytes,
            "parallel_openings": args.tables,
            "logical_polynomial_openings": int(qlog.get("logical_polynomial_openings", args.tables)),
            "physical_polynomial_opening_proofs": int(qlog.get("physical_polynomial_opening_proofs", args.tables)),
            "kzh_gomaxprocs": args.kzh_gomaxprocs if args.kzh_gomaxprocs > 0 else "default",
        },
    )
    if args.json_log:
        append_jsonl(args.json_log.resolve(), record)
    else:
        append_jsonl(out_dir / "four_method_bench.jsonl", record)
    return 0 if valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
