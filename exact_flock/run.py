#!/usr/bin/env python3
"""Standalone wrapper for exact original-space farness with Flock/Ligerito."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from common.far_common import (  # noqa: E402
    append_jsonl,
    common_benchmark_record,
    default_arg_parser,
    prepare_shared_inputs,
    print_summary,
    write_vectors,
)


def run_cmd(cmd: list[str], cwd: Path) -> str:
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}): {' '.join(cmd)}\n{proc.stdout}")
    return proc.stdout


def main() -> int:
    parser = default_arg_parser("Run standalone Exact-Flock original-space farness.")
    parser.add_argument("--cargo-bin", default="cargo")
    parser.add_argument("--keep-input-copy", action="store_true")
    args = parser.parse_args()

    if (args.n, args.d, args.coord_bits) != (100000, 128, 8):
        raise ValueError("Exact-Flock requires N=100000, d=128, and signed 8-bit coordinates")
    if args.radius_squared != 49460:
        raise ValueError("Exact-Flock SIFT p50 benchmark requires radius_squared=49460")
    if args.database_file is not None and args.query_index != 574:
        raise ValueError("the Exact-Flock SIFT target requires query subset index 574")

    shared = prepare_shared_inputs(args)
    exact = shared["exact_info"]
    nearest_index = int(exact["nearest_index"])
    nearest_distance = int(exact["nearest_distance_squared"])
    if shared.get("input_source") == "external_files":
        identity = (
            int(shared["query_index"]),
            int(shared.get("query_original_index", -1)),
            nearest_index,
            int(shared.get("nearest_original_index", -1)),
            nearest_distance,
        )
        expected = (574, 5762, 6850, 69048, 87226)
        if identity != expected:
            raise ValueError(f"unexpected SIFT query identity {identity}; expected {expected}")
    all_far = nearest_distance > int(shared["radius_squared"])

    params = {
        "N": args.n,
        "d": args.d,
        "coordinate_bits": args.coord_bits,
        "difference_bits": args.coord_bits + 1,
        "distance_bits": (args.d * ((1 << args.coord_bits) - 1) ** 2).bit_length(),
        "radius_squared": shared["radius_squared"],
    }
    log_path = (args.json_log or (args.output_dir / "exact_flock_bench.jsonl")).resolve()
    if not all_far:
        metrics = {
            "prover_time_sec": 0.0,
            "verifier_time_sec": 0.0,
            "proof_size_kb": 0.0,
            "peak_ram_gib": 0.0,
        }
        print_summary("EXACT-FLOCK", params, metrics, False, "NOT EXACTLY FAR")
        append_jsonl(
            log_path,
            common_benchmark_record(
                "exact_flock",
                "Flock/Ligerito",
                params,
                metrics,
                False,
                "exact original-space farness is false for selected query",
                args,
                shared,
                {
                    "nearest_exact_index": nearest_index,
                    "nearest_exact_distance_squared": nearest_distance,
                    "all_exact_distances_far": False,
                    "failure_reason": "nearest exact distance is <= radius_squared",
                },
            ),
        )
        return 0

    out_dir = args.output_dir.resolve()
    method_dir = out_dir / "exact_flock"
    method_dir.mkdir(parents=True, exist_ok=True)
    query_path = method_dir / "query.txt"
    write_vectors(query_path, [shared["query"]])
    if shared.get("input_source") == "external_files":
        database_path = Path(str(shared["database_file"]))
    else:
        database_path = method_dir / "database.txt"
        write_vectors(database_path, shared["database"])

    metrics_path = method_dir / "metrics.json"
    manifest = ROOT / "exact_flock" / "Cargo.toml"
    run_cmd(
        [
            args.cargo_bin,
            "run",
            "--release",
            "--manifest-path",
            str(manifest),
            "--",
            "--database",
            str(database_path),
            "--query",
            str(query_path),
            "--json-out",
            str(metrics_path),
            "--logical-n",
            str(args.n),
            "--dimension",
            str(args.d),
            "--coord-bits",
            str(args.coord_bits),
            "--radius-squared",
            str(shared["radius_squared"]),
        ],
        ROOT / "exact_flock",
    )

    native = json.loads(metrics_path.read_text(encoding="utf-8"))
    rust_nearest = (
        int(native.get("nearest_index", -1)),
        int(native.get("nearest_distance_squared", -1)),
    )
    if rust_nearest != (nearest_index, nearest_distance):
        raise RuntimeError(
            "Python/Rust exact-distance mismatch: "
            f"Python={(nearest_index, nearest_distance)}, Rust={rust_nearest}"
        )
    metrics = {
        "prover_time_sec": float(native.get("prover_time_sec", 0.0)),
        "verifier_time_sec": float(native.get("verifier_time_sec", 0.0)),
        "proof_size_kb": float(native.get("proof_size_kb", 0.0)),
        "peak_ram_gib": float(native.get("peak_ram_gib", 0.0)),
        "peak_allocated_gib": float(native.get("peak_allocated_gib", 0.0)),
        "witness_gen_sec": float(native.get("witness_gen_sec", 0.0)),
        "core_prover_sec": float(native.get("core_prover_sec", 0.0)),
        "pcs_open_sec": float(native.get("pcs_open_sec", 0.0)),
        "native_time_sec": float(native.get("native_time_sec", 0.0)),
    }
    valid = bool(native.get("proof_valid", False))
    print_summary("EXACT-FLOCK", params, metrics, valid, "EXACTLY FAR" if valid else "NOT EXACTLY FAR")
    append_jsonl(
        log_path,
        common_benchmark_record(
            "exact_flock",
            "Flock/Ligerito",
            params,
            metrics,
            valid,
            "exact original-space farness" if valid else "not proven exactly far",
            args,
            shared,
            {
                "commitment_type": "Flock Ligerito PCS commitment to repeated exact-distance witness",
                "nearest_exact_index": nearest_index,
                "nearest_exact_distance_squared": nearest_distance,
                "all_exact_distances_far": bool(native.get("all_distances_far", False)),
                "padded_n": int(native.get("padded_n", 0)),
                "padding_instances": int(native.get("padding_instances", 0)),
                "base_r1cs_rows": int(native.get("base_r1cs_rows", 0)),
                "base_r1cs_cols": int(native.get("base_r1cs_cols", 0)),
                "base_r1cs_padded_dim": int(native.get("base_r1cs_padded_dim", 0)),
                "public_bits": int(native.get("public_bits", 0)),
                "and_gates": int(native.get("and_gates", 0)),
                "memory_metric": str(native.get("memory_metric", "unknown")),
                "public_binding_included": bool(native.get("public_binding_included", False)),
            },
        ),
    )
    if not args.keep_input_copy:
        query_path.unlink(missing_ok=True)
        if shared.get("input_source") != "external_files":
            database_path.unlink(missing_ok=True)
    return 0 if valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
