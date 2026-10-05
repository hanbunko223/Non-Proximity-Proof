#!/usr/bin/env python3
from __future__ import annotations

import json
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
    file_sha256,
    jl_quantized_nearest_distance,
    jl_project_database,
    jl_project_vector,
    jl_projected_nearest_distance,
    prepare_shared_inputs,
    print_summary,
    quantized_jl_threshold,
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


def projected_coord_bits(original_d: int, coord_bits: int) -> int:
    bound = original_d * (1 << (coord_bits - 1))
    bits = 1
    while bound >= (1 << (bits - 1)):
        bits += 1
    return bits


def main() -> int:
    parser = default_arg_parser("Run the Flock JL projected full-scan farness benchmark.")
    parser.add_argument("--projected-dim", type=int, default=64)
    parser.add_argument("--jl-seed", type=int, default=None)
    parser.add_argument("--cargo-bin", default="cargo")
    parser.add_argument("--keep-projected-inputs", action="store_true")
    parser.add_argument("--quantization-divisor", type=int, default=0)
    parser.add_argument("--projected-coord-bits", type=int, default=8)
    args = parser.parse_args()

    jl_seed = args.seed if args.jl_seed is None else args.jl_seed
    if args.quantization_divisor < 0:
        raise ValueError("--quantization-divisor must be nonnegative")
    quantized = args.quantization_divisor > 0
    claim_name = "quantized projected-space farness" if quantized else "projected-space farness"
    shared = prepare_shared_inputs(args)
    preprocessing_started = time.perf_counter()
    quantization_metadata: dict[str, object] = {}
    if quantized:
        projected_threshold = quantized_jl_threshold(
            shared["radius_squared"], args.projected_dim, args.quantization_divisor
        )
        (
            nearest_proj_index,
            nearest_proj,
            projected_db,
            projected_query,
            clipped_db,
            clipped_query,
        ) = jl_quantized_nearest_distance(
            shared["database"],
            shared["query"],
            args.projected_dim,
            jl_seed,
            args.quantization_divisor,
            args.projected_coord_bits,
        )
        quantization_metadata = {
            "projection_family": "rademacher",
            "quantization_divisor": args.quantization_divisor,
            "quantization_rounding": "nearest_integer_half_away_from_zero",
            "quantization_clip_min": -(1 << (args.projected_coord_bits - 1)),
            "quantization_clip_max": (1 << (args.projected_coord_bits - 1)) - 1,
            "projected_coord_bits": args.projected_coord_bits,
            "database_clipped_values": clipped_db,
            "query_clipped_values": clipped_query,
            "database_coordinate_min": min(min(row) for row in projected_db),
            "database_coordinate_max": max(max(row) for row in projected_db),
            "query_coordinate_min": min(projected_query),
            "query_coordinate_max": max(projected_query),
        }
    else:
        projected_threshold = int(args.projected_dim * shared["radius_squared"])
        nearest_proj_index, nearest_proj = jl_projected_nearest_distance(
            shared["database"],
            shared["query"],
            args.projected_dim,
            jl_seed,
        )
    all_projected_far = nearest_proj > projected_threshold

    params = {
        "N": args.n,
        "d": args.d,
        "projected_dim": args.projected_dim,
        "jl_seed": jl_seed,
        "radius_squared": shared["radius_squared"],
        "quantization_divisor": args.quantization_divisor,
    }

    if not all_projected_far:
        metrics = {
            "prover_time_sec": 0.0,
            "verifier_time_sec": 0.0,
            "proof_size_kb": 0.0,
            "peak_ram_gib": 0.0,
        }
        print_summary("FLOCK-JL", params, metrics, False, "NOT PROVEN FAR")
        bench_record = common_benchmark_record(
            "far_flo",
            "Flock/Ligerito",
            params,
            metrics,
            False,
            f"{claim_name} is false for selected query",
            args,
            shared,
            {
                "projected_radius_squared": projected_threshold,
                "nearest_projected_distance_squared": nearest_proj,
                "nearest_projected_index": nearest_proj_index,
                "all_projected_distances_far": False,
                "failure_reason": "nearest projected distance is <= projected threshold",
                "preprocessing_time_sec": time.perf_counter() - preprocessing_started,
                **quantization_metadata,
            },
        )
        append_jsonl((args.json_log or (args.output_dir / "four_method_bench.jsonl")).resolve(), bench_record)
        return 0

    out_dir = args.output_dir.resolve()
    method_dir = out_dir / "far_flo"
    method_dir.mkdir(parents=True, exist_ok=True)
    projected_db_path = method_dir / "projected_db.txt"
    projected_query_path = method_dir / "projected_query.txt"
    metrics_path = method_dir / "metrics.json"

    if not quantized:
        projected_db = jl_project_database(shared["database"], args.projected_dim, jl_seed)
        projected_query = jl_project_vector(shared["query"], args.projected_dim, jl_seed)
    write_vectors(projected_db_path, projected_db)
    write_vectors(projected_query_path, [projected_query])
    preprocessing_time_sec = time.perf_counter() - preprocessing_started
    projected_database_sha256 = file_sha256(projected_db_path)
    projected_query_sha256 = file_sha256(projected_query_path)

    cargo_manifest = ROOT / "far_flo" / "Cargo.toml"
    run_cmd(
        [
            args.cargo_bin,
            "run",
            "--release",
            "--manifest-path",
            str(cargo_manifest),
            "--",
            "--projected-db",
            str(projected_db_path),
            "--projected-query",
            str(projected_query_path),
            "--json-out",
            str(metrics_path),
            "--logical-n",
            str(args.n),
            "--original-d",
            str(args.d),
            "--original-coord-bits",
            str(args.coord_bits),
            "--projected-dim",
            str(args.projected_dim),
            "--radius-squared",
            str(shared["radius_squared"]),
            "--threshold",
            str(projected_threshold),
            "--quantization-divisor",
            str(args.quantization_divisor),
            "--projected-coord-bits",
            str(args.projected_coord_bits if quantized else 0),
        ],
        ROOT / "far_flo",
    )

    record = json.loads(metrics_path.read_text(encoding="utf-8"))
    rust_nearest = (
        int(record.get("nearest_projected_index", -1)),
        int(record.get("nearest_projected_distance_squared", -1)),
    )
    if rust_nearest != (nearest_proj_index, nearest_proj):
        raise RuntimeError(
            "Python/Rust JL projected-input mismatch: "
            f"Python={(nearest_proj_index, nearest_proj)}, Rust={rust_nearest}"
        )
    metrics = {
        "prover_time_sec": float(record.get("prover_time_sec", 0.0)),
        "verifier_time_sec": float(record.get("verifier_time_sec", 0.0)),
        "proof_size_kb": float(record.get("proof_size_kb", 0.0)),
        "peak_ram_gib": float(record.get("peak_ram_gib", 0.0)),
        "peak_allocated_gib": float(record.get("peak_allocated_gib", 0.0)),
        "witness_gen_sec": float(record.get("witness_gen_sec", 0.0)),
        "core_prover_sec": float(record.get("core_prover_sec", 0.0)),
        "pcs_open_sec": float(record.get("pcs_open_sec", 0.0)),
        "native_time_sec": float(record.get("native_time_sec", 0.0)),
        "preprocessing_time_sec": preprocessing_time_sec,
    }
    valid = bool(record.get("proof_valid", False))
    print_summary("FLOCK-JL", params, metrics, valid, "QUANTIZED PROJECTED FAR" if valid and quantized else ("PROJECTED FAR" if valid else "NOT PROVEN FAR"))

    bench_record = common_benchmark_record(
        "far_flo",
        "Flock/Ligerito",
        params,
        metrics,
        valid,
        claim_name if valid else "not proven far",
        args,
        shared,
        {
            "commitment_type": "Flock Ligerito PCS commitment to repeated JL-distance witness",
            "projected_radius_squared": projected_threshold,
            "nearest_projected_distance_squared": nearest_proj,
            "nearest_projected_index": nearest_proj_index,
            "all_projected_distances_far": bool(record.get("all_projected_distances_far", False)),
            "padded_n": int(record.get("padded_n", 0)),
            "padding_instances": int(record.get("padding_instances", 0)),
            "projected_coord_bits": int(record.get("projected_coord_bits", projected_coord_bits(args.d, args.coord_bits))),
            "diff_bits": int(record.get("diff_bits", 0)),
            "dist_bits": int(record.get("dist_bits", 0)),
            "base_r1cs_rows": int(record.get("base_r1cs_rows", 0)),
            "base_r1cs_cols": int(record.get("base_r1cs_cols", 0)),
            "base_r1cs_padded_dim": int(record.get("base_r1cs_padded_dim", 0)),
            "witness_bits_per_instance": int(record.get("witness_bits_per_instance", 0)),
            "public_bits": int(record.get("public_bits", 0)),
            "xor_gates": int(record.get("xor_gates", 0)),
            "and_gates": int(record.get("and_gates", 0)),
            "subtraction_ands": int(record.get("subtraction_ands", 0)),
            "squaring_ands": int(record.get("squaring_ands", 0)),
            "accumulation_ands": int(record.get("accumulation_ands", 0)),
            "comparison_ands": int(record.get("comparison_ands", 0)),
            "proof_size_bytes": int(record.get("proof_size_bytes", 0)),
            "memory_metric": str(record.get("memory_metric", "unknown")),
            "public_binding_included": bool(record.get("public_binding_included", False)),
            "vectors_per_second": float(record.get("vectors_per_second", 0.0)),
            "coordinates_per_second": float(record.get("coordinates_per_second", 0.0)),
            "and_constraints_per_second": float(record.get("and_constraints_per_second", 0.0)),
            "native_vectors_per_second": float(record.get("native_vectors_per_second", 0.0)),
            "prover_native_overhead": float(record.get("prover_native_overhead", 0.0)),
            "preprocessing_time_sec": preprocessing_time_sec,
            "projected_database_sha256": projected_database_sha256,
            "projected_query_sha256": projected_query_sha256,
            **quantization_metadata,
        },
    )
    append_jsonl((args.json_log or (out_dir / "four_method_bench.jsonl")).resolve(), bench_record)

    if not args.keep_projected_inputs:
        projected_db_path.unlink(missing_ok=True)
        projected_query_path.unlink(missing_ok=True)
    return 0 if valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
