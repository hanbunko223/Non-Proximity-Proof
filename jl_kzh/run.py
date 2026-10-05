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
    jl_quantized_nearest_distance,
    jl_projected_nearest_distance,
    prepare_shared_inputs,
    print_summary,
    quantized_jl_threshold,
    vectors_sha256,
    write_vectors,
)


def run_cmd(cmd: list[str], cwd: Path) -> str:
    proc = subprocess.run(cmd, cwd=str(cwd), text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}): {' '.join(cmd)}\n{proc.stdout}")
    return proc.stdout


def main() -> int:
    parser = default_arg_parser("Run the JL projected exact-scan GKR+KZH benchmark.")
    parser.add_argument("--projected-dim", type=int, default=64)
    parser.add_argument("--slack-bits", type=int, default=48)
    parser.add_argument("--jl-seed", type=int, default=None)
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
            quantized_db,
            quantized_query,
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
            "database_coordinate_min": min(min(row) for row in quantized_db),
            "database_coordinate_max": max(max(row) for row in quantized_db),
            "query_coordinate_min": min(quantized_query),
            "query_coordinate_max": max(quantized_query),
            "projected_database_sha256": vectors_sha256(quantized_db),
            "projected_query_sha256": vectors_sha256([quantized_query]),
        }
        del quantized_db
    else:
        projected_threshold = int(args.projected_dim * shared["radius_squared"])
        nearest_proj_index, nearest_proj = jl_projected_nearest_distance(
            shared["database"],
            shared["query"],
            args.projected_dim,
            jl_seed,
        )
    preprocessing_time_sec = time.perf_counter() - preprocessing_started
    all_projected_far = nearest_proj > projected_threshold

    params = {
        "N": args.n,
        "d": args.d,
        "projected_dim": args.projected_dim,
        "jl_seed": jl_seed,
        "slack_bits": args.slack_bits,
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
        print_summary("JL-KZH", params, metrics, False, "NOT PROVEN FAR")
        bench_record = common_benchmark_record(
            "jl_kzh",
            "GKR+KZH",
            params,
            metrics,
            False,
            f"{claim_name} is false for selected query",
            args,
            shared,
            {
                "commitment_type": "KZH input commitment over GKR input vector",
                "projected_radius_squared": projected_threshold,
                "nearest_projected_distance_squared": nearest_proj,
                "nearest_projected_index": nearest_proj_index,
                "all_projected_distances_far": False,
                "failure_reason": "nearest projected distance is <= projected threshold",
                "preprocessing_time_sec": preprocessing_time_sec,
                **quantization_metadata,
            },
        )
        append_jsonl((args.json_log or (args.output_dir / "four_method_bench.jsonl")).resolve(), bench_record)
        return 0

    out_dir = args.output_dir.resolve()
    method_dir = out_dir / "jl_kzh"
    method_dir.mkdir(parents=True, exist_ok=True)
    log_path = method_dir / "jl_kzh.json"
    native_input_args: list[str] = []
    if shared.get("input_source") == "external_files":
        query_path = method_dir / "query.txt"
        write_vectors(query_path, [shared["query"]])
        native_input_args = [
            "--database", str(shared["database_file"]),
            "--query", str(query_path),
        ]
    snarkpeg = ROOT / "SNARKPEG_Commit"
    bin_path = snarkpeg / "cmake-build-release" / "VICsrc" / "jl_kzh_bench"
    if not bin_path.exists():
        raise RuntimeError("jl_kzh_bench is missing; build SNARKPEG_Commit release target first")

    run_cmd([
        str(bin_path),
        "--n", str(args.n),
        "--dimension", str(args.d),
        "--projected-dim", str(args.projected_dim),
        "--seed", str(args.seed),
        "--jl-seed", str(jl_seed),
        "--coord-bits", str(args.coord_bits),
        "--query-index", str(shared["query_index"]),
        "--radius-squared", str(shared["radius_squared"]),
        "--slack-bits", str(args.slack_bits),
        "--quantization-divisor", str(args.quantization_divisor),
        "--projected-coord-bits", str(args.projected_coord_bits),
        "--json-log", str(log_path),
        *native_input_args,
    ], snarkpeg)

    record = json.loads(log_path.read_text(encoding="utf-8"))
    if shared.get("input_source") == "external_files":
        native_nearest = int(record.get("nearest_projected_distance_squared", -1))
        native_index = int(record.get("nearest_projected_index", -1))
        if (native_index, native_nearest) != (nearest_proj_index, nearest_proj):
            raise RuntimeError(
                "Python/C++ JL projection mismatch: "
                f"Python={(nearest_proj_index, nearest_proj)}, C++={(native_index, native_nearest)}"
            )
    if quantized:
        native_quantized = {
            "quantization_divisor": int(record.get("quantization_divisor", -1)),
            "projected_coord_bits": int(record.get("projected_coord_bits", -1)),
            "database_clipped_values": int(record.get("database_clipped_values", -1)),
            "query_clipped_values": int(record.get("query_clipped_values", -1)),
            "database_coordinate_min": int(record.get("database_coordinate_min", 0)),
            "database_coordinate_max": int(record.get("database_coordinate_max", 0)),
            "query_coordinate_min": int(record.get("query_coordinate_min", 0)),
            "query_coordinate_max": int(record.get("query_coordinate_max", 0)),
        }
        expected_quantized = {
            key: int(quantization_metadata[key]) for key in native_quantized
        }
        if native_quantized != expected_quantized:
            raise RuntimeError(
                "Python/C++ quantized projection metadata mismatch: "
                f"Python={expected_quantized}, C++={native_quantized}"
            )
    metrics = {
        "prover_time_sec": float(record.get("prover_time_sec", 0.0)),
        "verifier_time_sec": float(record.get("verifier_time_sec", 0.0)),
        "proof_size_kb": float(record.get("proof_size_kb", 0.0)),
        "peak_ram_gib": float(record.get("peak_ram_gib", 0.0)),
        "sumcheck_prover_time_sec": float(record.get("sumcheck_prover_time_sec", 0.0)),
        "kzh_opening_prover_time_sec": float(record.get("kzh_opening_prover_time_sec", 0.0)),
        "preprocessing_time_sec": preprocessing_time_sec,
    }
    valid = bool(record.get("proof_valid", False))
    print_summary("JL-KZH", params, metrics, valid, "QUANTIZED PROJECTED FAR" if valid and quantized else ("PROJECTED FAR" if valid else "NOT PROVEN FAR"))
    bench_record = common_benchmark_record(
        "jl_kzh",
        "GKR+KZH",
        params,
        metrics,
        valid,
        claim_name if valid else "not proven far",
        args,
        shared,
        {
            "commitment_type": "KZH input commitment over GKR input vector",
            "projected_radius_squared": int(record.get("projected_radius_squared", 0)),
            "nearest_projected_distance_squared": nearest_proj,
            "nearest_projected_index": nearest_proj_index,
            "all_projected_distances_far": bool(record.get("all_projected_distances_far", False)),
            "preprocessing_time_sec": preprocessing_time_sec,
            **quantization_metadata,
        },
    )
    append_jsonl((args.json_log or (out_dir / "four_method_bench.jsonl")).resolve(), bench_record)
    return 0 if valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
