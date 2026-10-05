#!/usr/bin/env python3
from __future__ import annotations

import gc
import os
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
)


def l2(a: list[int], b: list[int]) -> int:
    return sum((x - y) * (x - y) for x, y in zip(a, b))


def next_pow2(n: int) -> int:
    p = 1
    while p < n:
        p <<= 1
    return p


def build_codebooks(m_segments: int, codewords: int, subdim: int) -> list[list[list[int]]]:
    step = max(1, 256 // max(1, codewords))
    return [
        [[(k - codewords // 2) * step for _ in range(subdim)] for k in range(codewords)]
        for _ in range(m_segments)
    ]


def quantize(vec: list[int], m_segments: int, codewords: int) -> list[int]:
    subdim = len(vec) // m_segments
    out: list[int] = []
    step = max(1, 256 // max(1, codewords))
    for seg in range(m_segments):
        block = vec[seg * subdim:(seg + 1) * subdim]
        avg = sum(block) // max(1, len(block))
        idx = int(round(avg / step)) + codewords // 2
        out.append(max(0, min(codewords - 1, idx)))
    return out


def approximate_top1_distance(
    query: list[int],
    centers: list[list[int]],
    cluster_idxes: list[int],
    selected_vpqss: list[list[list[int]]],
    selected_valids: list[list[int]],
    codebooks: list[list[list[int]]],
) -> int:
    segments = len(codebooks)
    subdim = len(query) // segments
    best: int | None = None
    for selected_pos, cluster_idx in enumerate(cluster_idxes):
        residual_query = [query[j] - centers[cluster_idx][j] for j in range(len(query))]
        for pos, valid in enumerate(selected_valids[selected_pos]):
            if not valid:
                continue
            codes = selected_vpqss[selected_pos][pos]
            distance = 0
            for segment, code in enumerate(codes):
                start = segment * subdim
                codeword = codebooks[segment][code]
                distance += sum(
                    (codeword[j] - residual_query[start + j]) ** 2
                    for j in range(subdim)
                )
            best = distance if best is None else min(best, distance)
    if best is None:
        raise RuntimeError("selected IVF clusters contain no valid PQ vectors")
    return best


def main() -> int:
    parser = default_arg_parser("Run the V3DB IVF-PQ private-radius benchmark.")
    parser.add_argument("--n-list", type=int, default=256)
    parser.add_argument("--n-probe", type=int, default=4)
    parser.add_argument("--segments", "--M", dest="segments", type=int, default=16)
    parser.add_argument("--pq-codewords", type=int, default=16)
    parser.add_argument("--top-k", type=int, default=1)
    args = parser.parse_args()

    if args.d % args.segments != 0:
        raise RuntimeError("dimension must be divisible by --segments")
    if args.top_k != 1:
        raise RuntimeError("the query-farness circuit currently supports --top-k 1")

    try:
        from zk_IVF_PQ.zk_IVF_PQ import py_circuit_ivf_pq_radius_proof, py_merkle_cluster_i64
    except Exception as exc:  # pragma: no cover - build-time dependency
        raise RuntimeError(
            "failed to import the V3DB Python extension. "
            f"python={sys.executable}, version={sys.version.split()[0]}, "
            f"error={type(exc).__name__}: {exc}. "
            "Use the same Python used to build v3db, or set FAR_PYTHON=/opt/anaconda3/bin/python3."
        ) from exc

    shared = prepare_shared_inputs(args)
    db = shared["database"]
    query = shared["query"]
    n_list = min(args.n_list, args.n)
    n_probe = min(args.n_probe, n_list)
    centers = [db[i][:] for i in range(n_list)]
    center_order = sorted(range(n_list), key=lambda i: (l2(centers[i], query), i))
    cluster_idxes = center_order[:n_probe]
    cap = next_pow2((args.n + n_list - 1) // n_list)
    codebooks = build_codebooks(args.segments, args.pq_codewords, args.d // args.segments)

    all_vpqss = [[[0 for _ in range(args.segments)] for _ in range(cap)] for _ in range(n_list)]
    all_valids = [[0 for _ in range(cap)] for _ in range(n_list)]
    all_items = [[0 for _ in range(cap)] for _ in range(n_list)]
    offsets = [0 for _ in range(n_list)]
    for idx, vec in enumerate(db):
        c = idx % n_list
        pos = offsets[c]
        offsets[c] += 1
        if pos >= cap:
            continue
        residual = [vec[j] - centers[c][j] for j in range(args.d)]
        all_vpqss[c][pos] = quantize(residual, args.segments, args.pq_codewords)
        all_valids[c][pos] = 1
        all_items[c][pos] = idx

    ivf_roots = [
        py_merkle_cluster_i64(i, all_valids[i], all_items[i], all_vpqss[i])
        for i in range(n_list)
    ]
    selected_vpqss = [all_vpqss[i] for i in cluster_idxes]
    selected_valids = [all_valids[i] for i in cluster_idxes]
    selected_items = [all_items[i] for i in cluster_idxes]
    approximate_nearest = approximate_top1_distance(
        query,
        centers,
        cluster_idxes,
        selected_vpqss,
        selected_valids,
        codebooks,
    )
    # The proof only needs the selected clusters and their authenticated roots.
    # Release the full source database and unselected Python containers before
    # entering the memory-intensive Plonky2 build/prove call.
    del db, all_vpqss, all_valids, all_items
    shared.pop("database", None)
    shared.pop("queries", None)
    gc.collect()

    metrics_tuple = py_circuit_ivf_pq_radius_proof(
        query,
        centers,
        [int(i) for i in cluster_idxes],
        selected_vpqss,
        selected_valids,
        selected_items,
        codebooks,
        ivf_roots,
        int(shared["radius_squared"]),
    )
    build_time, prove_time, verify_time, proof_size, memory_used, num_gates, root, codebooks_root = metrics_tuple
    metrics = {
        "prover_time_sec": float(prove_time),
        "verifier_time_sec": float(verify_time),
        "proof_size_kb": float(proof_size) / 1024.0,
        "peak_ram_gib": float(memory_used) / (1024.0 ** 3),
        "build_time_sec": float(build_time),
        "num_gates": int(num_gates),
    }
    params = {
        "N": args.n,
        "d": args.d,
        "n_list": n_list,
        "n_probe": n_probe,
        "M": args.segments,
        "pq_codewords": args.pq_codewords,
        "top_k": args.top_k,
        "rayon_num_threads": os.environ.get("RAYON_NUM_THREADS", "default"),
        "radius_squared": shared["radius_squared"],
    }
    print_summary("V3DB IVF-PQ RADIUS", params, metrics, True, "IVF-PQ APPROXIMATE FAR")
    record = common_benchmark_record(
        "v3db_ivf_pq_radius",
        "Plonky2",
        params,
        metrics,
        True,
        "IVF-PQ approximate farness",
        args,
        shared,
        {
            "root_type": "Poseidon Merkle IVF/PQ root",
            "trusted_root": int(root),
            "trusted_codebooks_root": int(codebooks_root),
            "approximate_nearest_distance_squared": approximate_nearest,
            "all_approximate_distances_far": approximate_nearest > int(shared["radius_squared"]),
        },
    )
    append_jsonl((args.json_log or (args.output_dir / "four_method_bench.jsonl")).resolve(), record)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
