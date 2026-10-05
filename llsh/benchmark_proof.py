#!/usr/bin/env python3
"""Measure complete query responses and verify weighted lattice certificates."""
import argparse
import json
from pathlib import Path
import platform
import statistics
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.proof import ROOT, OUT, DEFAULT_SRS, PreparedLattice, setup_snapshot
from llsh.runtime import confusion, sha256, write_json
from llsh.validate_proof import negative_checks
import numpy as np


def summarize(rows, field):
    values = [r[field] for r in rows]
    return {"median": statistics.median(values), "min": min(values), "max": max(values),
            "p95": float(np.quantile(values, .95)), "measurements": len(values)}


def referenced_proof_bytes(proof):
    data = json.loads(proof.read_text())
    return proof.stat().st_size + sum((proof.parent / "openings" / f"C_L_{e['table_id']}.query.artifact").stat().st_size for e in data["openings"])


def benchmark(method, repeats, workers, output_root):
    directory = output_root / method.lower()
    directory.mkdir(parents=True, exist_ok=True)
    snapshot = setup_snapshot(method, workers=workers)
    profile = json.loads((ROOT / method.lower() / "profile.json").read_text())
    queries = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")
    truth = np.load(ROOT / "data/sift_100k_1k/nearest_distance_squared.npy") > 49460
    saved = np.load(ROOT / ("artifacts/lattice_compact/lfp32/predictions.npz" if method == "LFP32" else f"artifacts/lfp_tuning/{method}_predictions.npz"))
    qi = 574 if saved["predicted_far"][574] else int(np.flatnonzero(saved["predicted_far"])[0])
    query = queries[qi].tolist()
    proof = directory / "measured" / "proof.json"
    results = {"method": method, "profile_sha256": sha256(ROOT / method.lower() / "profile.json"),
        "query_index": qi, "exact_far": bool(truth[qi]), "workers": workers, "repeats": repeats,
        "database_preprocessing": json.loads((snapshot / "preprocessing_metrics.json").read_text()),
        "setup_process": json.loads((snapshot.parent / "setup_client.json").read_text()),
        "environment": {"platform": platform.platform(), "go": subprocess.check_output(["go", "version"], text=True).strip()},
        "timing_scope": "Local query round trip after readiness: query hashing, index lookup, weighted subset selection, fresh KZH openings, serialization, proof-file output, JSON IPC. Verifier timing includes query hashing, proof-file loading, expected snapshot checks and all online KZH verification. No network transfer.",
        "preprocessing_scope": f"All {profile['tables']} polynomials, commitments, membership indexes and KZH auxiliary state constructed before queries. Existing common SRS reused. Fixed-basis tables and static verification checks prepared during separately reported process initialization.",
        "proof_size_scope": "JSON envelope plus every referenced compact binary KZH artifact (DY, DZ, FStar). Static C/DX come from the authenticated public snapshot and are not repeated. Public snapshot and SRS excluded.",
        "memory_scope": "Peak RSS of each complete Go prover/verifier process, including initialization; setup runs in a separate process. Python orchestration client excluded."}
    with PreparedLattice(method, snapshot, workers=workers) as prover, PreparedLattice(method, snapshot, mode="verifier", workers=workers) as verifier:
        results["prover_initialization"], results["verifier_initialization"] = prover.ready, verifier.ready
        proving, verifying = [], []
        for i in range(repeats + 1):
            p = prover.request("prove", query, proof)
            assert p["classifier_accepted"]
            v = verifier.request("verify", query, proof)
            assert v["valid"] and p["opening_count"] == v["opening_count"]
            assert p["proof_size_bytes"] == referenced_proof_bytes(proof)
            proving.append(p);verifying.append(v)
            if i in (0, repeats):
                print(f"{method} query {qi}, repeat {i}: prove={p['client_roundtrip_sec']:.4f}s verify={v['client_roundtrip_sec']:.4f}s openings={p['opening_count']}", flush=True)
        results["first_proof"], results["first_verification"] = proving[0], verifying[0]
        results["prover_rows"], results["verifier_rows"] = proving[1:], verifying[1:]
        results["prover_response"] = summarize(proving[1:], "client_roundtrip_sec")
        results["verification"] = summarize(verifying[1:], "client_roundtrip_sec")
        results["opening_compute"] = summarize(proving[1:], "opening_sec")
        results["classification"] = summarize(proving[1:], "classification_sec")
        results["proof_size_bytes"] = proving[-1]["proof_size_bytes"]
        results["opening_count"] = proving[-1]["opening_count"]
        results["prover_peak_RSS_bytes"] = max(p["peak_rss_bytes"] for p in proving)
        results["verifier_peak_RSS_bytes"] = max(v["peak_rss_bytes"] for v in verifying)
        # Validation is after timing. Recompute classification from the indexes
        # built from raw vectors, not the old cached empty-table flags.
        predictions = np.empty(len(queries), dtype=bool)
        scores = np.empty(len(queries), dtype=np.int64)
        counts = np.empty(len(queries), dtype=np.int64)
        flags = np.empty((profile["tables"], len(queries)), dtype=bool)
        expected_flags = np.empty(flags.shape, dtype=bool)
        for g in profile["groups"]:
            previous = np.load(ROOT / f"artifacts/lattice_lsh_accuracy/E8_product_m32_a{g['alpha']:.6f}.npz")["empty_by_table"]
            expected_flags[g["start_table"]:g["end_table"]] = previous[g["start_table"]:g["end_table"]]
        for i, q in enumerate(queries):
            c = prover.request("classify", q.tolist())
            predictions[i], scores[i], counts[i] = c["classifier_accepted"], c["weighted_empty_score"], c["opening_count"]
            flags[:, i] = c["empty_by_table"]
        assert np.array_equal(predictions, saved["predicted_far"])
        assert np.array_equal(scores, saved["scores"])
        assert np.array_equal(flags, expected_flags)
        assert confusion(truth, predictions) == profile["tuning_result"]["confusion"]
        results["all_query_validation"] = {"queries": len(queries), "table_flags": int(flags.size),
            "predictions_scores_and_all_table_flags_match": True, "confusion": confusion(truth, predictions),
            "accepted_opening_count_min": int(counts[predictions].min()),
            "accepted_opening_count_max": int(counts[predictions].max()),
            "accepted_opening_count_median": float(np.median(counts[predictions]))}
        np.savez_compressed(directory / "classification_validation.npz", predicted_far=predictions, scores=scores,
                            opening_counts=counts, empty_by_table=flags, exact_far=truth)
        rejected = int(np.flatnonzero(~predictions)[0])
        rejection_rows = [prover.request("prove", queries[rejected].tolist(), directory / "rejected/proof.json") for _ in range(10)]
        assert all(not p["classifier_accepted"] and p["opening_count"] == 0 for p in rejection_rows)
        assert not verifier.request("verify", queries[rejected].tolist(), directory / "rejected/proof.json", check=False)["ok"]
        results["rejected_query"] = {"query_index": rejected, "exact_far": bool(truth[rejected]),
            "opening_count": 0, "response": summarize(rejection_rows, "client_roundtrip_sec")}
        distinct = [int(i) for i in np.flatnonzero(predictions) if i != qi][:10]
        mixed = []
        for i in distinct:
            other = directory / f"distinct/{i}/proof.json"
            p = prover.request("prove", queries[i].tolist(), other)
            v = verifier.request("verify", queries[i].tolist(), other)
            assert p["classifier_accepted"] and v["valid"]
            assert p["proof_size_bytes"] == referenced_proof_bytes(other)
            mixed.append({"query_index": i, "exact_far": bool(truth[i]), "prover": p, "verifier": v})
        results["distinct_queries"] = mixed
        results["distinct_query_proving"] = summarize([m["prover"] for m in mixed], "client_roundtrip_sec")
        results["distinct_query_verification"] = summarize([m["verifier"] for m in mixed], "client_roundtrip_sec")
        results["distinct_opening_counts"] = [m["prover"]["opening_count"] for m in mixed]
        member = np.load(ROOT / "data/sift_100k_1k/database_centered_int16.npy")[0].tolist()
        results["full_snapshot_negative_checks"] = negative_checks(prover, verifier, query, queries[rejected].tolist(), member, directory / "negative_validation")
        legacy = OUT / method.lower() / "measured/proof.json"
        if legacy.exists():
            assert json.loads(legacy.read_text())["proof_kind"] == "lattice-weighted-kzh4-v1"
            assert verifier.request("verify", query, legacy)["valid"]
            results["legacy_certificate_verified"] = True
    write_json(directory / "benchmark.json", results)
    print(f"{method} complete: median proof {results['prover_response']['median']:.4f}s, verify {results['verification']['median']:.4f}s; all 1000 classifiers match", flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--method", choices=("LLSH", "LFP", "LFP32", "both", "all"), default="all")
    parser.add_argument("--repeats", type=int, default=20)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output-root", type=Path, default=ROOT / "artifacts/lattice_compact")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("positive repeat count required")
    methods = ("LLSH", "LFP", "LFP32") if args.method == "all" else (("LLSH", "LFP") if args.method == "both" else (args.method,))
    for method in methods:
        benchmark(method, args.repeats, args.workers, args.output_root)
    preserved = json.loads((ROOT / "artifacts/lattice_compact/preserved_sha256.json").read_text())
    assert all(sha256(ROOT / name) == digest for name, digest in preserved.items())
    write_json(args.output_root / "preservation.json", {"original_LSH_backend_and_wrappers_unchanged": True,
        "frozen_LLSH_LFP_profiles_and_classifier_code_unchanged": True, "files_checked": len(preserved)})


if __name__ == "__main__":
    main()
