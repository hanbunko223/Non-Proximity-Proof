#!/usr/bin/env python3
"""Tune only E for Ours 4--6, then measure fresh 499-query hybrid proofs."""
from __future__ import annotations

import argparse
import copy
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
from hybrid.runtime import (BINARY as EXACT_BINARY, HybridProver, HybridVerifier,
                            build_backend as build_exact)
from llsh.proof import (BINARY as LATTICE_BINARY, DEFAULT_SRS, build_backend,
                       environment, prepare_inputs)
from llsh.runtime import confusion, profile_arrays, sha256, write_json

OUT = ROOT / "artifacts/hybrid32_fpr"
TARGETS = {29: ("Ours 4", 5), 30: ("Ours 5", 3), 31: ("Ours 6", 1)}
EXPECTED = {29: {"lattice": 125, "exact_flock": 374},
            30: {"lattice": 77, "exact_flock": 422},
            31: {"lattice": 40, "exact_flock": 459}}
VERSION = "lfp32-fpr-target-hybrid-benchmark-v1"


def profile_path(threshold):
    assert threshold in TARGETS
    return ROOT / "lfp32" / f"profile_e{threshold}.json"


def frozen_json(path, value):
    if path.exists():
        assert json.loads(path.read_text()) == value, f"Frozen file differs: {path}"
    else:
        write_json(path, value)


def prepare():
    OUT.mkdir(parents=True, exist_ok=True)
    preservation = OUT / "preserved_sha256.json"
    if not preservation.exists():
        previous = json.loads((ROOT / "artifacts/v3db_capacity64/proof_preserved_sha256.json").read_text())
        assert all(sha256(ROOT / p) == h for p, h in previous.items())
        paths = [*sorted((ROOT / "lfp32").glob("*.py")), ROOT / "lfp32/profile.json",
                 ROOT / "lfp32/profile_e24.json", ROOT / "lfp32/README.md",
                 ROOT / "llsh/profile.json", ROOT / "lfp/profile.json", ROOT / "llsh/projections.npz",
                 ROOT / "hybrid/runtime.py", *sorted((ROOT / "report").glob("*.tex")),
                 *sorted((ROOT / "report").glob("*.bib"))]
        protected = {**previous, **{str(p.relative_to(ROOT)): sha256(p) for p in paths}}
        # This task changes only summary.tex and the compiled extended PDF in the report.
        protected.pop("report/summary.tex", None)
        protected.pop("lfp32/fpr_hybrid.py", None)
        write_json(preservation, protected)
        backup = OUT / "report_before"
        backup.mkdir()
        for name in ("summary.tex", "main_extended.tex", "main_extended.pdf", "EXTENDED_REPORT.txt"):
            shutil.copy2(ROOT / "report" / name, backup / name)
    assert all(sha256(ROOT / p) == h for p, h in json.loads(preservation.read_text()).items())
    base = json.loads((ROOT / "lfp32/profile.json").read_text())
    data = ROOT / "data/sift_100k_1k"
    for name, digest in base["dataset_sha256"].items():
        assert sha256(data / name) == digest
    source = ROOT / "artifacts/lattice_compact/lfp32/predictions.npz"
    with np.load(source) as saved:
        flags = saved["empty_by_table"].copy()
        scores = saved["scores"].copy()
        truth = saved["exact_far"].copy()
    assert flags.shape == (32, 1000) and np.array_equal(scores, flags.sum(axis=0))
    exact = np.load(data / "nearest_distance_squared.npy")
    assert np.array_equal(exact, np.load(ROOT / "artifacts/thresh_accuracy/verified_nearest_distance_squared.npy"))
    assert np.array_equal(truth, exact > 49460) and int(truth.sum()) == 499
    assert confusion(truth, scores >= 27) == base["tuning_result"]["confusion"]
    with np.load(ROOT / "llsh/projections.npz") as projections:
        matrix, shifts = projections["coefficients"], projections["shifts"]
    assert sha256(ROOT / "llsh/projections.npz") == base["projection_sha256"]
    candidates = []
    for e in range(1, 33):
        cm = confusion(truth, scores >= e)
        candidates.append({"threshold": e, **cm, "FPR_percent": 100 * cm["FP"] / 501,
                           "pure_accuracy": (cm["TP"] + cm["TN"]) / 1000})
    selected = []
    for e, (name, limit) in TARGETS.items():
        choice = next(row for row in candidates if 100 * row["FP"] <= limit * 501)
        assert choice["threshold"] == e
        profile = copy.deepcopy(base)
        profile["threshold"] = e
        profile["provenance"] = (f"{name}: preserve the frozen first 32 seed-7 E8^4 tables, alpha=4.6, "
                                 f"equal weights; smallest E with empirical FPR <= {limit}%.")
        profile["tuning_result"] = {"accuracy": choice["pure_accuracy"],
            "confusion": {k: choice[k] for k in ("TP", "FP", "TN", "FN")},
            "false_positive_rate": choice["FP"] / 501, "true_far_recall": choice["TP"] / 499,
            "queries": 1000, "evaluation": "All 1000 queries used for tuning; no held-out guarantee"}
        profile_arrays(profile, matrix, shifts)
        assert profile["groups"] == base["groups"] and profile["tables"] == 32
        frozen_json(profile_path(e), profile)
        assert EXPECTED[e] == {"lattice": choice["TP"], "exact_flock": choice["FN"]}
        selected.append({"method": name, "target_FPR_percent": limit, **choice,
                         "hybrid_TPR_percent": 100, "hybrid_accuracy": 1 - choice["FP"] / 1000,
                         "route_counts_on_far_queries": EXPECTED[e]})
    frozen_json(OUT / "threshold_search.json", {"version": VERSION,
        "selection": "Smallest integer E satisfying FP*100 <= target_percent*501; maximize lattice acceptance under target",
        "source_sha256": sha256(source), "fixed_profile_sha256": sha256(ROOT / "lfp32/profile.json"),
        "fixed_tables": 32, "fixed_alpha": 4.6, "fixed_weight": 1, "fixed_seed": 7,
        "near_queries": 501, "far_queries": 499, "candidates": candidates, "selected": selected})
    return flags, scores, truth


def prepare_snapshot(e):
    build_backend()
    projections, database, conversion = prepare_inputs()
    directory = OUT / f"e{e}"
    directory.mkdir(parents=True, exist_ok=True)
    snapshot = directory / "snapshot"
    if not snapshot.exists():
        started = time.perf_counter()
        with (directory / "setup.log").open("w") as log:
            subprocess.run([str(LATTICE_BINARY), "lattice-setup", "--snapshot", str(snapshot),
                "--srs", str(DEFAULT_SRS), "--profile", str(profile_path(e)),
                "--projections", str(projections), "--database", str(database), "--workers", "8"],
                env=environment(8), stdout=log, stderr=log, check=True)
        write_json(directory / "setup_client.json", {"process_wall_seconds": time.perf_counter() - started,
                   "input_export": conversion, "common_SRS_path": str(DEFAULT_SRS)})
    meta = json.loads((snapshot / "metadata.json").read_text())
    for key, path in (("profile_sha256", profile_path(e)), ("projections_binary_sha256", projections),
                      ("database_int16_sha256", database), ("srs_sha256", DEFAULT_SRS)):
        assert meta[key] == sha256(path), key
    return snapshot


def fingerprint(e, snapshot, ids):
    files = [Path(__file__).resolve(), ROOT / "hybrid/runtime.py", ROOT / "llsh/proof.py",
             ROOT / "hybrid/exact_flock/Cargo.toml", ROOT / "hybrid/exact_flock/Cargo.lock",
             *sorted((ROOT / "hybrid/exact_flock").rglob("*.rs")),
             *sorted((ROOT / "llsh/kzh_gnark").glob("*.go"))]
    return {"version": VERSION, "threshold": e, "workers": 8, "query_indices": ids,
        "radius_squared": 49460, "profile_sha256": sha256(profile_path(e)),
        "snapshot_metadata_sha256": sha256(snapshot / "metadata.json"),
        "exact_binary_sha256": sha256(EXACT_BINARY), "lattice_binary_sha256": sha256(LATTICE_BINARY),
        "dataset_sha256": json.loads(profile_path(e).read_text())["dataset_sha256"],
        "sources": {str(p.relative_to(ROOT)): sha256(p) for p in files}}


def payload_files(certificate):
    certificate = Path(certificate)
    envelope = json.loads(certificate.read_text())
    payload = certificate.parent / envelope["proof"]
    files = [certificate, payload]
    if envelope["backend"] == "lattice":
        proof = json.loads(payload.read_text())
        assert proof["proof_kind"] == "lattice-weighted-kzh4-compact-v2"
        files += [payload.parent / "openings" / f"C_L_{entry['table_id']}.query.artifact"
                  for entry in proof["openings"]]
    assert len(files) == len(set(files)) and all(p.is_file() for p in files)
    return files


def run(e, flags, scores, truth):
    build_exact()
    snapshot = prepare_snapshot(e)
    directory = OUT / f"e{e}"
    ids = np.flatnonzero(truth).tolist()
    queries = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")
    distances = np.load(ROOT / "data/sift_100k_1k/nearest_distance_squared.npy")
    expected = {qi: "lattice" if scores[qi] >= e else "exact_flock" for qi in ids}
    frozen_json(directory / "fingerprint.json", fingerprint(e, snapshot, ids))
    journal = directory / "queries.jsonl"
    rows = [json.loads(line) for line in journal.read_text().splitlines()] if journal.exists() else []
    assert [r["query_index"] for r in rows] == ids[:len(rows)]
    assert all(r["verified"] and r["accepted"] and r["backend"] == expected[r["query_index"]] for r in rows)
    if len(rows) < 499:
        segment = len(list(directory.glob("initialization_*.json")))
        with HybridProver("LFP32", snapshot=snapshot, profile=profile_path(e), log_dir=directory) as prover, \
             HybridVerifier("LFP32", snapshot=snapshot, profile=profile_path(e), log_dir=directory) as verifier:
            assert prover.lattice.ready["snapshot_id"] == verifier.lattice.ready["snapshot_id"]
            write_json(directory / f"initialization_{segment}.json", {"prover": prover.ready, "verifier": verifier.ready})
            for qi, q in enumerate(queries):
                c = prover.lattice.request("classify", q.tolist())
                assert c["weighted_empty_score"] == int(scores[qi])
                assert c["classifier_accepted"] == bool(scores[qi] >= e)
                assert c["empty_by_table"] == flags[:, qi].tolist()
            write_json(directory / "classification_validation.json", {"queries_checked": 1000,
                "table_flags_checked": 32000, "all_match": True, "no_proofs_generated": True})
            print(f"E={e}: ready; all 1000 classifier decisions validated", flush=True)
            with journal.open("a") as log:
                for position in range(len(rows), len(ids)):
                    qi = ids[position]
                    if shutil.disk_usage(ROOT).free < 1024**3:
                        raise RuntimeError("Less than 1 GiB free; stop at verified checkpoint")
                    query = queries[qi].tolist()
                    # Only the query reaches the router. Truth selects the workload, not the branch.
                    result = prover.prove(query, directory / "proofs" / str(qi))
                    assert result["accepted"] and result["backend"] == expected[qi]
                    if result["backend"] == "lattice":
                        assert result["lattice"]["opening_count"] == e and result["exact"] is None
                        native = json.loads((Path(result["certificate"]).parent / "lattice/proof.json").read_text())
                        assert [x["table_id"] for x in native["openings"]] == np.flatnonzero(flags[:, qi]).tolist()[:e]
                    else:
                        assert result["lattice"]["opening_count"] == 0
                        assert result["exact"]["nearest_distance_squared"] == int(distances[qi]) > 49460
                    files = payload_files(result["certificate"])
                    before = {str(p): sha256(p) for p in files}
                    started = time.perf_counter()
                    response = verifier.verify(query, result["certificate"])
                    verify_seconds = time.perf_counter() - started
                    assert response["valid"] and all(sha256(Path(p)) == digest for p, digest in before.items())
                    row = {"query_index": qi, "segment": segment, "verified": True, **result,
                           "verifier_seconds": verify_seconds, "verification": response,
                           "proof_bytes": sum(p.stat().st_size for p in files), "payload_sha256": before}
                    log.write(json.dumps(row, separators=(",", ":")) + "\n")
                    log.flush()
                    rows.append(row)
                    write_json(directory / "progress.json", {"threshold": e, "completed": len(rows),
                        "total": 499, "last_query_index": qi, "last_backend": result["backend"],
                        "updated_unix": time.time()})
                    print(f"E={e}: {len(rows)}/499 verified (query {qi}, {result['backend']})", flush=True)
    assert len(rows) == 499
    counts = {k: sum(r["backend"] == k for r in rows) for k in EXPECTED[e]}
    assert counts == EXPECTED[e]
    init = json.loads((directory / "initialization_0.json").read_text())
    setup = json.loads((snapshot / "preprocessing_metrics.json").read_text())
    profile = json.loads(profile_path(e).read_text())
    summary = {"method": TARGETS[e][0], "threshold": e, "target_FPR_percent": TARGETS[e][1],
        "far_queries": 499, "verified_certificates": 499, "route_counts": counts,
        "hybrid_TPR_percent": 100, "FPR_percent": 100 * profile["tuning_result"]["false_positive_rate"],
        "pure_classifier_confusion": profile["tuning_result"]["confusion"],
        "mean_prover_seconds": math.fsum(r["prover_seconds"] for r in rows) / 499,
        "mean_verifier_seconds": math.fsum(r["verifier_seconds"] for r in rows) / 499,
        "mean_proof_bytes": math.fsum(r["proof_bytes"] for r in rows) / 499,
        "preprocessing_seconds": setup["preprocessing_sec"] + init["prover"]["lattice"]["initialization_wall_sec"]
                                 + init["prover"]["exact"]["initialization_wall_seconds"],
        "false_positive_queries_proved": 0, "prior_database_binding_added": False,
        "workers": 8, "proof_format": "compact v2, static C and DX omitted",
        "prover_scope": "Full hybrid response including classification, routing, fallback exact scan, witness, fresh proof, serialization, file output, IPC, and scratch cleanup; initialization and verification excluded",
        "verifier_scope": "Full HybridVerifier.verify call including envelope and proof reads, statement checks, native verification and IPC; initialization excluded",
        "proof_size_scope": "All referenced binary artifacts and JSON envelopes; snapshot and SRS excluded; decimal KB = 1000 bytes",
        "preprocessing_scope": "Database snapshot construction reusing common SRS plus lattice and Exact-Flock prover initialization, matching Ours 3"}
    write_json(directory / "summary.json", summary)
    print(json.dumps(summary), flush=True)
    return summary


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--threshold", choices=("29", "30", "31", "all"), default="all")
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    flags, scores, truth = prepare()
    if args.prepare_only:
        print((OUT / "threshold_search.json").read_text())
        return
    thresholds = (29, 30, 31) if args.threshold == "all" else (int(args.threshold),)
    for e in thresholds:
        run(e, flags, scores, truth)
    protected = json.loads((OUT / "preserved_sha256.json").read_text())
    assert all(sha256(ROOT / p) == h for p, h in protected.items())
    write_json(OUT / "preservation.json", {"files_checked": len(protected), "all_unchanged": True})


if __name__ == "__main__":
    main()
