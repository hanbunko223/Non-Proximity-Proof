#!/usr/bin/env python3
"""Audit completed 32-table hybrid runs and exercise full-proof rejection."""
import copy
import json
import math
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hybrid.runtime import HybridVerifier
from lfp32.hybrid import OUT, ROOT, EXPECTED, fingerprint, inputs, prepare_snapshot, preserve, profile_path
from llsh.runtime import write_json


def rejects(verifier, query, path):
    try:
        verifier.verify(query, path)
    except (ValueError, RuntimeError):
        return True
    return False


def audit(threshold):
    directory = OUT / f"e{threshold}"
    summary = json.loads((directory / "summary.json").read_text())
    rows = [json.loads(line) for line in (directory / "queries.jsonl").read_text().splitlines()]
    queries, ids, scores, flags, expected = inputs(threshold)
    distances = np.load(ROOT / "data/sift_100k_1k/nearest_distance_squared.npy")
    snapshot = prepare_snapshot(threshold)
    assert json.loads((directory / "fingerprint.json").read_text()) == fingerprint(threshold, snapshot, ids)
    assert len(rows) == 499 and [r["query_index"] for r in rows] == ids
    assert all(r["accepted"] and r["verified"] and r["backend"] == expected[r["query_index"]] for r in rows)
    assert all(math.isfinite(r["prover_seconds"]) and r["prover_seconds"] > 0 for r in rows)
    assert {k: sum(r["backend"] == k for r in rows) for k in EXPECTED[threshold]} == EXPECTED[threshold]
    assert summary["mean_prover_seconds"] == math.fsum(r["prover_seconds"] for r in rows)/499
    assert len(set(r["certificate"] for r in rows)) == 499
    for row in rows:
        envelope = json.loads(Path(row["certificate"]).read_text())
        assert envelope["query"] == queries[row["query_index"]].tolist()
        assert envelope["backend"] == row["backend"] and envelope["accepted"]
        artifact = Path(row["certificate"]).parent / envelope["proof"]
        assert artifact.is_file()
        if row["backend"] == "lattice":
            proof = json.loads(artifact.read_text())
            assert proof["proof_kind"] == "lattice-weighted-kzh4-compact-v2"
            assert len(proof["openings"]) == threshold
            tables = [e["table_id"] for e in proof["openings"]]
            assert tables == [t for t in range(32) if flags[t, row["query_index"]]][:threshold]
            assert row["exact"] is None
        else:
            assert row["lattice"]["opening_count"] == 0
            assert row["exact"]["nearest_distance_squared"] > 49460
            assert row["exact"]["nearest_distance_squared"] == int(distances[row["query_index"]])
    report = {"ordered_workload_and_routes_valid": True, "all_499_records_verified": True,
              "mean_recomputed_exactly": True, "compact_openings_and_fallbacks_valid": True,
              "fingerprint_matches": True, "threshold": threshold}
    with HybridVerifier("LFP32", snapshot=snapshot, profile=profile_path(threshold), log_dir=directory) as verifier:
        for backend in ("lattice", "exact_flock"):
            row = next(r for r in rows if r["backend"] == backend)
            query = queries[row["query_index"]].tolist()
            certificate = Path(row["certificate"])
            assert verifier.verify(query, certificate)["valid"]
            original = certificate.read_bytes()
            envelope = json.loads(original)
            wrong = query.copy(); wrong[0] += 1 if wrong[0] < 127 else -1
            assert rejects(verifier, wrong, certificate)
            try:
                for key, value in [("query", wrong), ("radius_squared", 49461),
                                   ("lattice_snapshot_id", "wrong"), ("accepted", False),
                                   ("backend", "exact_flock" if backend == "lattice" else "lattice")]:
                    bad = copy.deepcopy(envelope); bad[key] = value
                    write_json(certificate, bad)
                    assert rejects(verifier, query, certificate), (backend,key)
                # Alter both caller and hybrid envelope: the native proof must
                # still reject a different query, independent of the wrapper.
                bad = copy.deepcopy(envelope); bad["query"] = wrong
                write_json(certificate,bad)
                assert rejects(verifier, wrong, certificate)
            finally:
                certificate.write_bytes(original)
            if backend == "lattice":
                native = certificate.parent / "lattice/proof.json"
                raw = native.read_bytes()
                parsed = json.loads(raw)
                try:
                    bad = copy.deepcopy(parsed);bad["openings"].pop()
                    write_json(native,bad);assert rejects(verifier,query,certificate)
                    bad = copy.deepcopy(parsed);bad["openings"][1]["table_id"] = bad["openings"][0]["table_id"]
                    write_json(native,bad);assert rejects(verifier,query,certificate)
                    bad = copy.deepcopy(parsed);bad["openings"][0]["polynomial_evaluation"] = "0"
                    write_json(native,bad);assert rejects(verifier,query,certificate)
                finally:
                    native.write_bytes(raw)
                artifact = native.parent / "openings" / f"C_L_{parsed['openings'][0]['table_id']}.query.artifact"
            else:
                artifact = certificate.parent / "exact/proof.bin"
            raw = artifact.read_bytes()
            try:
                artifact.write_bytes(raw[:-1]);assert rejects(verifier,query,certificate)
            finally:
                artifact.write_bytes(raw)
            assert verifier.verify(query, certificate)["valid"]
            report[backend + "_query_binding_and_malformed_proof_rejection"] = True
        if threshold == 27:
            other_rows = [json.loads(line) for line in (OUT / "e24/queries.jsonl").read_text().splitlines()]
            other = next(r for r in other_rows if r["backend"] == "lattice")
            certificate = Path(other["certificate"])
            query = queries[other["query_index"]].tolist()
            original = certificate.read_bytes()
            assert rejects(verifier, query, certificate)
            try:
                envelope = json.loads(original)
                envelope["lattice_snapshot_id"] = verifier.lattice.ready["snapshot_id"]
                write_json(certificate, envelope)
                assert rejects(verifier, query, certificate)
            finally:
                certificate.write_bytes(original)
            report["E24_certificate_rejected_under_E27_even_with_rewritten_envelope"] = True
    write_json(directory / "audit.json", report)
    return report


if __name__ == "__main__":
    results = {str(t): audit(t) for t in (24,27)}
    preserve()
    write_json(OUT / "audit.json", results)
    print(json.dumps(results,indent=2))
