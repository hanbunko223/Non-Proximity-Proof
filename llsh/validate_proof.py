#!/usr/bin/env python3
"""Cross-language labels and adversarial integration checks for lattice proofs."""
import copy
import json
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.proof import ROOT, OUT, BINARY, PreparedLattice, build_backend, environment, prepare_inputs
from llsh.runtime import native, pointer, sha256, write_json
import numpy as np


def expected_labels(method, queries):
    profile = json.loads((ROOT / method.lower() / "profile.json").read_text())
    with np.load(ROOT / "llsh/projections.npz") as saved:
        matrix, shifts = saved["coefficients"], saved["shifts"]
    lib = native()
    labels = np.empty((len(queries), profile["tables"]), dtype=object)
    for group in profile["groups"]:
        for table in range(group["start_table"], group["end_table"]):
            lo, hi = table * 32, (table + 1) * 32
            dot = np.ascontiguousarray(queries.astype(np.float64) @ matrix[:, lo:hi])
            shift = np.ascontiguousarray(shifts[lo:hi])
            packed = np.empty((len(queries), 4), dtype=np.uint64)
            enc = group["encoding"]
            assert lib.lattice_keys(pointer(dot), len(queries), 32, 2, group["alpha"] * np.sqrt(49460), pointer(shift), enc["coordinate_low"], enc["component_bits"], pointer(packed)) == 0
            labels[:, table] = [str(sum(int(limb) << (64*j) for j, limb in enumerate(row))) for row in packed]
    return labels


def validate_labels(methods=("LLSH", "LFP", "LFP32"), output=ROOT / "artifacts/lattice_compact"):
    output.mkdir(parents=True, exist_ok=True)
    queries = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")
    result = {}
    for method in methods:
        expected = expected_labels(method, queries)
        with PreparedLattice(method, label_only=True) as service:
            for i, query in enumerate(queries):
                actual = service.request("labels", query.tolist())["labels"]
                assert actual == expected[i].tolist(), (method, i)
        result[method] = {"queries_checked": len(queries), "table_labels_checked": int(expected.size), "all_match_preserved_cpp_numpy_hash": True}
        print(f"{method}: all {expected.size} Go/C++/NumPy query labels agree", flush=True)
    write_json(output / "label_validation.json", result)


def negative_checks(prover, verifier, query, wrong_query, member, directory):
    proof = directory / "proof.json"
    p = prover.request("prove", query, proof)
    assert p["classifier_accepted"] and verifier.request("verify", query, proof)["valid"]
    original = proof.read_bytes()
    report = {"valid_certificate_verified": True}
    data = json.loads(original)
    variants = {}
    for field in ("query_label", "polynomial_evaluation", "opening_value"):
        bad = copy.deepcopy(data)
        bad["openings"][0][field] = str(int(bad["openings"][0][field]) + 1)
        variants[f"altered_{field}"] = bad
    bad = copy.deepcopy(data);bad["openings"][0]["polynomial_evaluation"] = "0";variants["zero_evaluation"] = bad
    bad = copy.deepcopy(data);bad["openings"][1]["table_id"] = bad["openings"][0]["table_id"];variants["duplicate_table"] = bad
    bad = copy.deepcopy(data);bad["openings"].pop();variants["missing_table_insufficient_weight"] = bad
    bad = copy.deepcopy(data);bad["openings"][0]["table_id"] = -1;variants["negative_table_id"] = bad
    bad = copy.deepcopy(data);bad["openings"][-1]["table_id"] = 128;variants["out_of_range_table_id"] = bad
    bad = copy.deepcopy(data);bad["snapshot_id"] = "0" * 64;variants["wrong_snapshot"] = bad
    bad = copy.deepcopy(data);bad["proof_kind"] = "lsh_query_public_evaluation_v1";variants["wrong_protocol"] = bad
    bad = copy.deepcopy(data);bad["threshold"] = 1;variants["prover_supplied_threshold"] = bad
    bad = copy.deepcopy(data);bad["proof_kind"] = "lattice-weighted-kzh4-v1";variants["compact_artifact_with_legacy_envelope"] = bad
    bad = copy.deepcopy(data);bad["commitment"] = "prover-supplied";variants["prover_supplied_commitment"] = bad
    for name, bad in variants.items():
        proof.write_text(json.dumps(bad))
        assert not verifier.request("verify", query, proof, check=False)["ok"], name
        report[name + "_rejected"] = True
    proof.write_bytes(original)
    assert not verifier.request("verify", wrong_query, proof, check=False)["ok"]
    report["wrong_query_rejected"] = True
    t = data["openings"][0]["table_id"]
    artifact = directory / "openings" / f"C_L_{t}.query.artifact"
    original_artifact = artifact.read_bytes()
    for offset in (0, 8, 16, 64, len(original_artifact) - 1):
        bad = bytearray(original_artifact);bad[offset] ^= 1
        artifact.write_bytes(bad)
        assert not verifier.request("verify", query, proof, check=False)["ok"]
    artifact.write_bytes(original_artifact[:-1])
    assert not verifier.request("verify", query, proof, check=False)["ok"]
    artifact.write_bytes(original_artifact + b"\0")
    assert not verifier.request("verify", query, proof, check=False)["ok"]
    other = directory / "openings" / f"C_L_{data['openings'][1]['table_id']}.query.artifact"
    artifact.write_bytes(other.read_bytes())
    assert not verifier.request("verify", query, proof, check=False)["ok"]
    artifact.write_bytes(original_artifact)
    report["altered_magic_dimensions_opening_and_truncation_rejected"] = True
    report["trailing_bytes_and_other_table_opening_rejected"] = True
    assert verifier.request("verify", query, proof)["valid"]
    member_result = prover.request("prove", member, proof)
    assert not member_result["classifier_accepted"] and member_result["opening_count"] == 0
    assert not verifier.request("verify", member, proof, check=False)["ok"]
    report["member_rejected_and_old_envelope_invalidated"] = True
    for invalid in ([128] * 128, [0] * 127):
        assert not prover.request("prove", invalid, proof, check=False)["ok"]
        assert not verifier.request("verify", invalid, proof, check=False)["ok"]
    report["invalid_query_rejected"] = True
    return report


def small_proofs(methods=("LLSH", "LFP", "LFP32"), output=ROOT / "artifacts/lattice_compact"):
    directory = output / "small_validation"
    directory.mkdir(parents=True, exist_ok=True)
    database = np.load(ROOT / "data/sift_100k_1k/database_centered_int16.npy")[:32]
    (directory / "database.i16").write_bytes(database.astype("<i2").tobytes())
    query = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")[574].tolist()
    reports = {}
    for method in methods:
        profile = json.loads((ROOT / method.lower() / "profile.json").read_text())
        profile["database_rows"] = 32
        profile_path = directory / (method + "_profile.json")
        write_json(profile_path, profile)
        snapshot = directory / method / "snapshot"
        snapshot.parent.mkdir(exist_ok=True)
        srs = directory / "srs_n6.bin"
        if not snapshot.exists():
            subprocess.run([str(BINARY), "lattice-setup", "--snapshot", str(snapshot), "--srs", str(srs),
                "--profile", str(profile_path), "--projections", str(OUT / "inputs/projections.bin"),
                "--database", str(directory / "database.i16"), "--workers", "8"], check=True, env=environment(), stdout=subprocess.DEVNULL)
        with PreparedLattice(method, snapshot, srs=srs, profile=profile_path) as prover, PreparedLattice(method, snapshot, srs=srs, profile=profile_path, mode="verifier") as verifier:
            reports[method] = negative_checks(prover, verifier, query, database[1].tolist(), database[0].tolist(), directory / method / "proof")
        bad_profile = copy.deepcopy(profile)
        bad_profile["threshold"] -= 1
        changed = directory / (method + "_wrong_profile.json")
        write_json(changed, bad_profile)
        try:
            with PreparedLattice(method, snapshot, srs=srs, profile=changed, mode="verifier"):
                raise AssertionError("mismatched expected profile accepted")
        except RuntimeError as exc:
            assert "digest mismatch" in str(exc)
        reports[method]["mismatched_expected_threshold_rejected_at_initialization"] = True
        # A verifier receives only public files. It must not open polynomial,
        # database-index or auxiliary prover state.
        public = directory / method / "public_snapshot"
        if not public.exists():
            public.mkdir()
            for name in ("metadata.json", "profile.json", "projections.bin"):
                shutil.copyfile(snapshot / name, public / name)
            shutil.copytree(snapshot / "commitments", public / "commitments")
        proof = directory / method / "public_validation" / "proof.json"
        with PreparedLattice(method, snapshot, srs=srs, profile=profile_path) as prover:
            assert prover.request("prove", query, proof)["classifier_accepted"]
        with PreparedLattice(method, public, srs=srs, profile=profile_path, mode="verifier") as verifier:
            assert verifier.request("verify", query, proof)["valid"]
        reports[method]["public_only_verifier_passed"] = True
        # Even a valid commitment/opening pair for a different table changes
        # the snapshot identity. It cannot validate the original certificate.
        artifacts = sorted((public / "commitments").glob("*.artifact"))
        first, second = artifacts[:2]
        old_first, old_second = first.read_bytes(), second.read_bytes()
        first.write_bytes(old_second)
        second.write_bytes(old_first)
        try:
            with PreparedLattice(method, public, srs=srs, profile=profile_path, mode="verifier") as verifier:
                assert not verifier.request("verify", query, proof, check=False)["ok"]
        finally:
            first.write_bytes(old_first)
            second.write_bytes(old_second)
        reports[method]["substituted_snapshot_commitments_rejected"] = True
        print(method + ": small proof and adversarial rejection checks passed", flush=True)
    write_json(output / "small_validation.json", reports)


if __name__ == "__main__":
    build_backend()
    prepare_inputs()
    validate_labels()
    small_proofs()
