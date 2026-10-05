#!/usr/bin/env python3
"""Run one Table 12 Ours 1--6 query with the frozen profile and verify its proof.

This entry point needs no historical experiment caches. It does not reproduce
the multi-hour 499-query benchmark or treat Ours 4--6 estimates as measurements.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
PROFILES = {
    "ours1": ("LFP", "lfp/profile.json", False),
    "ours2": ("LFP", "lfp/profile.json", True),
    "ours3": ("LFP32", "lfp32/profile.json", True),
    "ours4": ("LFP32", "lfp32/profile_e29.json", True),
    "ours5": ("LFP32", "lfp32/profile_e30.json", True),
    "ours6": ("LFP32", "lfp32/profile_e31.json", True),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=PROFILES)
    parser.add_argument("--query-index", type=int, default=574)
    parser.add_argument("--setup-only", action="store_true")
    args = parser.parse_args()
    if not 0 <= args.query_index < 1000:
        parser.error("query index must be between 0 and 999")

    import numpy as np
    from llsh.proof import (BINARY, DEFAULT_SRS, PreparedLattice, build_backend,
                            environment, prepare_inputs)
    from llsh.runtime import sha256, write_json

    method, relative_profile, hybrid = PROFILES[args.method]
    profile = ROOT / relative_profile
    output = ROOT / "artifacts/table12" / args.method
    output.mkdir(parents=True, exist_ok=True)
    snapshot = output / "snapshot"
    build_backend()
    projection, database, _ = prepare_inputs()
    if not snapshot.exists():
        subprocess.run([str(BINARY), "lattice-setup", "--snapshot", str(snapshot),
            "--srs", str(DEFAULT_SRS), "--profile", str(profile),
            "--projections", str(projection), "--database", str(database),
            "--workers", "8"], env=environment(8), check=True)
    metadata = json.loads((snapshot / "metadata.json").read_text())
    for key, path in [("profile_sha256", profile), ("projections_binary_sha256", projection),
                      ("database_int16_sha256", database), ("srs_sha256", DEFAULT_SRS)]:
        if metadata[key] != sha256(path):
            raise ValueError(f"Snapshot differs from frozen inputs: {key}")
    if hybrid:
        from hybrid.runtime import build_backend as build_exact
        build_exact()
    if args.setup_only:
        print(f"Snapshot and native binaries prepared: {snapshot}")
        print("Each service additionally loads its reusable state before accepting queries.")
        return

    query = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")[args.query_index].tolist()
    directory = output / "queries" / str(args.query_index)
    # Ground-truth labels are not loaded and do not influence dispatch.
    if hybrid:
        from hybrid.runtime import HybridProver, HybridVerifier
        with HybridProver(method, snapshot=snapshot, profile=profile, log_dir=output) as prover, \
             HybridVerifier(method, snapshot=snapshot, profile=profile, log_dir=output) as verifier:
            result = prover.prove(query, directory)
            result["initialization"] = {"prover": prover.ready, "verifier": verifier.ready}
            start = time.perf_counter()
            verified = verifier.verify(query, result["certificate"]) if result["accepted"] else {"valid": False}
            result["verifier_seconds"] = time.perf_counter() - start
    else:
        proof = directory / "proof.json"
        with PreparedLattice(method, snapshot, profile=profile) as prover, \
             PreparedLattice(method, snapshot, profile=profile, mode="verifier") as verifier:
            response = prover.request("prove", query, proof)
            verified = verifier.request("verify", query, proof) if response["classifier_accepted"] else {"valid": False}
            result = {"accepted": response["classifier_accepted"], "lattice": response,
                      "proof": str(proof), "prover_seconds": response["client_roundtrip_sec"],
                      "initialization": {"prover": prover.ready, "verifier": verifier.ready}}
    result.update({"table12_method": args.method, "query_index": args.query_index,
                   "verification": verified, "profile": relative_profile})
    if result["accepted"] and not verified.get("valid"):
        raise RuntimeError("Accepted certificate failed verification")
    write_json(directory / "result.json", result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
