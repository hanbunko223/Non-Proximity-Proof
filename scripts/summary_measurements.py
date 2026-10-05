#!/usr/bin/env python3
"""Measure verification of saved hybrid certificates for the summary table.

No database, profile, proof, or implementation is modified. The historical
499-query prover mean is retained; this run only measures verification and
counts the complete serialized certificate payloads, including envelopes.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from hybrid.runtime import HybridVerifier

OUT = ROOT / "artifacts/report_summary"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=("lfp128", "lfp32-e27"), default="lfp128")
    args = parser.parse_args()
    is32 = args.profile == "lfp32-e27"
    output = OUT / "lfp32_e27" if is32 else OUT
    output.mkdir(parents=True, exist_ok=True)
    source = ROOT / ("artifacts/hybrid32/e27/queries.jsonl" if is32
                     else "artifacts/hybrid_farness/lfp/queries.jsonl")
    records = [json.loads(line) for line in source.read_text().splitlines()]
    assert len(records) == 499
    assert all(r["accepted"] and r["verified"] for r in records)
    assert sum(r["backend"] == "lattice" for r in records) == (254 if is32 else 315)
    rows = []
    with HybridVerifier("LFP32" if is32 else "LFP", log_dir=output) as verifier:
        (output / "verifier_initialization.json").write_text(json.dumps(verifier.ready, indent=2) + "\n")
        with (output / "hybrid_verification.jsonl").open("w") as journal:
            for i, record in enumerate(records):
                certificate = Path(record["certificate"])
                envelope = json.loads(certificate.read_text())
                query = envelope["query"]
                payload = certificate.parent / envelope["proof"]
                files = [certificate, payload]
                if record["backend"] == "lattice":
                    proof = json.loads(payload.read_text())
                    files += [payload.parent / "openings" / f"C_L_{entry['table_id']}.query.artifact"
                              for entry in proof["openings"]]
                sizes = [file.stat().st_size for file in files]
                before = {str(file): hashlib.sha256(file.read_bytes()).hexdigest() for file in files}
                start = time.perf_counter()
                response = verifier.verify(query, certificate)
                elapsed = time.perf_counter() - start
                assert response["valid"]
                assert all(hashlib.sha256(Path(file).read_bytes()).hexdigest() == digest
                           for file, digest in before.items())
                row = {"query_index": record["query_index"], "backend": record["backend"],
                       "verifier_seconds": elapsed, "proof_bytes": sum(sizes),
                       "valid": True, "proofs_unchanged": True, "response": response}
                journal.write(json.dumps(row) + "\n")
                journal.flush()
                rows.append(row)
                if (i + 1) % 50 == 0:
                    print(f"Verified {i + 1}/499 saved hybrid certificates", flush=True)
    summary = {"queries": 499, "all_valid": True, "all_proofs_unchanged": True,
               "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
               "mean_prover_seconds_historical": math.fsum(r["prover_seconds"] for r in records) / 499,
               "mean_verifier_seconds_new": math.fsum(r["verifier_seconds"] for r in rows) / 499,
               "mean_proof_bytes": math.fsum(r["proof_bytes"] for r in rows) / 499,
               "profile": args.profile,
               "proof_format": ("compact openings" if is32 else "historical full openings") + "; all query envelopes included",
               "verifier_scope": "read hybrid envelope, statement checks, backend IPC, proof reads and all verification; initialization excluded",
               "workers": 8}
    (output / "hybrid_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
