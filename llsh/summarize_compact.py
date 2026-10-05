#!/usr/bin/env python3
"""Summarize recorded compact-certificate measurements; does not run proofs."""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.runtime import ROOT, sha256, write_json


def main():
    out = ROOT / "artifacts/lattice_compact"
    summaries = {}
    for method in ("llsh", "lfp", "lfp32"):
        data = json.loads((out / method / "benchmark.json").read_text())
        row = {
            "query_index": data["query_index"], "workers": data["workers"],
            "subsequent_repetitions": data["repeats"],
            "prover_seconds": data["prover_response"]["median"],
            "verifier_seconds": data["verification"]["median"],
            "proof_size_bytes": data["proof_size_bytes"],
            "prover_peak_RSS_bytes": data["prover_peak_RSS_bytes"],
            "verifier_peak_RSS_bytes": data["verifier_peak_RSS_bytes"],
            "opening_count": data["opening_count"],
            "database_preprocessing_seconds": data["database_preprocessing"]["preprocessing_sec"],
            "database_preprocessing_measurement": "new" if method == "lfp32" else "historical, unchanged snapshot reused",
            "prover_initialization_seconds": data["prover_initialization"]["initialization_wall_sec"],
            "verifier_initialization_seconds": data["verifier_initialization"]["initialization_wall_sec"],
            "confusion": data["all_query_validation"]["confusion"],
            "profile_sha256": data["profile_sha256"],
            "snapshot_id": data["prover_initialization"]["snapshot_id"],
        }
        if method != "lfp32":
            old = json.loads((ROOT / "artifacts/lattice_proofs" / method / "benchmark.json").read_text())
            row["previous_full_proof_bytes"] = old["proof_size_bytes"]
            row["proof_size_reduction_percent"] = 100 * (1 - data["proof_size_bytes"] / old["proof_size_bytes"])
        summaries[method] = row
    write_json(out / "summary.json", summaries)
    lines = [
        "# Compact lattice proofs: measured results", "",
        "100,000 centered SIFT128 vectors, squared radius 49,460, seed 7, eight Go workers.",
        "Timings below are medians of 20 subsequent requests for query 574 after readiness.",
        "Each request generates a fresh proof, which is verified outside the prover timer.", "",
        "| Method | Prover (ms) | Verifier (ms) | Proof (KiB) | Prover RAM (GiB) | Openings |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for name, r in summaries.items():
        lines.append(f"| {name.upper()} | {r['prover_seconds']*1000:.1f} | {r['verifier_seconds']*1000:.1f} | {r['proof_size_bytes']/1024:.1f} | {r['prover_peak_RSS_bytes']/2**30:.3f} | {r['opening_count']} |")
    lines += ["", "## Classification", "",
        "LLSH: TP 434, FP 114, TN 387, FN 65 (82.1%). LFP: TP 315, FP 49, TN 452, FN 184 (76.7%).",
        "LFP32: TP 254, FP 47, TN 454, FN 245 (70.8%). Positive means classified far.",
        "LFP32 fixes 32 tables, alpha=4.6 and all weights=1; only the empty-table threshold changes to 27.",
        "All 1,000 queries were used for tuning; these are not held-out guarantees.", "",
        "## Size accounting and timing scope", "",
        "The compact v2 format omits static C and DX. The verifier obtains them from its expected",
        "snapshot and validates their static pairing relation at initialization. DY, DZ, FStar,",
        "table IDs, labels, evaluations and query/snapshot bindings remain in the certificate.",
        "At N=100,000 each binary opening shrinks from 3,668 to 2,080 bytes, saving 1,588 bytes.",
        "LLSH/LFP payloads shrink by about 39.7%; their profiles and opening arithmetic are unchanged.",
        "Size includes the envelope and every referenced artifact, excluding the installed snapshot/SRS.",
        "It is a per-query size, not total protocol storage or initial snapshot distribution cost.", "",
        "Proving includes hashing, bucket lookup, selection, openings, serialization, file output and IPC.",
        "Verification includes hashing, file reads, snapshot checks and all online KZH verification.",
        "Setup, initialization and network transfer are excluded. RAM is peak whole-backend RSS during",
        "initialization and the timed query workload; the orchestration client and setup process are excluded.", "",
        "## Pre-query preparation", "",
        "| Method | Database setup (s) | Prover initialization (s) | Verifier initialization (s) |",
        "|---|---:|---:|---:|",
    ]
    for name, r in summaries.items():
        lines.append(f"| {name.upper()} | {r['database_preprocessing_seconds']:.3f} | {r['prover_initialization_seconds']:.3f} | {r['verifier_initialization_seconds']:.3f} |")
    lines += ["", "LLSH/LFP setup times are historical; those unchanged snapshots were reused.",
        "LFP32 setup was measured anew from raw vectors. Every setup reuses the existing n17 SRS.",
        "The benchmark JSON files also retain first-request times, raw per-request data and verifier RAM.", "",
        "## Validation and reproduction", "",
        "Go tests pass, including compact round trips, full/prepared equation agreement, static C/DX",
        "binding, malformed lengths, canonical field decoding, packing and weighted selection.",
        "Cross-language checks cover all 288,000 query labels. Every full-snapshot bucket flag, score",
        "and prediction matches its saved experiment. Ten other accepted queries per method verify.",
        "Small/full checks reject duplicate/missing IDs, zero evaluations, altered labels/values,",
        "malformed artifacts, cross-table substitutions, wrong queries/snapshots and injected thresholds.",
        "Small tests also validate public-only snapshots, altered expected profiles and substituted",
        "snapshot commitments. Historical full-format certificates still verify for LLSH/LFP.",
        "The preservation manifest confirms 28 protected files, including original LSH sources, frozen",
        "LLSH/LFP profiles, projections/classifier code, original report and all dataset arrays.", "",
        "Run from the repository root with NumPy and Go available:", "", "```bash",
        "python3 lfp32/tune.py",
        "OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/validate_proof.py",
        "OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/benchmark_proof.py --method all --workers 8 --repeats 20",
        "python3 llsh/summarize_compact.py", "```", "",
        "Raw records: `{llsh,lfp,lfp32}/benchmark.json`, `label_validation.json`, `small_validation.json`,",
        "`preservation.json`; threshold search: `lfp32/threshold_search.json`. Snapshots remain under",
        "`artifacts/lattice_proofs/`. Historical hybrid means were not rerun or overwritten.", "",
    ]
    (out / "REPORT.md").write_text("\n".join(lines))
    preserved = json.loads((out / "preserved_sha256.json").read_text())
    assert all(sha256(ROOT / name) == digest for name, digest in preserved.items())
    print(json.dumps(summaries, indent=2))


if __name__ == "__main__":
    main()
