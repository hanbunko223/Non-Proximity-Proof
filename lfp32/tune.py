#!/usr/bin/env python3
"""Select only the empty-table threshold of the saved alpha=4.6 profile.

All 1000 queries are tuning data. No new width, projection or weight search.
"""
from pathlib import Path
import copy
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.runtime import ROOT, confusion, encoding, profile_arrays, sha256, write_json
import numpy as np


def main():
    out = ROOT / "artifacts/lattice_compact/lfp32"
    out.mkdir(parents=True, exist_ok=True)
    source = ROOT / "artifacts/lattice_lsh_accuracy/E8_product_m32_a4.600000.npz"
    empty = np.load(source)["empty_by_table"][:32]
    scores = empty.sum(axis=0).astype(np.int64)
    truth = np.load(ROOT / "data/sift_100k_1k/nearest_distance_squared.npy") > 49460
    rows = []
    for threshold in range(1, 33):
        predictions = scores >= threshold
        counts = confusion(truth, predictions)
        rows.append({"threshold": threshold, **counts, "accuracy": float((predictions == truth).mean())})
    # Closest to the requested FP count; prefer fewer FP on a tie, then recall.
    best = min(rows, key=lambda r: (abs(r["FP"] - 50), r["FP"], -r["TP"], r["threshold"]))
    profile = copy.deepcopy(json.loads((ROOT / "llsh/profile.json").read_text()))
    with np.load(ROOT / "llsh/projections.npz") as saved:
        matrix, shifts = saved["coefficients"], saved["shifts"]
    profile.update({"method": "LFP32", "tables": 32, "threshold": best["threshold"],
        "projection_file": "../llsh/projections.npz", "proof_system_implemented": True,
        "provenance": "Fixed E8^4, first 32 seed-7 tables, alpha=4.6, equal weights; only threshold tuned toward 50 FP.",
        "groups": [{"start_table": 0, "end_table": 32, "alpha": 4.6, "weight": 1,
                    "encoding": encoding(matrix, shifts, 32, 4.6, 49460)}],
        "tuning_result": {"accuracy": best["accuracy"], "confusion": {k: best[k] for k in ("TP", "FP", "TN", "FN")},
            "false_positive_rate": best["FP"] / int((~truth).sum()), "true_far_recall": best["TP"] / int(truth.sum()),
            "queries": len(truth), "evaluation": "All 1000 queries used for tuning; no held-out guarantee"}})
    profile_arrays(profile, matrix, shifts)
    target = ROOT / "lfp32/profile.json"
    if target.exists() and json.loads(target.read_text()) != profile:
        raise ValueError("Refusing to overwrite a different frozen LFP32 profile")
    write_json(target, profile)
    write_json(out / "threshold_search.json", {"source_sha256": sha256(source), "target_FP": 50,
        "selection": "Minimum absolute difference to 50 FP; ties prefer lower FP, then greater TP, then lower threshold",
        "fixed_tables": 32, "fixed_alpha": 4.6, "fixed_weight": 1, "fixed_seed": 7,
        "baseline_threshold": 24, "candidates": rows, "selected": best,
        "query_574_accepted": bool(scores[574] >= best["threshold"])})
    np.savez_compressed(out / "predictions.npz", scores=scores, predicted_far=scores >= best["threshold"],
                        exact_far=truth, empty_by_table=empty)
    print(json.dumps(best, indent=2))


if __name__ == "__main__":
    main()
