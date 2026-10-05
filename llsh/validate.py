#!/usr/bin/env python3
"""Independent raw-database validation of both saved lattice classifiers.

Run each method first, then this script. Validation uses unpacked coordinate
tuples and an independent NumPy closest-point implementation for every table.
"""
import argparse
import copy
import itertools
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.runtime import ROOT, confusion, native, pointer, profile_arrays, sha256, vectors, write_json
import numpy as np


def reference_coordinates(x):
    """Twice the closest coordinates in E8^k, using explicit squared distances."""
    def dn(y):
        q = np.floor(y + .5).astype(np.int64)
        residual = y - q
        j = np.abs(residual).argmax(axis=1)
        i = np.arange(len(y))
        q[i, j] += (q.sum(axis=1) % 2) * np.where(residual[i, j] >= 0, 1, -1)
        return q
    output = np.empty(x.shape, dtype=np.int64)
    for lo in range(0, x.shape[1], 8):
        y = x[:, lo:lo + 8]
        a, b = 2 * dn(y), 2 * dn(y - .5) + 1
        da, db = ((y - a / 2) ** 2).sum(axis=1), ((y - b / 2) ** 2).sum(axis=1)
        output[:, lo:lo + 8] = np.where((db < da)[:, None], b, a)
    return output


def expect_value_error(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("Invalid input was accepted")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--llsh-results", type=Path, default=ROOT / "artifacts/llsh")
    parser.add_argument("--lfp-results", type=Path, default=ROOT / "artifacts/lfp")
    parser.add_argument("--output", type=Path, default=ROOT / "artifacts/lfp_tuning/validation.json")
    args = parser.parse_args()
    lib = native()
    profiles = {m: json.loads((ROOT / m.lower() / "profile.json").read_text()) for m in ("LLSH", "LFP")}
    data_dir = ROOT / "data/sift_100k_1k"
    for filename, digest in profiles["LLSH"]["dataset_sha256"].items():
        assert sha256(data_dir / filename) == digest
    db = vectors(np.load(data_dir / "database_centered_int16.npy"))
    queries = vectors(np.load(data_dir / "queries_centered_int16.npy"))
    truth = np.load(data_dir / "nearest_distance_squared.npy") > 49460
    with np.load(ROOT / "llsh/projections.npz") as saved:
        matrix, shifts = saved["coefficients"], saved["shifts"]
    assert sha256(ROOT / "llsh/projections.npz") == profiles["LLSH"]["projection_sha256"]
    rng = np.random.default_rng(19)
    x = np.ascontiguousarray(np.vstack((rng.normal(size=(512, 32)) * 4,
        np.zeros((1, 32)), np.full((1, 32), .5), np.full((1, 32), -.5),
        np.tile(np.array([-1.5, -.5, .5, 1.5]), (1, 8)))))
    decoded = np.empty(x.shape, dtype=np.int64)
    assert lib.lattice_coordinates(pointer(x), len(x), 32, 2, pointer(decoded)) == 0
    assert np.array_equal(decoded, reference_coordinates(x))
    # Check E8 closest-point optimality independently by enumerating the nearby
    # corners in both cosets, retaining only even-parity integer sums.
    corners = np.array(list(itertools.product((0, 1), repeat=8)), dtype=np.int64)
    for vector in rng.uniform(-2, 2, size=(40, 8)):
        distances = []
        for half in (0., .5):
            candidate = np.floor(vector - half).astype(np.int64) + corners
            candidate = candidate[candidate.sum(axis=1) % 2 == 0] + half
            distances.extend(((candidate - vector) ** 2).sum(axis=1))
        actual = reference_coordinates(vector[None, :])[0] / 2
        assert abs(((actual - vector) ** 2).sum() - min(distances)) < 1e-10
    for invalid in (np.full((1, 128), 128), np.full((1, 128), -129), np.full((1, 128), .5),
                    np.full((1, 128), np.nan), np.zeros((1, 127))):
        expect_value_error(lambda: vectors(invalid))
    for method, profile in profiles.items():
        profile_arrays(profile, matrix, shifts)
        for field, value in (("threshold", 0), ("tables", 129), ("version", "different-version")):
            changed = copy.deepcopy(profile)
            changed[field] = value
            expect_value_error(lambda: profile_arrays(changed, matrix, shifts))
        for field, value in (("start_table", 1), ("weight", -1)):
            changed = copy.deepcopy(profile)
            changed["groups"][0][field] = value
            expect_value_error(lambda: profile_arrays(changed, matrix, shifts))
        changed = copy.deepcopy(profile)
        changed["groups"][0]["encoding"]["component_bits"] -= 1
        expect_value_error(lambda: profile_arrays(changed, matrix, shifts))
    results = {}
    # Avoid recomputing tables shared exactly by the two profiles.
    checked = {}
    for method, directory in (("LLSH", args.llsh_results), ("LFP", args.lfp_results)):
        profile = profiles[method]
        weights, _, _ = profile_arrays(profile, matrix, shifts)
        with np.load(directory / "predictions.npz") as saved:
            actual = {key: saved[key] for key in saved.files}
        assert np.array_equal(truth, actual["exact_far"])
        m = profile["dimension"]
        for group in profile["groups"]:
            scale = group["alpha"] * np.sqrt(profile["radius_squared"])
            enc = group["encoding"]
            for table in range(group["start_table"], group["end_table"]):
                key = m, group["alpha"], table
                if key not in checked:
                    lo, hi = table * m, (table + 1) * m
                    db_coordinates = np.ascontiguousarray(reference_coordinates((db @ matrix[:, lo:hi]) / scale + shifts[lo:hi]), dtype="<i4")
                    query_dot = np.ascontiguousarray(queries @ matrix[:, lo:hi])
                    query_coordinates = np.ascontiguousarray(reference_coordinates(query_dot / scale + shifts[lo:hi]), dtype="<i4")
                    row_type = np.dtype((np.void, 4 * m))
                    occupied = {r.tobytes() for r in db_coordinates.view(row_type).ravel()}
                    empty = np.array([r.tobytes() not in occupied for r in query_coordinates.view(row_type).ravel()])
                    # Independently decode the native 196-bit (four-limb) labels
                    # back to lattice coordinates, testing cross-limb packing.
                    packed = np.empty((len(queries), 4), dtype=np.uint64)
                    shift = np.ascontiguousarray(shifts[lo:hi])
                    assert lib.lattice_keys(pointer(query_dot), len(queries), m, 2, scale, pointer(shift), enc["coordinate_low"], enc["component_bits"], pointer(packed)) == 0
                    bits = enc["component_bits"]
                    mask = (1 << bits) - 1
                    for i, limbs in enumerate(packed):
                        label = sum(int(limb) << (64 * j) for j, limb in enumerate(limbs))
                        assert label < (1 << enc["packed_bits"])
                        coordinates = [2 * (((label >> (j * bits)) & mask) + enc["coordinate_low"]) +
                            ((label >> (m * bits + j // 8)) & 1) for j in range(m)]
                        assert np.array_equal(coordinates, query_coordinates[i])
                    checked[key] = empty
                assert np.array_equal(checked[key], actual["empty_by_table"][table]), (method, table)
                if (table + 1) % 16 == 0:
                    print(f"{method}: independently validated {table + 1}/{profile['tables']} tables", flush=True)
        scores = weights @ actual["empty_by_table"]
        prediction = scores >= profile["threshold"]
        assert np.array_equal(scores, actual["scores"])
        assert np.array_equal(prediction, actual["predicted_far"])
        cm = confusion(truth, prediction)
        assert cm == profile["tuning_result"]["confusion"]
        if method == "LFP":
            assert cm["FP"] < 50
            # Check every integer threshold independently; frozen threshold has
            # maximum TP under the cap for this profile, with minimal tied FP.
            thresholds = np.arange(1, int(weights.sum()) + 2)
            decisions = scores[None, :] >= thresholds[:, None]
            fp = (decisions & ~truth).sum(axis=1)
            tp = (decisions & truth).sum(axis=1)
            assert cm["TP"] == int(tp[fp < 50].max())
            assert cm["FP"] == int(fp[(fp < 50) & (tp == cm["TP"])].min())
        results[method] = {"confusion": cm, "all_query_flags_scores_and_predictions_match": True,
            "queries_at_threshold": int((scores == profile["threshold"]).sum()),
            "queries_one_below_threshold": int((scores == profile["threshold"] - 1).sum())}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_json(args.output, {"methods": results, "distinct_full_database_tables": len(checked),
        "database_rows_per_table": len(db), "queries_per_table": len(queries),
        "decoder_reference_vectors": len(x), "E8_exhaustive_CVP_cases": 40,
        "wide_label_roundtrips": len(checked) * len(queries), "malformed_input_and_profile_rejections": True,
        "LFP_all_integer_thresholds_checked": True, "dataset_hashes_match": True})
    print("Independent validation passed for both methods.", flush=True)


if __name__ == "__main__":
    main()
