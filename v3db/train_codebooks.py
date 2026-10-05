#!/usr/bin/env python3
"""Retrain the Table 12 capacity-64 IVF/PQ index using database rows only.

The distance assignment, rounding, k-means and capacity-assignment helpers are
copied from the experiment that produced Table 12. Historical experiment-cache
and report-preservation dependencies are removed from this standalone launcher.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parents[1]

def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + "\n")


def assign_integer(vectors, centers):
    """Exact integer L2 in float32's exact range, checked against int64."""
    vectors = np.ascontiguousarray(vectors, dtype=np.int64)
    centers = np.ascontiguousarray(centers, dtype=np.int64)
    span = np.maximum(np.abs(vectors.min(0) - centers.max(0)),
                      np.abs(vectors.max(0) - centers.min(0)))
    assert int(span @ span) < 2**24
    index = faiss.IndexFlatL2(vectors.shape[1])
    index.add(centers.astype(np.float32))
    labels = np.empty(len(vectors), dtype=np.int32)
    for start in range(0, len(vectors), 4096):
        block = vectors[start:start + 4096]
        distances, ids = index.search(block.astype(np.float32), 1)
        labels[start:start + len(block)] = ids[:, 0]
        integer_distances = ((block - centers[ids[:, 0]]) ** 2).sum(axis=1)
        assert np.array_equal(distances[:, 0], integer_distances)
    return labels


def train_stage(name, vectors, count):
    path = OUT / (name + ".npz")
    if path.exists():
        print(f"Loading completed training stage: {name}", flush=True)
        with np.load(path) as saved:
            return (saved["centers_float"], saved["centers_integer"],
                    saved["assignments"], float(saved["seconds"]))
    print(f"Training {name}: {len(vectors)} rows, {count} centroids, "
          f"{vectors.shape[1]} dimensions, seed 7, 64 iterations", flush=True)
    started = time.perf_counter()
    trainer = faiss.Kmeans(
        vectors.shape[1], count, niter=PROFILE["kmeans_iterations"],
        nredo=PROFILE["kmeans_restarts"], seed=PROFILE["seed"],
        max_points_per_centroid=len(vectors), gpu=False, verbose=True,
    )
    trainer.train(np.ascontiguousarray(vectors, dtype=np.float32))
    floating = trainer.centroids.copy()
    integer = np.rint(floating).astype(np.int64)
    assignments = assign_integer(vectors, integer)
    seconds = time.perf_counter() - started
    np.savez_compressed(path, centers_float=floating, centers_integer=integer,
                        assignments=assignments, seconds=seconds,
                        objective=np.asarray(trainer.obj))
    print(f"\nCompleted {name} in {seconds:.3f}s", flush=True)
    return floating, integer, assignments, seconds


def capacity_assignment(database, centers, capacity):
    """Deterministic deferred acceptance with exact integer distances and 64-slot quotas."""
    n = len(database)
    choices_count = 64
    index = faiss.IndexFlatL2(database.shape[1])
    index.add(centers.astype(np.float32))
    distances, choices = index.search(database.astype(np.float32), choices_count)
    # Every squared distance is exactly representable; explicitly validate the chosen distances later.
    assert 128 * 255**2 < 2**24
    sort = np.lexsort((choices, distances), axis=1)
    choices = np.take_along_axis(choices, sort, axis=1)
    distances = np.take_along_axis(distances, sort, axis=1).astype(np.int64)
    cursors = np.zeros(n, dtype=np.int32)
    pending = np.arange(n, dtype=np.int64)
    accepted = np.empty(0, dtype=np.int64)
    assigned = np.full(n, -1, dtype=np.int32)
    held_distance = np.zeros(n, dtype=np.int64)
    # Full exact preferences are generated only if a vector exhausts its initial shortlist.
    expanded = {}
    rounds = 0
    while len(pending):
        proposal_centers = np.empty(len(pending), dtype=np.int64)
        proposal_distances = np.empty(len(pending), dtype=np.int64)
        ordinary = cursors[pending] < choices_count
        ids = pending[ordinary]
        proposal_centers[ordinary] = choices[ids, cursors[ids]]
        proposal_distances[ordinary] = distances[ids, cursors[ids]]
        for pos in np.flatnonzero(~ordinary):
            row = int(pending[pos])
            if row not in expanded:
                dists = ((centers - database[row]) ** 2).sum(axis=1)
                ordering = np.lexsort((np.arange(len(centers)), dists))
                already = set(choices[row].tolist())
                remainder = np.array([c for c in ordering if int(c) not in already], dtype=np.int64)
                expanded[row] = (remainder, dists)
            remaining, all_distances = expanded[row]
            candidate = int(remaining[int(cursors[row]) - choices_count])
            proposal_centers[pos] = candidate
            proposal_distances[pos] = all_distances[candidate]
        contenders = np.concatenate((accepted, pending))
        candidate_centers = np.concatenate((assigned[accepted], proposal_centers))
        candidate_distances = np.concatenate((held_distance[accepted], proposal_distances))
        order = np.lexsort((contenders, candidate_distances, candidate_centers))
        sorted_centers = candidate_centers[order]
        starts = np.r_[0, np.flatnonzero(np.diff(sorted_centers)) + 1]
        ranks = np.arange(len(order)) - np.repeat(starts, np.diff(np.r_[starts, len(order)]))
        winners, losers = order[ranks < capacity], order[ranks >= capacity]
        assigned[contenders] = -1
        accepted = contenders[winners]
        assigned[accepted] = candidate_centers[winners]
        held_distance[accepted] = candidate_distances[winners]
        pending = contenders[losers]
        cursors[pending] += 1
        assert np.all(cursors[pending] < len(centers)), "Feasible total capacity must allow assignment"
        rounds += 1
    assert len(accepted) == n and len(np.unique(accepted)) == n
    counts = np.bincount(assigned, minlength=len(centers))
    assert counts.max() <= capacity
    assert np.array_equal(held_distance, ((database - centers[assigned]) ** 2).sum(axis=1))
    print(f"Capacity assignment completed: {rounds} rounds, maximum list size {counts.max()}", flush=True)
    return assigned, {"rounds": rounds, "max_list_size": int(counts.max()),
                      "vectors_away_from_first_choice": int((cursors != 0).sum()),
                      "max_preference_rank": int(cursors.max()) + 1,
                      "full_preference_expansions": len(expanded),
                      "all_assignment_distances_checked_exactly": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "artifacts/v3db_retrained")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "8")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
    global np, faiss, OUT, PROFILE
    import numpy as np
    import faiss
    OUT = args.output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    PROFILE = json.loads((ROOT / "v3db/trained_profile.json").read_text())
    database_path = ROOT / "data/sift_100k_1k/database_centered_int16.npy"
    if digest(database_path) != PROFILE["database_sha256"]:
        raise ValueError("Frozen database changed")
    PROFILE = {k: v for k, v in PROFILE.items() if k not in ("index_sha256", "description")}
    PROFILE.update({"faiss_version": faiss.__version__, "coarse_centers": "trained from database only in this run"})
    checkpoint = OUT / "training_profile.json"
    if checkpoint.exists() and json.loads(checkpoint.read_text()) != PROFILE:
        raise ValueError("Training checkpoint profile differs; use another output directory")
    write_json(checkpoint, PROFILE)
    faiss.omp_set_num_threads(8)
    database = np.load(database_path).astype(np.int64)
    coarse_float, centers, _, _ = train_stage("coarse", database, 2048)
    assignments, diagnostics = capacity_assignment(database, centers, 64)
    residuals = database - centers[assignments]
    codebooks = np.empty((8, 256, 16), dtype=np.int64)
    floating_codebooks = np.empty((8, 256, 16), dtype=np.float32)
    codes = np.empty((100000, 8), dtype=np.uint8)
    for segment in range(8):
        floating, integer, labels, _ = train_stage(f"pq_{segment}", residuals[:, segment * 16:(segment + 1) * 16], 256)
        floating_codebooks[segment] = floating
        codebooks[segment] = integer
        codes[:, segment] = labels
    counts = np.bincount(assignments, minlength=2048)
    order = np.argsort(assignments, kind="stable")
    offsets = np.concatenate(([0], np.cumsum(counts)))
    index = OUT / "trained_index.npz"
    np.savez_compressed(index, centers=centers, codebooks=codebooks, assignments=assignments,
        codes=codes, list_order=order, list_offsets=offsets, counts=counts,
        centers_float=coarse_float, codebooks_float=floating_codebooks)
    write_json(OUT / "trained_profile.json", {**PROFILE, "index_sha256": digest(index), "assignment": diagnostics})
    print(f"Saved {index}. Use v3db/table12.py accuracy --index {index} to evaluate it.")


if __name__ == "__main__":
    main()
