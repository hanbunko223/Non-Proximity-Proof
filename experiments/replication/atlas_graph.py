"""Build once and pin the exact HNSW instance, including all upper layers."""

from pathlib import Path
import hashlib, json, time, sys
import numpy as np
import faiss, h5py

root = Path(__file__).resolve().parents[2]
calibrate = "--table1" in sys.argv
M = 16 if calibrate else 32
out = root / "results/replication" / ("atlas_table1" if calibrate else "atlas")
out.mkdir(parents=True, exist_ok=True)
with h5py.File(root / "data/sift-128-euclidean.hdf5") as f:
    x, q, gt = f["train"][:], f["test"][:], f["neighbors"][:, :100]
assert x.shape == (1000000, 128) and q.shape == (10000, 128)
for a, name in [(x, "db"), (q, "queries")]:
    assert np.array_equal(a, a.astype("u1"))
    a.astype("u1").tofile(out / (name + ".bin"))
gt.astype("<u4").tofile(out / "gt.bin")
faiss.omp_set_num_threads(8)
assert faiss.__version__ == "1.13.2"
idx = faiss.IndexHNSWFlat(128, M)
idx.hnsw.efConstruction = 800
start = time.perf_counter()
idx.add(x)
elapsed = time.perf_counter() - start
g = idx.hnsw
levels, offsets, neighbors = map(faiss.vector_to_array, (g.levels, g.offsets, g.neighbors))
assert (levels.sum() + 1) <= 2**21
assert g.nb_neighbors(0) == 2 * M and g.nb_neighbors(1) == M
assert g.max_level == levels.max() - 1 and levels[g.entry_point] == levels.max()
with (out / "graph.bin").open("wb") as f:
    np.array([g.entry_point + 1, g.max_level, levels.sum()], dtype="<u4").tofile(f)
    for h in range(g.max_level + 1):
        ids = np.where(levels > h)[0]
        width = M if h else 2 * M
        for b in range(0, len(ids), 32768):
            chunk = ids[b : b + 32768]
            rows = np.zeros((len(chunk), 66), dtype="<u4")
            rows[:, 0] = h
            rows[:, 1] = chunk + 1
            starts = offsets[chunk].astype(np.int64) + (M * (h + 1) if h else 0)
            nb = neighbors[starts[:, None] + np.arange(width)]
            assert nb.min() >= -1 and nb.max() < len(x)
            assert (levels[nb[nb >= 0]] > h).all()
            rows[:, 2 : 2 + width] = nb + 1
            rows.tofile(f)


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


stats = dict(
    build_s=elapsed,
    rows=int(levels.sum()),
    levels=int(g.max_level + 1),
    entry=int(g.entry_point) + 1,
    M=M,
    efConstruction=800,
    efSearch=26 if calibrate else 128,
    threads=8,
    fanout=[2 * M, M],
    faiss=faiss.__version__,
    sha256={name: sha(out / name) for name in ["db.bin", "queries.bin", "gt.bin", "graph.bin"]},
)
(out / "graph.json").write_text(json.dumps(stats, indent=2) + "\n")
print(stats)
