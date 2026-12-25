"""Build once and pin the exact HNSW instance, including all upper layers."""

from pathlib import Path
import hashlib, json, time
import numpy as np
import faiss, h5py

root = Path(__file__).resolve().parents[2]
out = root / "results/rag"
out.mkdir(parents=True, exist_ok=True)
with h5py.File(root / "data/sift-128-euclidean.hdf5") as f:
    x, q, gt = f["train"][:], f["test"][:], f["neighbors"][:, :100]
assert x.shape == (1000000, 128) and q.shape == (10000, 128)
for a, name in [(x, "db"), (q, "queries")]:
    assert np.array_equal(a, a.astype("u1"))
    a.astype("u1").tofile(out / (name + ".bin"))
gt.astype("<u4").tofile(out / "gt.bin")
assert faiss.__version__ == "1.12.0", "Use requirements.txt for zkRAG"
faiss.omp_set_num_threads(8)
idx = faiss.IndexHNSWFlat(128, 32)
idx.hnsw.efConstruction = 200
start = time.perf_counter()
idx.add(x)
elapsed = time.perf_counter() - start
g = idx.hnsw
levels, offsets, neighbors = map(faiss.vector_to_array, (g.levels, g.offsets, g.neighbors))
assert (levels.sum() + 1) <= 2**20
assert g.nb_neighbors(0) == 64 and g.nb_neighbors(1) == 32
assert g.max_level == levels.max() - 1 and levels[g.entry_point] == levels.max()
with (out / "graph.bin").open("wb") as f:
    np.array([g.entry_point + 1, g.max_level, levels.sum()], dtype="<u4").tofile(f)
    for h in range(g.max_level + 1):
        ids = np.where(levels > h)[0]
        width = 32 if h else 64
        for b in range(0, len(ids), 32768):
            chunk = ids[b : b + 32768]
            rows = np.zeros((len(chunk), 66), dtype="<u4")
            rows[:, 0] = h
            rows[:, 1] = chunk + 1
            starts = offsets[chunk].astype(np.int64) + (32 * (h + 1) if h else 0)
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
    M=32,
    efConstruction=200,
    efSearch=128,
    threads=8,
    fanout=[64, 32],
    faiss=faiss.__version__,
    sha256={name: sha(out / name) for name in ["db.bin", "queries.bin", "gt.bin", "graph.bin"]},
)
(out / "graph.json").write_text(json.dumps(stats, indent=2) + "\n")
print(stats)
