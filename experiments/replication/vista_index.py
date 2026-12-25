"""Use the original VISTA tree builder, integer ranking and export with our SIFT order."""

from pathlib import Path
import hashlib, json, os, sys, shutil, time
import numpy as np

root = Path(__file__).resolve().parents[2]
path = root / ".local/deps/vista"
out = root / "results/replication/vista"
data = out / "inputs"
ids = json.loads((root / "data/top100/protocol.json").read_text())["source_query_ids"]
sys.path.insert(0, str(path / "scripts/ann"))
import integer_quality as iq

cache = out / "cache"
cache.mkdir(parents=True, exist_ok=True)
import h5py

data.mkdir(exist_ok=True)
meta = {"sha256": {}}
with h5py.File(root / "data/sift-128-euclidean.hdf5") as h:
    for k, fname in [("train", "db"), ("test", "queries"), ("neighbors", "gt")]:
        p = data / (fname + ".bin")
        x = h[k][:, :100] if k == "neighbors" else h[k][:]
        y = x.astype("<u4" if k == "neighbors" else "u1")
        assert np.array_equal(x, y)
        y.tofile(p)
        meta["sha256"][p.name] = iq.digest(p)
for src, tag, dt, d in [
    ("db", "base", "u1", 128),
    ("queries", "query", "u1", 128),
    ("gt", "gt", "<u4", 100),
]:
    p = data / (src + ".bin")
    assert iq.digest(p) == meta["sha256"][p.name]
    arr = np.fromfile(p, dt).reshape(-1, d)
    if d == 128:
        arr = iq.encode(arr, "sift")
    else:
        arr = arr.astype(np.int32)
    np.save(cache / ("sift_" + tag + ".npy"), arr)
iq.save_json(cache / "manifest.json", meta["sha256"])
iq.self_test()
case = out / "cases/sift-seed0-shape0"
iq.run_case(cache, case, "sift", 0, 0)
run = out / "audit"
for d in ["metrics", "public", "keys", "certificate", "verifier"]:
    (run / d).mkdir(exist_ok=True, parents=True)
if not (run / "private/spec.json").exists():
    source = path / "scripts/e2e/export.py"
    script = (
        source.read_text()
        .replace("queries[:nq]", "queries[" + repr(ids) + "]")
        .replace("]" + "[:nq]", "][" + repr(ids) + "]")
    )
    assert script.count(repr(ids)) == 3
    sys.argv = [str(source), "full", str(run / "private"), "--rq1", str(out)]
    exec(compile(script, str(source), "exec"), {"__name__": "__main__", "__file__": str(source)})
    shutil.copyfile(run / "private/spec.json", run / "public/spec.json")
a = json.loads((run / "private/oracle.json").read_text())
assert np.array_equal(np.array(a) - 1, np.load(case / "predictions.npz")["ids_zero_based"][ids])
print("Verified selected panel", ids)
