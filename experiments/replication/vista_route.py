"""Measure only leaf selection omitted from the authors' saved-route P3 witness."""

from pathlib import Path
import numpy as np
import json, time, statistics

root = Path(__file__).resolve().parents[2]
out = root / "results/replication/vista"
folder = out / "audit/private"
leaves = np.array(json.loads((folder / "selected.json").read_text())).T
spec = json.loads((folder / "spec.json").read_text())
panel = json.loads((root / "data/top100/protocol.json").read_text())["source_query_ids"]
qs = np.array(spec["queries"], dtype=np.int64)
assert np.array_equal(qs, np.fromfile(out / "inputs/queries.bin", "u1").reshape(-1, 128)[panel])
trees = [np.fromfile(folder / f"nodes-{i}.bin", "<i8").reshape(1023, 130) for i in range(8)]


def choose(q):
    answer = []
    for nodes in trees:
        path = 0
        for level in range(10):
            a = nodes[(1 << level) - 1 + path]
            path = 2 * path + int(q @ a[:128] >= a[128])
        answer.append(path)
    return answer


times = []
for i, q in enumerate(qs):
    start = time.perf_counter()
    answer = choose(q)
    times.append(time.perf_counter() - start)
    assert answer == leaves[i].tolist()
result = dict(matched=leaves.size, seconds=times, mean_s=statistics.mean(times))
(out / "route.json").write_text(json.dumps(result, indent=2) + "\n")
print("VISTA selection", result["mean_s"])
