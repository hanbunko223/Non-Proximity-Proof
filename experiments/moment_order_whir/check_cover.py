"""Check exact greedy covers before choosing a single, fixed capacity per dataset/order."""

from prepare import read, GIST, ROOT, HERE, executable
import struct, subprocess, csv
import numpy as np


def check(dataset, order, data_dir, dest):
    assert dataset in ("sift", "gist") and order in ("base", "center")
    dim = 960 if dataset == "gist" else 128
    w = HERE / "work" / dataset / order
    kernel = executable(w.parent / "kernel")
    if dim == 960:
        q = np.memmap(GIST / "queries.u8", "u1", "r", shape=(1000, dim))
        truth = np.memmap(GIST / "truth.u32", "<u4", "r", shape=(1000, 100))
        cut = np.memmap(GIST / "truth_d2.u32", "<u4", "r", shape=(1000, 100))[:, 99]
        panel = read(HERE / "gist_protocol.json")["source_query_ids"]
        ids = range(1000)
    else:
        import h5py

        panel = read(ROOT / "data/top100/protocol.json")["source_query_ids"]
        with h5py.File(data_dir / "sift-128-euclidean.hdf5") as file:
            raw = file["test"][:]
            q = raw.astype("u1")
            assert np.array_equal(raw, q) and q.shape == (10000, 128)
            expected = np.rint(file["distances"][:].astype("f8") ** 2).astype("i8")
            x = np.memmap(w / "original.bin", "u1", "r", shape=(1000000, 128))
            for a in range(0, len(x), 8192):
                assert np.array_equal(x[a : a + 8192], file["train"][a : a + 8192])
        ids = range(10000)
    out = []
    with subprocess.Popen(
        [kernel, w.relative_to(HERE)], stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as proc:
        assert proc.stdout.read(1) == b"R"
        for idx in ids:
            if dim == 960:
                b = q[idx].tobytes()
                ref = sorted(truth[idx].tolist())
                tt = int(cut[idx])
            else:
                b = q[idx].tobytes()
                tt = int(expected[idx, -1])
                ref = None
            proc.stdin.write(b"q" + b)
            proc.stdin.flush()
            header = proc.stdout.read(424)
            t, *v = struct.unpack("<I100IddI", header)
            assert tt == t, (idx, tt, t)
            if ref is None:
                # HDF5 and the prover may choose different rows at the cutoff tie.
                assert v[:100] == sorted(set(v[:100])) and len(set(v[:100])) == 100
                ds = np.square(x[v[:100]].astype("i8") - q[idx]).sum(1)
                assert np.array_equal(np.sort(ds), expected[idx]), idx
            else:
                assert ref == v[:100]
            n = v[-1]
            rows = np.frombuffer(
                proc.stdout.read(n * 24),
                dtype=[("end", "<u4"), ("exc", "<u4"), ("s", "<i8"), ("v", "<u8")],
            )
            assert len(rows) == n and rows["end"][-1] == 1000000
            lengths = np.diff(rows["end"].astype("i8"), prepend=0)
            assert lengths.min() > 0 and lengths.max() <= 1023
            out.append([idx, int(idx in panel), tt, n])
            if len(out) % 1000 == 0:
                print(dataset, order, len(out), flush=True)
        proc.stdin.close()
        assert proc.wait() == 0
    with (dest / "intervals.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["id", "panel", "cutoff", "intervals"])
        writer.writerows(out)
    a = np.array(out)
    print(
        dataset,
        order,
        "queries",
        len(ids),
        "mean",
        a[:, 3].mean(),
        "min",
        a[:, 3].min(),
        "max",
        a[:, 3].max(),
        "panel",
        a[a[:, 1] == 1, 3].tolist(),
    )
