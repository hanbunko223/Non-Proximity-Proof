"""Build the frozen integer datasets and exact GIST reference outside the timed run."""

import sys, subprocess
import h5py
import numpy as np
from prepare import HERE, ROOT, GIST, read, sha, compile_cpp, executable

sys.path.insert(0, str(ROOT))
from tools.dependencies import fetch, SPEC

sys.path.pop(0)

SIFT_PIN = "c05e675d849854591c6d8eafbc77a0a061cf49f708ba8b9d87aa3f459e4a31a6"


def check(path, digest):
    if sha(path) != digest:
        raise ValueError(f"SHA-256 mismatch for {path}")


def encode(source, name, dst, digest, gist):
    if not dst.exists():
        tmp = dst.with_suffix(".tmp")
        with h5py.File(source) as file, tmp.open("wb") as out:
            rows = file[name]
            n = 1_000_000 if name == "train" else 1000
            assert rows.shape == (n, 960 if gist else 128)
            if gist:
                # Exact training extrema of the pinned float32 database.
                low, high = 0.0, 1.4772000312805176
            for start in range(0, n, 8192):
                block = rows[start : start + 8192]
                assert np.isfinite(block).all()
                if gist:
                    block = np.rint(
                        (block.astype("f8") - low) * (255.0 / (high - low))
                    ).clip(0, 255)
                else:
                    assert np.array_equal(block, block.astype("u1"))
                block.astype("u1").tofile(out)
        check(tmp, digest)
        tmp.replace(dst)
    else:
        check(dst, digest)


def setup(dataset, data_dir):
    gist = dataset == "gist"
    cfg = read(HERE / "gist_protocol.json") if gist else SPEC
    folder = HERE / "work" / dataset
    folder.mkdir(parents=True, exist_ok=True)
    name = cfg["dataset"] if gist else "sift-128-euclidean.hdf5"
    source = data_dir / name
    print("Checking", source, flush=True)
    fetch("https://ann-benchmarks.com/" + name, source, cfg["source_sha256"])
    raw = folder / "original.bin"
    encode(source, "train", raw, cfg["train_sha256"] if gist else SIFT_PIN, gist)
    if not gist:
        return
    encode(source, "test", GIST / "queries.u8", cfg["query_sha256"], True)
    paths = [GIST / "truth.u32", GIST / "truth_d2.u32"]
    pins = [cfg["truth_sha256"], cfg["truth_d2_sha256"]]
    if not all(p.is_file() for p in paths):
        print(
            "Computing the exact quantized GIST top 100 for 1,000 queries once",
            flush=True,
        )
        exe = executable(GIST / "reference")
        compile_cpp("preprocessing/reference.cpp", 960, exe)
        tmp = [p.with_suffix(".part") for p in paths]
        args = [str(p.relative_to(HERE)) for p in [raw, GIST / "queries.u8", *tmp]]
        subprocess.run([exe, *args], check=True)
        for p, h in zip(tmp, pins):
            check(p, h)
        for p, dst in zip(tmp, paths):
            p.replace(dst)
    for p, h in zip(paths, pins):
        check(p, h)
