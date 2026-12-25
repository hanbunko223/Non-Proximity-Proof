"""Shared CPU IVF-PQ training, the V3DB driver, and the adapted zkGPT retrieval service."""

import concurrent.futures
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from .dependencies import ROOT, DATA, PANEL, checkout, sha

IVF = ROOT / ".local/ivf"
V3 = ROOT / ".local/v3"
VR = ROOT / ".local/verirag"
SHAPE = ["4096", "64", "24", "512"]
DRIVER = V3 / "driver/target/release/edge_sift1m"


def train():
    import faiss
    import numpy as np
    import h5py

    assert faiss.__version__ == "1.12.0", "Use requirements.txt for the IVF-PQ profile"
    # Preserve the original V3DB assignment and rebalance routine. The equivalent
    # matrix form of squared distance avoids a very large 3D tensor in this step.
    source = checkout("v3db") / "ivf_pq/rebalance.py"
    old = "diff_free = X[:, None, :] - centers_free[None, :, :]\n            dist_free = np.sum(diff_free * diff_free, axis=2)"
    new = "dist_free = (X*X).sum(1)[:,None] + (centers_free**2).sum(1)[None,:] - 2*(X @ centers_free.T)"
    code = source.read_text()
    assert code.count(old) == 1
    env = {}
    exec(compile(code.replace(old, new), str(source), "exec"), env)
    with h5py.File(DATA) as f:
        x, q = f["train"][:], f["test"][:]
    assert x.min() == 0 and x.max() == 218

    def scale(a):
        return np.rint(a.astype("f8") * (65535.0 / 218)).clip(0, 65535).astype("<i8")

    db = scale(x)
    del x
    faiss.omp_set_num_threads(8)

    def fit(a, k):
        z = np.ascontiguousarray(a, dtype="f4")
        model = faiss.Kmeans(d=z.shape[1], k=k, niter=64, seed=7, gpu=False)
        model.train(z)
        idx = faiss.IndexFlatL2(z.shape[1])
        idx.add(model.centroids)
        _, label = idx.search(z, 1)
        return np.rint(model.centroids).astype("<i8"), label.ravel().astype("i4")

    print("Training coarse index", flush=True)
    centers, labels = fit(db, 4096)
    labels, groups, moved = env["rebalance_clusters"](db, centers, labels, 512)
    offsets = np.r_[0, np.bincount(labels, minlength=4096).cumsum()].astype("<u4")
    order = np.concatenate([groups[i] for i in range(4096)]).astype("<u4")
    assert np.array_equal(np.sort(order), np.arange(len(db))) and np.diff(offsets).max() <= 512
    for i in range(0, len(db), 8192):
        db[i : i + 8192] -= centers[labels[i : i + 8192]]
    xt = np.ascontiguousarray(db.T, dtype="f4")
    del db
    print("Training residual codebooks", flush=True)

    def fit_pair(j):
        faiss.omp_set_num_threads(1)
        return fit(xt[2 * j : 2 * j + 2].T, 256)

    books = np.empty((64, 256, 2), "<i8")
    codes = np.empty((len(order), 64), "u1")
    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        for j, (cb, code) in enumerate(pool.map(fit_pair, range(64))):
            books[j] = cb
            codes[:, j] = code
    export(centers, books, offsets, order, codes, scale(q))


def export(centers, books, offsets, order, codes, queries):
    """Serialize a complete snapshot and compute expected answers outside both timers."""
    import numpy as np

    IVF.mkdir(parents=True, exist_ok=True)
    with (IVF / "snapshot.bin").open("wb") as f:
        for a, d in zip(
            [centers, books, offsets, order, codes], ["<i8", "<i8", "<u4", "<u4", "u1"]
        ):
            np.asarray(a, dtype=d).tofile(f)
    assert (IVF / "snapshot.bin").stat().st_size == 72472836
    for qid in PANEL:
        q = queries[qid].astype("<i8")
        groups = np.argsort(((centers - q) ** 2).sum(axis=1), kind="stable")[:24]
        ids, scores = [], []
        for c in groups:
            rows = order[offsets[c] : offsets[c + 1]]
            ids.append(rows)
            residue = (q - centers[c]).reshape(64, 1, 2)
            lut = ((books - residue) ** 2).sum(axis=2)
            scores.append(lut[np.arange(64), codes[rows]].sum(axis=1))
        result = np.concatenate(ids)[np.argsort(np.concatenate(scores), kind="stable")[:100]]
        assert len(set(result)) == 100
        q.tofile(IVF / f"{qid}.q")
        result.astype("<u4").tofile(IVF / f"{qid}.ans")
        np.concatenate((q, result)).astype("<u8").tofile(IVF / f"{qid}.expected")
    files = ["snapshot.bin"] + [f"{i}.{ext}" for i in PANEL for ext in ("q", "ans", "expected")]
    (IVF / "pins.json").write_text(json.dumps({p: sha(IVF / p) for p in files}, indent=2))


def check():
    for p, h in json.loads((IVF / "pins.json").read_text()).items():
        if sha(IVF / p) != h:
            raise ValueError(f"Index inputs changed at {p}")


def build_v3():
    driver = V3 / "driver"
    shutil.copytree(
        checkout("v3db") / "src",
        driver / "src",
        ignore=shutil.ignore_patterns("lib.rs"),
        dirs_exist_ok=True,
    )
    shutil.copytree(ROOT / "experiments/v3db/driver", driver, dirs_exist_ok=True)
    shutil.copytree(checkout("plonky2"), V3 / "plonky2", dirs_exist_ok=True)
    subprocess.run(
        ["cargo", "+nightly", "build", "--release", "--locked", "--bin", "edge_sift1m"],
        cwd=driver,
        env=dict(os.environ, PYO3_PYTHON=sys.executable, CARGO_TARGET_DIR=str(driver / "target")),
        check=True,
    )


def build_verirag():
    mcl = checkout("mcl")
    src = ROOT / "experiments/verirag"
    VR.mkdir(exist_ok=True)
    flags = [
        "clang++",
        "-std=c++20",
        "-O3",
        "-DNDEBUG",
        "-pthread",
        "-DMCL_USE_LLVM=1",
        "-DMCL_LLVM_BMI2=0",
        "-DMCL_DONT_USE_XBYAK",
        "-DCYBOZU_DONT_USE_OPENSSL",
        "-Wno-deprecated-declarations",
        "-DMCL_MAX_BIT_SIZE=384",
        "-I" + str(mcl / "include"),
    ]
    if sys.platform == "darwin":
        for dep in ("gmp", "openssl@3"):
            path = subprocess.check_output(["brew", "--prefix", dep], text=True).strip()
            flags.extend(["-I" + path + "/include", "-L" + path + "/lib"])
    for obj in ("base", "bint"):
        subprocess.run(
            ["clang", "-c", "-O3", "-fPIC", mcl / f"src/{obj}64.ll", "-o", VR / f"{obj}.o"],
            check=True,
        )
    subprocess.run([*flags, "-fPIC", "-c", mcl / "src/fp.cpp", "-o", VR / "fp.o"], check=True)

    def build(name, *extra):
        subprocess.run(
            [
                *flags,
                *extra,
                src / (name + ".cc"),
                VR / "fp.o",
                VR / "base.o",
                VR / "bint.o",
                "-lgmpxx",
                "-lgmp",
                "-lcrypto",
                "-o",
                VR / name,
            ],
            check=True,
        )

    build("register", "-DREGISTER_ONLY")
    for role in ("prover", "verifier"):
        folder = VR / role / "results"
        inp = folder / "paper_controls/inputs"
        inp.mkdir(parents=True, exist_ok=True)
        (folder / "replication/sift").mkdir(parents=True, exist_ok=True)
        for q in PANEL:
            shutil.copyfile(IVF / f"{q}.q", inp / f"sift.{q}.q")
    prover = VR / "prover/results"
    snapshot = prover / "paper_controls/inputs/sift.snapshot"
    if not snapshot.exists():
        snapshot.symlink_to(IVF / "snapshot.bin")
    assert sha(snapshot) == sha(IVF / "snapshot.bin")
    reg = json.loads(subprocess.check_output([VR / "register"], cwd=VR / "prover"))
    for file, tag in [
        ("replication/sift/vk", "key_sha256"),
        ("paper_controls/inputs/gens", "generator_sha256"),
    ]:
        assert sha(prover / file) == reg[tag]
        shutil.copyfile(prover / file, VR / "verifier/results" / file)
    build("service", '-DLOCAL_VK_SHA="' + reg["key_sha256"] + '"')
    (VR / "setup.json").write_text(json.dumps(reg))
    print(reg)


def prepare(method):
    if not (IVF / "pins.json").is_file():
        train()
    check()
    if method == "v3db":
        build_v3()
    else:
        build_verirag()


def run(method, ids, dest):
    check()
    args = list(map(str, ids))
    if method == "v3db":
        (dest / "snapshot.bin").symlink_to(IVF / "snapshot.bin")
        view = dest / "verifier"
        view.mkdir()
        for i in ids:
            shutil.copyfile(IVF / f"{i}.expected", dest / f"{i}.expected")
        with (dest / "prove.log").open("w") as out:
            subprocess.run([DRIVER, "prove", *SHAPE, *args], cwd=dest, stdout=out, check=True)
        for name in ["roots.bin", "vk.bin"] + [f"{i}.proof" for i in ids]:
            shutil.copyfile(dest / name, view / name)
        for i in ids:
            shutil.copyfile(IVF / f"{i}.expected", view / f"{i}.expected")
            rec = json.loads(subprocess.check_output([DRIVER, "verify", *SHAPE, str(i)], cwd=view))
            assert rec["verified"]
            (dest / f"{i}.verify.json").write_text(json.dumps(rec))
            print(rec)
        print("Prepared prover timings in", dest / "prove.log")
    else:
        for role, action in [("prover", "prove"), ("verifier", "verify")]:
            with (dest / f"{action}.log").open("w") as out:
                subprocess.run(
                    [VR / "service", action, "sift", dest, *args],
                    cwd=VR / role,
                    stdout=out,
                    check=True,
                )
            records = [
                json.loads(line)
                for line in (dest / f"{action}.log").read_text().splitlines()
                if line.startswith("{")
            ]
            assert [r["id"] for r in records] == ids
            for r in records:
                i = r["id"]
                if action == "prove":
                    audit = subprocess.check_output(
                        [
                            VR / "service",
                            "audit",
                            IVF / f"{i}.ans",
                            dest / f"{i}.proof",
                            str(int(r["fine_end_bytes"])),
                        ],
                        cwd=VR / "verifier",
                    )
                    assert audit.strip() == b"matched"
                else:
                    assert r["verified"]
                print(action, i, r["online_s"], r["proof_bytes"])
