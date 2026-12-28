"""Build a pinned native release and prepare one private registration per order."""

import os, json, subprocess, sys, hashlib, shutil, time, platform
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
os.umask(0o077)
ROOT = HERE.parents[1]
GIST = HERE / "work/gist"
WORKERS = int(os.environ.get("RAYON_NUM_THREADS", "8"))
if not 1 <= WORKERS <= 256:
    raise ValueError("Use 1 to 256 workers")
WINDOWS = sys.platform == "win32"
CLOCK = time.perf_counter
os.environ.update(
    CARGO_TARGET_DIR=str(HERE / "target"),
    RUSTFLAGS="-C target-cpu=native -C debuginfo=0",
    CARGO_BUILD_JOBS=str(WORKERS),
    RAYON_NUM_THREADS=str(WORKERS),
    OMP_NUM_THREADS=str(WORKERS),
    OPENBLAS_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
)
if not __debug__:
    raise ValueError("Run Python with checks enabled")


def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(p, x):
    Path(p).write_text(json.dumps(x, indent=2) + "\n")


def read(p):
    return json.loads(Path(p).read_text())


def executable(p):
    return p.with_suffix(".exe") if WINDOWS else p


def compile_cpp(src, d, out):
    cpu = (
        "-mcpu=native"
        if platform.machine().lower() in ("arm64", "aarch64")
        else "-march=native"
    )
    cxx = os.environ.get(
        "CXX", "clang++" if WINDOWS or sys.platform == "darwin" else "c++"
    )
    cmd = [cxx, "-std=c++20", "-O3", cpu, f"-DDIMENSIONS={d}", src, "-o", out]
    if WINDOWS:
        cmd.append("-lpsapi")
    else:
        cmd.append("-pthread")
    subprocess.run(cmd, check=True)


def prover(w, lg, compact):
    suffix = "-compact" if compact else ""
    return executable(w / f"prove-{lg}{suffix}")


def mode(dataset, order, lg, compact=False):
    assert (
        dataset in ("sift", "gist")
        and order in ("base", "center")
        and lg in (15, 16, 17)
    )
    features = (["gist"] if dataset == "gist" else []) + {
        15: [],
        16: ["medium"],
        17: ["large"],
    }[lg]
    if compact:
        if lg not in (16, 17):
            raise ValueError("compact requires 65536 or 131072 slots")
        features.append("compact")
    suffix = "-compact" if compact else ""
    return (
        HERE / "work" / dataset / order,
        HERE / "results" / f"{dataset}-{order}-{lg}{suffix}",
        ",".join(features),
    )


def cargo(w, features, action="build", **vars):
    toolchain = "+nightly-x86_64-pc-windows-msvc" if WINDOWS else "+nightly"
    run = ["cargo", toolchain, action, "--locked", "--release"]
    if features:
        run += ["--features", features]
    env = dict(
        os.environ, ORDERED_PIN=sha(w / "ordered.bin"), IDS_PIN=sha(w / "ids.bin")
    )
    env.pop("ART_PIN", None)
    if (w / "art/vk").is_file():
        env["ART_PIN"] = sha(w / "art/vk")
    env.update(vars)
    if action == "test":
        run += ["--", "--test-threads=1"]
    subprocess.run(run, env=env, check=True)
    return executable(HERE / "target/release/moment-lookup")


def prepare(dataset, order, lg, compact=False):
    w, r, features = mode(dataset, order, lg, compact)
    w.mkdir(mode=0o700, parents=True, exist_ok=True)
    r.mkdir(parents=True, exist_ok=True)
    db = w.parent
    d = 960 if dataset == "gist" else 128
    raw = db / "original.bin"
    out = dict(
        dataset=dataset,
        dim=d,
        ordering=order,
        slot_log=lg,
        workers=WORKERS,
        profile=features,
        variant="compact" if compact else "original",
        platform=platform.platform(),
        machine=platform.machine(),
    )
    kernel = executable(db / "kernel")
    compile_cpp("algorithm/kernel.cpp", d, kernel)
    if not (w / "original.bin").exists():
        try:
            os.link(raw, w / "original.bin")
        except OSError:
            shutil.copyfile(raw, w / "original.bin")
    assert raw.samefile(w / "original.bin") or sha(raw) == sha(w / "original.bin")
    reference = db / "base/ids.bin"
    if not reference.exists():
        reference.parent.mkdir(exist_ok=True)
        initial = executable(db / "order")
        compile_cpp("preprocessing/order.cpp", d, initial)
        t = CLOCK()
        subprocess.run(
            [initial, raw.relative_to(HERE), reference.relative_to(HERE)], check=True
        )
        out["two_means_s"] = CLOCK() - t
    if not (w / "ordered.bin").exists():
        if order == "center":
            refine = executable(db / "reorder")
            compile_cpp("preprocessing/reorder.cpp", d, refine)
            t = CLOCK()
            subprocess.run(
                [
                    refine,
                    raw.relative_to(HERE),
                    reference.relative_to(HERE),
                    (w / "ids.bin").relative_to(HERE),
                ],
                check=True,
            )
            out["refinement_s"] = CLOCK() - t
        t = CLOCK()
        ids = np.fromfile(w / "ids.bin", "<u4")
        assert np.array_equal(np.sort(ids), np.arange(1000000))
        x = np.memmap(raw, "u1", "r", shape=(1000000, d))
        tmp = w / "ordered.tmp"
        with tmp.open("wb") as f:
            for i in range(0, len(x), 8192):
                x[ids[i : i + 8192]].tofile(f)
        tmp.rename(w / "ordered.bin")
        del x
        out["materialize_check_s"] = CLOCK() - t
    out["original_sha256"] = sha(raw)
    out["ordered_sha256"] = sha(w / "ordered.bin")
    out["permutation_sha256"] = sha(w / "ids.bin")
    pinned = read(HERE / "order_hashes.json")[dataset][order]
    for k in ("original_sha256", "ordered_sha256", "permutation_sha256"):
        assert out[k] == pinned[k], k
    if order == "center":
        bid = np.fromfile(db / "base/ids.bin", "<u4")
        new = np.fromfile(w / "ids.bin", "<u4")
        n = len(new) // 256 * 256
        assert np.array_equal(
            np.sort(bid[:n].reshape(-1, 256)), np.sort(new[:n].reshape(-1, 256))
        )
        assert np.array_equal(np.sort(bid[n:]), np.sort(new[n:]))
    print(out, flush=True)
    if not (w / "art/vk").exists():
        exe = cargo(w, features)
        t = CLOCK()
        subprocess.run([exe, "enroll", w, w], check=True)
        out["registration_s"] = CLOCK() - t
    else:
        out["registration_reused"] = True
    key = w / "art/vk"
    out["key_bytes"] = key.stat().st_size
    out["key_sha256"] = sha(key)
    out["answer_root"] = key.read_bytes()[:32].hex()
    if (r / "prepare.json").is_file():
        old = read(r / "prepare.json")
        assert all(
            old[k] == out[k]
            for k in [
                "original_sha256",
                "ordered_sha256",
                "key_sha256",
                "permutation_sha256",
            ]
        )
        for k in (
            "two_means_s",
            "refinement_s",
            "materialize_check_s",
            "registration_s",
        ):
            if k in old:
                out[k] = old[k]
    save(r / "prepare.json", out)
    exe = cargo(w, features)
    name = prover(w, lg, compact)
    shutil.copy2(exe, name)
    out["binary_sha256"] = sha(name)
    out["kernel_sha256"] = sha(kernel)
    out["geometry"] = [
        json.loads(b) for b in subprocess.check_output([name, "geometry"]).splitlines()
    ]
    save(r / "prepare.json", out)
    print("prepared", r, out.get("registration_s"), out["key_bytes"], flush=True)
