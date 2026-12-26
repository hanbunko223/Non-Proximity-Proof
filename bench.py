"""Local SIFT1M top-100 benchmarks. Use Python 3.11 or 3.12 on a Unix host."""

import argparse
import datetime
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from tools import dependencies as deps
from tools import exact, graphs, ivf

METHODS = ("moment", "bruteforce", "kd", "tree", "v3db", "verirag", "atlas", "zkrag", "vista")
ROOT = deps.ROOT


def script(name, *args):
    subprocess.run(
        [sys.executable, "-B", ROOT / "experiments/replication" / name, *args], check=True
    )


def prepare(method):
    deps.dataset()
    if method in exact.VARIANTS:
        exact.prepare(method)
    elif method in graphs.METHODS:
        graphs.prepare(method)
    elif method == "vista":
        deps.checkout("vista")
        script("vista_online.py", "--compile")
        marker = ROOT / "results/replication/vista/online-pins.json"
        if not marker.exists():
            script("vista_index.py")
            script("vista_online.py", "--setup")
        print("VISTA registration", marker)
    else:
        ivf.prepare(method)


def run(method, panel):
    ids = deps.PANEL if panel or method == "vista" else deps.PANEL[:1]
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
    dest = ROOT / "runs" / f"{method}-{now}"
    dest.mkdir(parents=True)
    print("Run directory", dest, flush=True)
    (dest / "settings.json").write_text(
        json.dumps(
            dict(method=method, queries=ids, k=100, workers=8, source=deps.SPEC["source_sha256"]),
            indent=2,
        )
    )
    if method in exact.VARIANTS:
        exact.run(method, ids, dest)
    elif method in graphs.METHODS:
        graphs.run(method, ids, dest)
    elif method == "vista":
        script("vista_route.py")
        script("vista_online.py", dest)
    else:
        ivf.run(method, ids, dest)
    print("Verified all requested queries in", dest)


def doctor():
    print(
        sys.version.split()[0],
        sys.platform,
        round(shutil.disk_usage(ROOT).free / 2**30, 1),
        "GiB free",
    )
    for exe in ("git", "curl", "rustup", "cargo", "clang", "clang++", "c++"):
        print(exe, shutil.which(exe) or "unavailable")
    from importlib.metadata import version, PackageNotFoundError

    for dep in ("numpy", "h5py", "faiss-cpu"):
        try:
            print(dep, version(dep))
        except PackageNotFoundError:
            print(dep, "unavailable")
    print(
        "SIFT1M",
        (
            deps.sha(deps.DATA) == deps.SPEC["source_sha256"]
            if deps.DATA.exists()
            else "not downloaded"
        ),
    )
    assert len(set(deps.PANEL)) == 10
    queries = json.loads((ROOT / "data/top100/queries.json").read_text())
    for i, qid in enumerate(deps.PANEL):
        statement = (ROOT / f"data/top100/q{qid}.pub").read_bytes()
        assert len(statement) == 13396 and int.from_bytes(statement[192:196], "little") == 100
        assert list(memoryview(statement)[64:192].cast("b")) == queries[i]
    print("Checked ten public SIFT1M fixtures")


def main():
    if sys.flags.optimize:
        raise SystemExit("Checks require Python without -O")
    if sys.platform == "win32":
        raise SystemExit("Use Linux in WSL2. See the README.")
    os.chdir(ROOT)
    os.umask(0o077)
    os.environ.update(
        RAYON_NUM_THREADS="8",
        CARGO_BUILD_JOBS="8",
        OMP_NUM_THREADS="8",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="task", required=True)
    sub.add_parser("doctor", help="check tools and frozen query inputs")
    sub.add_parser("data", help="download SIFT1M and verify SHA-256")
    test = sub.add_parser("test", help="run WHIR checks against a freshly verified packet")
    test.add_argument("method", choices=exact.VARIANTS)
    test.add_argument("packet", type=Path, help="6194.bin from the selected method")
    for task in ("prepare", "run"):
        op = sub.add_parser(task)
        op.add_argument("method", choices=METHODS)
        if task == "run":
            op.add_argument(
                "--panel", action="store_true", help="use all ten queries (always on for VISTA)"
            )
    args = parser.parse_args()
    if args.task == "doctor":
        doctor()
    elif args.task == "data":
        print("Verified", deps.dataset())
    elif args.task == "test":
        exact.test(args.method, args.packet.resolve(strict=True))
    elif args.task == "prepare":
        prepare(args.method)
    else:
        run(args.method, args.panel)


if __name__ == "__main__":
    main()
