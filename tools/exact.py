"""Prepare the four WHIR variants, prove and independently check frozen answers."""

from pathlib import Path
from hashlib import file_digest
import json
import os
import platform
import shutil
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
REG = ROOT / "private_registration"
BASE = ROOT / "moment_whir"
LOOKUP = BASE / "lookup"
VARIANTS = {
    "moment": (LOOKUP, "moment-lookup"),
    "bruteforce": (LOOKUP, "bruteforce-whir"),
    "kd": (ROOT / "experiments/kdtree_whir", "kdtree-whir"),
    "tree": (ROOT / "experiments/moment_tree_whir", "moment-tree-whir"),
}


def pin(p):
    with p.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def compile_rs(d, name, **env):
    subprocess.run(
        ["cargo", "+nightly", "build", "--locked", "--release", "--bin", name],
        cwd=d,
        check=True,
        env=dict(
            os.environ,
            RUSTFLAGS="-C target-cpu=native -C debuginfo=0",
            CARGO_TARGET_DIR=str(d / "target"),
            **env,
        ),
    )
    return d / "target/release" / name


def prepare(method):
    from moment_whir.preprocessing import prepare as rows

    REG.mkdir(exist_ok=True)
    (BASE / "bin").mkdir(exist_ok=True)
    for src, dst in [("algorithm/kernel.cpp", "kernel"), ("preprocessing/order.cpp", "order")]:
        if method == "bruteforce" and dst == "kernel":
            continue
        flags = ["-DPREFIX_JUMPS", "-DTIGHT_WITNESS"] if dst == "kernel" else []
        cpu = "-mcpu=native" if platform.machine() in ("arm64", "aarch64") else "-march=native"
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-std=c++20",
                "-O3",
                cpu,
                "-pthread",
                *flags,
                src,
                "-o",
                "bin/" + dst,
            ],
            cwd=BASE,
            check=True,
        )
    loc = REG / "rows"
    if not loc.exists():
        rows.prepare(loc)
    for f, h in rows.PINS.items():
        rows.check(loc / f, h)
    vk = REG / "art/vk"
    if not vk.exists():
        enrollment = "bruteforce-whir" if method == "bruteforce" else "moment-lookup"
        exe = compile_rs(LOOKUP, enrollment)
        subprocess.run([exe, "enroll", loc, REG], check=True)
    public = BASE / "parameters/vk"
    if not public.exists():
        shutil.copyfile(vk, public)
    rows.check(public, pin(vk))
    d, exe = VARIANTS[method]
    if d != LOOKUP:
        priv = d / "private"
        priv.mkdir(exist_ok=True)
        if not (priv / "vk").exists():
            enroll = compile_rs(d, "enroll", ANSWER_KEY_PIN=pin(vk))
            subprocess.run([enroll, "setup"], cwd=d, check=True)
        vk = priv / "vk"
        with vk.open("rb") as f, public.open("rb") as g:
            if f.read(32) != g.read(32):
                raise ValueError("Tree registration uses a different answer root")
    compile_rs(d, exe, ART_PIN=pin(vk))
    print("Registered verification key SHA-256", pin(vk))


def run(method, ids, dest):
    d, name = VARIANTS[method]
    exe = d / "target/release" / name
    vk = BASE / "parameters/vk" if d == LOOKUP else d / "private/vk"
    if d == LOOKUP:
        args = [REG / "rows", REG]
        if method == "moment":
            args.append(BASE / "bin/kernel")
    else:
        args = [d / "private", REG / "anchor"]
    with subprocess.Popen(
        [exe, "service", *args], cwd=d, text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as proc:
        try:
            ready = json.loads(proc.stdout.readline())
            assert ready["ready"]
            print(json.dumps(ready))
            for qid in ids:
                expected = (ROOT / f"data/top100/q{qid}.pub").read_bytes()
                if d != LOOKUP:
                    expected = expected[:32] + bytes.fromhex(pin(vk)) + expected[64:]
                assert len(expected) == 13396
                (dest / f"{qid}.pub").write_bytes(expected)
                q = list(memoryview(expected)[64:192].cast("b"))
                packet = dest / f"{qid}.bin"
                start = time.perf_counter()
                print(json.dumps({"Q": q, "Path": str(packet)}), file=proc.stdin, flush=True)
                proof = json.loads(proc.stdout.readline())
                proof["wall_s"] = time.perf_counter() - start
                assert proof["accepted"] and packet.stat().st_size == proof["bytes"], proof
                (dest / f"{qid}.json").write_text(json.dumps(proof, indent=2))
                print(qid, json.dumps(proof), flush=True)
        finally:
            proc.stdin.close()
        assert proc.wait() == 0
    for qid in ids:
        start = time.perf_counter()
        v = subprocess.check_output(
            [exe, "verify-expected", vk, dest / f"{qid}.bin", dest / f"{qid}.pub"], cwd=d
        )
        verified = json.loads(v)
        assert verified["accepted"]
        verified.update(process_s=time.perf_counter() - start, key_sha256=pin(vk))
        (dest / f"{qid}.verify.json").write_text(json.dumps(verified))
        print(qid, verified)


def test(method, packet):
    d, name = VARIANTS[method]
    vk = BASE / "parameters/vk" if d == LOOKUP else d / "private/vk"
    (d / "results").mkdir(exist_ok=True)
    env = dict(
        os.environ,
        RUSTFLAGS="-C target-cpu=native -C debuginfo=0",
        ART_PIN=pin(vk),
        PANEL_FIXTURE=str(packet),
        CARGO_TARGET_DIR=str(d / "target"),
    )
    subprocess.run(
        [
            "cargo",
            "+nightly",
            "test",
            "--release",
            "--locked",
            "--bin",
            name,
            "--",
            "--test-threads=1",
        ],
        cwd=d,
        check=True,
        env=env,
    )
