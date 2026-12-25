"""Build CPU HNSW indexes and register fresh commitments for each reconstruction."""

import json
import shutil
import subprocess
import sys

from .dependencies import ROOT, sha

METHODS = {
    "atlas": (
        "atlas_fidelity",
        "atlas-reproduction",
        "replication/atlas",
        "replication/atlas_graph.py",
        9,
    ),
    "zkrag": ("zkrag_fidelity", "zkrag-fidelity", "rag", "rag/graph.py", 16),
}


def layout(method):
    folder, binary, data, script, space = METHODS[method]
    d = ROOT / "experiments" / folder
    return (
        d,
        d / "target/release" / binary,
        ROOT / "results" / data,
        ROOT / "experiments" / script,
        space,
    )


def check(data):
    cfg = json.loads((data / "graph.json").read_text())
    for name in ["db.bin", "graph.bin", "queries.bin", "gt.bin"]:
        if sha(data / name) != cfg["sha256"][name]:
            raise ValueError(f"Graph input changed: {name}")
    if (cfg["entry"], cfg["levels"], cfg["rows"]) != (118296, 5, 1032260):
        raise ValueError(
            "This graph header differs from the compiled SIFT1M profile. Check FAISS version."
        )


def keys(method, d):
    if method == "atlas":
        return [d / "evidence/public" / p for p in ["params", "tables.vk", "halo.vk"]]
    return [d / "evidence/setup.vk", d / "evidence/short.vk"]


def pins(method, d, data):
    return {p.name: sha(p) for p in [*keys(method, d), data / "graph.json"]}


def prepare(method):
    d, binary, data, script, space = layout(method)
    subprocess.run(
        ["cargo", "+stable", "build", "--locked", "--release", "--target-dir", "target"],
        cwd=d,
        check=True,
    )
    frozen = d / "evidence/registration.json"
    if frozen.is_file():
        check(data)
        assert pins(method, d, data) == json.loads(frozen.read_text())
        print("Reusing local registration", frozen)
        return
    if shutil.disk_usage(d).free < space * 2**30:
        raise SystemExit(f"Allow at least {space} GiB free for {method} preparation")
    if not (data / "graph.json").is_file():
        subprocess.run([sys.executable, script], check=True)
    check(data)
    (d / "evidence").mkdir(exist_ok=True)
    (d / ("private" if method == "atlas" else "work")).mkdir()
    subprocess.run([binary, "setup"], cwd=d, check=True)
    if method == "atlas":
        public = d / "evidence/public"
        public.mkdir()
        for name in ["params", "tables.vk"]:
            shutil.copyfile(d / "private" / name, public / name)
        subprocess.run([binary, "keygen"], cwd=d, check=True)
        shutil.copyfile(d / "private/halo.vk", public / "halo.vk")
    else:
        with (d / "work/pst").open("rb") as src:
            (d / "evidence/test-bases.pst").write_bytes(src.read(8191 * 64))
    frozen.write_text(json.dumps(pins(method, d, data), indent=2))
    print("Registered", frozen)


def run(method, ids, dest):
    d, binary, data, _, _ = layout(method)
    check(data)
    frozen = json.loads((d / "evidence/registration.json").read_text())
    assert pins(method, d, data) == frozen
    queries = (data / "queries.bin").read_bytes()
    if method == "atlas":
        for i in ids:
            (dest / f"{i}.query").write_bytes(queries[i * 128 : (i + 1) * 128])
    params = [] if method == "atlas" else ["128", "100"]
    key = "id" if method == "atlas" else "qid"
    for mode in ("prove", "verify"):
        if mode == "verify":
            for i in ids:
                assert (dest / f"{i}.query").read_bytes() == queries[i * 128 : (i + 1) * 128]
            assert pins(method, d, data) == frozen
        with (dest / f"{mode}.jsonl").open("x") as f:
            subprocess.run(
                [binary, mode, dest, *params, *map(str, ids)], cwd=d, stdout=f, check=True
            )
        lines = (dest / f"{mode}.jsonl").read_text().splitlines()
        rows = [json.loads(line) for line in lines if line.startswith("{")]
        assert [r[key] for r in rows[1:]] == ids
        for row in rows[1:]:
            if method == "atlas" and mode == "verify":
                assert row["verified"]
            else:
                assert row["proof_bytes"] == (dest / f"{row[key]}.proof").stat().st_size
            print(
                mode, row[key], row.get("elapsed_s", row.get("online_s", row.get("verify_s"))), "s"
            )
    if method == "atlas" and 6194 in ids:
        fixture = d / "evidence/fixture"
        fixture.mkdir(exist_ok=True)
        for ext in ("query", "answer"):
            shutil.copyfile(dest / f"6194.{ext}", fixture / f"6194.{ext}")
    (dest / "verified.json").write_text(json.dumps(dict(ids=ids, registration=frozen), indent=2))
