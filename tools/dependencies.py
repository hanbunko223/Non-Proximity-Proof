"""Fetch only the public, versioned inputs needed by the selected method."""

from pathlib import Path, PurePosixPath
import hashlib
import json
import shutil
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".local/deps"
DATA = ROOT / "data/sift-128-euclidean.hdf5"
SPEC = json.loads((ROOT / "data/top100/protocol.json").read_text())
PANEL = SPEC["source_query_ids"]
SOURCES = {
    "vista": (
        "https://codeload.github.com/TabibitoQZP/zkRPF/tar.gz/7a67452ae8fbbed6920e5375714edcc086489d88",
        "9a21eee54336bc4cede639c4c5a32cd747fdd77bfc7215945d320c698be15e93",
    ),
    "v3db": (
        "https://codeload.github.com/Relaxed-System-Lab/V3DB/tar.gz/a82ac732828591bd49b83d8f31c56fa4bd1cd9b2",
        "95de5f23f66f325ed56f48bfb62ea12b1ab3197d185f5bf7fe4fae5eaee78a94",
    ),
    "plonky2": (
        "https://static.crates.io/crates/plonky2/plonky2-1.1.0.crate",
        "b512f56329cfde01b7b5c49f092145ae4fbdbb9cd8742f57879315ed7a893d65",
    ),
    "mcl": (
        "https://codeload.github.com/herumi/mcl/tar.gz/0ede57b846f02298bd80995533fb789f9067d86e",
        "ca0d19246c01e24231a4d6bca470c87c2c36b8b1037b02a1051f210601a52af8",
    ),
}


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(url, path, expected):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        staged = path.with_suffix(path.suffix + ".part")
        subprocess.run(
            ["curl", "-fL", "--proto", "=https", "--retry", "3", "-o", staged, url], check=True
        )
        if sha(staged) != expected:
            raise ValueError(f"{staged} failed the SHA-256 check")
        staged.rename(path)
    if sha(path) != expected:
        raise ValueError(f"Unexpected data in {path}")
    return path


def dataset():
    return fetch("https://ann-benchmarks.com/sift-128-euclidean.hdf5", DATA, SPEC["source_sha256"])


def checkout(name):
    url, digest = SOURCES[name]
    archive = fetch(url, CACHE / (name + ".tar.gz"), digest)
    dst = CACHE / name
    if dst.exists():
        if (dst / ".revision").read_text() != digest:
            raise ValueError(f"Unexpected version in {dst}")
        return dst
    with tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        src = Path(tmp) / name
        src.mkdir()
        with tarfile.open(archive, "r:gz") as ar:
            for member in ar:
                rel = PurePosixPath(member.name)
                if not member.isfile():
                    continue
                if rel.is_absolute() or ".." in rel.parts or len(rel.parts) < 2:
                    raise ValueError(member.name)
                p = src.joinpath(*rel.parts[1:])
                p.parent.mkdir(parents=True, exist_ok=True)
                with ar.extractfile(member) as r, p.open("xb") as w:
                    shutil.copyfileobj(r, w)
        if name == "plonky2":
            subprocess.run(
                ["git", "apply", "--no-index", ROOT / "experiments/v3db/cosets.patch"],
                cwd=src,
                check=True,
            )
        (src / ".revision").write_text(digest)
        src.rename(dst)
    return dst
