"""Recreate pinned original and two-means ordered rows for local enrollment."""

import hashlib
import json
from pathlib import Path
from struct import pack
import subprocess

import h5py
import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parent
INPUT = ROOT / "data/sift-128-euclidean.hdf5"
SOURCE = "dd6f0a6ed6b7ebb8934680f861a33ed01ff33991eaee4fd60914d854a0ca5984"
FOREST = "8708f02a164b218d15472979dbe8e0354e3f9c1a50bbfbbbc4f453a50ad055cb"
CD = "5ba8768f966b798737dea0c8ea3f73654c82b63febfad0fa05bf743cbe8808f2"
CF = "a495d8d5f87317d7adeb8c2609cdb5896372b7ece3e056fe1ca2120a51f0e3a5"
PINS = {
    "original.bin": "c05e675d849854591c6d8eafbc77a0a061cf49f708ba8b9d87aa3f459e4a31a6",
    "ordered.bin": "6b812ac792b9e22cb1f08e990c327db3e57fca92f9d108e79f4a0947dba9d58a",
    "ids.bin": "300a224c05d31e8961c84355804f8db5ccf18640f70ef9902b1dd3f4c28770a6",
}


def check(path, expected):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError(f"fingerprint mismatch for {path}")


def check_context():
    """Reconstruct the enrolled forest context with its original bincode layout.

    This checks the historical Manifest::digest. It cannot certify construction.
    """
    path = PROJECT / "parameters/forest-origin.json"
    check(path, FOREST)
    manifest = json.loads(path.read_bytes())
    db = bytes(manifest["original_database_root"])
    if (
        db.hex() != CD
        or manifest["version"] != 1
        or manifest["metric"] != "padded"
        or manifest["shortlist"] != 0
        or len(manifest["members"]) != 3
    ):
        raise ValueError("unsupported enrollment")

    def string(v):
        b = v.encode("utf8")
        return pack("<Q", len(b)) + b

    h = hashlib.sha256()
    h.update(string("sub-flock-complementary-forest-v1"))
    h.update(pack("<I", manifest["version"]) + db + string(manifest["metric"]))
    h.update(pack("<QQ", manifest["shortlist"], len(manifest["members"])))
    for member in manifest["members"]:
        pin = member["pin"]
        index = bytes(pin["index_root"])
        if (
            member["anchor"] is not None
            or member["transform"] is not None
            or bytes(pin["database_root"]) != db
            or len(index) != 32
            or pin["n"] != 1_000_000
            or pin["mode"] != "Box"
            or pin["accepted_construction"] is not True
        ):
            raise ValueError("foreign member in enrollment")
        h.update(string(member["name"]) + db + index)
        # Mode::Box = variant 1, bool true, then two absent options.
        h.update(pack("<QQIBBB", pin["n"], pin["record_count"], 1, 1, 0, 0))
    if h.hexdigest() != CF:
        raise ValueError("forest context commitment mismatch")


def prepare(rows):
    check(INPUT, SOURCE)
    check_context()
    rows.mkdir()
    with h5py.File(INPUT, "r") as h, (rows / "original.bin").open("xb") as out:
        if h["train"].shape != (1_000_000, 128):
            raise ValueError("wrong SIFT1M shape")
        for first in range(0, 1_000_000, 8192):
            x = h["train"][first : first + 8192]
            if not np.all((x >= 0) & (x <= 255) & (x == np.floor(x))):
                raise ValueError("expected exact unsigned-byte SIFT coordinates")
            out.write(x.astype(np.uint8).tobytes())
    check(rows / "original.bin", PINS["original.bin"])
    subprocess.run([PROJECT / "bin/order", rows / "original.bin", rows / "ids.bin"], check=True)
    check(rows / "ids.bin", PINS["ids.bin"])
    ids = np.fromfile(rows / "ids.bin", dtype="<u4")
    if not np.array_equal(np.sort(ids), np.arange(1_000_000)):
        raise ValueError("invalid permutation")
    original = np.memmap(rows / "original.bin", mode="r", dtype=np.uint8, shape=(1_000_000, 128))
    with (rows / "ordered.bin").open("xb") as out:
        for start in range(0, len(ids), 8192):
            out.write(original[ids[start : start + 8192]].tobytes())
    check(rows / "ordered.bin", PINS["ordered.bin"])
