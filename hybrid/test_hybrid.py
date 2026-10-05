"""Focused service and routing checks; no actually-near SIFT proof generation."""
import copy
import json
from pathlib import Path
import unittest

from hybrid.runtime import OUT, ROOT, PreparedExact, HybridProver, HybridVerifier, VERSION, build_backend
from llsh.runtime import write_json
import numpy as np


class ExactServiceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        build_backend()
        cls.directory = OUT / "validation"
        cls.directory.mkdir(parents=True, exist_ok=True)
        # 64 rows use the smallest registered PCS security profile (m=22).
        cls.database = np.load(ROOT / "data/sift_100k_1k/database_centered_int16.npy")[:64]
        cls.query = np.load(ROOT / "data/sift_100k_1k/queries_centered_int16.npy")[574].tolist()
        cls.data_file = cls.directory / "small_database.i16"
        cls.data_file.write_bytes(cls.database.astype("<i2").tobytes())
        cls.prover = PreparedExact(rows=64, database=cls.data_file, log_dir=cls.directory)
        cls.verifier = PreparedExact(mode="verifier", rows=64, log_dir=cls.directory)

    @classmethod
    def tearDownClass(cls):
        cls.prover.close()
        cls.verifier.close()

    def test_exact_proof_and_statement_binding(self):
        proof = self.directory / "small_proof.bin"
        answer = self.prover.request("prove", self.query, proof)
        self.assertTrue(answer["accepted"])
        self.assertTrue(self.verifier.request("verify", self.query, proof)["valid"])
        original = proof.read_bytes()
        wrong = self.query.copy()
        wrong[0] = wrong[0] + 1 if wrong[0] < 127 else wrong[0] - 1
        self.assertFalse(self.verifier.request("verify", wrong, proof, check=False)["ok"])
        self.assertFalse(self.verifier.request("verify", self.query, proof, radius_squared=49461, check=False)["ok"])
        for data in (b"malformed", original[:20], original[:-32]):
            proof.write_bytes(data)
            self.assertFalse(self.verifier.request("verify", self.query, proof, check=False)["ok"])
        proof.write_bytes(original)
        self.assertTrue(self.verifier.request("verify", self.query, proof)["valid"])
        # A database member triggers only a rejection, never an exact proof.
        member = self.database[0].tolist()
        rejected = self.prover.request("prove", member, proof)
        self.assertFalse(rejected["accepted"])
        self.assertFalse(self.verifier.request("verify", member, proof, check=False)["ok"])
        self.assertFalse(self.prover.request("prove", [128] * 128, proof, check=False)["ok"])
        self.assertFalse(self.prover.request("prove", [0] * 127, proof, check=False)["ok"])


class FakeLattice:
    def __init__(self, accepted):
        self.accepted = accepted
        self.ready = {"snapshot_id": "expected"}
        self.calls = []

    def request(self, op, query, proof):
        self.calls.append(op)
        Path(proof).parent.mkdir(parents=True, exist_ok=True)
        return {"classifier_accepted": self.accepted, "opening_count": 110 if self.accepted else 0}


class FakeExact:
    def __init__(self):
        self.calls = []

    def request(self, op, query, proof):
        self.calls.append(op)
        return {"accepted": True}


class RoutingTests(unittest.TestCase):
    def test_single_lattice_call_and_conditional_fallback(self):
        for accepted in (False, True):
            prover = HybridProver.__new__(HybridProver)
            prover.method = "LLSH"
            prover.lattice = FakeLattice(accepted)
            prover.exact = FakeExact()
            result = prover.prove([0] * 128, OUT / "validation/routing" / str(accepted))
            self.assertEqual(prover.lattice.calls, ["prove"])
            self.assertEqual(prover.exact.calls, [] if accepted else ["prove"])
            self.assertEqual(result["backend"], "lattice" if accepted else "exact_flock")
            self.assertGreater(result["prover_seconds"], 0)

    def test_hybrid_envelope_rejects_wrong_dispatch_and_statement(self):
        verifier = HybridVerifier.__new__(HybridVerifier)
        verifier.method = "LLSH"
        verifier.lattice = FakeLattice(True)
        verifier.exact = FakeExact()
        query = [0] * 128
        original = {"version": VERSION, "method": "LLSH+Exact-Flock", "backend": "lattice",
            "query": query, "radius_squared": 49460, "accepted": True,
            "proof": "lattice/proof.json", "lattice_snapshot_id": "expected"}
        path = OUT / "validation/routing/tampered.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        for key, value in (("backend", "exact_flock"), ("method", "LFP+Exact-Flock"),
                ("radius_squared", 49461), ("query", [1] * 128), ("lattice_snapshot_id", "other"),
                ("proof", "../other/proof.json"), ("accepted", False)):
            bad = copy.deepcopy(original)
            bad[key] = value
            write_json(path, bad)
            with self.assertRaises(ValueError):
                verifier.verify(query, path)


if __name__ == "__main__":
    unittest.main()
