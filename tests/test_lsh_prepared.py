"""Small integration tests for the pre-query cache lifecycle and public verifier."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from lsh.prepared import BINARY, PreparedLSH


@unittest.skipUnless(BINARY.exists(), "build the Go KZH backend first")
class PreparedLSHTests(unittest.TestCase):
    def test_setup_cache_migration_and_verifier_without_private_state(self):
        with tempfile.TemporaryDirectory(prefix="lsh-prepared-") as temp:
            root = Path(temp)
            database = root / "db.txt"
            # Very narrow buckets make the far query differ even at dimension four.
            database.write_text("0 0 0 0\n1 0 0 0\n")
            snapshot, srs = root / "snapshot", root / "srs"
            setup = subprocess.run(
                [str(BINARY), "lsh-setup", "--snapshot", str(snapshot), "--srs", str(srs),
                 "--database", str(database), "--n", "2", "--dimension", "4",
                 "--tables", "2", "--hashes", "2", "--width", "8", "--workers", "2"],
                check=True, text=True, capture_output=True,
            )
            self.assertGreater(json.loads(setup.stdout)["preprocessing_sec"], 0)
            caches = [snapshot / "prover_state" / f"kzh_{i}.cache" for i in range(2)]
            original = [p.read_bytes() for p in caches]
            for p in caches:
                p.unlink()
            subprocess.run([str(BINARY), "lsh-prepare", "--snapshot", str(snapshot), "--srs", str(srs), "--workers", "2"], check=True, capture_output=True)
            self.assertEqual([p.read_bytes() for p in caches], original)
            proof = root / "proof/query_proof.json"
            query = [127, -127, 127, -127]
            with PreparedLSH(snapshot, srs, workers=2) as prover:
                result = prover.request("prove", query, proof)
                self.assertTrue(result["classifier_accepted"])
                self.assertEqual(result["opening_count"], 2)
                self.assertFalse(prover.request("prove", [0, 0, 0, 0], root / "collision/proof.json")["classifier_accepted"])
            # Public verifier must not read database coefficients or auxiliary caches.
            (snapshot / "prover_state").rename(snapshot / "private_saved")
            with PreparedLSH(snapshot, srs, mode="verifier", workers=2) as verifier:
                self.assertTrue(verifier.request("verify", query, proof)["valid"])
                self.assertFalse(verifier.request("verify", [128, 0, 0, 0], proof, check=False)["ok"])
            (snapshot / "private_saved").rename(snapshot / "prover_state")
            # A seed change preserves bounds but invalidates the prepared cache binding.
            metadata = json.loads((snapshot / "metadata.json").read_text())
            metadata["seed"] += 1
            (snapshot / "metadata.json").write_text(json.dumps(metadata))
            invalid = subprocess.run([str(BINARY), "lsh-serve", "--snapshot", str(snapshot), "--srs", str(srs), "--workers", "2"], input="", capture_output=True, text=True)
            self.assertNotEqual(invalid.returncode, 0)
            self.assertIn("cache digest mismatch", invalid.stderr)


if __name__ == "__main__":
    unittest.main()
