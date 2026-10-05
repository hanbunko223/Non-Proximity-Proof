from __future__ import annotations

import json
import os
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "SNARKPEG_Commit" / "cmake-build-release" / "VICsrc"


@unittest.skipUnless(os.environ.get("RUN_LSH_KZH_E2E") == "1", "set RUN_LSH_KZH_E2E=1 to run KZH integration")
class LshKzhT16EndToEndTests(unittest.TestCase):
    def run_binary(self, name: str, *args: str, expected: int = 0) -> subprocess.CompletedProcess[str]:
        result = subprocess.run(
            [str(BIN / name), *args],
            cwd=ROOT / "SNARKPEG_Commit",
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        self.assertEqual(result.returncode, expected, result.stdout)
        return result

    def test_t16_openings_and_tamper_rejection(self):
        with tempfile.TemporaryDirectory(prefix="lsh-t16-e2e-") as tmp:
            snapshot = Path(tmp) / "snapshot"
            setup_log = Path(tmp) / "setup.json"
            self.run_binary(
                "lsh_setup",
                "--database", "synthetic",
                "--n", "8",
                "--dimension", "4",
                "--tables", "16",
                "--hashes-per-table", "16",
                "--bucket-width", "32768",
                "--seed", "7",
                "--coord-bits", "8",
                "--projection-bits", "8",
                "--output-dir", str(snapshot),
                "--json-log", str(setup_log),
            )
            metadata = json.loads((snapshot / "metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(metadata["protocol_version"], "lsh-farness-v1")
            self.assertEqual(metadata["tables"], 16)
            self.assertEqual(metadata["hashes_per_table"], 16)
            self.assertEqual(metadata["bucket_width"], 32768)
            self.assertEqual(metadata["projection_coefficient_bit_width"], 8)
            self.assertEqual(metadata["projection_family"], "integer_uniform")

            far_query = Path(tmp) / "far_query.txt"
            far_query.write_text("127 -127 127 -127\n", encoding="utf-8")
            far_proof = snapshot / "far_proof.json"
            query_log = Path(tmp) / "query.json"
            self.run_binary(
                "lsh_query",
                "--snapshot-dir", str(snapshot),
                "--query", str(far_query),
                "--proof-out", str(far_proof),
                "--json-log", str(query_log),
            )
            self.run_binary(
                "lsh_verify_query",
                "--snapshot-dir", str(snapshot),
                "--query", str(far_query),
                "--proof", str(far_proof),
            )
            query_record = json.loads(query_log.read_text(encoding="utf-8").splitlines()[-1])
            self.assertEqual(query_record["logical_polynomial_openings"], 16)
            self.assertEqual(query_record["physical_polynomial_opening_proofs"], 16)
            self.assertTrue(query_record["all_polynomial_evaluations_nonzero"])

            original_proof = json.loads(far_proof.read_text(encoding="utf-8"))
            for field in ("query_labels", "evaluation_values", "opening_values"):
                tampered = json.loads(json.dumps(original_proof))
                tampered[field][0] = str(int(tampered[field][0]) + 1)
                tampered_path = snapshot / f"tampered_{field}.json"
                tampered_path.write_text(json.dumps(tampered), encoding="utf-8")
                self.run_binary(
                    "lsh_verify_query",
                    "--snapshot-dir", str(snapshot),
                    "--query", str(far_query),
                    "--proof", str(tampered_path),
                    expected=1,
                )

            commitment = snapshot / "commitments" / "C_L_0.artifact"
            original_commitment = commitment.read_bytes()
            corrupted = bytearray(original_commitment)
            corrupted[16] ^= 1
            commitment.write_bytes(corrupted)
            self.run_binary(
                "lsh_verify_query",
                "--snapshot-dir", str(snapshot),
                "--query", str(far_query),
                "--proof", str(far_proof),
                expected=1,
            )
            commitment.write_bytes(original_commitment)

            collision_query = Path(tmp) / "collision_query.txt"
            first_database_row = (snapshot / "prover_state" / "database.txt").read_text(encoding="utf-8").splitlines()[0]
            collision_query.write_text(first_database_row + "\n", encoding="utf-8")
            collision_proof = snapshot / "collision_proof.json"
            self.run_binary(
                "lsh_query",
                "--snapshot-dir", str(snapshot),
                "--query", str(collision_query),
                "--proof-out", str(collision_proof),
                "--json-log", str(Path(tmp) / "collision.json"),
                expected=1,
            )
            self.run_binary(
                "lsh_verify_query",
                "--snapshot-dir", str(snapshot),
                "--query", str(collision_query),
                "--proof", str(collision_proof),
                expected=1,
            )


if __name__ == "__main__":
    unittest.main()
