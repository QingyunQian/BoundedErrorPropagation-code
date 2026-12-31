"""Reproducibility and snapshot integrity tests (Python 3 standard library)."""
from pathlib import Path
import csv
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]


class TestReproducibility(unittest.TestCase):
    def test_finite_checks_matches_snapshot(self):
        proc = subprocess.run(
            [sys.executable, "-B", str(ROOT / "checks" / "finite_checks.py")],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        expected = (ROOT / "checks" / "finite_checks.txt").read_text(encoding="utf-8")
        self.assertEqual(proc.stdout, expected)

    def test_weight_trace_audit_and_byte_exact_outputs(self):
        csv_path = ROOT / "checks" / "weights.csv"
        tex_path = ROOT / "figures" / "weights.tex"
        csv_before = csv_path.read_bytes()
        tex_before = tex_path.read_bytes()

        proc = subprocess.run(
            [sys.executable, "-B", str(ROOT / "checks" / "weight_trace.py"), "--audit"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        expected_log = (ROOT / "checks" / "weight_audit.txt").read_text(encoding="utf-8")
        self.assertEqual(proc.stdout, expected_log)
        self.assertEqual(csv_path.read_bytes(), csv_before)
        self.assertEqual(tex_path.read_bytes(), tex_before)

    def test_weights_csv_key_manuscript_milestones(self):
        with (ROOT / "checks" / "weights.csv").open(encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows[0], ["shift", "minimum_weight"])
        data = [(int(t), int(w)) for t, w in rows[1:]]
        self.assertEqual(len(data), 2147)
        self.assertEqual(data[0], (0, 9))
        self.assertEqual(data[129], (129, 3))
        self.assertEqual(data[-1], (2146, 49))
        self.assertEqual(min(w for _, w in data), 3)
        self.assertEqual(max(w for _, w in data), 49)


if __name__ == "__main__":
    unittest.main()
