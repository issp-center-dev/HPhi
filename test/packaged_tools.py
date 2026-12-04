"""Regression tests for the installed analysis scripts and their tutorial copies."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


class PackagedTools(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)

    def run_tool(self, *args):
        return subprocess.run(args, cwd=self.work, text=True, capture_output=True)

    def test_tpq_average(self):
        script = ROOT / "tool/AveSSrand.py"
        for copy in ("tool/FiniteT", "samples/tutorial_2.1", "samples/tutorial_2.2"):
            self.assertEqual(script.read_bytes(), (ROOT / copy / script.name).read_bytes())

        directory = self.work / "output"
        directory.mkdir()
        first, second = (directory / f"SS_rand{n}.dat" for n in range(2))
        header = "# inv_tmp energy phys_var phys_doublon phys_num step_i\n"
        initial = "0 0 0 0 4 0\n"
        first.write_text(header + initial + "0.5 2 5 0 4 1\n1 3 11 0 4 2\n")
        rows = ["0.25 4 18 0 4 1\n", "0.5 7 50 0 4 2\n"]
        second.write_text(header + initial + "".join(rows))
        command = [sys.executable, str(script), "-n", "2", "-o", "result.dat"]
        result = self.run_tool(*command)
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.work / "result.dat"
        np.testing.assert_allclose(np.loadtxt(output), [
            [3, 1, 3, 1, 0.1875, 0.0625],
            [1.5, 0.5, 5, 2, 1.125, 0.875],
        ])
        original = output.read_bytes()

        cases = {
            "short": [rows[0]],
            "long": rows + ["2 6 40 0 4 3\n"],
            "repeated": [rows[0], rows[0]],
            "out of order": list(reversed(rows)),
            "missing step": [rows[0], "1 2 5 0 4 3\n"],
            "broken row": [rows[0], "0.5 2\n"],
            "missing initial row": rows,
        }
        for label, bad_rows in cases.items():
            with self.subTest(label):
                prefix = "" if label == "missing initial row" else initial
                second.write_text(header + prefix + "".join(bad_rows))
                result = self.run_tool(*command)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(second.name, result.stderr)
                self.assertEqual(output.read_bytes(), original)
        for path in (second, first):
            path.unlink()
            result = self.run_tool(*command)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(path.name, result.stderr)
            self.assertEqual(output.read_bytes(), original)


if __name__ == "__main__":
    unittest.main()
