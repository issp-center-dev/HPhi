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



    def test_wannier_geometry(self):
        lattice = [
            " Lattice Vectors (Ang)",
            " a_1 2.0 0.0 0.0", " a_2 1.0 1.0 0.0", " a_3 0.0 0.0 1.0",
            " Reciprocal-Space Vectors (Ang^-1)",
            " b_1 3.141592654 -3.141592654 0", " b_2 0 6.283185307 0", " b_3 0 0 6.283185307",
            " |  Number of Wannier Functions               : 2 |",
            " Initial State", " WF centre and spread 1 ( 9.0, 9.0, 9.0 ) 0.0",
            " Final State",
            " WF centre and spread 1 ( 1.5, 0.5, -0.25 ) 0.0",
            " WF centre and spread 2 ( -1.0, 1.0, 0.75 ) 0.0",
        ]
        script = ROOT / "tool/wout2geom.sh"
        original = self.work / "boron.wout"
        original.write_text("\n".join(lattice) + "\n")
        direct = self.run_tool("sh", script, original)
        self.assertEqual(direct.returncode, 0, direct.stderr)
        rows = direct.stdout.splitlines()
        self.assertEqual(rows[:4], ["2.0 0.0 0.0", "1.0 1.0 0.0", "0.0 0.0 1.0", "2"])
        np.testing.assert_allclose(np.loadtxt(rows[4:]), [[0, 0.5, 0.5, -0.25], [1, -1, 1, 0.75]])
        renamed = self.work / "different name.wout"
        original.rename(renamed)
        original.write_text(" Lattice Vectors (Ang)\n a_1 99 0 0\n")
        result = self.run_tool("sh", script, renamed)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, direct.stdout)

        for row in (lattice[2], lattice[6], lattice[-1]):
            with self.subTest(missing=row):
                renamed.write_text("\n".join(line for line in lattice if line != row) + "\n")
                result = self.run_tool("sh", script, renamed)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(renamed.name, result.stderr)
                self.assertEqual(result.stdout, "")


if __name__ == "__main__":
    unittest.main()
