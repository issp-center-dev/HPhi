import unittest
from io import StringIO

from compare_spin_partner_basis import compare


class PartnerBasisOutputTest(unittest.TestCase):
    def test_malformed_energy(self):
        reference = "Energy 0.5\nSz 0\n"
        for malformed in ("Energy NaN\nSz 0\n", "Energy -Inf\nSz 0\n",
                          "Energy 0.5\n", "Energy\nSz 0\n", "Other 0.5\nSz 0\n"):
            for left, right in ((reference, malformed), (malformed, reference)):
                with self.subTest(left=left, right=right), self.assertRaises(ValueError):
                    compare(StringIO(left), StringIO(right), 2, ("Energy", "Sz"))

    def test_invalid_numeric_tables(self):
        for contents in ("", "# header\n", "1 broken\n", "1 nan\n", "1 2 3\n"):
            with self.subTest(contents=contents), self.assertRaises(ValueError):
                compare(StringIO(contents), StringIO(contents), 2)
        with self.assertRaises(ValueError):
            compare(StringIO("# a b\n1 2\n"), StringIO("# a c\n1 2\n"), 2)

    def test_strict_tolerance_before_formatting(self):
        self.assertEqual(compare(StringIO("0\n"), StringIO("9.9999e-11\n"), 1), 9.9999e-11)
        for value in ("1e-10", "1.0001e-10", "-1"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                compare(StringIO("0\n"), StringIO(value), 1)


if __name__ == "__main__":
    unittest.main()
