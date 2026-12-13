import unittest
from pathlib import Path
from python.pairs import classify
from python.remote import R, check_row, nodes, radius, read


class RemoteTests(unittest.TestCase):
    def test_radius(self):
        r = radius(R(1), R(0))
        self.assertTrue(r.a < 1 and r.b > 1)
        with self.assertRaises(AssertionError):
            radius(R(["0.99", "1.01"]), R(0))

    def test_invalid_spacing_and_harmonics(self):
        v = read("remote.txt")
        for idx, value in [(10, 0), (10, 1), (0, 3), (6, 25)]:
            w = v.copy()
            w[idx] = R(value)
            with self.assertRaises(AssertionError):
                next(nodes(read("params.txt"), w))

    def test_tampered_bounds(self):
        row = tuple(map(int, Path("data/bounds.tsv").read_text().splitlines()[0].split()))
        j, a, b = row
        x = R(a+b)/(2*10**58)
        check_row(0, x, row)
        for bad in [(1,a,b), (j,a,b+1), (j,a+1,b+1), (j,-b,-a), (j,0,1)]:
            with self.assertRaises(AssertionError):
                check_row(0, x, bad)

    def test_scale_is_not_an_energy_comparison(self):
        r = ("Remote", 1, 3)
        self.assertEqual(classify(r, ("Cap", 60, 110)), "scale")
        with self.assertRaises(ValueError):
            classify(r, ("Remote", 2, 4))
