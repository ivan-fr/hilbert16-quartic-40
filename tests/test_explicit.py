"""Rejection tests for the explicit certificate, independent of file digests."""
import unittest
from fractions import Fraction as Q
from flint import ctx
from python import field, disk, explicit


class WitnessTests(unittest.TestCase):
    def test_exact_field(self):
        field.check(field.read_field(field.rows("field.tsv")))

    def test_coefficient_tampering(self):
        for index in (3,4):
            rows = field.rows("field.tsv")
            rows[1][index] = str(Q(rows[1][index])+Q("1e-800"))
            with self.assertRaises(AssertionError):
                field.check(field.read_field(rows))

    def test_duplicate(self):
        rows = field.rows("field.tsv")
        rows[-1] = rows[1]
        with self.assertRaises(AssertionError):
            field.read_field(rows)

    def test_bad_parameters(self):
        for d,e,f in [("1e-240","0","0"),("1e-240","1e-90","1e-120"),
                      ("1e-100","0","1e-120"),("1e-240","0","1e-60")]:
            with self.assertRaises(AssertionError):
                explicit.budgets(Q(d),Q(e),Q(f))

    def test_interval_failure(self):
        table = [int(a) for _,a,_ in field.rows("taylor.tsv")]
        with ctx.workprec(512):
            disk.intervals(table)
            table[0] += 10**33
            with self.assertRaises(AssertionError):
                disk.intervals(table)

    def test_overlapping_enlarged_strips(self):
        with self.assertRaises(AssertionError):
            explicit.classification([1,"Pocket",-2,-1,""],[2,"Outer",-1,0,""])
