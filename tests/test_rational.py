"""Rejection tests for the purely rational quartic witness over QQ."""
import unittest
from fractions import Fraction as Q
from pathlib import Path
from python import field_rational


class RationalWitnessTests(unittest.TestCase):
    def test_exact_rational_field(self):
        field_rational.check_rational(
            field_rational.read_rational_field(field_rational.rows("field-rational.tsv"))
        )

    def test_rational_coefficient_tampering(self):
        rows = field_rational.rows("field-rational.tsv")
        rows[1][3] = str(Q(rows[1][3]) + Q("1e-1200"))
        with self.assertRaises(AssertionError):
            field_rational.check_rational(field_rational.read_rational_field(rows))

    def test_bad_sqrt_d_approximation(self):
        r_bad = str(Q(Path("data/sqrt_d_rat.txt").read_text().strip()) + Q("1e-200"))
        with self.assertRaises(AssertionError):
            field_rational.check_rational(
                field_rational.read_rational_field(field_rational.rows("field-rational.tsv")),
                r_str=r_bad,
            )
