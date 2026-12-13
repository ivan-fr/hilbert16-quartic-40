import unittest
from python.pairs import classify


class PairChecks(unittest.TestCase):
    def test_open_endpoint(self):
        self.assertEqual(classify(("Cap", 1, 2), ("Cap", 2, 3)), "touch")

    def test_overlap(self):
        a = ("Pocket", -3, -1)
        self.assertEqual(classify(a, ("Outer", -2, -1)), "rectangle")
        for b in [
            ("Pocket", -2, -1),
            ("Merged", -2, -1),
            ("Outer", -2, 1),
            ("Outer", -2, -2),
        ]:
            with self.subTest(b=b), self.assertRaises(ValueError):
                classify(a, b)
