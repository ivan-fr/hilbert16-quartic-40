"""Emit one row per unordered pair of open return brackets."""

from fractions import Fraction
from pathlib import Path
from collections import Counter
from itertools import combinations
from .sections import verify_sections


def classify(a, b):
    f, l, r = a
    g, s, t = b
    if not (l < r and s < t):
        raise ValueError("Empty bracket")
    if (f == "Remote") != (g == "Remote"):
        return "scale"
    overlap = min(r, t) - max(l, s)
    if overlap < 0:
        return "gap"
    if overlap == 0:
        return "touch"
    if {f, g} == {"Pocket", "Outer"} and max(r, t) < 0:
        return "rectangle"
    raise ValueError(f"Unjustified overlap {a} {b}")


def main():
    bands = verify_sections()
    h = Fraction(Path("data/remote.txt").read_text().split()[-1])
    bands += [("Remote", (2*i+1)*h/2, (2*i+3)*h/2) for i in range(10)]
    assert len(bands) == 40
    tally = Counter()
    for (i, a), (j, b) in combinations(enumerate(bands, 1), 2):
        label = classify(a, b)
        tally[label] += 1
        print(i, j, label, sep=",")
    assert tally == {"gap": 417, "touch": 53, "rectangle": 10, "scale": 300}


if __name__ == "__main__":
    main()
