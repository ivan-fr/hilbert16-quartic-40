"""Generate Lean integer input from exact decimal data, or check it for drift."""

from fractions import Fraction
from itertools import groupby
from pathlib import Path
import sys


def scaled(s, digits):
    n = Fraction(s) * 10**digits
    if n.denominator != 1:
        raise ValueError(s)
    return int(n)


data = Path(__file__).resolve().parents[1] / "data"
rows = map(str.split, (data / "levels.tsv").read_text().splitlines())
groups = []
families = ("Pocket", "Outer", "Merged", "Cap", "Far")
for expected, (name, group) in zip(
    families, groupby(rows, lambda row: row[0]), strict=True
):
    if name != expected:
        raise ValueError(name)
    pairs = [(scaled(h, 18), int(sign)) for _, h, sign in group]
    groups.append(f"  -- {name}\n  {pairs}")
source = "def levels : List (List (Int × Int)) := [\n" + ",\n".join(groups) + "\n]\n"
params = (data / "params.txt").read_text().split()
source += f"def params : List Int := {[scaled(s, 90) for s in params]}\n"
remote = [scaled(s,90) for s in (data/"remote.txt").read_text().split()]
bounds = [tuple(map(int,row.split())) for row in (data/"bounds.tsv").read_text().splitlines()]
source += f"def remote : List Int := {remote}\n"
source += f"def bounds : List (Nat × Int × Int) := {bounds}\n"
target = Path(__file__).with_name("Input.lean")
if sys.argv[1:] == ["--write"]:
    target.write_text(source)
elif target.read_text() != source:
    raise SystemExit("Lean input mismatch")

# Bind the explicit witness independently of the original bracket tables.
def rows(name):
    return [s.split() for s in (data/name).read_text().splitlines()]


def emit(name, typ, values):
    return "def " + name + " : List (" + typ + ") := [\n  " + ",\n  ".join(map(str,values)) + "\n]\n"


def field_number(s):
    z = 12 * 10**900 * Fraction(s)
    if z.denominator != 1:
        raise ValueError("Invalid field denominator")
    return int(z)


triplet = rows("witness.tsv")
assert [k for k,_ in triplet] == ["delta","eta","epsilon","d"]
assert triplet[-1][1] == params[3]
fixed = emit("triple", "Int", [scaled(a,240) for _,a in triplet[:3]])
terms = rows("field.tsv")
assert terms[0] == ["component","i","j","a","b"]
fixed += emit("terms", "Nat × Nat × Nat × Int × Int",
    [(("dx","dy").index(n),int(i),int(j),field_number(a),field_number(b)) for n,i,j,a,b in terms[1:]])
fixed += emit("taylor", "Nat × Int × Int",
    [tuple(map(int,t)) for t in rows("taylor.tsv")])
fixed += emit("centers", "Nat × Nat × Int × Int",
    [(int(i),families.index(n),scaled(h,90),scaled(r,90)) for i,n,h,r in rows("centers.tsv")])
strips = rows("strips.tsv")
assert strips[0] == ["id","family","lower_E","upper_E","stability"]
fixed += emit("published", "Nat × Nat × Int × Int × Int",
    [(int(i),(families+("Remote",)).index(n),scaled(a,186),scaled(b,186),
      {"attracting":-1,"repelling":1}[s]) for i,n,a,b,s in strips[1:]])
target = data.parent / "lean" / "FixedData.lean"
if sys.argv[1:] == ["--write"]:
    target.write_text(fixed)
elif target.read_text() != fixed:
    raise SystemExit("Fixed witness input mismatch")

# Bind the purely rational quartic witness (over Q, zero sqrt(d)).
def rational_field_number(s):
    z = 12 * 10**1500 * Fraction(s)
    if z.denominator != 1:
        raise ValueError("Invalid rational field denominator")
    return int(z)


sqrt_d_rat = scaled((data / "sqrt_d_rat.txt").read_text().strip(), 220)
rat_terms = rows("field-rational.tsv")
assert rat_terms[0] == ["component", "i", "j", "value"]
rat_src = f"def sqrtDRat : Int := {sqrt_d_rat}\n"
rat_src += emit(
    "rationalTerms",
    "Nat × Nat × Nat × Int",
    [
        (("dx", "dy").index(n), int(i), int(j), rational_field_number(v))
        for n, i, j, v in rat_terms[1:]
    ],
)
rat_target = data.parent / "lean" / "RationalData.lean"
if sys.argv[1:] == ["--write"]:
    rat_target.write_text(rat_src)
elif rat_target.read_text() != rat_src:
    raise SystemExit("Rational witness input mismatch")
