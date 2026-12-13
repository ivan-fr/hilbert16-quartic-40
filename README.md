# Forty limit cycles in a planar quartic family

[![Verify quartic 40](https://github.com/ivan-fr/hilbert16-quartic-40/actions/workflows/verify.yml/badge.svg)](https://github.com/ivan-fr/hilbert16-quartic-40/actions/workflows/verify.yml)
[**Read the preprint (PDF)**](paper/main.pdf) · [LaTeX](paper/main.tex) · [Numerical bounds](data/bounds.tsv) · [Pair report](data/pairs.csv)

**Ivan Bešević** · Research preprint · 13 December 2026

This repository supports a proposed computer-assisted proof of **H(4) ≥ 40**. The claim is that one planar polynomial vector field of **degree exactly four** has at least forty distinct hyperbolic limit cycles. Independent mathematical review is welcome.

[Gerko's construction](https://hexagonmath.org/pdf/2612.01066v1#page=1) is cubic and establishes H(3) ≥ 30. His abstract also gives H(4) ≥ 30 by inclusion under the degree-at-most convention. The question here is whether a quartic perturbation can create ten additional cycles.

## Where the ten new brackets come from

A quintic Hamiltonian term contributes a quartic vector field. With coefficient δ it is small on the five fixed annuli of the cubic seed. At distances of order 1/δ it competes with the leading term of the seed. In rescaled coordinates a sixth annulus appears. Eleven alternating signs of a disk integral on this annulus give ten open intervals for zeros.

| Scale | Annuli | Integral signs | Open brackets |
| --- | --- | ---: | ---: |
| Fixed | Pocket, Outer, Merged, Cap, Far | 35 | 10 + 12 + 5 + 2 + 1 |
| Rescaled | Remote | 11 | 10 |
| **Total** | **6** | **46** | **40** |

[Section 4](paper/main.pdf#page=4) explains the order of choices. First choose δ small enough for both scales. Then choose a common regular shift η to obtain simple zeros. Finally choose ε small enough for these zeros to persist as hyperbolic cycles. The argument is existential. **No explicit final triple (δ, η, ε) is certified.**

## What CI checks

* **Julia** replays the seed arcs with integers. For the remote integrals it builds 4,096 nodes by half-angle identities and rotation, brackets each positive radius by exact integer inequalities and rounds outwards on a dyadic grid of spacing 2⁻³⁸⁴.
* **Python** uses FLINT/Arb for critical points and seed arcs, and mpmath for the sections and the remote computation. The latter uses 460-bit intervals, direct trigonometry and a Newton estimate followed by interval endpoint tests. Both remote programs include the analytic quadrature allowance of 10⁻⁸³. Each row of [bounds.tsv](data/bounds.tsv) gives the index and two consecutive integers enclosing 10⁵⁸ G(tⱼ).
* **Lean 4** checks the sign patterns, counts, separating rectangle, rational inequalities for the strip and quadrature budget, and the pair classifications. [Input binding](lean/bind.py) checks the integer transcription against the data. CI compares the printed axioms with [the expected list](lean/expected.txt).
* **Coverage** compares three independently generated reports and checks every unordered pair exactly once. Of 780 pairs, 417 have a strict gap, 53 share an excluded endpoint, 10 use the rectangle and 300 lie on different scales.
* **Paper** recompiles LaTeX and checks the 24 exact inputs and 11 enclosure rows in both PDFs against the data.

Lean takes the integral tables as inputs. Analyticity, the Fourier tail estimate, continuation of annuli, separation across scales and the return-map argument are mathematical steps in the paper. The 300 cross-scale labels record where that separation argument applies. The workflow does not formally prove the ODE theorem.

## Reproduce from the repository root

Use Python 3.12, Julia 1.11, gzip and elan with the [pinned Lean toolchain](lean/lean-toolchain). Keep Python assertions enabled. On macOS use `shasum -a 256 -c` in place of `sha256sum -c`.

```bash
set -e
sha256sum -c data/SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --only-binary=:all: -r python/requirements.txt
python -m unittest discover -s tests
python python/sections.py
python python/critical.py
python python/verify.py
python python/remote.py
out=$(mktemp -d)
python -m python.pairs > "$out/python.csv"

julia --startup-file=no julia/verify.jl
julia --startup-file=no julia/remote.jl > "$out/bounds.tsv"
diff -u data/bounds.tsv "$out/bounds.tsv"
julia --startup-file=no julia/pairs.jl > "$out/julia.csv"

python lean/bind.py
(cd lean && lake build && lake env lean Audit.lean > "$out/axioms.txt")
diff -u lean/expected.txt "$out/axioms.txt"
(cd lean && lake env lean --run Report.lean) > "$out/lean.csv"
for lang in python julia lean
do
  diff -u data/pairs.csv "$out/$lang.csv"
done
```

With Poppler and TeX Live installed, run `python tests/check_paper.py paper/main.pdf` and rebuild in `paper/` with `pdflatex -no-shell-escape -halt-on-error main.tex` twice. The [workflow](.github/workflows/verify.yml) includes both checks.

## Provenance

The fixed-scale data, arc verifiers and parts of the finite checks come from [Thirty hyperbolic limit cycles in a planar cubic family, commit a63e263](https://github.com/ivan-fr/hilbert16-cubic-30/tree/a63e2633418c02035706d9a0f8ac935db63f2857). The field, rescaling, coefficients and quadrature proof are described in [the preprint](paper/main.pdf). ChatGPT assisted with the construction, calculations, software and writing.

[MIT license for the software](LICENSE) · [Citation metadata](CITATION.cff)
