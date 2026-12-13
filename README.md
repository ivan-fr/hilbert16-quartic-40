# H(4) ≥ 40 — an explicit quartic vector field

[![Verify quartic 40](https://github.com/ivan-fr/hilbert16-quartic-40/actions/workflows/verify.yml/badge.svg)](https://github.com/ivan-fr/hilbert16-quartic-40/actions/workflows/verify.yml)
[![Zenodo v2 DOI 10.5281/zenodo.25148325](https://zenodo.org/badge/DOI/10.5281/zenodo.25148325.svg)](https://doi.org/10.5281/zenodo.25148325 "Zenodo v2")

[**Read the explicit construction (PDF)**](paper/explicit.pdf) · [LaTeX](paper/explicit.tex) · [Field over Q(√d)](data/field.tsv) · [Purely rational field over Q](data/field-rational.tsv) · [40 strips](data/strips.tsv) · [780 pairs](data/strip-pairs.tsv)

**Ivan Bešević** · Research preprint · 13 December 2026

This repository presents a proposed computer-assisted proof that one planar polynomial vector field of **degree exactly four** has at least **40 hyperbolic limit cycles**, with 20 attracting and 20 repelling. The proof combines numerical certificates, finite Lean proofs and an analytic return-map argument. Independent review is welcome.

## The two polynomials

For the Hamiltonian and density of [Section 1](paper/explicit.pdf#page=1), set
$K=H+\delta P_5\circ U$ and $R=\Psi+\delta(B_3\circ U)/4$. The components in the original coordinates are

$$\dot x=-\partial_y K+\varepsilon x R, \qquad \dot y=\partial_x K+\varepsilon y R.$$

The [fixed parameter file](data/witness.tsv) gives $\delta=10^{-240}$, $\eta=0$ and $\varepsilon=10^{-120}$, along with the exact decimal $d$. Use the positive square root.

The [expanded coefficient table](data/field.tsv) is sufficient with $d$ to evaluate the field over $\mathbb Q(\sqrt d)$. Each row `component i j a b` adds $(a+b\sqrt d)x^iy^j$ to `dx` or `dy`. There are 14 nonzero terms per component. In addition, [Section 8](paper/explicit.pdf) and [data/field-rational.tsv](data/field-rational.tsv) provide an **explicit purely rational quartic witness over $\mathbb Q$** (zero $\sqrt d$), obtained by replacing $\sqrt d$ in $U$ with the 220-digit rational approximation $r_d$ in [data/sqrt\_d\_rat.txt](data/sqrt_d_rat.txt) ($0 < d - r_d^2 < 10^{-220}$), which preserves all 40 enlarged strips and $|\log\mu|>10^{-168}$. Preserve the fractions exactly. Binary64 rounding can erase the perturbation.

## What the proof uses

A quintic term in the Hamiltonian contributes a quartic vector field. It is small on the five fixed annuli of the cubic seed. At distances of order $1/\delta$ it competes with the leading term of the seed. A sixth annulus appears there.

| Scale | Attracting | Repelling | Pairs separated by energy |
| --- | ---: | ---: | ---: |
| Fixed, including Far | 15 | 15 | 435 |
| Remote | 5 | 5 | 45 |

The remaining 300 pairs are separated in space. In the coordinates $z=\delta Uw$ the fixed strips satisfy $|z|<10^{-219}$ and the remote strips satisfy $|z|>0.005$. The two energy columns of [strips.tsv](data/strips.tsv) refer to the original $H$ on fixed strips and the limiting energy of Section 4 on remote strips. They give the **enlarged** intervals containing the selected cycles.

[Section 2](paper/explicit.pdf#page=2) transfers signs and derivative bounds to a return map. The normalized displacement and normalized log-multiplier errors are bounded by $10^{-73}$ and $10^{-60}$ respectively. The resulting bound on the primitive transverse multiplier is $|\log\mu|>10^{-168}$. No upper bound on the total cycle count is claimed.

## What GitHub Actions checks

| Check | Method |
| --- | --- |
| Exact field and divergence | Python/FLINT checks three polynomial pullbacks over $\mathbb Q(\sqrt d)$, and `python/field_rational.py` checks all 28 exact rational coefficients over $\mathbb Q$. Julia interpolates both fields on a 5 × 5 rational grid and independently verifies all 5 seed sections (Bernstein) and critical points (Sturm) in `julia/sections.jl`. Lean checks both homogeneous fields (`Field.lean`, `RationalField.lean`) and their divergences. |
| Fixed scale | Python/Arb and Julia independently cover the gradient domains and replay the arc and moment certificates at 30 centers. |
| Remote scale | Python/Arb at 512 bits and Julia on a 768-bit dyadic grid reproduce all [53 Taylor coefficient intervals](data/taylor.tsv). Both verify the slope on each of ten full strips. A separate direct 4096-bit Arb calculation checks 20 endpoints. |
| Stability and separation | Lean, Julia and Python check the finite error budgets, all 40 labels and all 780 enlarged-strip comparisons. A final job compares their reports and checks coverage. |
| Earlier construction | Both original arc verifiers, 460-bit mpmath quadrature, Julia integer quadrature and the [original bracket classifications](data/pairs.csv) remain active. |
| Manuscripts | Check both committed PDFs, recompile both with pdfLaTeX and check the numerical inputs again. |

**Scope of Lean.** The kernel checks the integer transcription, polynomial tests, translated Taylor bounds, rational inequalities and combinatorics. The [binding script](lean/bind.py) compares inputs with the data files. The [axiom audit](lean/expected.txt) covers the named theorems. The contour integrals and Taylor coefficients are inputs to Lean. The ODE theorem, analytic continuation, error estimates for the quadrature and the return-map identities require the mathematical arguments in the papers. The CI is a reproducibility check.

## Reproduce from a clean checkout

Use Python 3.12, Julia 1.11, gzip and elan with the [pinned Lean toolchain](lean/lean-toolchain). Keep assertions enabled. On macOS use `shasum -a 256 -c` in place of `sha256sum -c`.

```bash
set -e
sha256sum -c data/SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --only-binary=:all: -r python/requirements.txt
out=$(mktemp -d)
python -m unittest discover -s tests
python python/field.py
python python/field_rational.py
python python/sections.py
python python/critical.py
python python/verify.py
python python/remote.py
python -m python.cover
python -m python.hyperbolic > "$out/py.signs"
python python/disk.py > "$out/py.tsv"
python python/disk.py --faces
python python/explicit.py "$out/py.signs" > "$out/py.strips"
python -m python.pairs > "$out/py.csv"

julia --startup-file=no julia/sections.jl
julia --startup-file=no julia/field.jl
julia --startup-file=no julia/field_rational.jl
julia --startup-file=no julia/verify.jl
julia --startup-file=no julia/cover.jl
julia --startup-file=no julia/hyperbolic.jl > "$out/jl.signs"
julia --startup-file=no julia/remote.jl > "$out/bounds.tsv"
julia --startup-file=no julia/disk.jl > "$out/jl.tsv"
julia --startup-file=no julia/explicit.jl "$out/jl.signs" > "$out/jl.strips"
julia --startup-file=no julia/pairs.jl > "$out/jl.csv"
diff -u data/bounds.tsv "$out/bounds.tsv"
diff -u data/taylor.tsv "$out/py.tsv"
diff -u data/taylor.tsv "$out/jl.tsv"

python lean/bind.py
(cd lean && lake build && lake env lean Audit.lean > "$out/axioms.txt")
diff -u lean/expected.txt "$out/axioms.txt"
(cd lean && lake env lean --run Report.lean) > "$out/lean.csv"
(cd lean && lake env lean --run ExplicitReport.lean) > "$out/lean.strips"
for lang in py jl lean
do
  diff -u data/pairs.csv "$out/$lang.csv"
  diff -u data/strip-pairs.tsv "$out/$lang.strips"
done
```

See the [workflow](.github/workflows/verify.yml) for the Poppler and TeX Live checks.

## Earlier work and attribution

* The [original paper](paper/main.pdf) gives the existence argument with unspecified small parameters. [Zenodo DOI 10.5281/zenodo.25147324](https://doi.org/10.5281/zenodo.25147324) identifies that earlier version. The [explicit supplement](paper/explicit.pdf) fixes all three parameters.
* [Gerko's construction](https://hexagonmath.org/pdf/2612.01066v1#page=1) is cubic. Its bound H(3) ≥ 30 also implies H(4) ≥ 30 under the degree-at-most convention.
* Fixed-scale data and verifiers come from [Thirty hyperbolic limit cycles in a planar cubic family, revision a63e263](https://github.com/ivan-fr/hilbert16-cubic-30/tree/a63e2633418c02035706d9a0f8ac935db63f2857). The gradient checks here use the covers from that repository. The final perturbation estimates are specific to this quartic field.

ChatGPT assisted with the construction, calculations, software and writing. [MIT license for the software](LICENSE) · [Citation metadata](CITATION.cff)
