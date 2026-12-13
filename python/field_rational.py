"""Exact verification of the purely rational quartic witness over QQ[x, y]."""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


def rows(name):
    return [line.split() for line in Path("data", name).read_text().splitlines()]


def padd(a, b, sign=1):
    out = defaultdict(Q, a)
    for key, val in b.items():
        out[key] += sign * val
        if out[key] == 0:
            del out[key]
    return dict(out)


def pmul(a, b):
    out = defaultdict(Q)
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            out[(i1 + i2, j1 + j2)] += v1 * v2
    return {key: val for key, val in out.items() if val != 0}


def pscale(a, c):
    return {} if c == 0 else {key: val * c for key, val in a.items()}


def pdx(a):
    return {(i - 1, j): val * i for (i, j), val in a.items() if i > 0}


def pdy(a):
    return {(i, j - 1): val * j for (i, j), val in a.items() if j > 0}


def read_rational_field(table):
    assert table[0] == ["component", "i", "j", "value"]
    terms = {}
    for comp, i_s, j_s, v_s in table[1:]:
        i, j = int(i_s), int(j_s)
        idx = (comp, i, j)
        assert idx not in terms and comp in ("dx", "dy")
        assert i >= 0 and j >= 0 and 1 <= i + j <= 4
        val = Q(v_s)
        assert val != 0
        terms[idx] = val
    assert len(terms) == 28
    assert sum(1 for (_, i, j) in terms if i + j == 4) == 10
    dx = {(i, j): val for (c, i, j), val in terms.items() if c == "dx"}
    dy = {(i, j): val for (c, i, j), val in terms.items() if c == "dy"}
    return dx, dy


def check_rational(field_pair, r_str=None):
    p, k, g, d, u, v, b, L, N, X, Y, T, C = [Q(t) for t, in rows("params.txt")]
    *A, _ = [Q(t) for t, in rows("remote.txt")]
    witness = dict(rows("witness.tsv"))
    delta, eta, eps, root2 = (Q(witness[k_]) for k_ in ("delta", "eta", "epsilon", "d"))
    assert (delta, eta, eps, root2) == (Q(1, 10**240), 0, Q(1, 10**120), d)

    if r_str is None:
        r_str = Path("data/sqrt_d_rat.txt").read_text().strip()
    r_d = Q(r_str)
    # Certify 1/5 < r_d < 1/4 < 1 and 0 < d - r_d^2 < 10^-220.
    assert Q(1, 5) < r_d < Q(1, 4)
    assert Q(4, 100) < d < 1
    assert 0 < d - r_d * r_d < Q(1, 10**220)

    # Exact polynomial reconstruction over Q[x, y] using U_r(x, y) = (r_d x, y - p x).
    px, py = {(1, 0): Q(1)}, {(0, 1): Q(1)}
    z1 = {(1, 0): r_d}
    z2 = padd(py, pscale(px, -p))
    r2 = padd(pmul(z1, z1), pmul(z2, z2))

    re, im = z1, z2
    h_p = []
    low = B3 = None
    for m in range(1, 6):
        if m % 2 == 1:
            h_p.append(padd(pscale(re, A[m - 1]), pscale(im, A[m])))
        if m == 1:
            low = padd(pscale(re, A[6]), pscale(im, A[7]))
        if m == 3:
            B3 = padd(pmul(low, r2), padd(pscale(re, A[8]), pscale(im, A[9])))
        re, im = padd(pmul(re, z1), pmul(im, z2), -1), padd(pmul(re, z2), pmul(im, z1), 1)
    P5 = padd(pmul(padd(pmul(h_p[0], r2), h_p[1]), r2), h_p[2])
    assert B3 and any(i + j == 3 for (i, j) in B3)

    q_in = padd(pmul(z2, padd(py, pscale(px, -k))), {(2, 0): -d})
    H = padd(
        {(2, 0): Q(1), (0, 2): -b, (3, 0): u, (2, 1): v, (0, 3): Q(1)},
        padd(pmul(q_in, q_in), pscale(pmul(pmul(px, px), pmul(z2, z2)), g * g)),
        -1,
    )
    K = padd(H, pscale(P5, delta))
    Psi = padd(
        {(0, 0): C / 2, (1, 0): L / 3, (0, 1): N / 3, (2, 0): X / 4, (1, 1): Y / 4, (0, 2): T / 4},
        pscale(B3, delta / 4),
    )
    exp_dx = padd(pscale(pdy(K), -1), pscale(pmul(px, Psi), eps))
    exp_dy = padd(pdx(K), pscale(pmul(py, Psi), eps))

    dx, dy = field_pair
    assert dx == exp_dx and dy == exp_dy
    div = padd(pdx(dx), pdy(dy))
    exp_div = pscale(
        padd(
            {(0, 0): C, (1, 0): L, (0, 1): N, (2, 0): X, (1, 1): Y, (0, 2): T},
            pscale(B3, Q(5, 4) * delta),
        ),
        eps,
    )
    assert div == exp_div

    # Verify rational-approximation perturbation budgets on Remote scale:
    # |tau| = |r_d / sqrt(d) - 1| = |r_d^2 - d| / (sqrt(d)*(r_d + sqrt(d))) < (25/2)*10^-220 < 13*10^-220.
    tau = Q(13, 10**220)
    extra_form = (4000 / eps + 2) * tau
    extra_dens = 15 * tau
    assert 10 * (12 * delta + delta**2) + (6**5 * delta + 288 * delta**2) / eps + extra_form < Q("1e-80")
    assert 5 * (36 * delta + delta**2) + extra_dens < Q("1e-80")


if __name__ == "__main__":
    check_rational(read_rational_field(rows("field-rational.tsv")))
    print("28 exact rational coefficients over Q, degree 4, divergence, and rational-perturbation budgets verified.")
