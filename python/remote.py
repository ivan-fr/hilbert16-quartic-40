"""Interval quadrature of the remote disk flux. Run from the repository root."""
from pathlib import Path
from mpmath import iv, mp

if not __debug__:
    raise RuntimeError("Enable assertions")
mp.dps = 115
iv.prec = 460
R = iv.mpf
N = 4096


def read(name):
    return [R(v) for v in Path("data", name).read_text().split()]


def nodes(params, coeff):
    p, k, g, d, _, _, _, _, _, X, Y, T, _ = params
    *a, h = coeff
    assert len(a) == 10 and 0 < h and 21*h/2 < R("0.03")**2
    root = iv.sqrt(d)
    shift = (p-k)/root
    # Analytic strip estimates used for the infinite Fourier tail.
    assert abs((shift**2 + g**2/d - 4)/8) < R(".216")
    assert abs(shift/2) < R(".043")
    assert 104*sum(map(abs, a[:6])) < 150
    assert 102*sum(map(abs, a[6:])) < 1900
    xx = (X+p*Y+p*p*T)/d
    assert 102*(abs(xx+T)+abs(xx-T)+abs((Y+2*T*p)/root)) < 600
    for i in range(N):
        theta = 2*i*iv.pi/N
        c, s = iv.cos(theta), iv.sin(theta)
        x, y = c/root, s+p*c/root
        q = ((y-p*x)*(y-k*x)-d*x*x)**2 + (g*x*(y-p*x))**2
        density = X*x*x + Y*x*y + T*y*y
        basis = [c,s,iv.cos(3*theta),iv.sin(3*theta),iv.cos(5*theta),iv.sin(5*theta)]
        P = sum(u*v for u,v in zip(a[:6],basis,strict=True))
        B = sum(u*v for u,v in zip(a[6:],basis[:4],strict=True))
        yield q, density, P, B


def radius(q, a):
    """The scalar iterate only locates a box. Certify the faces independently."""
    x = mp.one
    Q, A = mp.mpf(q.mid), mp.mpf(a.mid)
    for _ in range(9):
        x -= (x**4*(Q-A*x)-1)/(x**3*(4*Q-5*A*x))
    # The decimal string is itself enclosed before adding the radius.
    center = R(mp.nstr(x, 101))
    z = center + R(["-1e-88","1e-88"])
    assert 0 < z and z < R("1.4") and 4*q-5*z*a > 0
    assert z.a**4*(q-z.a*a) < 1 and z.b**4*(q-z.b*a) > 1
    return z


def check_row(j, enclosure, row):
    index, lo, hi = row
    assert j == index and hi == lo+1
    assert (lo > 10**15 if j%2 == 0 else hi < -10**15)
    assert lo < enclosure*10**58 and enclosure*10**58 < hi


def main():
    coeff = read("remote.txt")
    grid = list(nodes(read("params.txt"), coeff))
    assert len(grid) == N
    bounds = [tuple(map(int, row.split())) for row in Path("data/bounds.tsv").read_text().splitlines()]
    assert len(bounds) == 11
    # exp(4096/20) > exp(2)^102 > 7^102, by the exponential series.
    assert 4096 > 20*204 and 7**102-1 > 8*10**83
    for j,row in enumerate(bounds):
        t = iv.sqrt((2*j+1)*coeff[-1]/2)
        acc = R(0)
        for q,D,P,B in grid:
            r = radius(q,t*P)
            acc += r**4*(D+t*r*B)
        value = acc/(4*N) + R(["-1e-83","1e-83"])
        check_row(j, value, row)
        print(j, iv.nstr(value, 30), flush=True)


if __name__ == "__main__":
    main()
