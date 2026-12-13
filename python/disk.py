"""Arb validation on the remote annulus. Run from the repository root."""
from flint import arb, ctx, fmpq
from pathlib import Path
from math import factorial, prod
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

N = 4096
ORDER = 52
UNIT = 10**72


def grid():
    p, k, g, d, *_, X, Y, T, C = map(arb, Path("data/params.txt").read_text().split())
    *v, h = map(arb, Path("data/remote.txt").read_text().split())
    assert len(v) == 10 and arb("5e-5") < h < arb("6e-5")
    ds = d.sqrt()
    # Antipodal symmetry applies to Taylor coefficients. The direct calculation
    # below nevertheless evaluates every individual quadrature node.
    for i in range(N):
        theta = arb.pi() * (2*i) / N
        s, c = theta.sin_cos()
        s3, c3 = (3*theta).sin_cos()
        s5, c5 = (5*theta).sin_cos()
        x, y = c/ds, s+p*c/ds
        q = (s*(y-k*x)-d*x*x)**2 + (g*x*s)**2
        D = X*x*x + Y*x*y + T*y*y
        P = v[0]*c + v[1]*s + v[2]*c3 + v[3]*s3 + v[4]*c5 + v[5]*s5
        B = v[6]*c + v[7]*s + v[8]*c3 + v[9]*s3
        yield q, D, P, B, h


def coefficients():
    # Lagrange inversion for the finite mean in y = X*/16.
    weights = [fmpq(prod(2+m+2*i for i in range(2*m)),
                     4**m*(4+2*m)*factorial(2*m)) for m in range(ORDER+1)]
    sums = [arb(0) for _ in weights]
    for q, D, P, B, h in grid():
        a = 16*h/(q*q*q.sqrt())
        sums[0] += D/q
        factor = a*P*(D*P/q+B)
        ratio = a*P*P
        for m in range(1, ORDER+1):
            sums[m] += factor
            factor *= ratio
    table = []
    for m, z in enumerate(sums):
        scaled = z * weights[m] * UNIT / N
        # The lower integer and its successor must strictly enclose the ball.
        b = int(scaled.mid().floor().unique_fmpz())
        assert b < scaled < b+1
        table.append(b)
    return table


def intervals(table):
    assert len(table) == ORDER+1
    assert 6*11**53*160*10**60 < 9*160**53*149 and 7**102-1 > 12*10**83
    assert 160*6 < 1000 and 30*14**4 > 100*10**4
    assert 15**4*100**5 < 80**4*30**5
    err = arb(0,"1e-59")
    # Translate by nested multiplication. Bound the slope of the translated
    # polynomial, then enclose the whole strip and the two boundary values.
    for j in range(1,11):
        a = []
        for n in reversed(table):
            c = arb(2*n+1, 1)/(2*UNIT)
            a = [c]+[v/16 for v in a]
            for i in range(len(a)-1):
                a[i] += j*a[i+1]
        r = arb("0.01")
        def value(y):
            z = arb(0)
            for coef in reversed(a):
                z = coef + y*z
            return z + err
        ball = arb(0,r)
        grad = arb(0)
        for i in range(ORDER,0,-1):
            grad = i*a[i]+ball*grad
        grad += 2*err
        sigma = (-1)**j
        assert sigma*grad > arb("1e-44")
        assert sigma*(value(ball)+(j+ball)*grad/2) > arb("1e-44")
        assert min(sigma*value(r),-sigma*value(-r)) > arb("1e-46")


def faces():
    ctx.prec = 4096
    points = list(grid())
    assert len(points) == N
    tolerance = arb(0,"1e-80")
    for j in range(1,11):
        for side in (-1,1):
            t = (points[0][-1]*(100*j+side)/100).sqrt()
            flux = arb(0)
            derivative = arb(0)
            for q,D,P,B,_ in points:
                a = t*P
                # Fixed point iteration in balls would lose width. Use Newton
                # only for the center and verify strict residuals on both faces.
                x = arb(1)
                for _ in range(12):
                    x = ((3*q*x**4-4*a*x**5+1)/(x**3*(4*q-5*a*x))).mid()
                r = x + arb(0, "1e-180")
                lo, hi = r.lower(), r.upper()
                assert lo > 0 and hi < arb("1.4") and 4*q-5*a*r > 0
                assert lo**4*(q-a*lo) < 1 < hi**4*(q-a*hi)
                flux += r**4*(D+t*r*B)
                derivative += (4*D+5*t*r*B)/(16*q-20*a*r)
            f = flux/(4*N)+tolerance
            v = derivative/N+tolerance
            assert side*(-1)**j*f > arb("1e-46") and (-1)**j*v > arb("1e-44")
            print(j, side, f.str(12), v.str(12), flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--faces"]:
        faces()
    else:
        ctx.prec = 512
        table = coefficients()
        intervals(table)
        for i,b in enumerate(table):
            print(i,b,b+1,sep="\t")
