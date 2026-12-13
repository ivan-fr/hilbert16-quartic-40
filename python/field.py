"""Reconstruct the field in QQ[x,y,s]/(s^2-d), then check one-form pullbacks."""
from fractions import Fraction
from pathlib import Path
from flint import fmpq, fmpq_mpoly_ctx

if not __debug__:
    raise RuntimeError("Enable assertions")


def rational(value):
    v = Fraction(value)
    return fmpq(v.numerator, v.denominator)


def rows(name):
    return [line.split() for line in Path("data", name).read_text().splitlines()]


x,y,s = fmpq_mpoly_ctx.get(("x","y","s")).gens()
p,k,g,d,u,v,b,L,N,X,Y,T,C = [rational(t) for t, in rows("params.txt")]
*coeff,h = [rational(t) for t, in rows("remote.txt")]
relation = s*s-d


def read_field(table):
    assert table[0] == ["component","i","j","a","b"]
    terms = {}
    for key,i,j,A,B in table[1:]:
        index = (key,int(i),int(j))
        assert index not in terms and key in ("dx","dy")
        assert min(index[1:])>=0 and 1<=sum(index[1:])<=4
        value = rational(A)+s*rational(B)
        assert not value.is_zero()
        terms[index] = value*x**int(i)*y**int(j)
    assert len(terms)==28
    return tuple(sum(z for (k,_,_),z in terms.items() if k==name) for name in ("dx","dy"))


def modes(a,z):
    re,im = a,z
    radius = a*a+z*z
    harmonics = []
    for m in range(1,6):
        if m%2:
            harmonics.append(coeff[m-1]*re+coeff[m]*im)
        if m==1:
            low = coeff[6]*re+coeff[7]*im
        if m==3:
            cubic = low*radius+coeff[8]*re+coeff[9]*im
        re,im = re*a-im*z, re*z+im*a
    return (harmonics[0]*radius+harmonics[1])*radius+harmonics[2], cubic


def check(field):
    names,values = zip(*rows("witness.tsv"))
    assert names == ("delta","eta","epsilon","d")
    delta,eta,eps,root2 = map(rational,values)
    assert (delta,eta,eps,root2)==(fmpq(1,10**240),0,fmpq(1,10**120),d)
    f,g0 = field
    D = X*x*x+Y*x*y+T*y*y
    _,b3 = modes(s*x,y-p*x)
    residual = f.derivative(0)+g0.derivative(1)-eps*(C+L*x+N*y+D+5*b3*delta/4)
    assert (residual % relation).is_zero()

    # Each tuple specifies w = (a,c), a positive multiplier of the pulled-back
    # form and the scaled Hamiltonian and radial coefficient written in the chart.
    def compare(a,c,factor,H,radial):
        F,G = f.compose(a,c,s),g0.compose(a,c,s)
        for i,area in enumerate((-y,x)):
            actual = (G*a.derivative(i)-F*c.derivative(i))*factor
            expected = H.derivative(i)-eps*radial*area
            assert ((actual-expected)%relation).is_zero()

    q = ((y-p*x)*(y-k*x)-d*x*x)**2+(g*x*(y-p*x))**2
    P,B = modes(s*x,y-p*x)
    for w in [fmpq(1),fmpq(1,10**18)]:
        H = w*w*(x*x-b*y*y)+w*(u*x**3+v*x*x*y+y**3)-q+delta*P/w
        R = (C*w*w)/2+w*(L*x+N*y)/3+(D+delta*B/w)/4
        compare(x/w,y/w,w**4,H,R)
    a = s*x/d
    c = y+p*a
    P,B = modes(x,y)
    H = P-((y*(c-k*a)-d*a*a)**2+(g*a*y)**2)
    H += delta*(u*a**3+v*a*a*c+c**3)+delta**2*(a*a-b*c*c)
    R = ((X*a*a+Y*a*c+T*c*c+B)/4+delta*(L*a+N*c)/3+delta**2*C/2)*s/d
    compare(a/delta,c/delta,delta**4,H,R)


if __name__ == "__main__":
    check(read_field(rows("field.tsv")))
    print("28 terms, divergence and all three polynomial pullbacks verified over Q(sqrt(d)).")
