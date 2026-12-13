"""Generate the separation report from the actual enlarged energy strips."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(path):
    return [s.split() for s in Path(path).read_text().splitlines()]


def budgets(delta, eta, eps):
    assert delta > 0 and eps > 0 and eta == 0
    p,k,g,d,u,v,b,*other = (Q(z) for z, in read("data/params.txt"))
    *angular,h = (Q(z) for z, in read("data/remote.txt"))
    assert Q(".04")<d<1 and max(map(abs,[p,k,g,b,*other]))<1
    assert abs(u)<2 and abs(v)<3
    assert sum(map(abs,angular[:6]))<2 and sum(map(abs,angular[6:]))<19
    assert Q("5e-5")<h<Q("6e-5")
    # Seed collars. Lambda = 10^-18 gives the largest correction.
    assert 500*5*202<10**6
    for radius, inv in ((10,10**6),(101,10**4)):
        hessian = 2*(12*29*radius**2+36*radius+4)
        assert hessian*inv**2<10**17
    assert 4*Q("1.1e-19")*10**17 < 1
    p5,b3 = 2*3**5,19*3**3
    assert 2*6*101**3 < 10**9 and 6*101**2+24*101<10**7
    assert delta*10**18 * (10*p5/eps + 2*b3)*101**4 < Q("1e-80")
    assert delta*10**18 * 2*b3*(101**3+6*101**2) < Q("1e-80")
    # Remote polar chart and the two terms in its density.
    small,large = Q(".005"),Q(".042")
    assert 3*101*10**18*delta < Q("1e-219") < small
    assert Q(".8")**4*Q("1.5")*(1+large)<1
    assert Q(".8")**2*h*Q(".98") > small**2
    assert h*Q("10.02")*Q("1.4")**2 < large**2
    assert 4*Q(".51")-5*large*Q("1.5")>1 and 1/small**3<10**7
    assert Q("1.036")+large*Q("7.5")<2 and 3*large<1
    assert 18+30*large<20 and 21*10**7/small < 10**11
    assert 5*2*(108+2*19*2**3)*7 < 10**7
    assert 10*(12*delta+delta**2)+(6**5*delta+288*delta**2)/eps < Q("1e-80")
    assert 5*(36*delta+delta**2) < Q("1e-80")
    assert h*h*Q(".99")**2>Q("1e-9") and h*h/100>Q("1e-12")
    # Bounds propagate through the displacement and variational identities.
    period, jac, density = 10**6, 2*10**8, 10**8
    K, dK = 10**17, 10**36
    assert jac*density < K and jac*density*(10**8+10**19)<dK
    assert 2*eps*10**18<1
    travel = 4*period*10**10*eps
    assert travel<Q("1e-24")
    assert period*(2*Q("1e-80")+K*travel) < Q("1e-73")
    error = period*(jac*Q("1e-80")+dK*travel+2*eps*10**18*K)
    assert error < Q("1e-60")
    assert eps*(Q("1e-44")-error)>2000*Q("1e-168")
    return h


def classification(left,right):
    _,f,a,b,_ = left
    _,g,c,d,_ = right
    assert a < b and c < d
    if (f=="Remote") != (g=="Remote"):
        return "spatial"
    assert b<c or d<a, (left,right)
    return "energy"


def run(logfile):
    delta,eta,eps,d = (Q(v) for _,v in read("data/witness.tsv"))
    h = budgets(delta,eta,eps)
    levels = read("data/levels.tsv")
    expected = []
    for (idx,family,center,width),label in zip(read("data/centers.tsv"),read(logfile),strict=True):
        i = len(expected)+1
        e,r = Q(center),Q(width)
        factor = 10**72 if family=="Far" else 1
        lo,hi = (e-2*r)*factor,(e+2*r)*factor
        a,b = levels[int(idx):int(idx)+2]
        assert a[0]==b[0]==family and Q(a[1])<lo<hi<Q(b[1])
        mode = "attracting" if b[2]=="-1" else "repelling"
        assert label[:3]==[str(i),family,mode]
        expected.append([str(i),family,lo,hi,mode])
    assert len(expected)==30
    for j in range(1,11):
        lo,hi = (-h*h*Q(50*j+k,50)**2 for k in (1,-1))
        expected.append([str(30+j),"Remote",lo,hi,"attracting" if j%2 else "repelling"])
    assert Counter(row[4] for row in expected)=={"attracting":20,"repelling":20}
    assert [[str(x) for x in row] for row in expected]==read("data/strips.tsv")[1:]
    print("i","j","reason",sep="\t")
    for a,b in combinations(expected,2):
        print(a[0],b[0],classification(a,b),sep="\t")


if __name__=="__main__":
    run(sys.argv[1])
