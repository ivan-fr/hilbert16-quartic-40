# Directed dyadic arithmetic. The only analytic input is the strip estimate
# proved in the paper. No transcendental function or floating point is used.
include("decimal.jl")
const S = big(1) << (isdefined(@__MODULE__, :SERIES_BITS) ? SERIES_BITS : 384)
const N = 4096
struct Box
    lo::BigInt
    hi::BigInt
    function Box(a,b)
        @assert a <= b
        new(a,b)
    end
end
box(x) = Box(floor(BigInt,S*x),ceil(BigInt,S*x))
Base.:+(x::Box,y::Box) = Box(x.lo+y.lo,x.hi+y.hi)
Base.:-(x::Box,y::Box) = Box(x.lo-y.hi,x.hi-y.lo)
function Base.:*(x::Box,y::Box)
    z = (x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
    Box(fld(minimum(z),S),cld(maximum(z),S))
end
function Base.:/(x::Box,n::Int)
    @assert n > 0
    Box(fld(x.lo,n), cld(x.hi,n))
end
function root(x::Box)
    @assert x.lo >= 0
    Box(isqrt(x.lo*S),isqrt(x.hi*S)+1)
end
mag(x::Box) = max(abs(x.lo),abs(x.hi))
const UNIT = box(1)
const ZERO = box(0)

function sample(coeff)
    vals = decimal.(readlines("data/params.txt"))
    p,k,g,d = vals[1:4]
    X,Y,T = vals[10:12]
    ds = root(box(d))
    invroot = Box(fld(S^2,ds.hi),cld(S^2,ds.lo))
    a = box(p-k)*invroot
    q0 = box(((p-k)^2/d+g^2/d-4)/8)
    q1 = (ZERO-a)/2
    XX = (X+Y*p+T*p^2)/d
    D0,D1,D2 = box((XX+T)/2),box((XX-T)/2),box((Y+2*T*p)/2)*invroot
    @assert 1000*mag(q0)<216*S && 1000*mag(q1)<43*S
    @assert 102*sum(mag,(D0,D1,D2))<300*S
    @assert 104*sum(mag,coeff[1:6])<150*S && 102*sum(mag,coeff[7:10])<1900*S
    # Ten halvings from pi/2. Advance around the circle by rotation.
    u = ZERO
    for _ in 1:10
        u = root((UNIT+u)/2)
    end
    v = root(UNIT-u*u)
    c,s = UNIT,ZERO
    out = NTuple{4,Box}[]
    for _ in 1:N
        c2,s2 = c*c-s*s, c*s+s*c
        c3,s3 = c*c2-s*s2, c*s2+s*c2
        c4,s4 = c2*c2-s2*s2, c2*s2+s2*c2
        c5,s5 = c*c4-s*s4, c*s4+s*c4
        q = UNIT + q0*(UNIT-c4) + q1*s4
        D = D0 + D1*c2 + D2*s2
        w = (c,s,c3,s3,c5,s5)
        P = sum(coeff[i]*w[i] for i in 1:6)
        B = sum(coeff[i+6]*w[i] for i in 1:4)
        push!(out,(q,D,P,B))
        c,s = u*c-v*s, v*c+u*s
    end
    @assert c.lo <= S <= c.hi && s.lo <= 0 <= s.hi
    out
end

const RIGHT = S^6
function radius(q::Box,a::Box)
    # Locate a root by integer bisection on one corner of the box.
    l,u = big(0),2*S
    for _ in 1:236
        m = (l+u)>>1
        if m^4*(q.lo*S-m*a.hi) < RIGHT
            l = m
        else
            u = m
        end
    end
    pad = S>>224
    l -= pad
    u += pad
    # Certify both signs against the whole box, independent of the search.
    @assert 0 < l < u && 5*u < 7*S
    @assert l^4*(q.hi*S-l*a.lo) < RIGHT < u^4*(q.lo*S-u*a.hi)
    Box(l,u)
end

function main()
    v = box.(decimal.(readlines("data/remote.txt")))
    @assert length(v)==11 && 0<v[11].lo && 21*v[11].hi*10000 < 18*S
    grid = sample(v)
    table = readlines("data/bounds.tsv")
    @assert length(table)==11 && N>204*20 && big(7)^102-1 > 8*big(10)^83
    for j in 0:10
        t = root((v[11]*box(2*j+1))/2)
        total = ZERO
        for (q,D,P,B) in grid
            r = radius(q,t*P)
            r2 = r*r
            total = total+(D+t*r*B)*(r2*r2)
        end
        integral = total/(4*N)
        error = cld(S,big(10)^83)
        lower = fld((integral.lo-error)*big(10)^58,S)
        upper = cld((integral.hi+error)*big(10)^58,S)
        @assert [j,lower,upper] == parse.(BigInt,split(table[j+1]))
        @assert iseven(j) ? lower>10^15 : upper < -10^15
        println(j,"\t",lower,"\t",upper)
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    main()
end
