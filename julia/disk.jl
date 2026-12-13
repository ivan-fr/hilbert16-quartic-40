# Independent dyadic check for the degree-52 expansion in X*/16.
const SERIES_BITS = 768
include("remote.jl")
const order = 52
const scale72 = big(10)^72
function series()
    v = box.(decimal.(readlines("data/remote.txt")))
    h = v[end]
    @assert 5*S < 100000*h.lo && 100000*h.hi < 6*S
    factors = [prod(big(m+2+2*i) for i in 0:2*m-1) //
               (big(4)^m*(4+2*m)*factorial(big(2*m))) for m in 1:order]
    ratio = box.(factors[2:end] ./ factors[1:end-1])
    out = fill(ZERO,order+1)
    first = box(factors[1])
    for (q,D,P,B) in sample(v)
        @assert q.lo > 0
        inv = Box(fld(S^2,q.hi),cld(S^2,q.lo))
        a = inv*D
        z = box(16)*h*inv*inv*root(inv)
        out[1] += a/4
        term = first*z*P*(a*P+B)
        update = P*P*z
        for k in 1:order
            out[k+1] += term
            if k < order
                term = term*ratio[k]*update
            end
        end
    end
    return [c/N for c in out]
end

function certify(coeff)
    @assert length(coeff)==order+1
    @assert big(7)^102-1 > 12*big(10)^83
    @assert 6*big(11)^53*160*big(10)^60 < 9*big(160)^53*149
    # Cauchy tail, contraction on the enlarged disk, and modulus bound.
    @assert 30*14^4>100*10^4 && big(15)^4*100^5 < big(80)^4*30^5
    @assert 14^4*(3000+100*14*19÷10)<24*10^4*1000
    err=cld(S,big(10)^59)
    for j in 1:10
        # Coefficients in z=100*(X*-j) by the binomial theorem.
        b = [sum(coeff[k+1]*box((binomial(big(k),r)*big(j)^(k-r)) //
             (big(16)^k * big(100)^r)) for k in r:order) for r in 0:order]
        a = iseven(j) ? b : map(t->ZERO-t,b)
        slope = 100*(a[2].lo - sum(i*mag(a[i+1]) for i in 2:order))-2*err
        size = sum(mag,a)+err
        @assert slope*big(10)^44>S
        @assert ((100*j-1)*slope-200*size)*big(10)^44>200*S
        for u in (-1,1)
            value = sum((u^(i+1)==1 ? a[i+1].lo : -a[i+1].hi) for i in 0:order)
            @assert (value-err)*big(10)^46>S
        end
    end
end

function verify_series()
    coeff=series()
    certify(coeff)
    for (m,t) in enumerate(coeff)
        lo=fld(t.lo*scale72,S)
        hi=cld(t.hi*scale72,S)
        @assert hi==lo+1 && lo*S < t.lo*scale72 && t.hi*scale72 < hi*S
        println(m-1,"\t",lo,"\t",hi)
    end
end
verify_series()
