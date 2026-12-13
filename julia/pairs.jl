# Exact rational Bernstein interpolation along the separating rectangle.
using LinearAlgebra
include("decimal.jl")

function boundary()
    p,k,g,d,u,v,b = decimal.(readlines("data/params.txt")[1:7])
    H(x,y) = x^2-b*y^2+u*x^3+v*x^2*y+y^3-
             ((y-p*x)*(y-k*x)-d*x^2)^2-(g*x*(y-p*x))^2
    nodes = [big(i)//4 for i in 0:4]
    basis = [binomial(4,j)*t^j*(1-t)^(4-j) for t in nodes, j in 0:4]
    # Endpoints in hundredths. Split the base at the origin.
    for (x,y,X,Y) in [(-4,0,-4,12),(4,0,4,12),(-4,12,4,12),(-4,0,0,0),(0,0,4,0)]
        values = [H((x+(X-x)*t)/100,(y+(Y-y)*t)/100) for t in nodes]
        coeff = basis \ values
        @assert basis*coeff == values && all(>=(0),coeff)
    end
    @assert 0 < 5 < 7 < 12 < 85 < 150
end

function report()
    boundary()
    levels = split.(readlines("data/levels.tsv"))
    @assert length(levels) == 35
    families = ["Pocket","Outer","Merged","Cap","Far"]
    @assert first.(levels) == repeat_families(families)
    bands = [(f,decimal(h),decimal(k)) for ((f,h,s),(g,k,t)) in
             zip(levels,levels[2:end]) if f==g]
    @assert length(bands)==30 && all(a->a[2]<a[3],bands)
    h = decimal(last(readlines("data/remote.txt")))
    @assert h > 0
    append!(bands, [("Remote",h*(2*i+1)/2,h*(2*i+3)/2) for i in 0:9])
    tally = zeros(Int,4)
    for i in 1:39, j in i+1:40
        f,l,r = bands[i]
        g,s,t = bands[j]
        if (f=="Remote") != (g=="Remote")
            code = 4
        elseif r<s || t<l
            code = 1
        elseif r==s || t==l
            code = 2
        else
            @assert f=="Pocket" && g=="Outer" && r<0 && t<0
            code = 3
        end
        tally[code] += 1
        println(i,",",j,",",("gap","touch","rectangle","scale")[code])
    end
    @assert tally == [417,53,10,300]
end

repeat_families(names) = [f for (f,n) in zip(names,[11,13,6,3,2]) for _ in 1:n]
report()
