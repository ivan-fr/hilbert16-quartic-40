# Exact rational interpolation at 25 points determines each degree-four component.
# Work with coefficient pairs in the basis (1,sqrt(d)).
include("decimal.jl")
function frac(t)
    a = split(t,'/')
    @assert 1<=length(a)<=2
    parse(BigInt,a[1])//(length(a)==1 ? big(1) : parse(BigInt,a[2]))
end
function verify_field()
    p,k,g,d,u,v,b,L,N,X,Y,T,C = decimal.(readlines("data/params.txt"))
    A = decimal.(readlines("data/remote.txt"))
    witness = split.(readlines("data/witness.tsv"))
    @assert first.(witness)==["delta","eta","epsilon","d"]
    δ,η,ε,rad = decimal.(last.(witness))
    @assert (δ,η,ε,rad)==(decimal("1e-240"),0,decimal("1e-120"),d)
    rows = split.(readlines("data/field.tsv")[2:end])
    poly = Dict((n,parse(Int,i),parse(Int,j))=>[frac(a),frac(b)] for (n,i,j,a,b) in rows)
    @assert length(rows)==length(poly)==28
    @assert all(n in ("dx","dy") && min(i,j)>=0 && 1<=i+j<=4 for (n,i,j) in keys(poly))
    function calc(x,y)
        z=y-p*x
        t=d*x^2
        norm=t+z^2
        c1=[0,x]
        s1=[z,0]
        c3=[0,x*(t-3*z^2)]
        s3=[z*(3*t-z^2),0]
        c5=[0,x*(t^2-10*t*z^2+5*z^4)]
        s5=[z*(5*t^2-10*t*z^2+z^4),0]
        P=norm^2*(A[1]*c1+A[2]*s1)+norm*(A[3]*c3+A[4]*s3)+A[5]*c5+A[6]*s5
        B=norm*(A[7]*c1+A[8]*s1)+A[9]*c3+A[10]*s3
        H=x^2-b*y^2+u*x^3+v*x^2*y+y^3-(z*(y-k*x)-t)^2-(g*x*z)^2
        D=X*x^2+Y*x*y+T*y^2
        linear=L*x+N*y
        return [H,0]+δ*P, ε*([(C+η)/2+linear/3+D/4,0]+δ*B/4),
               ε*([C+η+linear+D,0]+5*δ*B/4)
    end
    stencil=[-137,300,-300,200,-75,12]
    for m in 0:5
        @assert sum(stencil[i+1]*i^m for i in 0:5)==(m==1 ? 60 : 0)
    end
    for x in 0:4, y in 0:4
        grad(a,b) = sum(stencil[i+1]*first(calc(x+a*i,y+b*i)) for i in 0:5) .// 60
        _,psi,divergence = calc(x,y)
        value(name) = sum(z*x^i*y^j for ((n,i,j),z) in poly if n==name)
        @assert value("dx")==x*psi-grad(0,1)
        @assert value("dy")==y*psi+grad(1,0)
        div = sum(z*(n=="dx" ? i*x^max(0,i-1)*y^j : j*x^i*y^max(0,j-1)) for ((n,i,j),z) in poly)
        @assert div==divergence
    end
    println("Both quartic components and divergence agree on the full interpolation grid.")
end
abspath(PROGRAM_FILE) == (@__FILE__) && verify_field()
