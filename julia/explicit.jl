include("field.jl")
function check_limits()
    δ,η,ε,d = decimal.(last.(split.(readlines("data/witness.tsv"))))
    h=decimal(last(readlines("data/remote.txt")))
    ten(n) = (big(10)//1)^n
    @assert η==0 && 0<ε && 0<δ && d>4*ten(-2)
    @assert 5*ten(-5)<h<6*ten(-5)
    @assert 3*101*ten(18)*δ<ten(-219)<1//200
    @assert 2*(12*29*100+360+4)*ten(12)<ten(17)
    @assert 2*(12*29*101^2+36*101+4)*ten(8)<ten(17)
    @assert 44*ten(-20)*ten(17)<1 && 500*5*202<ten(6)
    @assert δ*ten(18)*(20*3^5/ε+38*3^3)*101^4<ten(-80)
    @assert δ*ten(18)*38*3^3*(101^3+6*101^2)<ten(-80)
    @assert 130*δ+(6^5+288)*δ/ε<ten(-80)
    @assert 185*δ<ten(-80)
    @assert 98*h*16/2500 > 1//40000 && 1002*h/100<9*ten(-4)
    @assert 4*510-5*42*3÷2>1000 && 200^3<ten(7) && 21*200*ten(7)<ten(11)
    @assert h^2/100>ten(-12) && h^2*99^2/10000>ten(-9)
    @assert 2*ten(16)<ten(17) && 2*ten(16)*(ten(8)+ten(19))<ten(36)
    travel=4*ten(16)*ε
    @assert travel<ten(-24) && 2*ε*ten(18)<1
    disp=2*ten(-74)+travel*ten(23)
    err=2*ten(-66)+travel*ten(42)+2*ε*ten(41)
    @assert disp<ten(-73) && err<ten(-60) && ε*(ten(-44)-err)>2000*ten(-168)
    h
end

function report()
    h=check_limits()
    labels=split.(readlines(only(ARGS)))
    rows=split.(readlines("data/strips.tsv")[2:end])
    centers=split.(readlines("data/centers.tsv"))
    @assert length(rows)==40 && length(labels)==length(centers)==30
    @assert count(r->r[5]=="repelling",rows)==20
    for (i,(idx,f,a,b,s)) in enumerate(rows)
        @assert parse(Int,idx)==i && frac(a)<frac(b)
        if i<=30
            _,n,e,r=centers[i]
            @assert f==n && labels[i]==[idx,f,s]
            m=f=="Far" ? big(10)^72 : 1
            @assert frac(a)+frac(b)==2*m*decimal(e)
            @assert frac(b)-frac(a)==4*m*decimal(r)
        else
            j=i-30
            @assert f=="Remote" && s==(isodd(j) ? "attracting" : "repelling")
            @assert frac(a)==-(h*(50*j+1)/50)^2 && frac(b)==-(h*(50*j-1)/50)^2
        end
    end
    println("i\tj\treason")
    for i in 1:39,j in i+1:40
        if i<=30<j
            label="spatial"
        else
            @assert frac(rows[i][4])<frac(rows[j][3]) || frac(rows[j][4])<frac(rows[i][3])
            label="energy"
        end
        println(i,"\t",j,"\t",label)
    end
end
report()
