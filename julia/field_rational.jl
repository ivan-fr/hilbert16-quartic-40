# Independent exact rational interpolation over Q (zero sqrt(d)) on a 5x5 grid,
# plus exact verification of |r_d^2 - d| < 10^-220 and rational perturbation budgets.
include("decimal.jl")

function frac_q(t)
    a = split(t, '/')
    @assert 1 <= length(a) <= 2
    parse(BigInt, a[1]) // (length(a) == 1 ? big(1) : parse(BigInt, a[2]))
end

function verify_rational_field()
    p, k, g, d, u, v, b, L, N, X, Y, T, C = decimal.(readlines("data/params.txt"))
    A = decimal.(readlines("data/remote.txt"))
    witness = split.(readlines("data/witness.tsv"))
    @assert first.(witness) == ["delta", "eta", "epsilon", "d"]
    δ, η, ε, rad = decimal.(last.(witness))
    @assert (δ, η, ε, rad) == (decimal("1e-240"), 0, decimal("1e-120"), d)

    r_d = decimal(strip(read("data/sqrt_d_rat.txt", String)))
    @assert 1 // 5 < r_d < 1 // 4
    @assert 4 // 100 < d < 1
    @assert 0 < d - r_d^2 < decimal("1e-220")

    rows = split.(readlines("data/field-rational.tsv")[2:end])
    poly = Dict((n, parse(Int, i), parse(Int, j)) => frac_q(val) for (n, i, j, val) in rows)
    @assert length(rows) == length(poly) == 28
    @assert all(n in ("dx", "dy") && min(i, j) >= 0 && 1 <= i + j <= 4 for (n, i, j) in keys(poly))
    @assert all(!iszero, values(poly))
    @assert count(((n, i, j),) -> i + j == 4, keys(poly)) == 10

    function calc(x, y)
        z1 = r_d * x
        z2 = y - p * x
        t = z1^2
        norm = t + z2^2
        c1 = z1
        s1 = z2
        c3 = z1 * (t - 3 * z2^2)
        s3 = z2 * (3 * t - z2^2)
        c5 = z1 * (t^2 - 10 * t * z2^2 + 5 * z2^4)
        s5 = z2 * (5 * t^2 - 10 * t * z2^2 + z2^4)
        P = norm^2 * (A[1] * c1 + A[2] * s1) + norm * (A[3] * c3 + A[4] * s3) + A[5] * c5 + A[6] * s5
        B = norm * (A[7] * c1 + A[8] * s1) + A[9] * c3 + A[10] * s3
        H = x^2 - b * y^2 + u * x^3 + v * x^2 * y + y^3 - (z2 * (y - k * x) - d * x^2)^2 - (g * x * z2)^2
        D = X * x^2 + Y * x * y + T * y^2
        linear = L * x + N * y
        return H + δ * P, ε * ((C + η) / 2 + linear / 3 + D / 4 + δ * B / 4),
               ε * (C + η + linear + D + 5 * δ * B / 4)
    end

    stencil = [-137, 300, -300, 200, -75, 12]
    for m in 0:5
        @assert sum(stencil[i + 1] * i^m for i in 0:5) == (m == 1 ? 60 : 0)
    end
    for x in 0:4, y in 0:4
        grad(a, c) = sum(stencil[i + 1] * first(calc(x + a * i, y + c * i)) for i in 0:5) // 60
        _, psi, divergence = calc(x, y)
        value(name) = sum(val * x^i * y^j for ((n, i, j), val) in poly if n == name)
        @assert value("dx") == x * psi - grad(0, 1)
        @assert value("dy") == y * psi + grad(1, 0)
        div = sum(val * (n == "dx" ? i * x^max(0, i - 1) * y^j : j * x^i * y^max(0, j - 1)) for ((n, i, j), val) in poly)
        @assert div == divergence
    end

    # Remote rational-approximation budgets (|tau| < 13 * 10^-220)
    ten(n) = (big(10) // 1)^n
    tau = 13 * ten(-220)
    @assert 10 * (12 * δ + δ^2) + (6^5 * δ + 288 * δ^2) / ε + (4000 / ε + 2) * tau < ten(-80)
    @assert 5 * (36 * δ + δ^2) + 15 * tau < ten(-80)
    println("Exact rational quartic witness (28 terms over Q), divergence on 5x5 grid, and rational budgets verified.")
end

abspath(PROGRAM_FILE) == (@__FILE__) && verify_rational_field()
