# Ben-Or/Tiwari Sparse Polynomial Interpolation — runnable examples
#
# The algorithm recovers a t-sparse multivariate polynomial f(x1,...,xn) from
# 2t evaluations at geometric sequences (p1^k, p2^k, ...) where p1,p2,... are
# distinct primes. Finding the sparsity t reduces to a linear-recurrence problem
# solved by Berlekamp-Massey.
#
# Run with: julia example.jl

include("BenorTiwariVol2.jl")

using Nemo
using Primes

R, (x, y, z) = polynomial_ring(Nemo.ZZ, [:x, :y, :z])

# A[j] = j-th prime; evaluation point at step k is (A[1]^k, A[2]^k, A[3]^k).
# Must be global so benortiwari (in BenorTiwariVol2.jl) can access it.
A = [nextprime(1, i) for i in 1:length(gens(R))]   # [2, 3, 5]

function sample(f, t)
    U = [A[j]^k for k in 0:2t-1, j in 1:length(gens(R))]
    [Nemo.ZZ(evaluate(f, U[k, :])) for k in 1:2t]
end

function run_example(label, f, t; method="BMK")
    println("─" ^ 55)
    println(label)
    println("  f        = ", f)
    println("  t (terms)= ", t, "   method = ", method)
    vals = sample(f, t)
    println("  values   = ", vals)
    result = benortiwari(vals, gens(R), t, method)
    println("  recovered= ", result)
    println("  correct? ", result == f)
    println()
end

run_example("Example 1 — single variable, 1 term",
    7*x^5, 1)

run_example("Example 2 — two variables, 2 terms",
    3*x^2*y + 5*z, 2)

run_example("Example 3 — constant plus mixed terms, 3 terms",
    x^3*z + 4*y^2 + 9, 3)

run_example("Example 4 — the benchmark polynomial from test.jl, 4 terms",
    256*x^14 + x*y + 25*z + 31, 4)
