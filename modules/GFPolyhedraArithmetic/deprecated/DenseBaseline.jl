using Nemo
using AbstractAlgebra

# Dense multivariate interpolation baseline, using the univariate
# `interpolate` provided by AbstractAlgebra.jl (Oscar.jl re-exports the
# same function unchanged -- it does not implement its own interpolation
# algorithm). A multivariate polynomial with per-variable degree bounds
# `degbounds` is recovered via a Kronecker substitution x_i = z^{B_i} into
# a single new variable z, followed by dense Lagrange interpolation of the
# resulting univariate polynomial. This needs prod(degbounds .+ 1) points,
# regardless of how many monomials are actually present -- unlike the
# sparse Ben-Or/Tiwari-style method in Code/Functions.jl, which only needs
# O(number of monomials) points.

function dense_interpolate(blackbox, nvars::Int, degbounds::Vector{Int})
    B = ones(BigInt, nvars)
    for i in 2:nvars
        B[i] = B[i-1] * (degbounds[i-1] + 1)
    end
    totaldeg = sum(degbounds[i] * B[i] for i in 1:nvars)
    S, _ = polynomial_ring(Nemo.QQ, :z)
    # start at k=1 (not 0) so blackboxes with poles/negative exponents at the
    # origin (e.g. a Brion sum of vertex tangent cones) can still be used
    ks = 1:(totaldeg+1)
    xs = [Nemo.QQ(k) for k in ks]
    ys = [blackbox([Nemo.QQ(k)^B[i] for i in 1:nvars]) for k in ks]
    g = AbstractAlgebra.interpolate(S, xs, ys)

    exponents = Vector{Vector{Int}}()
    coeffs = Vector{Any}()
    for e in 0:degree(g)
        c = coeff(g, e)
        if !iszero(c)
            rem = e
            expo = zeros(Int, nvars)
            for i in nvars:-1:1
                expo[i] = div(rem, B[i])
                rem = mod(rem, B[i])
            end
            push!(exponents, expo)
            push!(coeffs, c)
        end
    end
    return (; exponents, coeffs, npoints=length(xs))
end
