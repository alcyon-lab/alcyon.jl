# Numerical approximation of the roots of univariate polynomials. Part of
# alcyon.Algebra.Polynomials.
# Authors and origin: the PTOPO port (Julia port, 2026, of Christina Katsamaki's Maple package
# PTOPO, https://github.com/zafeirakopoulos/PTOPO; the Maple code used fsolve(..., complex), the
# Aberth-Ehrlich iteration was written for the port): _complex_roots of
# packages/Geometry/Curves/ParametricCurves.jl, moved here in the reorganization by concept as
# complex_roots (nothing in it is about curves; RootIsolation is exact real isolation, so this
# numerical solver is a file of Polynomials, loaded in the first stage).

# from packages/Geometry/Curves/ParametricCurves.jl (_complex_roots; the PTOPO port)
"""
    complex_roots(u; prec = 256, maxiter = 2000) -> Vector{Complex{BigFloat}}

Approximations of all complex roots of the univariate polynomial `u` (with multiplicity, `degree(u)`
of them; none for a constant) by the Aberth-Ehrlich iteration in `BigFloat` of `prec` bits,
starting on a circle of radius `1 + max |c_i / c_n|`, at most `maxiter` sweeps (it stops when
the largest correction is below `2^(20 - prec)`). Numerical: the roots of a polynomial with
multiple roots converge slowly; use `squarefree_part` first. (The exact real roots are given
by `alcyon.Algebra.Polynomials.RootIsolation`.)
"""
function complex_roots(u::UnivariatePolynomial; prec::Int = 256, maxiter::Int = 2000)
    p = coefficients(u)      # dense ascending coefficients (consolidation step 2)
    n = degree(u)
    n <= 0 && return Complex{BigFloat}[]
    setprecision(BigFloat, prec) do
        a = [Complex{BigFloat}(BigFloat(x)) for x in p] ./ BigFloat(p[end])
        R = 1 + maximum(abs.(a[1:end-1]))
        z = [R * cis(2 * BigFloat(pi) * (k + BigFloat(1) / 4) / n) for k in 0:n-1]
        f(x) = foldr((cc, acc) -> acc * x + cc, a)
        df(x) = foldr((k, acc) -> acc * x + k * a[k+1], 1:n; init = zero(Complex{BigFloat}))
        tol = BigFloat(2)^(-prec + 20)
        for _ in 1:maxiter                       # Aberth-Ehrlich iteration
            maxcorr = zero(BigFloat)
            for i in 1:n
                ratio = f(z[i]) / df(z[i])
                s = sum((1 / (z[i] - z[j]) for j in 1:n if j != i); init = zero(Complex{BigFloat}))
                w = ratio / (1 - ratio * s)
                z[i] -= w
                maxcorr = max(maxcorr, abs(w))
            end
            maxcorr < tol && break
        end
        z
    end
end
