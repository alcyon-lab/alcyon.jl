# Determinants of polynomial matrices: by fraction-free elimination (Bareiss) of a matrix of
# alcyon polynomials (`bareiss_det`), and by sparse interpolation (Ben-Or–Tiwari) of a matrix of
# Nemo / AbstractAlgebra polynomials (`sparse_determinant`: the determinant is a black box,
# evaluate the entries and take the determinant over QQ, interpolated with the Hankel-rank
# monomial count of sparse_interpolation.jl).
#
# Part of alcyon.Algebra.Polynomials (module file packages/Algebra/Polynomials/Polynomials.jl).
# Authors and origin:
#  - the SLV port (Julia port of the Maple library SLV; original author not recorded in its
#    source files), src/poly.jl: bareiss_det (in subresultants.jl from consolidation step 2
#    until the reorganization by concept, moved here).
#  - Betsani (git name; the email suggests Eugenia Betsani) and Zafeirakis Zafeirakopoulos,
#    GFPolyhedraArithmetic (https://github.com/zafeirakopoulos/GeneratingFunctionsOfPolyhedraArithmetic),
#    Code/MatrixBOT.jl ("BEN-OR TIWARI FOR DETERMINANT OF POLYNOMIAL MATRICES"; this file is
#    that one, moved with git mv in consolidation step 4 as sparse_determinants.jl, renamed
#    determinants.jl in the reorganization by concept). It was loaded as the submodule
#    alcyon.Geometry.GFPolyhedraArithmetic.MatrixBOT, because it redefined
#    number_of_monomials_rank, generating_monomials and generating_coefficients of
#    Code/Functions.jl with other meanings.
#  - Consolidation step 4 (2026): the redefined functions were renamed
#    (_matrix_number_of_monomials_rank, _matrix_generating_monomials; generating_coefficients
#    was identical to the one of sparse_interpolation.jl and is not repeated); the debugging
#    output is removed; `sparse_determinant` is new. Bugs fixed (they were recorded as
#    @test_broken):
#      * SymDet built `matrix(Nemo.QQ, m, m, Mat)` from a matrix of polynomials (which cannot
#        be converted to QQ) before evaluating it: the entries are now evaluated first (and a
#        vector of rows, as in Code/G4.jl, is accepted);
#      * generating_monomials used `nvars` before defining it: the number of variables is
#        passed.
#  - Reorganization by concept: _matrix_number_of_monomials_rank and
#    _matrix_generating_monomials were line-for-line copies of number_of_monomials_rank and
#    generating_monomials of sparse_interpolation.jl (with the black box called as
#    `f(data, vars, point)`); find_det calls those (the MatrixBOT alias keeps the old
#    signatures as adapters, packages/Combinatorics/compat.jl). benortiwari (Ben-Or–Tiwari
#    with a known number of terms; nothing about determinants) is in sparse_interpolation.jl.

using ...Citation: cite      # the papers implemented here, cited inside the functions

# ---------------------------------------------------------------------------------------------
# Fraction-free determinant (Bareiss) of a matrix of AbstractAlcyonPolynomials
# from packages/Algebra/Polynomials/subresultants.jl (bareiss_det; the SLV port, src/poly.jl),
# moved here in the reorganization by concept

"""    bareiss_det(M) -- determinant of a square matrix of polynomials (fraction free)"""
function bareiss_det(M::AbstractMatrix{<:AbstractAlcyonPolynomial})
    n = size(M, 1)
    n == 0 && return MultivariatePolynomial(1)
    A = Matrix{MultivariatePolynomial}(multivariate.(M))
    sgn = 1
    prev = one(A[1, 1])
    for k in 1:n-1
        if iszero(A[k, k])
            piv = findfirst(i -> !iszero(A[i, k]), k+1:n)
            piv === nothing && return zero(A[1, 1])
            piv += k
            A[k, :], A[piv, :] = A[piv, :], A[k, :]
            sgn = -sgn
        end
        for i in k+1:n, j in k+1:n
            A[i, j] = divide_exact(A[k, k] * A[i, j] - A[i, k] * A[k, j], prev)
        end
        prev = A[k, k]
    end
    return sgn == 1 ? A[n, n] : -A[n, n]
end


# --- black box: the determinant at a point ----------------------------------------------------

_eval_entry(a::Number, vals) = a
_eval_entry(a, vals) = Nemo.evaluate(a, vals)
_as_matrix(M::AbstractMatrix) = M
_as_matrix(M::AbstractVector{<:AbstractVector}) = permutedims(reduce(hcat, M))

"""
    SymDet(M, vars, vals)

The determinant (over QQ) of the polynomial matrix `M` (Nemo/AbstractAlgebra polynomials and
numbers; a matrix or a vector of rows) at the point `vars = vals`.
From GFPolyhedraArithmetic, Code/MatrixBOT.jl (fixed in consolidation step 4: the entries are
evaluated before the matrix is built).
"""
function SymDet(Mat, vars, vals)
    E = _as_matrix(Mat)
    m = size(E, 1)
    V = Nemo.matrix(Nemo.QQ, m, m, [Nemo.QQ(_eval_entry(E[i, j], vals)) for i in 1:m, j in 1:m])
    ###PROBLEM FOR LAURENT SEE FURTHER
    return Nemo.det(V)
end

"""
    find_det(G, R, t = 1, zero_ = 4) -> ((exponents, mis), coefficients)

The determinant of the polynomial matrix `G` (entries in the Nemo polynomial ring `R`) by
sparse interpolation: the exponent matrix (one row per monomial), the roots `mis` and the
coefficients. From GFPolyhedraArithmetic, Code/MatrixBOT.jl.
"""
function find_det(G, R, t = 1, zero_ = 4)
    cite("DBLP:conf/stoc/Ben-OrT88")   # the determinant as a black box, by sparse interpolation
    # extra= alexprocess(G,gens(R))
    # G = [[ e*extra for e in r] for r in G]
    vars = Nemo.gens(R)
    # reorganization by concept: the library functions of sparse_interpolation.jl, with the
    # black box pt -> SymDet(G, vars, pt) (were the copies _matrix_number_of_monomials_rank,
    # _matrix_generating_monomials)
    bt = number_of_monomials_rank(pt -> SymDet(G, vars, pt), length(vars), t, zero_)
    #bt=t, Values[1:2*t], V[1:t,1:t], A
    exps, _, mis = generating_monomials(bt[2], _ -> 1, interpolation_points(length(vars)))
    coeff = generating_coefficients(mis, bt[2])
    # return bt/extra^length(G)
    return (exps, mis), coeff
end

"""
    sparse_determinant(G, R; zero_ = 4)

The determinant of the polynomial matrix `G` (entries in the Nemo polynomial ring `R`, or
numbers) as an element of `R`, by sparse interpolation ([`find_det`](@ref)).
(consolidation step 4)
"""
function sparse_determinant(G, R; zero_::Integer = 4)
    cite("DBLP:conf/stoc/Ben-OrT88")   # the determinant as a black box, by sparse interpolation
    (exps, _), coeffs = find_det(G, R, 1, zero_)
    xs = Nemo.gens(R)
    r = zero(R)
    for i in eachindex(coeffs)
        r += Nemo.base_ring(R)(coeffs[i]) * prod(xs[j]^exps[i, j] for j in eachindex(xs); init = one(R))
    end
    return r
end

"""
    alexprocess(A, vars)

The monomial `1 / x^e` that clears the negative exponents of the entries of the matrix `A`
(vector of rows). From GFPolyhedraArithmetic, Code/MatrixBOT.jl (unused by find_det).
"""
function alexprocess(A,vars)
    n=length(vars)
    Helper=[A[i][j] for i in 1:length(A), j in 1:length(A[1])]
    extra=[0 for i in 1:n]
    for el in Helper
        if typeof(el)!= Int64
            Exp=[exp for exp in Nemo.exponent_vectors(el)]
            for i in 1:length(Exp)
                for j in 1:n
                    if Exp[i][j]<extra[j]
                        extra[j]=Exp[i][j]
                    end
                end
            end
        end
    end
    return 1/prod([ vars[i]^extra[i] for i in 1:n])
end
