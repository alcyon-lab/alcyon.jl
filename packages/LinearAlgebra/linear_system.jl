# Linear systems of alcyon. Part of alcyon.LinearAlgebra.
# Author: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/LinearAlgebra/LinearSystem.jl).
# Consolidation step 2 (2026): the constructors (which called `new` outside an inner
# constructor) are an inner constructor; the fields hold Julia arrays (the module's Matrix/Vector
# no longer shadow Base's); solve(::LinearSystem{ZZ,NN}) calls Polyhedral Omega
# (polyhedral_omega.jl) instead of an unfinished MacMahon lifting.

const ZZ = Algebra.ZZ    # alcyon's symbol (public, not exported by alcyon.Algebra)

"""
    LinearSystem{C,S}(A, b, e = falses(length(b)))

The linear system `A x ≥ b` with coefficients in the domain `C` and solutions sought in the
domain `S` (alcyon structures used as tags, e.g. `LinearSystem{ZZ,NN}`: integer coefficients,
non-negative integer solutions, a linear Diophantine system). Row `i` is the equation
`A[i,:] x = b[i]` when `e[i]` is true, and the inequality `A[i,:] x ≥ b[i]` otherwise.
"""
struct LinearSystem{coefficientDomain,solutionDomain}
    A::Base.AbstractMatrix
    b::Base.AbstractVector
    e::Base.AbstractVector{Bool}

    function LinearSystem{coefficientDomain,solutionDomain}(A::Base.AbstractMatrix, b::Base.AbstractVector,
                                                             e::Base.AbstractVector{Bool} = falses(length(b))) where {coefficientDomain,solutionDomain}
        size(A, 1) == length(b) == length(e) ||
            throw(DimensionMismatch("LinearSystem: A has $(size(A, 1)) rows, b has $(length(b)) and e has $(length(e)) entries"))
        return new{coefficientDomain,solutionDomain}(A, b, e)
    end
end

Base.size(S::LinearSystem) = size(S.A)

###############################################################################
###############################################################################
#########                       Algorithms                            #########
###############################################################################
###############################################################################

# Gaussian Elimination
function solve(S::LinearSystem{AbstractField,AbstractField})
    return true
end


###############################################################################
#########                  Polyhedral Omega                           #########
###############################################################################

"""
    solve(S::LinearSystem{ZZ,NN}) -> (cones, fpps, r)

The non-negative integer solutions of the linear Diophantine system `S`, by Polyhedral Omega
(see [`PolyhedralOmega`](@ref)): `r` is their generating function, a rational function in
`x1, …, x_(n+m)` whose first `n` variables mark the solution. Equations (`e[i]` true) are
given to Polyhedral Omega as two inequalities.
"""
function solve(S::LinearSystem{ZZ,NN})
    rows = Base.Vector{Int}[]
    A = Base.Matrix{Int}(S.A)
    b = Base.Vector{Int}(S.b)
    Arows = [A[i, :] for i in axes(A, 1)]
    bs = Int[]
    for i in eachindex(b)
        push!(rows, Arows[i]); push!(bs, b[i])
        if S.e[i]
            push!(rows, -Arows[i]); push!(bs, -b[i])
        end
    end
    M = isempty(rows) ? zeros(Int, 0, size(A, 2)) : permutedims(reduce(hcat, rows))
    return PolyhedralOmega(M, bs)
end
