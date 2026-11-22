# Linear systems of alcyon. Part of alcyon.LinearAlgebra.
# Author: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/LinearAlgebra/LinearSystem.jl).
# Consolidation step 2 (2026): the constructors (which called `new` outside an inner
# constructor) are an inner constructor; the fields hold Julia arrays (the module's Matrix/Vector
# no longer shadow Base's); solve(::LinearSystem{ZZ,NN}) calls Polyhedral Omega instead of an
# unfinished MacMahon lifting (since the concept-placement pass that method is defined in
# src/Combinatorics/polyhedral_omega.jl).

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


# solve(::LinearSystem{ZZ,NN}; output) (Polyhedral Omega) is a method added by
# alcyon.Combinatorics (src/Combinatorics/polyhedral_omega.jl; concept-placement pass, 2026),
# and so is solve(::LinearSystem{SymbolicZZ,NN}, values; output) (a symbolic right-hand side, 2026),
# solve(::LinearSystem{ZZ,NN}, f, values; output) (integer optimization) one added by
# alcyon.Optimization (src/Optimization/integer_optimization.jl; 2026).
