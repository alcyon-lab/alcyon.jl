# SmithNormalForm: the Smith normal form of integer matrices (`snf`, `smith`, `Smith`), with
# bezout.jl (extended gcd) and snf.jl (the elimination).
#
# Vendored copy of SmithNormalForm.jl by Art (wildart), https://github.com/wildart/SmithNormalForm.jl,
# © 2017, MIT License (LICENSE.md in this folder; the upstream README is in doc/src/linearalgebra.md). It came
# into alcyon with the PO branch (packages/SmithNormalForm/src/) and was moved to
# packages/LinearAlgebra/SmithNormalForm/ (integer linear algebra) in consolidation step 5
# (2026) with git mv, unchanged apart from this header. Nested module of alcyon.LinearAlgebra
# (alcyon.LinearAlgebra.SmithNormalForm), included by packages/LinearAlgebra/LinearAlgebra.jl
# (until the concept-placement pass, 2026, by src/alcyon.jl before alcyon.Geometry, whose cones
# use it; `alcyon.SmithNormalForm` stays as a deprecated binding).
"""
    alcyon.LinearAlgebra.SmithNormalForm

The Smith normal form of integer matrices ([`smith`](@ref), [`snf`](@ref), `Smith`): the
vendored SmithNormalForm.jl by Art (wildart), MIT License. Used by the cones of
`alcyon.Geometry` (fundamental parallelepipeds) and by Polyhedral Omega.
"""
module SmithNormalForm

# import Base: show, getindex
using LinearAlgebra
using SparseArrays
using Base.CoreLogging

import Base: show
import LinearAlgebra: diagm

export snf, smith

include("bezout.jl")
include("snf.jl")

struct Smith{P,Q<:AbstractMatrix} <: Factorization{P}
    S::Q
    Sinv::Q
    T::Q
    Tinv::Q
    SNF::AbstractVector{P}
    Smith{P,Q}(S::AbstractMatrix{P}, Sinv::AbstractMatrix{P},
               T::AbstractMatrix{P}, Tinv::AbstractMatrix{P},
               A::AbstractVector{P}) where {P,Q} = new(S, Sinv, T, Tinv, A)
end
Smith(S::AbstractMatrix{P}, T::AbstractMatrix{P}, A::AbstractVector{P}) where {P} =
    Smith{P,typeof(A)}(S, similar(S, 0, 0), T, similar(T, 0, 0), A)

"""
    smith(X::AbstractMatrix; inverse = true) -> F::Smith

The Smith normal form of the integer matrix `X`: `F.S * diagm(F) * F.T == X` with unimodular
`F.S`, `F.T` (and their inverses `F.Sinv`, `F.Tinv` when `inverse`), `F.SNF` the diagonal.
(Docstring added for the alcyon documentation; the code is the vendored SmithNormalForm.jl.)
"""
function smith(X::AbstractMatrix{P}; inverse=true) where {P}
    S, T, A, Sinv, Tinv = snf(X, inverse=inverse)
    return Smith{P, typeof(X)}(S, Sinv, T, Tinv, diag(A))
end

"""Retrive SNF matrix from the factorization"""
function diagm(F::Smith{P,Q}) where {P,Q}
    base = issparse(F.SNF) ? spzeros(P, size(F.S,1), size(F.T,1)) : zeros(P, size(F.S,1), size(F.T,1))
    for i in 1:length(F.SNF)
        base[i,i] = F.SNF[i]
    end
    return base
end

function show(io::IO, F::Smith)
    println(io, "Smith normal form:")
    show(io, diagm(F))
end

end # module
