# Placeholder matrix and vector types of alcyon. Part of alcyon.LinearAlgebra.
# Author: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/LinearAlgebra/Matrix.jl).
# Consolidation step 2 (2026): the types were called AbstractMatrix, AbstractVector, Matrix and
# Vector, which shadowed Base's inside alcyon.LinearAlgebra (so a LinearSystem could not hold a
# Julia matrix). They are renamed; inside the module Matrix/Vector are Base's again.

export AbstractAlcyonMatrix, AbstractAlcyonVector, AbstractSparseMatrix, AlcyonMatrix, AlcyonVector

"""    AbstractAlcyonMatrix -- supertype of alcyon's own matrix types (a placeholder; was `AbstractMatrix`)"""
abstract type AbstractAlcyonMatrix end
"""    AbstractAlcyonVector -- supertype of alcyon's own vector types (a placeholder; was `AbstractVector`)"""
abstract type AbstractAlcyonVector end

"""    AbstractSparseMatrix -- supertype of alcyon's sparse matrices (a placeholder)"""
abstract type AbstractSparseMatrix end

"""Placeholder for an alcyon matrix type with entries of type `elementType` (no fields yet)."""
mutable struct AlcyonMatrix{elementType} <: AbstractAlcyonMatrix
end

"""Placeholder for an alcyon vector type with entries of type `elementType` (no fields yet)."""
mutable struct AlcyonVector{elementType} <: AbstractAlcyonVector
end
