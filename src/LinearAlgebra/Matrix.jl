abstract type AbstractMatrix end
abstract type AbstractVector end

abstract type AbstractSparseMatrix end

mutable struct Matrix{elementType} <: AbstractMatrix
end

mutable struct Vector{elementType} <: AbstractVector
end
