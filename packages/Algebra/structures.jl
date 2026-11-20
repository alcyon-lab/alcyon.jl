
# Algebraic structures of alcyon: operations with properties, group-like and ring-like
# structures. Part of alcyon.Algebra (packages/Algebra/Algebra.jl).
# Authors: Zafeirakis Zafeirakopoulos (alcyon core, 2021: src/Algebra/Structures.jl, moved here
# with git mv), Sena Erdoğan (docstrings, 2022).
# Consolidation step 2 (2026): `is` and `OperationError` defined at module level, Operation
# stores property *types*, `Neutral` added, Ring/Field became thin wrappers of a Nemo /
# AbstractAlgebra ring (see backends.jl for the delegation and the extension point).

###############################################################################
#########                       Exported names                        #########
###############################################################################
export Associative, Commutative, HasInverses, NeutralElement, Neutral
export Operation, OperationProperty, OperationError

export Semigroup, Monoid
export AbstractSemigroup, AbstractMonoid, AbstractGroup
export AbstractRing, AbstractField
export AlgebraicStructure
# `Group`, `Ring` and `Field` are also exported by AbstractAlgebra/Nemo (and `ZZ`, `QQ`, see
# symbols.jl). To avoid ambiguities in code that uses both alcyon.Algebra and Nemo, they are
# public but not exported: write `Algebra.Ring`, or `using alcyon.Algebra: Ring`.
public Group, Ring, Field, is

###############################################################################
###############################################################################
#########                         Operations                          #########
###############################################################################
###############################################################################


###############################################################################
#########      Properties of operations and special elements          #########
###############################################################################


# Define properties of operations
"""
 ```julia
 abstract type OperationProperty 
```
***description of OperationProperty***
"""
abstract type OperationProperty end

"""
 ```julia
 abstract type Associative <: OperationProperty 
```
***description of Associative***
"""
abstract type Associative <: OperationProperty end
"""
 ```julia
 abstract type Commutative <: OperationProperty 
```
***description of Commutative***
"""
abstract type Commutative <: OperationProperty end
"""
 ```julia
 abstract type HasInverses <: OperationProperty 
```
***description of HasInverses***
"""
abstract type HasInverses <: OperationProperty end

# Define properties of elements
"""
    NeutralElement

Supertype of neutral elements: the identity of a `Monoid` or `Group`, see [`Neutral`](@ref).
"""
abstract type NeutralElement end

"""
    Neutral(e)

The neutral element `e` of a Monoid or Group (a concrete `NeutralElement`; added in
consolidation step 2, before no `NeutralElement` could be built).
"""
struct Neutral{T} <: NeutralElement
    element::T
end

"""
 ```julia
struct Operation
```

***description of struct Operation***
            
- `apply::Function`
***description of apply***
- `properties::Vector{Type{<:OperationProperty}}`
***the properties of the operation, as types (Associative, Commutative, ...)***

- `Operation(apply::Function, properties::Tuple)`, `Operation(apply, properties...)`
***an operation `apply` with the given property types; an Operation is callable***
- `is(operation::Operation, property::Type{<:OperationProperty})`
***true if the operation has the property***

Consolidation step 2: properties are stored as types (before, the field was an
`Array{OperationProperty}` of instances, which do not exist, so no Operation could be
built) and any number of them is accepted.
"""
struct Operation
    apply::Function
    properties::Vector{Type{<:OperationProperty}}

    function Operation(apply::Function, properties::Tuple = ())
        all(p -> p isa Type && p <: OperationProperty, properties) ||
            throw(ArgumentError("Operation: the properties must be subtypes of OperationProperty"))
        return new(apply, collect(Type{<:OperationProperty}, properties))
    end
end
Operation(apply::Function, property::Type{<:OperationProperty}, properties::Type{<:OperationProperty}...) =
    Operation(apply, (property, properties...))
(op::Operation)(args...) = op.apply(args...)

# consolidation step 2: `is` was defined inside the struct body (a local function, never a
# binding of the module), with an instance instead of a type as property
"""
    is(operation, property) -> Bool

true if `operation` has the property `property` (a subtype of `OperationProperty`).
"""
is(operation::Operation, property::Type{<:OperationProperty}) =
    any(p -> p <: property, operation.properties)

"""
    OperationError(operation, msg)

Thrown when an operation lacks a property that a structure needs (e.g. a Semigroup needs
an associative operation). Consolidation step 2: it was used but never defined.
"""
struct OperationError <: Exception
    operation::Operation
    msg::String
end
Base.showerror(io::IO, e::OperationError) = print(io, "OperationError: the operation ", e.msg)

###############################################################################
###############################################################################
#########                 Algebraic Structures                        #########
###############################################################################
###############################################################################

# We split into the following categories
# - Group like structures
# - Ring like structures
# - Vector spcace like structures
# - Algebra like structures  
# - Domains (Euclidean, Integral, ...)
# - Polynomial rings 



###############################################################################
#########               Group like  Structures                        #########
###############################################################################
#abstract type Monoid{S,O} where {S::Set, O::Operation} end 
"""
    AbstractSemigroup

Supertype of the group-like structures: a set with an associative operation. Subtypes:
[`Semigroup`](@ref), [`AbstractMonoid`](@ref) (and the number symbol `NN`).
"""
abstract type AbstractSemigroup end
"""
 ```julia
 struct Semigroup <: AbstractSemigroup
```

***description of struct Semigroup***
            
- `set::Set`
***description of set***
- `operation::Operation`
***description of operation***

- `function Semigroup(set::Set,operation::Operation)`
***description of function Semigroup***
"""
struct Semigroup <: AbstractSemigroup
    set::Set
    operation::Operation

    function Semigroup(set::Set,operation::Operation)
        if is(operation, Associative)
            return new(set,operation)
        else
            throw(OperationError(operation, "is not associative"))
        end
    end
end

"""
    AbstractMonoid <: AbstractSemigroup

Supertype of monoids (semigroups with a neutral element); subtypes [`Monoid`](@ref),
[`AbstractGroup`](@ref).
"""
abstract type AbstractMonoid <: AbstractSemigroup end
"""
    Monoid(set, operation, neutral)

A monoid: a `set`, an associative `Operation` (checked, `OperationError` otherwise) and its
neutral element (a [`NeutralElement`](@ref), e.g. `Neutral(0)`).
"""
struct Monoid <: AbstractMonoid
    set::Set
    operation::Operation
    neutral::NeutralElement

    function Monoid(set::Set,operation::Operation,neutral::NeutralElement)
        if is(operation, Associative)
            return new(set,operation,neutral)
        else
            throw(OperationError(operation, "is not associative"))
        end
    end
end

"""
    AbstractGroup <: AbstractMonoid

Supertype of groups; subtypes [`Group`](@ref) and the number symbol `ZZ`.
"""
abstract type AbstractGroup <: AbstractMonoid end
"""
    Group(set, operation, neutral)

A group: a `set`, an associative `Operation` with inverses (both checked, `OperationError`
otherwise) and its neutral element.
"""
struct Group <: AbstractGroup
    set::Set
    operation::Operation
    neutral::NeutralElement

    function Group(set::Set,operation::Operation,neutral::NeutralElement)
        if is(operation, Associative)
            if is(operation, HasInverses)
                return new(set,operation,neutral)
            else
                throw(OperationError(operation, "has no inverses"))
            end
        else
            throw(OperationError(operation, "is not associative"))
        end
    end
end



###############################################################################
#########               Ring like  Structures                         #########
###############################################################################

"""
    AbstractRing

Supertype of rings: [`Ring`](@ref) (a wrapper of a Nemo / AbstractAlgebra ring), the fields
([`AbstractField`](@ref)) and the number symbols `ZZ`, `QQ`, `RR`, `CC`. An own ring
implementation subtypes it and defines the generic functions (`zero`, `one`,
`characteristic`, ...); what it does not define falls back to `backend`.
"""
abstract type AbstractRing end
"""
    AbstractField <: AbstractRing

Supertype of fields: [`Field`](@ref) and the number symbols `QQ`, `RR`, `CC`.
"""
abstract type AbstractField <: AbstractRing end

"""
    Ring(R)
    Ring()

An alcyon ring. Consolidation step 2: a thin wrapper of a Nemo / AbstractAlgebra ring `R`
(for example `Ring(Nemo.ZZ)`, or `Ring(ZZ)` with alcyon's `ZZ`), to which all operations are
delegated (see `backend`). `Ring()` is a ring without a backend (the former empty `Ring`).
"""
struct Ring{R} <: AbstractRing
    backend::R
end
Ring() = Ring{Nothing}(nothing)

"""
    Field(F)
    Field()

An alcyon field: a thin wrapper of a Nemo / AbstractAlgebra field `F` (e.g. `Field(QQ)`).
`Field()` is a field without a backend (the former empty `Field`).
"""
struct Field{F} <: AbstractField
    backend::F
    function Field{F}(K::F) where {F}
        K === nothing || K isa AbstractAlgebra.Field ||
            throw(ArgumentError("Field: $K is not a field"))
        return new{F}(K)
    end
end
Field(K) = Field{typeof(K)}(K)
Field() = Field{Nothing}(nothing)

###############################################################################
#########                       General Tools                         #########
###############################################################################

"""
    AlgebraicStructure

The union of the abstract structure types: `AbstractSemigroup`, `AbstractMonoid`,
`AbstractGroup`, `AbstractRing`, `AbstractField`.
"""
const AlgebraicStructure = Union{AbstractSemigroup,AbstractMonoid,AbstractGroup,AbstractRing,AbstractField}

