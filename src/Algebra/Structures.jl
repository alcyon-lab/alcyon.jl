
###############################################################################
#########                       Exported names                        #########
###############################################################################
export Associative, Commutative, HasInverses, NeutralElement
export Operation, OperationProperty

export Semigroup, Monoid, Group
export AbstractSemigroup, AbstractMonoid, AbstractGroup
export Ring, Field 
export AbstractRing, AbstractField 
export AlgebraicStructure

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

"""
 ```julia
 abstract type NeutralElement
```
***description of NeutralElement***
"""
# Define properties of elements
abstract type NeutralElement end

"""
 ```julia
struct Operation
```

***description of struct Operation***
            
- `apply::Function`
***description of apply***
- `properties::Array{OperationProperty}`
***description of properties***

- `function Operation(apply::Function, properties::Tuple{typeof(OperationProperty)})`
***description of function Operation***
- `function is(operation::Operation, property::OperationProperty)`
***description of function is***
"""
struct Operation
    apply::Function
    properties::Array{OperationProperty}

    function Operation(apply::Function, properties::Tuple{typeof(OperationProperty)})
        return new(apply, properties)
    end

    function is(operation::Operation, property::OperationProperty)
        return property in operation.properties
    end
end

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

abstract type AbstractMonoid <: AbstractSemigroup end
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

abstract type AbstractGroup <: AbstractMonoid end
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

abstract type AbstractRing end
struct Ring <: AbstractRing
end

abstract type AbstractField <: AbstractRing end
struct Field <: AbstractField
end

###############################################################################
#########                       General Tools                         #########
###############################################################################

AlgebraicStructure = Union{AbstractSemigroup,AbstractMonoid,AbstractGroup,AbstractRing,AbstractField}

