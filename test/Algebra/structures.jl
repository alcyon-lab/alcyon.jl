# Tests for the algebraic structures of alcyon.Algebra (src/Algebra/structures.jl,
# symbols.jl; formerly src/Algebra.jl, src/Algebra/Structures.jl, src/Algebra/Symbols.jl).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl). Was test/core/algebra.jl (with the
# Nemo wrappers, now in backends.jl) until the concept-placement pass (2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/Algebra/structures.jl

using Test
using alcyon

@testset "alcyon.Algebra: structures" begin
    Al = alcyon.Algebra

    @testset "type hierarchy" begin
        @test Al.Associative <: Al.OperationProperty
        @test Al.Commutative <: Al.OperationProperty
        @test Al.HasInverses <: Al.OperationProperty
        @test !(Al.NeutralElement <: Al.OperationProperty)
        @test Al.AbstractGroup <: Al.AbstractMonoid <: Al.AbstractSemigroup
        @test Al.AbstractField <: Al.AbstractRing
        @test Al.Semigroup <: Al.AbstractSemigroup
        @test Al.Monoid <: Al.AbstractMonoid
        @test Al.Group <: Al.AbstractGroup
        @test Al.Ring <: Al.AbstractRing
        @test Al.Field <: Al.AbstractField
        @test !(Al.Ring <: Al.AbstractField)
        # number "symbols"
        @test Al.NN <: Al.AbstractSemigroup
        @test !(Al.NN <: Al.AbstractMonoid)
        @test Al.ZZ <: Al.AbstractGroup
        @test Al.QQ <: Al.AbstractField
        @test Al.RR <: Al.AbstractField
        @test Al.CC <: Al.AbstractField
        for T in (Al.NN, Al.ZZ, Al.QQ, Al.RR, Al.CC)
            @test isabstracttype(T)
            @test T <: Union{Al.AbstractSemigroup,Al.AbstractMonoid,Al.AbstractGroup,Al.AbstractRing,Al.AbstractField}
        end
        @test Al.Group <: Union{Al.AbstractSemigroup,Al.AbstractMonoid,Al.AbstractGroup,Al.AbstractRing,Al.AbstractField}
        @test !(Int <: Union{Al.AbstractSemigroup,Al.AbstractMonoid,Al.AbstractGroup,Al.AbstractRing,Al.AbstractField})
        @test Al.Ring() isa Al.AbstractRing
        @test Al.Field() isa Al.AbstractField
    end

    @testset "Operation" begin
        # fixed in consolidation step 2: Operation took `properties::Tuple{typeof(OperationProperty)}`
        # and stored it in an `Array{OperationProperty}` of instances (properties are abstract
        # types), so no Operation could ever be built. It now stores the property types.
        @test (try Al.Operation(+, (Al.Associative,)) isa Al.Operation catch; false end)
        # (formerly pinned: @test_throws MethodError Al.Operation(+, (Al.Associative,)) and with
        # two properties; both now build an Operation)
        op = Al.Operation(+, (Al.Associative, Al.Commutative))
        @test op isa Al.Operation
        @test op(2, 3) == 5
        @test Al.Operation(*, Al.Associative).properties == [Al.Associative]
        # fixed in consolidation step 2: `is` was defined inside the struct body (a local
        # function, never a binding of the module)
        @test isdefined(Al, :is)
        @test Al.is(op, Al.Associative) && Al.is(op, Al.Commutative) && !Al.is(op, Al.HasInverses)
    end

    @testset "Semigroup / Monoid / Group" begin
        # fixed in consolidation step 2: OperationError was used but not defined
        @test isdefined(Al, :OperationError)
        @test hasmethod(Al.Semigroup, Tuple{Set,Al.Operation})
        @test hasmethod(Al.Group, Tuple{Set,Al.Operation,Al.NeutralElement})
        @test fieldnames(Al.Group) == (:set, :operation, :neutral)
        @test fieldnames(Al.Semigroup) == (:set, :operation)
        assoc = Al.Operation(max, (Al.Associative, Al.Commutative))
        @test Al.Semigroup(Set([1, 2, 3]), assoc) isa Al.Semigroup
        @test_throws Al.OperationError Al.Semigroup(Set([1, 2]), Al.Operation(-, ()))
        @test Al.Monoid(Set([0, 1, 2]), assoc, Al.Neutral(0)).neutral.element == 0
        add = Al.Operation((a, b) -> mod(a + b, 3), (Al.Associative, Al.Commutative, Al.HasInverses))
        @test Al.Group(Set([0, 1, 2]), add, Al.Neutral(0)) isa Al.Group
        @test_throws Al.OperationError Al.Group(Set([0, 1, 2]), assoc, Al.Neutral(0))
    end
end
