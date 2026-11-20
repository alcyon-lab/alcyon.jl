# Tests for alcyon.Algebra (src/Algebra.jl, src/Algebra/Structures.jl, src/Algebra/Symbols.jl).
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl)
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/core/algebra.jl

using Test
using alcyon

@testset "alcyon.Algebra" begin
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
            @test T <: Al.AlgebraicStructure
        end
        @test Al.Group <: Al.AlgebraicStructure
        @test !(Int <: Al.AlgebraicStructure)
        @test Al.Ring() isa Al.AbstractRing
        @test Al.Field() isa Al.AbstractField
    end

    @testset "Operation" begin
        # BUG: Operation's only constructor takes `properties::Tuple{typeof(OperationProperty)}`
        # (= Tuple{DataType}) and stores it in an `Array{OperationProperty}` field. Properties
        # are abstract types (Associative, ...), not instances, so the conversion always fails:
        # no Operation can ever be built.
        @test_broken (try Al.Operation(+, (Al.Associative,)) isa Al.Operation catch; false end)
        @test_throws MethodError Al.Operation(+, (Al.Associative,))
        # ... and more than one property is not even accepted by the signature
        @test_throws MethodError Al.Operation(+, (Al.Associative, Al.Commutative))
        # BUG: `is(operation, property)` is defined *inside* the struct body, so it is a local
        # function and never becomes a binding of the module; Semigroup/Monoid/Group call it.
        @test_broken isdefined(Al, :is)
    end

    @testset "Semigroup / Monoid / Group (unreachable)" begin
        # Their constructors need an Operation (impossible, see above) and call the undefined
        # `is` with a *type* (Associative / HasInverses) and an undefined `OperationError`.
        @test_broken isdefined(Al, :OperationError)
        @test hasmethod(Al.Semigroup, Tuple{Set,Al.Operation})
        @test hasmethod(Al.Group, Tuple{Set,Al.Operation,Al.NeutralElement})
        @test fieldnames(Al.Group) == (:set, :operation, :neutral)
        @test fieldnames(Al.Semigroup) == (:set, :operation)
    end
end
