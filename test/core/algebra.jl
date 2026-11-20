# Tests for alcyon.Algebra (packages/Algebra/Algebra.jl, structures.jl, symbols.jl, backends.jl;
# formerly src/Algebra.jl, src/Algebra/Structures.jl, src/Algebra/Symbols.jl).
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

    @testset "wrappers of Nemo (backend)" begin
        Nemo = Al.Nemo
        @test Al.backend(Al.ZZ) === Nemo.ZZ
        @test Al.backend(Al.QQ) === Nemo.QQ
        @test Al.ZZ(3) == Nemo.ZZ(3) && Al.ZZ(3) isa Nemo.ZZRingElem
        @test Al.QQ(1, 3) == Nemo.QQ(1, 3)
        @test zero(Al.QQ) == 0 && one(Al.ZZ) == 1
        R = Al.Ring(Al.ZZ)
        @test R isa Al.AbstractRing && Al.backend(R) === Nemo.ZZ
        @test R(5) == 5 && zero(R) == 0
        @test Al.characteristic(R) == 0
        @test Nemo.ZZ(2) in R
        F = Al.Field(Al.QQ)
        @test F isa Al.AbstractField && F(1, 2) == Nemo.QQ(1, 2)
        @test Al.Field(Nemo.GF(7)) isa Al.Field && Al.characteristic(Al.Field(Nemo.GF(7))) == 7
        @test_throws ArgumentError Al.Field(Al.ZZ)
        @test_throws ArgumentError Al.Field(Nemo.ZZ)
        @test_throws ArgumentError Al.backend(Al.Ring())
        @test Al.Ring(Nemo.ZZ) == Al.Ring(Al.ZZ)
        # no name clash with Nemo: ZZ and QQ are public, not exported, so a module that uses
        # both alcyon.Algebra and Nemo sees Nemo's ZZ without ambiguity
        @test !Base.isexported(Al, :ZZ) && Base.ispublic(Al, :ZZ) && Base.ispublic(Al, :QQ)
        m = Module(:UsesBoth)
        Core.eval(m, :(using alcyon.Algebra; using alcyon.Algebra.Nemo))
        @test Core.eval(m, :(ZZ)) === Nemo.ZZ
        @test Core.eval(m, :(NN)) === Al.NN
        # Nemo is imported, not `using`-ed: its names do not leak into alcyon.Algebra
        @test !isdefined(Al, :polynomial_ring) && !isdefined(Al, :fmpz)
    end
end
