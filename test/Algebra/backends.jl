# Tests for the Nemo wrappers of alcyon.Algebra (src/Algebra/backends.jl): backend, Ring,
# Field, characteristic.
# Original author: Zafeirakis Zafeirakopoulos (alcyon.jl). From test/core/algebra.jl
# (concept-placement pass, 2026).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/Algebra/backends.jl

using Test
using alcyon

@testset "alcyon.Algebra: backends" begin
    Al = alcyon.Algebra

    @testset "wrappers of Nemo (backend)" begin
        Nemo = Al.Nemo
        @test Al.backend(Al.ZZ) === Nemo.ZZ
        @test Al.backend(Al.QQ) === Nemo.QQ
        @test Al.ZZ(3) == Nemo.ZZ(3) && Al.ZZ(3) isa Nemo.ZZRingElem
        @test Al.QQ(1, 3) == Nemo.QQ(1, 3)
        @test zero(Al.QQ) == 0 && one(Al.ZZ) == 1
        # the algebraic numbers (2026): Nemo's QQBarField
        @test Al.backend(Al.AA) === Nemo.QQBarField() && Al.AA <: Al.AbstractField
        @test sqrt(Al.AA(2))^2 == Al.AA(2) && Al.Field(Al.AA) isa Al.Field
        @test Al.is_field(Al.AA) && Al.characteristic(Al.AA) == 0
        # the tag of domains with parameters (2026): Symbolic{D}, one type per domain
        @test Al.Symbolic{Al.ZZ} !== Al.Symbolic{Al.QQ} && Al.Symbolic{Al.AA} <: Al.Symbolic
        @test Al.Symbolic !== alcyon.Symbolic        # alcyon.Symbolic is the module
        @test :Symbolic in names(Al) && :AA in names(Al)   # public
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
