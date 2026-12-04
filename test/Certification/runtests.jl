# Tests of alcyon.Certification (src/Certification): Lean terms of Julia values, Lean files of
# certificates, and their checking by Lean (when Lean and the project lean/ are available;
# `lean/lake.sh exe cache get` once). The certificates of a module are tested with its tests
# (test/LinearAlgebra/certificates.jl).
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos, with Claude.
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
# or on its own:                   test/jl.sh --project=. test/Certification/runtests.jl

using Test
using alcyon
const Cert = alcyon.Certification

@testset "Certification" begin
    @testset "to_lean" begin
        @test Cert.to_lean(3) == "3"
        @test Cert.to_lean(-5 // 3) == "-5/3"
        @test Cert.to_lean(big(4) // 2) == "2"
        @test Cert.to_lean([1, -2]) == "![1, -2]"
        @test Cert.to_lean([1 2; 3 4]) == "!![1, 2; 3, 4]"
        @test Cert.to_lean(reshape(Int[], 0, 0)) == "!![]"
        @test Cert.to_lean(reshape(Int[], 0, 2)) == "!![,,]"
        @test Cert.to_lean(reshape(Int[], 2, 0)) == "!![;;]"
        @test Cert.to_lean_fin([1, 3]) == "![0, 2]"
    end

    @testset "lean_file" begin
        c = Cert.Certificate("t", "1 + 1 = 2", "by decide"; imports = ["Mathlib.Tactic"], source = "a test")
        f = Cert.lean_file([c, c])   # the same theorem once
        @test occursin("import Mathlib.Tactic", f)
        @test count("theorem t :", f) == 1
        @test occursin("#print axioms t", f)
        @test occursin("/-- a test -/", f)
        # the JSON of the compiled checker
        d = Cert.Certificate("x", "True", "trivial"; data = Dict{String,Any}("kind" => "rank", "r" => 0))
        @test Cert.JSON.parse(Cert._checker_json([d])) ==
              Dict("certificates" => [Dict("name" => "x", "kind" => "rank", "r" => 0)])
    end

    @testset "certify needs a certified function" begin
        @test_throws Cert.CertificateError Cert.certify(sum, [1, 2])
        @test alcyon.LinearAlgebra._rank in Cert.certified_functions()
    end

    if Cert.lean_available()
        @testset "verify (Lean)" begin
            ok = Cert.Certificate("t", "(1 : ℚ) / 2 + 1 / 2 = 1", "by norm_num"; imports = ["Mathlib.Tactic"])
            @test Cert.verify(ok)
            # a false claim, a proof with sorry: rejected
            wrong = Cert.Certificate("w", "(1 : ℚ) / 2 + 1 / 2 = 2", "by norm_num"; imports = ["Mathlib.Tactic"])
            @test_throws Cert.CertificateError Cert.verify(wrong)
            cheat = Cert.Certificate("s", "(1 : ℚ) = 2", "sorry"; imports = ["Mathlib.Tactic"])
            err = try Cert.verify(cheat); nothing catch e; e end
            @test err isa Cert.CertificateError && occursin("sorryAx", err.msg)
            # the compiled checker needs the certificate's data
            @test_throws Cert.CertificateError Cert.verify(ok; method = :compiled)
            @test_throws ArgumentError Cert.verify(ok; method = :other)
            @test isfile(Cert.build_checker())
        end
    else
        @info "Lean is not available: the certificates are not checked (lean/lake.sh exe cache get)"
    end
end
