# Tests of src/LinearAlgebra/certificates.jl: the Lean certificates of _rank (alcyon.Certification).
# The witnesses are tested in Julia; the certificates are checked by Lean when it is available.
# Written for alcyon (2026) by Zafeirakis Zafeirakopoulos, with Claude.

using Test
using alcyon
using Random
const LA = alcyon.LinearAlgebra
const Cert = alcyon.Certification

Q(M) = LA._exact_matrix(M)

const CASES = [[1 2 3; 4 5 6; 7 8 9], [1//2 0; 0 3], zeros(Int, 2, 3), [0 0 1; 0 0 2],
               reshape(Int[], 0, 3), reshape(Int[], 3, 0), [1 2; 2 4; 3 6], [0.5 1.0; 1.0 2.0],
               [0 1; 1 0], [2 4 1; 1 2 0; 3 6 1]]

@testset "rank certificates" begin
    @testset "the witness" begin
        Random.seed!(3)
        for M in [CASES; [rand(-5:5, 6, 3) * rand(-5:5, 3, 7) for _ in 1:5]]
            A = Q(M)
            C, R, rows, cols, Inv = LA._rank_witness(A)
            r = length(cols)
            @test r == LA._rank(A)
            @test C * R == A
            @test size(C) == (size(A, 1), r) && size(R) == (r, size(A, 2))
            @test A[rows, cols] * Inv == LA.I_matrix(r)
        end
    end

    @testset "the certificate" begin
        r, c = Cert.certify(LA._rank, Q([1 2 3; 4 5 6; 7 8 9]))
        @test r == 2
        @test c.claim == "RankSpec (!![1, 2, 3; 4, 5, 6; 7, 8, 9] : Matrix (Fin 3) (Fin 3) ℚ) 2"
        @test occursin("rank_of_certificate", c.proof)
        _, z = Cert.certify(LA._rank, Q(zeros(Int, 2, 2)))
        @test occursin("rank_zero_of_certificate", z.proof)
        # a wrong rank has no certificate
        @test_throws Cert.CertificateError Cert.certificate(LA._rank, 3, Q([1 2 3; 4 5 6; 7 8 9]))
        @test_throws Cert.CertificateError Cert.certificate(LA._rank, 1, Q([1 2 3; 4 5 6; 7 8 9]))
    end

    if Cert.lean_available()
        @testset "checked by Lean" begin
            certs = [last(Cert.certify(LA._rank, Q(M))) for M in CASES]
            @test Cert.verify(certs)
            # a claim changed after the proof was made: Lean rejects it
            c = certs[1]
            bad = Cert.Certificate(c.name, replace(c.claim, r"\) 2$" => ") 3"), c.proof,
                                   c.imports, c.opens, c.source)
            @test bad.claim != c.claim
            @test_throws Cert.CertificateError Cert.verify(bad)
        end

        @testset "checked by the compiled checker (alcyon-check)" begin
            certs = [last(Cert.certify(LA._rank, Q(M))) for M in CASES]
            @test Cert.verify(certs; method = :compiled)
            Random.seed!(5)
            big = [last(Cert.certify(LA._rank, Q(rand(-9:9, 25, 12) * rand(-9:9, 12, 25))))]
            @test Cert.verify(big; method = :compiled)
            # a wrong rank, a minor outside the matrix, a matrix of another shape: rejected
            c = certs[1]
            for change in (Dict{String,Any}("r" => 3), Dict{String,Any}("rows" => [0, 7]),
                           Dict{String,Any}("m" => 2), Dict{String,Any}("M" => [["1", "2", "3"], ["4", "5", "6"], ["7", "8", "10"]]))
                bad = Cert.Certificate(c.name, c.claim, c.proof, c.imports, c.opens, c.source,
                                       merge(c.data, change))
                @test_throws Cert.CertificateError Cert.verify(bad; method = :compiled)
            end
        end
    end
end
