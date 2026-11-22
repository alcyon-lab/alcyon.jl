# Tests of the vendored SmithNormalForm.jl (Art), upstream test/runtests.jl, adapted for
# alcyon in consolidation step 5 (2026): the module is alcyon.LinearAlgebra.SmithNormalForm
# (not a package), and LinearAlgebra / SparseArrays are taken from it.
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
using Test
using alcyon
const SmithNormalForm = alcyon.LinearAlgebra.SmithNormalForm
using .SmithNormalForm: snf, smith, diagm
using .SmithNormalForm.LinearAlgebra: I, inv
using .SmithNormalForm.SparseArrays: sparse, issparse, dropzeros

@testset "Bezout" begin
    a = 12
    b = 42

    s,t,g = SmithNormalForm.bezout(a,b)
    @test s*a + t*b == g
    g,s,t = gcdx(a,b)
    @test s*a + t*b == g

    s,t,g = SmithNormalForm.bezout(b,a)
    @test s*b + t*a == g
    g,s,t = gcdx(b,a)
    @test s*b + t*a == g
end

@testset "Smith Normal Form" begin
    M=[ 1  0  0  0  0  0 ;
        0  0  0  0  0  0 ;
       -1  0  1  0  0  1 ;
        0 -1  0 -1  0  0 ;
        0  0  0  1  1 -1 ;
        0  1 -1  0 -1  0 ]

    P, Q, A, Pinv, Qinv = snf(M)
    @test !issparse(A)
    @test P*A*Q == M
    @test inv(P) == Pinv
    @test inv(Q) == Qinv
    @testset "dense diag" for i in 1:4
        @test A[i,i] == 1
    end

    P, Q, A, Pinv, Qinv = snf(dropzeros(sparse(M)))
    @test issparse(A)
    @test P*A*Q == M
    @test inv(collect(P)) == Pinv
    @test inv(collect(Q)) == Qinv
    @testset "sparse diag" for i in 1:4
        @test A[i,i] == 1
    end

    P, Q, A, Pinv, Qinv = snf(sparse(M), inverse=false)
    @test issparse(A)
    @test iszero(Pinv)
    @test iszero(Qinv)
    @test P*A*Q == M
    @testset "sparse diag" for i in 1:4
        @test A[i,i] == 1
    end

    # Factorization
    M =[22  30  64  93  36;
        45  42  22  11  67;
        21   1  35  45  42]
    n, m = size(M)
    F = smith(M)
    @test !issparse(F.SNF)
    @test size(F.S) == (n,n)
    @test size(F.T) == (m,m)
    @test size(F.Sinv) == (n,n)
    @test size(F.Tinv) == (m,m)
    @test F.S*diagm(F)*F.T == M
    @test F.S*F.Sinv == Matrix{eltype(F)}(I, n, n)
    @test F.T*F.Tinv == Matrix{eltype(F)}(I, m, m)

    F = smith(sparse(M), inverse=false)
    @test issparse(F.SNF)
    @test size(F.S) == (n,n)
    @test size(F.T) == (m,m)
    @test F.S*diagm(F)*F.T == M
    @test iszero(F.Sinv)
    @test iszero(F.Tinv)

    # https://en.wikipedia.org/wiki/Smith_normal_form#Example
    M = [2 4 4; -6 6 12; 10 -4 -16]
    F = smith(M, inverse=true)
    @test F.SNF == [2, 6, 12]
    @test F.S*diagm(F)*F.T == M

    # from scripts/snf_errors.jl of the Symbolics.jl version of İsmail Tapan's Polyhedral Omega
    # implementation; concept-placement pass, 2026):
    # a matrix with Rational entries throws (the elimination mixes Int literals with the
    # element type); the same matrix as Int has the Smith normal form [1, 3, 3]
    R = [4//1 1//1 7//1; -1//1 -1//1 -1//1; 0//1 0//1 -3//1]
    @test smith(Int.(R)).SNF == [1, 3, 3]
    @test_broken (try smith(R).SNF == [1, 3, 3] catch; false end)
end
