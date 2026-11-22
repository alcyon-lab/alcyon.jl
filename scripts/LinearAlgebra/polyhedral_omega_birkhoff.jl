# İsmail Tapan, the Symbolics.jl version of his Polyhedral Omega implementation
# (https://github.com/ismltpn/POGA, branch symbolic.jl), birkhoff.jl.
# Review of 2026: written for the standalone package; now on alcyon's API: Polyhedral Omega with
# Symbolics.jl output is `solve(S::LinearSystem{ZZ,NN}; output = :symbolics)`
# (alcyon.LinearAlgebra); the cones of the decomposition are `solve(S; output = :cones).cones`
# (a second run; the standalone package returned both at once).
# Runs in alcyon's environment:
#   test/jl.sh --project=. scripts/LinearAlgebra/polyhedral_omega_birkhoff.jl
using alcyon
using alcyon.LinearAlgebra: solve
using alcyon.LinearAlgebra: LinearSystem
using alcyon.Algebra: ZZ, NN

# Birkhoff (2)
A = [
    [0 0 0 1]
    [0 0 0 -1]
    [0 0 1 1]
    [1 0 0 -1]
    [0 1 0 1]
    [0 0 -1 -1]
    [-1 0 0 1]
    [0 -1 0 -1]
]
b = -[0, 1, -1, 0, -1, 1, 0, 1]
S = LinearSystem{ZZ,NN}(A, b)
r = solve(S; output = :symbolics);
c = solve(S; output = :cones).cones

# Birkhoff (3)
A = [
    [0 -1 0 0 0 1 0 0 1]
    [0 0 0 0 0 0 0 0 1]
    [0 0 0 -1 0 -1 0 0 0]
    [0 1 0 -1 0 -1 0 0 -1]
    [0 0 0 0 0 -1 0 0 -1]
    [0 -1 0 1 0 1 0 0 0]
    [0 0 0 0 0 1 0 0 0]
    [0 0 0 1 0 0 0 0 0]
    [0 1 0 0 0 0 0 0 0]
    [0 0 0 1 1 1 0 0 0]
    [1 1 0 0 0 -1 0 0 -1]
    [0 1 0 -1 0 -1 -1 0 -1]
    [0 0 1 0 0 1 0 0 1]
    [0 1 0 -1 0 -1 0 1 0]
    [0 0 0 -1 -1 -1 0 0 0]
    [-1 -1 0 0 0 1 0 0 1]
    [0 -1 0 1 0 1 1 0 1]
    [0 0 -1 0 0 -1 0 0 -1]
    [0 -1 0 1 0 1 0 -1 0]
]
b = -[0, 0, 1, 1, 1, 0, 0, 0, 0, -1, 0, 1, -1, 0, 1, 0, -1, 1, 0]
S = LinearSystem{ZZ,NN}(A, b)
r = solve(S; output = :symbolics);
c = solve(S; output = :cones).cones

# Birkhoff (4): long-running (not finished after 9 minutes on the test machine, 2026; Birkhoff
# (2) and (3) take seconds)
A = [[0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0]
    [0 0 0 2 0 0 0 0 0 0 0 0 0 -1 -1 -1]
    [0 -1 -1 0 1 0 0 0 1 0 0 0 0 -1 -1 -1]
    [0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0]
    [0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0]
    [0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0]
    [0 0 1 0 -1 -1 0 0 0 0 1 0 0 0 1 0]
    [0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0]
    [0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0]
    [0 -1 0 0 0 -1 0 0 0 0 0 0 0 -1 0 0]
    [0 0 -1 0 0 0 0 0 0 0 -1 0 0 0 -1 0]
    [0 1 0 0 0 1 0 0 -1 0 -1 0 0 1 0 0]
    [0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0]
    [0 0 0 0 -1 0 0 0 -1 0 0 0 0 1 1 1]
    [0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0]
    [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1]
    [0 0 1 0 0 0 1 0 0 0 1 0 0 0 1 0]
    [1 0 0 0 1 0 0 0 1 0 0 0 0 -1 -1 -1]
    [0 0 1 0 -1 -1 0 -1 0 0 1 0 0 0 1 0]
    [0 1 0 0 0 1 0 0 0 1 0 0 0 1 0 0]
    [0 1 1 1 -1 0 0 0 -1 0 0 0 0 1 1 1]
    [0 1 0 0 0 1 0 0 -1 0 -1 -1 0 1 0 0]
    [0 0 0 0 0 0 0 0 0 0 0 0 1 1 1 1]
    [0 0 -1 0 0 0 -1 0 0 0 -1 0 0 0 -1 0]
    [-1 0 0 0 -1 0 0 0 -1 0 0 0 0 1 1 1]
    [0 0 -1 0 1 1 0 1 0 0 -1 0 0 0 -1 0]
    [0 -1 0 0 0 -1 0 0 0 -1 0 0 0 -1 0 0]
    [0 -1 -1 -1 1 0 0 0 1 0 0 0 0 -1 -1 -1]
    [0 -1 0 0 0 -1 0 0 1 0 1 1 0 -1 0 0]
    [0 0 0 0 0 0 0 0 0 0 0 0 -1 -1 -1 -1]
]
b = -[0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, -1, 0, 0, -1, -1, 0, -1, 1, 0, 0, 1, 1, 0, 1]

S = LinearSystem{ZZ,NN}(A, b)
r = solve(S; output = :symbolics);
c = solve(S; output = :cones).cones

