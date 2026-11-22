# İsmail Tapan, POGA's symbolic version (https://github.com/ismltpn/POGA, branch symbolic.jl),
# birkhoff.jl.
# Review of 2026: written for the standalone POGASymbolic package (`using POGA`); now on alcyon's
# API (Polyhedral Omega with `output = :symbolics`, POGASymbolic's output, in
# alcyon.Combinatorics). Runs in alcyon's environment:
#   test/jl.sh --project=. scripts/Combinatorics/polyhedral_omega_birkhoff.jl
using alcyon
using alcyon.Combinatorics   # PolyhedralOmega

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
c, f, r = PolyhedralOmega(A, b; output = :symbolics);
c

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
c, f, r = PolyhedralOmega(A, b; output = :symbolics);
c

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

c, f, r = PolyhedralOmega(A, b; output = :symbolics);
c

