# Tests of Polyhedral Omega (src/LinearAlgebra/polyhedral_omega.jl; until the
# concept-placement pass packages/LinearAlgebra/polyhedral_omega.jl; formerly İsmail Tapan's
# implementation as a subpackage, packages/LinearAlgebra/PolyhedralOmega) on the test cases of
# the Polyhedral Omega prototype packages/LinearAlgebra/PolyhedralOmega.jl (alcyon-lab branch PO,
# Zafeirakis Zafeirakopoulos 2023-05; Expr support by İsmail Tapan 2023-10, poga po-expr). The
# prototype was removed from the tree (it is kept in the git history, commit 59276b56 / b98546b4);
# its EliminateLastCoordinateTestCase0 cases are copied here verbatim (struct name shortened).
#
# Each case: A, b and the expected cones (rays, apex, openness per cone) after eliminating
# coordinates of MacmahonLifting(A, b) with EliminateCoordinates. The prototype loop eliminated
# size(b, 1) coordinates, but the expected cones have dimension size(b, 1) (the lifted cone has
# dimension size(A, 2) + size(b, 1)), i.e. they were generated eliminating size(A, 2) coordinates (the same when A is square; for the
# non-square cases eliminating size(b, 1) gives cones of another dimension). So size(A, 2)
# coordinates are eliminated here. As in the prototype's test loop, cones of opposite sign with the
# same apex cancel. Checked:
#  1. the number of cones left, counted exactly as the prototype loop does (every pair of a
#     negative and a positive cone with equal apex removes two);
#  2. the cones left (opposite-sign cones with the same apex cancelled pairwise, one to one),
#     compared with the expected ones as sets of (apex, {(primitive ray, open?)}), the sign
#     being ignored (the cases do not record it).
# Mismatches are recorded as @test_broken (code not changed). Consolidation step 4: the 5
# mismatching cases have the same signed generating function as the expected cones (an
# equivalent decomposition); see the end of polyhedral_omega_prototype.jl.

PrototypeCase(A, b, rays, apex, openness) = (; A, b, rays, apex, openness)

const PROTOTYPE_CASES = [
    PrototypeCase([[0 10]; [-6 7]], [-7, 10], [[[0, 1], [7, 6]]], [[0, 10 / 7]], [[false, false]]),
    PrototypeCase([[0 -5]; [-8 -3]], [5, 4], [], [], []),
    PrototypeCase([[3 -7]; [8 4]], [8, -9], [[[1, 0], [7, 3]]], [[8 / 3, 0]], [[false, false]]),
    PrototypeCase([[3 3]; [3 -2]], [-1, 5], [[[1, 0], [2, 3]]], [[5 / 3, 0]], [[false, false]]),
    PrototypeCase([[-2 -5]; [-7 -1]], [-5, -9], [[[1, -7], [1, 0]], [[0, 1], [5, -2]], [[0, 1], [1, 0]], [[1, -7], [5, -2]]], [[9 / 7, 0], [0, 1], [0, 0], [40 / 33, 17 / 33]], [[true, true], [true, false], [false, false], [false, true]]),
    PrototypeCase([[-4 9]; [2 -8]; [-4 9]], [7, 8, -8], [], [], []),
    PrototypeCase([[-6 2]; [-1 1]; [-7 6]], [6, 6, -9], [[[0, 1, 2], [1, 1, -4]], [[1, 1, -4], [6, 7, -22]]], [[0, 6, 6], [45, 51, -174]], [[false, false], [true, false]]),
    PrototypeCase([[-10 -5]; [-1 -6]; [-2 7]], [-3, 6, 0], [], [], []),
    PrototypeCase([[-8 6]; [5 -7]; [6 -1]], [1, -10, -1], [[[1, 6, 28], [7, 5, -26]], [[0, 1, 6], [1, 0, -8]], [[0, 1, 6], [1, 6, 28]]], [[3 / 37, 55 / 37, 269 / 37], [0, 0, -1], [0, 1, 5]], [[true, false], [false, false], [true, false]]),
    PrototypeCase([[8 1]; [8 -9]; [-3 0]], [-1, 9, -7], [[[1, 0, 8], [9, 8, 80]], [[0, 1, 1], [1, 0, 8]], [[0, 1, 1], [9, 8, 80]]], [[9 / 8, 0, 10], [7 / 3, 0, 59 / 3], [7 / 3, 29 / 27, 560 / 27]], [[false, false], [false, true], [true, true]]),
    PrototypeCase([[-10 10]; [2 -7]; [9 -4]; [4 -5]], [2, -10, 0, -10], [[[0, 1, 10, -7], [4, 9, 50, -55]], [[0, 1, 10, -7], [1, 0, -10, 2]], [[4, 9, 50, -55], [5, 4, -10, -18]]], [[0, 0, -2, 10], [0, 0, -2, 10], [40 / 29, 90 / 29, 442 / 29, -260 / 29]], [[true, false], [false, false], [true, false]]),
    PrototypeCase([[-7 -10]; [5 2]; [9 -6]; [-8 0]], [-4, 1, -6, 0], [[[0, 1, -10, 2], [2, 3, -44, 16]], [[0, 1, -10, 2], [2, 3, -44, 16]], [[0, 1, -10, 2], [1, 0, -7, 5]], [[0, 1, -10, 2], [1, 0, -7, 5]]], [[0, 1, -6, 1], [0, 1, -6, 1], [0, 0, 4, -1], [0, 0, 4, -1]], [[true, false], [true, true], [false, true], [false, false]]),
    PrototypeCase([[-3 8]; [10 -3]; [9 -2]; [9 -5]], [3, -5, 3, -7], [[[1, 0, -3, 10], [2, 9, 66, -7]], [[2, 9, 66, -7], [5, 9, 57, 23]]], [[1 / 3, 0, -4, 25 / 3], [29 / 27, 10 / 3, 184 / 9, 155 / 27]], [[false, false], [true, false]]),
    PrototypeCase([[-2 0]; [-3 10]; [-4 5]; [-9 3]], [-5, 6, -4, 0], [[[1, 0, -2, -3], [1, 3, -2, 27]], [[0, 1, 0, 10], [1, 0, -2, -3]]], [[0, 0, 5, -6], [0, 0, 5, -6]], [[true, false], [false, false]]),
    PrototypeCase([[-1 5]; [9 -4]; [10 -5]; [-3 -9]], [-10, 1, 8, 0], [], [], []),
    PrototypeCase([[8 8 -4]; [-7 -3 9]; [-4 0 -1]], [6, -10, 3], [], [], []),
    PrototypeCase([[10 -8 9]; [5 -5 -6]; [1 -10 -3]], [2, 6, -10], [[[3, 0, 1], [5, -1, 5], [6, 0, 5]], [[1, 1, 0], [5, -1, 5], [10, 1, 0]], [[1, 0, 0], [1, 1, 0], [6, 0, 5]]], [[26 / 3, 0, 56 / 9], [22 / 9, 56 / 45, 0], [6 / 5, 0, 0]], [[false, true, true], [true, false, false], [false, false, false]]),
    PrototypeCase([[7 5 -3]; [5 -2 3]; [4 -10 -8]], [-4, -8, 0], [[[0, 1, 0], [0, 4, -5], [5, 2, 0]], [[0, 0, 1], [0, 1, 0], [1, 0, 0]], [[0, 0, 1], [0, 4, -5], [2, 0, 1]]], [[0, 0, 0], [0, 0, 0], [0, 0, 0]], [[true, true, false], [false, false, false], [true, false, false]]),
    PrototypeCase([[2 0 1]; [10 7 -8]; [-4 -3 3]], [7, 4, 7], [], [], []),
    PrototypeCase([[-3 -3 -9]; [-9 -9 3]; [-7 -5 6]], [-6, -5, 9], [], [], []),
    PrototypeCase([[-1 -5 10]; [-6 -7 -8]; [-9 8 1]; [-1 2 8]], [-7, 0, 0, -4], [[[7, -6, 0, 23], [8, 9, 0, -53], [19, 26, -37, -519]], [[1, 0, 0, -1], [1, 0, 9, 89], [8, 9, 0, -53]], [[0, 0, 1, 10], [0, 1, 0, -5], [1, 0, 0, -1]], [[0, 0, 1, 10], [0, 8, -7, -110], [4, 0, -3, -34]], [[0, 1, 0, -5], [0, 8, -7, -110], [7, -6, 0, 23]], [[1, 0, 9, 89], [4, 0, -3, -34], [19, 26, -37, -519]]], [[0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7]], [[true, true, true], [true, false, false], [false, false, false], [true, false, false], [true, true, false], [true, true, false]]),
    PrototypeCase([[4 6 7]; [-1 8 -6]; [7 10 4]; [9 8 -1]], [10, -7, -3, -4], [[[1, 0, 0, 4], [6, 0, -1, 17], [8, 1, 0, 38]], [[0, 0, 1, 7], [0, 3, 4, 46], [6, 0, -1, 17]], [[0, 0, 1, 7], [0, 1, 0, 6], [1, 0, 0, 4]]], [[7, 0, 0, 18], [0, 0, 7 / 6, -11 / 6], [0, 0, 0, -10]], [[true, true, false], [true, false, false], [false, false, false]]),
    PrototypeCase([[-10 2 5]; [-4 2 -2]; [5 5 6]; [1 -5 6]], [3, -6, 3, 3], [[[0, 0, 1, 5], [0, 1, 1, 7], [1, 0, -2, -20]], [[0, 0, 1, 5], [0, 6, 5, 37], [6, 0, -1, -65]], [[1, 0, -2, -20], [1, 11, 9, 57], [6, 0, -1, -65]]], [[0, 0, 3, 12], [0, 0, 1 / 2, -1 / 2], [15 / 11, 0, 3 / 11, -168 / 11]], [[true, false, false], [false, false, false], [true, false, true]]),
    PrototypeCase([[1 5 -8]; [-9 9 -8]; [-2 1 -4]; [1 9 0]], [1, 2, 10, -3], [[[0, 1, 0, 5], [0, 4, 1, 12], [1, 2, 0, 11]]], [[0, 10, 0, 49]], [[false, false, false]]),
    PrototypeCase([[0 -10 6]; [10 -6 8]; [-6 0 -1]; [0 -9 -8]], [-7, 3, 9, -9], [], [], []),
    PrototypeCase([[-2 2 4 0]; [-10 8 10 0]; [7 4 -4 4]; [-2 -6 -5 8]], [-1, -2, 7, 5], [[[4, 5, 0, -12], [16, 20, 0, 19], [28, -32, 0, -17], [164, -130, 268, 111]], [[4, 0, 4, -3], [8, 0, 8, 7], [12, 0, 64, 43], [164, -130, 268, 111]], [[0, 0, 0, 1], [0, 0, 1, 1], [0, 1, 0, -1], [4, 0, 0, -7]], [[0, 1, 0, -1], [0, 3, 14, 11], [0, 4, 0, 3], [28, -32, 0, -17]], [[0, 0, 0, 1], [4, 0, 0, -7], [4, 0, 4, -3], [4, 5, 0, -12]]], [[25 / 67, 29 / 134, 0, 59 / 67], [42 / 65, 0, 29 / 65, 277 / 260], [0, 0, 0, 7 / 4], [0, 9 / 14, 0, 31 / 28], [1 / 5, 0, 0, 7 / 5]], [[true, false, true, false], [true, false, false, true], [false, false, false, false], [true, false, false, false], [false, true, false, false]]),
    PrototypeCase([[4 -10 9 3]; [0 -3 -9 5]; [0 -2 -3 10]; [-1 5 4 6]], [-1, -9, -7, -5], [[[0, 0, 1, 0], [0, 0, 5, 9], [0, 3, -1, 0], [1, 0, 0, 0]], [[1, 0, 0, 0], [4, 0, 1, 0], [11, 3, -1, 0], [74, 0, 5, 9]], [[1, 0, 0, 0], [4, 0, 1, 0], [5, 1, 0, 0], [6, 0, 0, 1]], [[0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0], [1, 0, 0, 0]], [[1, 0, 0, 0], [5, 2, 0, 0], [39, 12, -4, 0], [41, 20, 0, 12]], [[1, 0, 0, 0], [5, 1, 0, 0], [11, 3, -1, 0], [43, 5, 0, 3]], [[0, 1, 0, 0], [0, 3, 0, 10], [0, 9, 10, 0], [5, 2, 0, 0]], [[0, 3, -1, 0], [0, 9, 10, 0], [0, 72, 41, 117], [39, 12, -4, 0]]], [[0, 0, 1, 0], [9, 0, 1, 0], [5, 0, 0, 0], [0, 0, 0, 0], [29 / 4, 3, 0, 0], [20, 3, 0, 0], [0, 1 / 10, 0, 0], [0, 10 / 13, 29 / 39, 0]], [[true, false, false, false], [true, true, false, false], [true, false, false, false], [false, false, false, false], [false, true, true, false], [true, true, true, false], [true, false, false, false], [true, true, false, false]]),
    PrototypeCase([[-9 -1 5 1]; [-8 -6 -2 -6]; [3 9 -1 -2]; [-10 -6 5 1]], [8, 4, -6, 4], [], [], []),
    PrototypeCase([[10 -7 -9 6]; [4 -1 -9 5]; [3 -4 -4 6]; [-10 3 7 1]], [-3, -4, -7, 5], [[[0, 1, 0, -3], [0, 6, 0, 7], [0, 51, -25, 22], [5, 14, 0, 8]], [[9, 0, -26, -54], [22, 0, 27, 31], [51, 0, 70, 20], [142, 163, 115, 126]], [[0, 0, 0, 1], [0, 0, 1, -7], [0, 1, 0, -3], [1, 0, 0, 10]], [[0, 0, 2, 3], [0, 0, 5, 9], [0, 9, 29, 54], [9, 0, -26, -54]], [[0, 0, 1, -7], [0, 0, 2, 3], [0, 51, -25, 22], [51, 0, 70, 20]]], [[0, 33 / 25, 0, 26 / 25], [27 / 326, 0, 124 / 163, 82 / 163], [0, 0, 0, 5], [0, 0, 1, 1], [0, 0, 11 / 17, 8 / 17]], [[true, false, true, false], [true, false, true, false], [false, false, false, false], [true, false, false, false], [true, false, false, false]]),
    PrototypeCase([[1 -3 7 5]; [-4 9 -6 7]; [-9 -8 8 -4]; [-4 6 3 -3]], [-7, 8, 0, 7], [[[0, 1, -23, -21], [0, 1, 4, 6], [0, 8, 5, -6], [324, 149, 893, 759]], [[0, 0, 1, 1], [0, 0, 7, 6], [0, 1, -23, -21], [3, 0, 40, 36]], [[0, 1, 1, 0], [0, 2, 3, 0], [0, 8, 5, -6], [24, 86, 113, 0]]], [[0, 80 / 81, 131 / 81, 34 / 27], [0, 0, 73 / 3, 22], [0, 8 / 3, 8 / 3, 0]], [[true, false, false, false], [false, false, false, false], [false, false, true, false]]),
]

const PO = alcyon.Geometry              # MacmahonLifting (LinearAlgebra until the concept-placement pass)
const PG = alcyon.Geometry               # EliminateCoordinates
const PV = (Value = alcyon.Arithmetic.Symbolic{alcyon.Algebra.QQ},)   # the entries (alcyon.Symbolic.Value until 2026)

torat(x::PV.Value) = torat(x.val)
torat(x::Integer) = Rational{BigInt}(x)
torat(x::Rational) = Rational{BigInt}(x)
torat(x::AbstractFloat) = Rational{BigInt}(rationalize(x))

primitive_int(v) = (w = torat.(v); g = gcd(w); iszero(g) ? w : w .// g)

conekey(apex, rays, openness) =
    (torat.(apex), Set(zip([primitive_int(r) for r in rays], openness)))

function result_cones(A, b)
    cone = PO.MacmahonLifting(Matrix{PV.Value}(A), Vector{PV.Value}(b))
    comb = PG.EliminateCoordinates(cone, size(A, 2))
    return [c for (c, count) in comb.cones for _ in 1:count]
end

# 1. the prototype's count
function prototype_count(res)
    total = length(res)
    for n in filter(c -> !c.sign, res), p in filter(c -> c.sign, res)
        torat.(n.apex) == torat.(p.apex) && (total -= 2)
    end
    return total
end

# 2. one-to-one cancellation, then the remaining cones as keys
function remaining_keys(res)
    left = collect(res)
    changed = true
    while changed
        changed = false
        for i in eachindex(left), j in eachindex(left)
            if left[i].sign && !left[j].sign && torat.(left[i].apex) == torat.(left[j].apex)
                deleteat!(left, sort([i, j]))
                changed = true
                break
            end
        end
    end
    return sort([conekey(c.apex, [r.direction for r in c.rays], c.openness) for c in left]; by = string)
end

expected_keys(case) =
    sort([conekey(case.apex[k], case.rays[k], case.openness[k]) for k in eachindex(case.rays)]; by = string)
