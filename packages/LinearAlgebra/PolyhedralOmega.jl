using LinearAlgebra # for I
using IterTools

include("../SmithNormalForm/src/SmithNormalForm.jl")


function MacmahonLifting(A::Matrix{T}, b::Vector{T})::Cone{T} where {T<:NumberOrExpr}
    size_a = size(A)
    Id = Matrix{T}(Matrix(1I, size_a[2], size_a[2]))
    new_matrix = vcat(Id, A)
    apex = append!(zeros(T, size_a[2]), -b)
    openness = zeros(Bool, size_a[2])
    rays = convert(Vector{Vector{NumberOrExpr}}, collect(eachcol(new_matrix)))
    # return Cone{NumberOrExpr}(rays, apex, openness)
    """
    println("MachMahon Create Cone Types")
    println("Rays:", typeof(rays))
    println("Apex:", typeof(apex))
    println("Openness:", typeof(openness))
    """
    return Cone(rays, apex, openness)
end

function MacmahonLifting(A::Matrix{T}, b::Vector{T}, f::Vector{T})::Cone{T} where {T<:NumberOrExpr}
    size_a = size(A)
    Id = Matrix{T}(Matrix(1I, size_a[2], size_a[2]))
    new_matrix = vcat(Id, transpose(f), A)
    apex = append!(zeros(T, size_a[2]), [Expr(Symbol('a'))], -b)
    openness = zeros(Bool, size_a[2])
    rays = convert(Vector{Vector{NumberOrExpr}}, collect(eachcol(new_matrix)))
    """
    println("MachMahon v2 Create Cone Types")
    println("Rays:", typeof(rays))
    println("\t", rays)
    println("Apex:", typeof(apex))
    println("\t", apex)
    println("Openness:", typeof(openness))
    println("\t", openness)
    """
    return Cone(rays, apex, openness)
end


function EliminateLastCoordinate(cone::Cone{T})::Vector{Cone{T}} where {T<:NumberOrExpr}
    p_indices = Vector{Int}([])
    n_indices = Vector{Int}([])
    result = Vector{Cone{T}}([])
    indices::Vector{Int} = []
    for i in eachindex(cone.rays)
        if cone.rays[i].direction.coordinates[end] > 0
            push!(p_indices, i)
        elseif cone.rays[i].direction.coordinates[end] < 0
            push!(n_indices, i)
        end
    end

    last_apex = cone.apex.coordinates[end]
    if last_apex < 0 #|| last_apex == 0 # && size(p_indices, 1) <= size(n_indices, 1) && size(p_indices, 1) >= 1
        indices = p_indices
    else
        indices = n_indices
        # TODO: make the cone prim
        rays = collect(map(r -> Ray{T}(r.direction.coordinates[1:end-1], Vertex(r.apex.coordinates[1:end-1])), cone.rays))
        push!(result, Cone(rays, cone.apex.coordinates[1:end-1], cone.openess[:]))
    end
    for j in indices
        L = Vector{Ray}([])
        for (i, ray) in enumerate(cone.rays)
            if i == j
                push!(L, (last_apex >= 0 ? -1 : 1) * ray)
            else
                ray_sum = -ray * cone.rays[j].direction.coordinates[end] + cone.rays[j] * ray.direction.coordinates[end]
                push!(L, (last_apex >= 0 ? 1 : -1) * ray_sum)
            end
        end

        openness = deepcopy(cone.openess)
        openness[j] = false

        rays = collect(map(r -> primitive(Ray{T}(r.direction.coordinates[1:end-1], Vertex(r.apex.coordinates[1:end-1]))), L))
        # print(typeof(last_apex))
        # print(typeof(cone.rays[j].direction.coordinates[end]))
        apex = Vector{T}(cone.apex.coordinates .+ cone.rays[j].direction.coordinates * ((-last_apex) // cone.rays[j].direction.coordinates[end]))[1:end-1]

        new_cone = Cone(rays, apex, openness, cone.sign)
        new_cone = flip(new_cone)
        push!(result, new_cone)
    end
    return result
end
Number

function EliminateLastCoordinate2(cone::Cone{T})::Vector{Cone{T}} where {T<:NumberOrExpr}
    result = Vector{Cone{T}}([])
    last_apex = cone.apex.coordinates[end]
    indices = []
    if last_apex < 0
        for j in eachindex(cone.rays)
            if cone.rays[j].direction.coordinates[end] > 0
                push!(indices, j)
            end
        end
    else
        for j in eachindex(cone.rays)
            if cone.rays[j].direction.coordinates[end] < 0
                push!(indices, j)
            end
        end
        rays = collect(map(r -> Ray{T}(r.direction.coordinates[1:end-1], Vertex(r.apex.coordinates[1:end-1])), cone.rays))
        push!(result, Cone(rays, cone.apex.coordinates[1:end-1], cone.openess[:]))
    end
    for j in indices
        ray_j = cone.rays[j]
        rays = Vector{Ray{T}}([])
        for (i, ray_i) in enumerate(cone.rays)
            sign = last_apex >= 0 ? 1 : -1
            if i == j
                ray = -sign * ray_i
            else
                ray = sign * (ray_j * ray_i.direction.coordinates[end] - ray_i * ray_j.direction.coordinates[end])
            end
            reduced_ray = primitive(Ray{T}(ray.direction.coordinates[1:end-1], Vertex(ray.apex.coordinates[1:end-1])))
            push!(rays, reduced_ray)
        end

        # println(typeof(cone))
        # println(typeof(cone.rays[j].direction.coordinates[end]))
        # println(cone.rays[j].direction.coordinates[end])
        apex = Vector{T}(cone.apex.coordinates - (last_apex // ray_j.direction.coordinates[end]) * ray_j.direction.coordinates)
        reduced_apex = apex[1:end-1]

        openness = deepcopy(cone.openess)
        openness[j] = false

        new_cone = Cone(rays, reduced_apex, openness, cone.sign)
        new_cone = flip(new_cone)
        push!(result, new_cone)
    end
    return result
end

cone_inners_noe = EliminateLastCoordinate(cone_outer_noe);
cone_inners_noe2 = EliminateLastCoordinate2(cone_outer_noe);
cone_inners_noeb
cone_inners_noe2

function EliminateCoordinates(cone::Cone{T}, k::Int) where {T<:NumberOrExpr}
    res = EliminateLastCoordinate(cone)
    inner_res = []
    for i = 1:(k-1)
        for j in eachindex(res)
            eres = EliminateLastCoordinate(res[j])
            append!(inner_res, eres)
        end
        # println("$(i): $(size(res,1)) $(size(inner_res,1))")
        res = inner_res
        inner_res = []
        # println("$(i): $(size(res,1)) $(size(inner_res,1))")
    end
    return res
end

function EliminateCoordinates2(cone::Cone{T}, k::Int) where {T<:NumberOrExpr}
    res = EliminateLastCoordinate2(cone)
    inner_res = []
    for i = 1:(k-1)
        for j in eachindex(res)
            eres = EliminateLastCoordinate2(res[j])
            append!(inner_res, eres)
        end
        # println("$(i): $(size(res,1)) $(size(inner_res,1))")
        res = inner_res
        inner_res = []
        # println("$(i): $(size(res,1)) $(size(inner_res,1))")
    end
    return res
end


function EnumerateFundamentalParallelepiped(cone::Cone{T}) where {T<:NumberOrExpr}
    # TODO
    vrep = vrep_matrix(cone)
    println("VREP:", vrep)
    SMFRes = SmithNormalForm.smith(vrep)
    S = SmithNormalForm.diagm(SMFRes)
    Uinv = SMFRes.Sinv
    Winv = SMFRes.Tinv
    dimension = size(vrep, 2) # num of rows
    ambientDimension = size(vrep, 1) # num of cols

    diagonals = Int64[]
    for i in 1:dimension
        if (i <= size(S, 1) && i <= size(S, 2))
            push!(diagonals, S[i, i])
        end
    end

    lastDiagonal = diagonals[end]

    # sprime = [Integer(sk / si) for si in s]
    primeDiagonals = Int64[]
    for d in diagonals
        push!(primeDiagonals, Int64(lastDiagonal // d))
    end
    println("Prime diagonals: ", primeDiagonals)

    # qhat = Uinv * q
    apex = cone.apex.coordinates
    println("q: ", apex, "\nV: ", vrep)

    println("uinv: ", Uinv)

    qhat = Uinv * apex
    println("qhat: ", qhat)

    # Wprime
    Wprime = [Winv[j, i] * primeDiagonals[i] for i = 1:dimension, j = 1:dimension] #Winv * primeDiagonals
    println("wprime: ", Wprime)

    # qtrans
    qtrans = [sum([-Wprime[j, i] * qhat[i] for i = 1:dimension]) for j = 1:dimension]
    println("qtrans: ", qtrans)

    #qfrac
    qfrac = [qtrans[i] - floor.(Int, qtrans[i]) for i = 1:dimension]
    println("qfrac: ", qfrac)

    #qint
    qint = [floor.(Int, qi) for qi in qtrans]
    println("qint: ", qint)



    #qsummand
    qsummand = [Int64(qi) for qi in (lastDiagonal * apex + vrep * qfrac)]
    #println("qsummand", qsummand)

    #openness
    openness = [(qfrac[j] == 0 ? cone.openess[j] : 0) for j in 1:dimension]
    #println("openness: ", openness)

    #bigP
    #res1 = [[1:1:diagonals[i];] for i= 1:dimension]
    #println("res1: ", res1)

    # CartesianProduct( *[xrange(s[i]) for i in 1:k] )
    L = []
    P = []
    for v in IterTools.product([1:diagonals[i] for i in 1:dimension]...)
        push!(P, v)
        innerRes = []
        j = 1
        for qj in qint
            inner = 0
            i = 1
            for vi in v
                inner += Wprime[i, j] * vi
                i += 1
            end
            inner += qj
            inner = inner % lastDiagonal

            if inner == 0 && cone.openess[j]
                inner = lastDiagonal
            end
            append!(innerRes, inner)
            j += 1
        end
        #println("inneerres: ", innerRes)

        outerRes = []
        for l in 1:ambientDimension
            outer = 0
            j = 1
            for innerResi in innerRes
                outer += vrep[l, j] * innerResi
                j += 1
            end
            append!(outerRes, outer) # outerRes is an integral vector
        end
        #println("outerRes: ", outerRes)
        #push!(L, tuple(collect( ((ai + bi) / lastDiagonal) for (ai,bi) in collect(zip(outerRes, qsummand)) )))
        push!(L, collect(Int64((ai + bi) / lastDiagonal) for (ai, bi) in collect(zip(outerRes, qsummand))))
    end
    return L
end

function solve(A::Matrix{T}, b::Vector{T}) where {T<:NumberOrExpr}
    # TODO add rational function
    macmahon = MacmahonLifting(A, b)
    for cone in EliminateLastCoordinate(macmahon,)
        fp = EnumerateFundamentalParallelepiped(cone)
        println(fp)
    end
    return false
end

NoE = NumberOrExpr

A = Matrix{NoE}([[-2 -1 -1]; [-1 -2 -1]; [-1 -1 -2]])
b = Vector{NoE}([-5, 5, -3])
f = Vector{NoE}([1, 1, 1])

o = EliminateCoordinates(cone_outer_noe, 3)

A = Matrix{NoE}([1 -1])
b = Vector{NoE}([0])

c = MacmahonLifting(A, b)

cone = c

w(4)

c
EliminateLastCoordinate(c)
o

A = Matrix{Int64}([[-2 -1 -1]; [-1 -2 -1]; [-1 -1 -2]])
b = [-5, -5, -3]

A = Matrix{NoE}([[1 1]; [-6 1]])
b = Vector{NoE}([-1, 0])
f = Vector{NoE}([1, 1])
#  SymbolicCone([1 0; 2 1; -1 -1], [0.0, 1.0, -2.0], Bool[0, 0], 1, #undef, #undef)
cone_outer_noe = MacmahonLifting(A, b)
cone_outer_noe = MacmahonLifting(A, b, f)
cone_inners_noe = EliminateLastCoordinate(cone_outer_noe)
cone_inners_noe2 = EliminateLastCoordinate2(cone_outer_noe)
flip(cone_inners_noe[1])

EliminateCoordinates(cone_outer_noe, 3)




A = Matrix{NoE}([[1 1 1]; [1 1 1]; [1 1 1]])
b = Vector{NoE}([10, 10, 10])
cone_inners_noe

EnumerateFundamentalParallelepiped(cone_outer_noe)

cone = cone_outer_noe

vrep_matrix(cone_outer_noe)




cone_inners_noe[1]
cone_inners_i_noe = EliminateLastCoordinate(cone_inners_noe[1])

new_res = EliminateLastCoordinate(cone_inners_i_noe[1]);
new_res

cone_outer_noe

r = Ray{NoE}(Vector{NoE}([-1.0, -0.0, -1.0, 2.0]))

r

primitive(r)
r.direction.coordinates
fc = collect(map(x -> Integer(x), filter(x -> isinteger(x), r.direction.coordinates)))
fc

map(x -> Integer(x), r.direction.coordinates)

gcd(fc)


for i in eachindex(cone_outer_noe.rays)
    if cone_outer_noe.rays[i].direction.coordinates[end] > 0
        push!(p_indices, i)
    elseif cone_outer_noe.rays[i].direction.coordinates[end] < 0
        push!(n_indices, i)
    end
end

p_indices
n_indices

primitive(Ray{Number}(Vector{Number}([0])))


struct EliminateLastCoordinateTestCase0{T<:NumberOrExpr}
    # constructor
    A::Matrix{T}
    b::Vector{T}

    # expected result
    rays::Vector{Vector{Vector{T}}}
    apex::Vector{Vector{T}}
    openness::Vector{Vector{Bool}}
end

a = EliminateLastCoordinateTestCase0{NoE}(
    [[4 7]; [-9 -8]],
    [-9, 5],
    [[[0, 1], [1, 0]]],
    [[0, 0]],
    [[false, false]]
)



test_cases = [
    EliminateLastCoordinateTestCase0{NoE}([[0 10]; [-6 7]], [-7, 10], [[[0, 1], [7, 6]]], [[0, 10 / 7]], [[false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[0 -5]; [-8 -3]], [5, 4], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[3 -7]; [8 4]], [8, -9], [[[1, 0], [7, 3]]], [[8 / 3, 0]], [[false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[3 3]; [3 -2]], [-1, 5], [[[1, 0], [2, 3]]], [[5 / 3, 0]], [[false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-2 -5]; [-7 -1]], [-5, -9], [[[1, -7], [1, 0]], [[0, 1], [5, -2]], [[0, 1], [1, 0]], [[1, -7], [5, -2]]], [[9 / 7, 0], [0, 1], [0, 0], [40 / 33, 17 / 33]], [[true, true], [true, false], [false, false], [false, true]]),
    EliminateLastCoordinateTestCase0{NoE}([[-4 9]; [2 -8]; [-4 9]], [7, 8, -8], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[-6 2]; [-1 1]; [-7 6]], [6, 6, -9], [[[0, 1, 2], [1, 1, -4]], [[1, 1, -4], [6, 7, -22]]], [[0, 6, 6], [45, 51, -174]], [[false, false], [true, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-10 -5]; [-1 -6]; [-2 7]], [-3, 6, 0], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[-8 6]; [5 -7]; [6 -1]], [1, -10, -1], [[[1, 6, 28], [7, 5, -26]], [[0, 1, 6], [1, 0, -8]], [[0, 1, 6], [1, 6, 28]]], [[3 / 37, 55 / 37, 269 / 37], [0, 0, -1], [0, 1, 5]], [[true, false], [false, false], [true, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[8 1]; [8 -9]; [-3 0]], [-1, 9, -7], [[[1, 0, 8], [9, 8, 80]], [[0, 1, 1], [1, 0, 8]], [[0, 1, 1], [9, 8, 80]]], [[9 / 8, 0, 10], [7 / 3, 0, 59 / 3], [7 / 3, 29 / 27, 560 / 27]], [[false, false], [false, true], [true, true]]),
    EliminateLastCoordinateTestCase0{NoE}([[-10 10]; [2 -7]; [9 -4]; [4 -5]], [2, -10, 0, -10], [[[0, 1, 10, -7], [4, 9, 50, -55]], [[0, 1, 10, -7], [1, 0, -10, 2]], [[4, 9, 50, -55], [5, 4, -10, -18]]], [[0, 0, -2, 10], [0, 0, -2, 10], [40 / 29, 90 / 29, 442 / 29, -260 / 29]], [[true, false], [false, false], [true, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-7 -10]; [5 2]; [9 -6]; [-8 0]], [-4, 1, -6, 0], [[[0, 1, -10, 2], [2, 3, -44, 16]], [[0, 1, -10, 2], [2, 3, -44, 16]], [[0, 1, -10, 2], [1, 0, -7, 5]], [[0, 1, -10, 2], [1, 0, -7, 5]]], [[0, 1, -6, 1], [0, 1, -6, 1], [0, 0, 4, -1], [0, 0, 4, -1]], [[true, false], [true, true], [false, true], [false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-3 8]; [10 -3]; [9 -2]; [9 -5]], [3, -5, 3, -7], [[[1, 0, -3, 10], [2, 9, 66, -7]], [[2, 9, 66, -7], [5, 9, 57, 23]]], [[1 / 3, 0, -4, 25 / 3], [29 / 27, 10 / 3, 184 / 9, 155 / 27]], [[false, false], [true, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-2 0]; [-3 10]; [-4 5]; [-9 3]], [-5, 6, -4, 0], [[[1, 0, -2, -3], [1, 3, -2, 27]], [[0, 1, 0, 10], [1, 0, -2, -3]]], [[0, 0, 5, -6], [0, 0, 5, -6]], [[true, false], [false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-1 5]; [9 -4]; [10 -5]; [-3 -9]], [-10, 1, 8, 0], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[8 8 -4]; [-7 -3 9]; [-4 0 -1]], [6, -10, 3], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[10 -8 9]; [5 -5 -6]; [1 -10 -3]], [2, 6, -10], [[[3, 0, 1], [5, -1, 5], [6, 0, 5]], [[1, 1, 0], [5, -1, 5], [10, 1, 0]], [[1, 0, 0], [1, 1, 0], [6, 0, 5]]], [[26 / 3, 0, 56 / 9], [22 / 9, 56 / 45, 0], [6 / 5, 0, 0]], [[false, true, true], [true, false, false], [false, false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[7 5 -3]; [5 -2 3]; [4 -10 -8]], [-4, -8, 0], [[[0, 1, 0], [0, 4, -5], [5, 2, 0]], [[0, 0, 1], [0, 1, 0], [1, 0, 0]], [[0, 0, 1], [0, 4, -5], [2, 0, 1]]], [[0, 0, 0], [0, 0, 0], [0, 0, 0]], [[true, true, false], [false, false, false], [true, false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[2 0 1]; [10 7 -8]; [-4 -3 3]], [7, 4, 7], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[-3 -3 -9]; [-9 -9 3]; [-7 -5 6]], [-6, -5, 9], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[-1 -5 10]; [-6 -7 -8]; [-9 8 1]; [-1 2 8]], [-7, 0, 0, -4], [[[7, -6, 0, 23], [8, 9, 0, -53], [19, 26, -37, -519]], [[1, 0, 0, -1], [1, 0, 9, 89], [8, 9, 0, -53]], [[0, 0, 1, 10], [0, 1, 0, -5], [1, 0, 0, -1]], [[0, 0, 1, 10], [0, 8, -7, -110], [4, 0, -3, -34]], [[0, 1, 0, -5], [0, 8, -7, -110], [7, -6, 0, 23]], [[1, 0, 9, 89], [4, 0, -3, -34], [19, 26, -37, -519]]], [[0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7], [0, 0, 0, 7]], [[true, true, true], [true, false, false], [false, false, false], [true, false, false], [true, true, false], [true, true, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[4 6 7]; [-1 8 -6]; [7 10 4]; [9 8 -1]], [10, -7, -3, -4], [[[1, 0, 0, 4], [6, 0, -1, 17], [8, 1, 0, 38]], [[0, 0, 1, 7], [0, 3, 4, 46], [6, 0, -1, 17]], [[0, 0, 1, 7], [0, 1, 0, 6], [1, 0, 0, 4]]], [[7, 0, 0, 18], [0, 0, 7 / 6, -11 / 6], [0, 0, 0, -10]], [[true, true, false], [true, false, false], [false, false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-10 2 5]; [-4 2 -2]; [5 5 6]; [1 -5 6]], [3, -6, 3, 3], [[[0, 0, 1, 5], [0, 1, 1, 7], [1, 0, -2, -20]], [[0, 0, 1, 5], [0, 6, 5, 37], [6, 0, -1, -65]], [[1, 0, -2, -20], [1, 11, 9, 57], [6, 0, -1, -65]]], [[0, 0, 3, 12], [0, 0, 1 / 2, -1 / 2], [15 / 11, 0, 3 / 11, -168 / 11]], [[true, false, false], [false, false, false], [true, false, true]]),
    EliminateLastCoordinateTestCase0{NoE}([[1 5 -8]; [-9 9 -8]; [-2 1 -4]; [1 9 0]], [1, 2, 10, -3], [[[0, 1, 0, 5], [0, 4, 1, 12], [1, 2, 0, 11]]], [[0, 10, 0, 49]], [[false, false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[0 -10 6]; [10 -6 8]; [-6 0 -1]; [0 -9 -8]], [-7, 3, 9, -9], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[-2 2 4 0]; [-10 8 10 0]; [7 4 -4 4]; [-2 -6 -5 8]], [-1, -2, 7, 5], [[[4, 5, 0, -12], [16, 20, 0, 19], [28, -32, 0, -17], [164, -130, 268, 111]], [[4, 0, 4, -3], [8, 0, 8, 7], [12, 0, 64, 43], [164, -130, 268, 111]], [[0, 0, 0, 1], [0, 0, 1, 1], [0, 1, 0, -1], [4, 0, 0, -7]], [[0, 1, 0, -1], [0, 3, 14, 11], [0, 4, 0, 3], [28, -32, 0, -17]], [[0, 0, 0, 1], [4, 0, 0, -7], [4, 0, 4, -3], [4, 5, 0, -12]]], [[25 / 67, 29 / 134, 0, 59 / 67], [42 / 65, 0, 29 / 65, 277 / 260], [0, 0, 0, 7 / 4], [0, 9 / 14, 0, 31 / 28], [1 / 5, 0, 0, 7 / 5]], [[true, false, true, false], [true, false, false, true], [false, false, false, false], [true, false, false, false], [false, true, false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[4 -10 9 3]; [0 -3 -9 5]; [0 -2 -3 10]; [-1 5 4 6]], [-1, -9, -7, -5], [[[0, 0, 1, 0], [0, 0, 5, 9], [0, 3, -1, 0], [1, 0, 0, 0]], [[1, 0, 0, 0], [4, 0, 1, 0], [11, 3, -1, 0], [74, 0, 5, 9]], [[1, 0, 0, 0], [4, 0, 1, 0], [5, 1, 0, 0], [6, 0, 0, 1]], [[0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0], [1, 0, 0, 0]], [[1, 0, 0, 0], [5, 2, 0, 0], [39, 12, -4, 0], [41, 20, 0, 12]], [[1, 0, 0, 0], [5, 1, 0, 0], [11, 3, -1, 0], [43, 5, 0, 3]], [[0, 1, 0, 0], [0, 3, 0, 10], [0, 9, 10, 0], [5, 2, 0, 0]], [[0, 3, -1, 0], [0, 9, 10, 0], [0, 72, 41, 117], [39, 12, -4, 0]]], [[0, 0, 1, 0], [9, 0, 1, 0], [5, 0, 0, 0], [0, 0, 0, 0], [29 / 4, 3, 0, 0], [20, 3, 0, 0], [0, 1 / 10, 0, 0], [0, 10 / 13, 29 / 39, 0]], [[true, false, false, false], [true, true, false, false], [true, false, false, false], [false, false, false, false], [false, true, true, false], [true, true, true, false], [true, false, false, false], [true, true, false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[-9 -1 5 1]; [-8 -6 -2 -6]; [3 9 -1 -2]; [-10 -6 5 1]], [8, 4, -6, 4], [], [], []),
    EliminateLastCoordinateTestCase0{NoE}([[10 -7 -9 6]; [4 -1 -9 5]; [3 -4 -4 6]; [-10 3 7 1]], [-3, -4, -7, 5], [[[0, 1, 0, -3], [0, 6, 0, 7], [0, 51, -25, 22], [5, 14, 0, 8]], [[9, 0, -26, -54], [22, 0, 27, 31], [51, 0, 70, 20], [142, 163, 115, 126]], [[0, 0, 0, 1], [0, 0, 1, -7], [0, 1, 0, -3], [1, 0, 0, 10]], [[0, 0, 2, 3], [0, 0, 5, 9], [0, 9, 29, 54], [9, 0, -26, -54]], [[0, 0, 1, -7], [0, 0, 2, 3], [0, 51, -25, 22], [51, 0, 70, 20]]], [[0, 33 / 25, 0, 26 / 25], [27 / 326, 0, 124 / 163, 82 / 163], [0, 0, 0, 5], [0, 0, 1, 1], [0, 0, 11 / 17, 8 / 17]], [[true, false, true, false], [true, false, true, false], [false, false, false, false], [true, false, false, false], [true, false, false, false]]),
    EliminateLastCoordinateTestCase0{NoE}([[1 -3 7 5]; [-4 9 -6 7]; [-9 -8 8 -4]; [-4 6 3 -3]], [-7, 8, 0, 7], [[[0, 1, -23, -21], [0, 1, 4, 6], [0, 8, 5, -6], [324, 149, 893, 759]], [[0, 0, 1, 1], [0, 0, 7, 6], [0, 1, -23, -21], [3, 0, 40, 36]], [[0, 1, 1, 0], [0, 2, 3, 0], [0, 8, 5, -6], [24, 86, 113, 0]]], [[0, 80 / 81, 131 / 81, 34 / 27], [0, 0, 73 / 3, 22], [0, 8 / 3, 8 / 3, 0]], [[true, false, false, false], [false, false, false, false], [false, false, true, false]]),
];

for (i, test_case) in enumerate(test_cases)
    if i != 9
        continue
    end
    A = test_case.A
    b = test_case.b
    cone = MacmahonLifting(A, b)
    expected_cone_rays = test_case.rays
    expected_cone_apexes = test_case.apex
    expected_cone_opennesses = test_case.openness
    res::Vector = EliminateCoordinates(cone, size(b, 1))
    res2::Vector = EliminateCoordinates2(cone, size(b, 1))
    total_con_res = size(res, 1)
    for n_cone in filter(x -> !x.sign, res)
        for p_cone in filter(x -> x.sign, res)
            println("---")
            println(n_cone)
            println(p_cone)
            if n_cone.apex.coordinates == p_cone.apex.coordinates
                println("✅SAME")
                total_con_res -= 2
            else
                println("NOT SAME")
            end
        end
    end
    total_con_res2 = size(res2, 1)
    for n_cone in filter(x -> !x.sign, res2)
        for p_cone in filter(x -> x.sign, res2)
            if n_cone.apex.coordinates == p_cone.apex.coordinates
                total_con_res2 -= 2
            end
        end
    end
    if total_con_res != size(expected_cone_rays, 1)
        print("[$(lpad(i,2," "))] ❌ Error $(total_con_res) != $(size(expected_cone_rays, 1))\t")
    else
        print("[$(lpad(i,2," "))] ✅ Passed\t")
    end

    if total_con_res2 != size(expected_cone_rays, 1)
        println("❌ Error $(total_con_res2) != $(size(expected_cone_rays, 1))\t")
    else
        println("✅ Passed")
    end
end

A = Matrix{NoE}([[1 -8]; [-7 -1]])
b = Vector{NoE}([4, -2])

using BenchmarkTools

@btime EliminateCoordinates(MacmahonLifting(A, b), size(b, 1));


ccc = EliminateLastCoordinate2(MacmahonLifting(A, b))

EliminateCoordinates2(MacmahonLifting(A, b), size(b, 1))


ccc[1]

EliminateLastCoordinate2(ccc[1])
EliminateLastCoordinate2(ccc[3])
EliminateLastCoordinate2(ccc[2])

ccc[2]

ccc[1]

typeof(A[1, 1])

ccc[2]

EnumerateFundamentalParallelepiped(ccc[2])


cone = ccc[2]


A, b = test_cases[4].A, test_cases[4].b


test_case = test_cases[9]
EliminateCoordinates2(MacmahonLifting(test_case.A, test_case.b), size(test_case.b, 1))
