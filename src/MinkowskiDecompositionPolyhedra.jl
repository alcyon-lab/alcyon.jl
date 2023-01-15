"""
    DefaultLib = CDDLib.Library(:exact)

Default backend library for Polyhedra.jl, if no library is specified, this will be used.
"""
DefaultLib = CDDLib.Library(:exact)


"""
    BuildPolyhedraPolytope(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, [lib::Polyhedra.Library=DefaultLib])

Build Polytope P from inequality system ``Ax <= b``, ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{Rational}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function BuildPolyhedraPolytope(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    m, d = size(A)
    halfspaces = Array{HalfSpace}(undef, m)
    for i = 1:m
        halfspaces[i] = HalfSpace(A[i, :], b[i])
    end
    return Polyhedra.polyhedron(intersect(halfspaces...), lib)
end

"""
    BuildHyperPlanesAndHalfSpaces(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real})

Build hyperplanes where ``a_i = b`` and halfspaces where ``a_i <= b`` from A and b

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
"""
function BuildHyperPlanesAndHalfSpaces(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real})
    m = size(b, 1)
    halfspaces = Array{HalfSpace}(undef, m) # H^-
    hyperplanes = Array{HyperPlane}(undef, m) # H
    for i = 1:m
        halfspaces[i] = HalfSpace(A[i, :], b[i])
        hyperplanes[i] = HyperPlane(A[i, :], b[i])
    end
    return hyperplanes, halfspaces
end

"""
    GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})

Get rays of ker(A)

# Arguments
- `At::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{d×m}`` a matrix whose row vectors ``a_i ∈ Z^m``
"""
function GetRaysOfKernel(At::Polyhedra.Matrix{<:Real})
    return convert(Array{Array{Rational}}, collect(eachcol(nullspacex(At))))
end

"""
    BuildOrthantCone(dim::Int, [lib::Polyhedra.Library=DefaultLib])

Build orthant cone in given dimension

# Arguments
- `dim::Int`: dimension of desired cone
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function BuildOrthantCone(dim::Int, lib::Polyhedra.Library=DefaultLib)
    cones = Polyhedra.Array{Polyhedra.Array}(undef, dim)
    for i = 1:dim
        cone = convert(Polyhedra.Array{Rational}, zeros(dim))
        cone[i] = 1
        cones[i] = cone
    end
    return Polyhedra.polyhedron(conichull(cones...), lib)
end

"""
    BuildUACone(A::Polyhedra.Matrix{<:Real}, [lib::Polyhedra.Library=DefaultLib])

Build U(A) cone that is explained in the paper from ``A ∈ Z^{d×m}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function BuildUACone(A::Polyhedra.Matrix{<:Real}, lib::Polyhedra.Library=DefaultLib)
    m = size(A, 1)
    orthantCone = BuildOrthantCone(m, lib)
    # R <- rays of ker(Aᵀ) ∩ ℝᵐ₊
    kr = GetRaysOfKernel(collect(transpose(A)))
    # kr = convert(Array{Array{Rational}}, collect(eachcol(nullspacex(collect(transpose(A))))))
    # U(A) <- {x ∈ ℝᵐ : rᵀx >= 0 for r ∈ R}
    krCone = Polyhedra.polyhedron(conichull(kr...), lib)
    Polyhedra.intersect!(krCone, hrep(orthantCone))
    @debug "Rays before vredreduce: $(nrays(krCone))"
    removevredundancy!(krCone)
    @debug "Rays after vredreduce: $(nrays(krCone))"
    krPosConeRays = collect(rays(krCone))
    rm = size(krPosConeRays, 1)
    krHalfspaces = Array{Polyhedra.HalfSpace}(undef, rm)
    for i = 1:rm
        krHalfspaces[i] = HalfSpace(-krPosConeRays[i].a, 0)
    end
    krCone = Polyhedra.polyhedron(intersect(krHalfspaces...), lib)
    return krCone
end


"""
    GetAllFacesOfPolytope(polytope::Polyhedra.Polyhedron)

Get all faces of given polytope.
The result list is ordered by dimension of the faces (vertices, edges, ..., facets)

```
Note: it only returns 0 dimensional faces for now, it should be enough for the algorithm to work
```

# Arguments
- `polytope::Polyhedra.Polyhedron`: Polytope
"""
function GetAllFacesOfPolytope(polytope::Polyhedra.Polyhedron)
    return Polyhedra.points(polytope) #, map(hs -> HyperPlane(hs.a, hs.β), halfspaces(hrep(polytope)))))
end

"""
    GetEnclosingHyperPlaneIndices(hyperplanes::Array{HyperPlane}, face::Vector{<:Real})

Filter the hyperplanes which are superset of the given face (contains the face).
```
Note: it only works for 0 dimensional faces for now, it should be enough for the algorithm to work
```

# Arguments
- `hyperplanes::Array{HyperPlane}`: HyperPlane set to be filtered
- `face::Vector{<:Real}`: Face to be checked if it's a subset of the hyperplanes
"""
function GetEnclosingHyperPlaneIndices(hyperplanes::Array{HyperPlane}, face::Vector{<:Real})
    m = size(hyperplanes, 1)
    I = Array{Int}(undef, m)
    count = 0
    for i = 1:m
        hyperplane = hyperplanes[i]
        if Polyhedra.in(face, hyperplane)
            count += 1
            I[count] = i
        end
    end
    return I, count
end


"""
    CalculateLambdas(bs::Polyhedra.Vector{<:Polyhedra.Array{<:Real}}, b::Polyhedra.Vector{<:Real})

Write b as a linear combination of bs, return the coefficients as bs.

# Arguments
- `bs::Polyhedra.Vector{<:Polyhedra.Array{<:Real}}`: b vectors of summand polytopes
- `b::Polyhedra.Vector{<:Real}`: b vector of the input polytope
"""
function CalculateLambdas(bs::Polyhedra.Vector{<:Polyhedra.Array{<:Real}}, b::Polyhedra.Vector{<:Real})
    bsM = Matrix{Rational}(undef, size(bs, 1), size(bs[1], 1))
    for i in eachindex(bs)
        bsM[i, :] = bs[i]
    end
    bsMT = collect(transpose(bsM))
    # TODO: \ gives results in float, implement something that gives results in Rational
    # return SolveRationalSystem(bsMT, b)
    return bsMT \ b
end

"""
    BuildSummandsFromUAb(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, UAb::Polyhedra.Polyhedron, [lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false])

Build the summands from the computed ``U(A)_b`` cone. It adds the 0 dimensioned summands and calculate the scales of the summands so that the sum of the result gives the input summand if `ignoreScaling` is false.

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{Rational}`: ``b ∈ R^m``, b vector of the input polytope
- `UAb::Polyhedra.Polyhedron`: ``U(A)_b`` cone
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
function BuildSummandsFromUAb(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, UAb::Polyhedra.Polyhedron, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
    bP = b
    Bs = Array{Rational}[]
    # Handle point summands
    dim = size(A, 2)
    if !ignoreScaling
        for i = 1:dim
            point = convert(Polyhedra.Array{Rational}, zeros(dim))
            point[i] = 1
            b = A * point
            push!(Bs, convert(Polyhedra.Array{Rational}, b))
        end
    end
    for ray in rays(UAb)
        poly = BuildPolyhedraPolytope(A, convert(Array{Rational}, ray.a), lib)
        pts = collect(points(poly))
        numerators = Int[]
        denominators = Int[]
        b = ray.a - A * (pts[1])
        poly = BuildPolyhedraPolytope(A, convert(Array{Rational}, b), lib)
        pts = points(poly)
        for point in pts
            for i in point
                if i isa Rational
                    push!(numerators, numerator(i))
                    push!(denominators, denominator(i))
                else
                    r_i = rationalize(i)
                    push!(numerators, numerator(r_i))
                    push!(denominators, denominator(r_i))
                end
            end
        end
        gcdn = gcd(numerators)
        li = lcm(denominators) / gcdn
        b = collect(map((i) -> li * i, convert(Array{Rational}, b)))
        push!(Bs, b)
    end
    if ignoreScaling
        lambdas = fill(1 // 1, size(Bs, 1))
    else
        lambdas = CalculateLambdas(Bs, bP)
    end
    summands = Polyhedra.Polyhedron[]
    for i in eachindex(Bs)
        b = Bs[i]
        if lambdas[i] isa Rational
            lambda = lambdas[i]
        else
            lambda = rationalize(Int32, lambdas[i])
        end
        if lambda != 0
            summand = BuildPolyhedraPolytope(A, lambda * b, lib)
            if !Polyhedra.isempty(summand)
                push!(summands, summand)
            end
        end
    end
    return summands
end

"""
    MinkowskiSummandsPolyhedra(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, [lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true])

Compute all Minkowski Decompositions of a given, integral d-dimensional polytope ``P = {x ∈ R^d : Ax ≤ b}``

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
function MinkowskiSummandsPolyhedra(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=true)
    @assert (size(A, 1) == size(b, 1)) "Wrong Usage"
    m = size(A, 1)
    dim = size(A, 2)
    @info "Dim: $dim, m: $m"
    # Hᵢ⁻ <- {x ∈ R : aᵢx ≤ bᵢ}
    # Hᵢ <- {x ∈ R : aᵢx = bᵢ}
    H, H_ = BuildHyperPlanesAndHalfSpaces(A, b)
    polytope = BuildPolyhedraPolytope(A, b, lib)
    @assert (!Polyhedra.isempty(polytope)) "Input polytope is empty"
    # R <- rays of ker(Aᵀ) ∩ ℝᵐ₊
    # U(A) <- {x ∈ ℝᵐ : rᵀx >= 0 for r ∈ R}
    UA = BuildUACone(A, lib)
    # U(A)ᵦ <- U(A)
    UAb = UA
    # for k <- 0...dim(P)-1 do
    # for F face with dim(F) = k do
    faces = collect(GetAllFacesOfPolytope(polytope))
    for f_i in eachindex(faces)
        @info "$f_i of $(size(faces,1))"
        face = faces[f_i]
        # println("$f_i of $(size(faces, 1))")
        # I <- {i₁,...,iₗ} ⊆ [m] such that F ⊆ Hᵢₛ
        I, s = GetEnclosingHyperPlaneIndices(H, face)
        Af = Matrix{Int}(undef, m + s, dim)
        for i in 1:m
            Af[i, :] = A[i, :]
        end
        for i in 1:s
            Af[m+i, :] = -A[I[i], :]
        end
        UAf_ = BuildUACone(Af, lib)
        hsAf_ = collect(halfspaces(UAf_))
        if size(hsAf_, 1) > 0
            AUAf = Matrix{Rational}(undef, size(hsAf_, 1), size(hsAf_[1].a, 1) - s)
            for i ∈ eachindex(hsAf_)
                hsAf_[i]
                AUAf[i, :] = hsAf_[i].a[1:end-s]
                for j in 1:s
                    index = I[j]
                    AUAf[i, index] -= hsAf_[i].a[end-s+j]
                end
            end
            bUAf = convert(Polyhedra.Array{Rational}, zeros(size(AUAf, 1)))
            UAf = BuildPolyhedraPolytope(AUAf, bUAf, lib)
            UAb = UAb ∩ UAf
        end
    end
    Summands = BuildSummandsFromUAb(A, b, UAb, lib, ignoreScaling=ignoreScaling)
    return UAb, Summands
end

"""
    CalculateSumOfSummands(summands::Array{Polyhedra.Polyhedron}, [lib::Polyhedra.Library=DefaultLib])

Compute the sum of the given polytopes, the result has no redundancy.

# Arguments
- `summands::Array{Polyhedra.Polyhedron}`: summand polytope list
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl
"""
function CalculateSumOfSummands(summands::Array{Polyhedra.Polyhedron}, lib::Polyhedra.Library=DefaultLib)
    return Polyhedra.polyhedron(hrep(sum(summands)), lib)
end

"""
    VisualizeDecomposition(summands::Array{Polyhedra.Polyhedron}, [lib::Polyhedra.Library=DefaultLib])

Calculate the summands and plot them using Makie.jl. It only works for 2d and 3d polytopes.
The result figure is contains the input polytope, summand polytopes and the sum of the summands.

# Arguments
- `A::Polyhedra.Matrix{<:Real}`: ``A ∈ Z^{m×d}`` a matrix whose row vectors ``a_i ∈ Z^d`` positively span ``R^d`` where ``d <= 4``
- `b::Polyhedra.Vector{<:Real}`: ``b ∈ R^m``
- `lib::Polyhedra.Library=DefaultLib`: backend library for Polyhedra.jl

# Keyword Arguments
- `ignoreScaling::Bool=false`: option to ignore scaling calculations and adding 0 dimensioned summands
"""
function VisualizeDecomposition(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=DefaultLib; ignoreScaling::Bool=false)
    @assert(size(A, 2) <= 3)
    is3d = size(A, 2) == 3
    poly = BuildPolyhedraPolytope(A, b, lib)
    @time uab, summands = MinkowskiSummandsPolyhedra(A, b, lib, ignoreScaling=ignoreScaling)
    fig = Figure()
    summandCount = size(summands, 1)
    if is3d
        ax = Axis3(fig[0:2, 0:2])
    else
        ax = Axis(fig[0:2, 0:2])
    end
    GLMakie.mesh!(ax, Polyhedra.Mesh(poly), color=:red, shading=true)
    for i = 1:summandCount
        summand = summands[i]
        figR = (i - 1) % 3
        figC = Int(floor((i - 1) / 3)) + 3
        if is3d
            ax = Axis3(fig[figR, figC])
        else
            ax = Axis(fig[figR, figC])
        end
        vertices = collect(points(summand))
        if size(vertices, 1) > 2
            GLMakie.mesh!(ax, Polyhedra.Mesh(summand), color=:red, shading=true)
        elseif size(vertices, 1) == 2
            GLMakie.lines!(ax, eachrow(hcat(vertices...))..., color=:red)
        elseif size(vertices, 1) == 1
            GLMakie.scatter!(ax, eachrow(hcat(vertices...))..., color=:red)
        end
    end
    endCol = Int(floor((summandCount - 1) / 3)) + 4
    if is3d
        ax = Axis3(fig[0:2, endCol:endCol+2])
    else
        ax = Axis(fig[0:2, endCol:endCol+2])
    end
    GLMakie.mesh!(ax, Polyhedra.Mesh(CalculateSumOfSummands(summands, lib)), color=:red, shading=true)
    fig
end