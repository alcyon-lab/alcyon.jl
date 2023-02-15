function SelectPointInsideCone(rs::Vector{Polyhedra.Ray{T,AT}}) where {T,AT}
    rayCount = size(rs, 1)
    if rayCount < 2
        return rs[1].a
    end
    largestNorm = max(map(r -> norm(r.a), rs)...)
    sum = rs[1].a
    for i = 2:rayCount
        ray = rs[i].a
        rayNorm = norm(ray)
        scale = floor(Int, largestNorm / rayNorm)
        if scale < 1
            @warn "Scale < 1: $scale"
            scale = 1
        end
        sum += scale * ray
    end
    return sum
end

function SelectPointInsideCone(cone::Polyhedra.Polyhedron)
    return SelectPointInsideCone(collect(rays(cone)))
end

function GetFacetsOfCone(cone::Polyhedra.Polyhedron)
    removehredundancy!(cone)
    facets = HyperPlane[]
    for halfspace in Polyhedra.halfspaces(cone)
        push!(facets, Polyhedra.HyperPlane(halfspace.a, halfspace.β))
    end
    return facets
end

function GetFacetNormalsOfCone(cone::Polyhedra.Polyhedron)
    removehredundancy!(cone)
    normals = Vector[]
    for halfspace in Polyhedra.halfspaces(cone)
        push!(normals, halfspace.a)
    end
    return normals
end

function FindOuterFeasibleBs(A::Polyhedra.Matrix{<:Real}, uab::Polyhedra.Polyhedron)
    newBs = []
    startPoint = SelectPointInsideCone(uab)
    normals = GetFacetNormalsOfCone(uab)
    for i = eachindex(normals)
        normal = normals[i]
        lambda = dot(normal, -startPoint) / dot(normal, normal)
        intersectionPoint = startPoint + (lambda + 1 // 10000) * normal
        p = BuildPolyhedraPolytope(A, intersectionPoint)
        if !Polyhedra.isempty(p)
            push!(newBs, intersectionPoint)
        end
    end
    return newBs
end

function CompareCones(c1::Polyhedra.Polyhedron, c2::Polyhedra.Polyhedron)
    pc1 = collect(points(c1))
    pc2 = collect(points(c2))
    if size(pc1, 1) != size(pc2, 1)
        return false
    end
    for i in eachindex(pc1)
        if pc1[i] != pc2[i]
            return false
        end
    end
    lc1 = collect(Polyhedra.lines(c1))
    lc2 = collect(Polyhedra.lines(c2))
    if size(lc1, 1) != size(lc2, 1)
        return false
    end
    for i in eachindex(lc1)
        if lc1[i] != lc2[i]
            return false
        end
    end
    rc1 = collect(rays(c1))
    rc2 = collect(rays(c2))
    if size(rc1, 1) != size(rc2, 1)
        return false
    end
    for i in eachindex(rc1)
        if rc1[i] != rc2[i]
            return false
        end
    end
    return true
end

function BuildCleanUAb(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    UAb = BuildUAb(A, b, lib, ignoreScaling=true)
    # remove 0 dimensional summand producing rays and lines from cone
    rs = collect(Polyhedra.rays(UAb))
    nrs = Polyhedra.Ray[]
    for r in rs
        pr = BuildPolyhedraPolytope(A, r.a, lib)
        if Polyhedra.dim(pr) > 0
            push!(nrs, r)
        end
    end
    newUab = Polyhedra.polyhedron(Polyhedra.conichull(nrs...), lib)
    return newUab
end

function IsInsideAnotherCone(inner::Polyhedra.Polyhedron, outer::Polyhedra.Polyhedron)
    inside = true
    for r in rays(inner)
        if !Polyhedra.in(r, outer)
            inside = false
        end
    end
    return inside
end

function IsInsideAnotherCone2(inner::Polyhedra.Polyhedron, outer::Polyhedra.Polyhedron)
    inside = true
    for hs in allhalfspaces(outer)
        if !Polyhedra.issubset(inner, hs)
            inside = false
        end
    end
    return inside
end

function ChamberComplex(A::Matrix{<:Real}, uab::Polyhedra.Polyhedron, computedCones::Vector{Polyhedra.Polyhedron}, lib::Polyhedra.Library=DefaultLib; depth::Int=1)
    @debug "$depth| ###########################"
    push!(computedCones, uab)
    @debug "$depth| ---"
    bs = FindOuterFeasibleBs(A, uab)
    @debug "$depth|$(size(bs,1)) feasible b found"
    for newB in bs
        newUab = BuildCleanUAb(A, newB, lib)
        found = false
        for (coneIndex, oldCone) in enumerate(computedCones)
            if IsInsideAnotherCone(newUab, oldCone)
                found = true
                # TODO: this step causes skipping some chambers, for now clearing non-top dimensional chambers is done after computing all chambers
                # elseif IsInsideAnotherCone(oldCone, newUab)
                #     computedCones[coneIndex] = newUab
                #     found = true
            end
        end
        if !found
            @debug "$depth| not found $newB"
            ChamberComplex(A, newUab, computedCones, lib, depth=depth + 1)
        end
    end
    @debug "---"
end

function ChamberComplex(A::Matrix{<:Real}, b::Vector{<:Real}, lib::Polyhedra.Library=DefaultLib)
    @info "Computing for\nA: $A\nb: $b"
    uab = BuildCleanUAb(A, b, lib)
    cones = Polyhedra.Polyhedron[]
    # compute chambers
    ChamberComplex(A, uab, cones, lib)
    @debug "before clear $(size(cones,1)) chamber found"
    # clear non-top dimensional cones
    relations = Pair{Int,Int}[]
    for i in eachindex(cones)
        for j in eachindex(cones)
            if i != j
                if IsInsideAnotherCone(cones[i], cones[j])
                    @debug "Cone $i inside cone $j"
                    push!(relations, i => j)
                end
            end
        end
    end
    rootIndices = Int[]
    for i in eachindex(cones)
        found = false
        for rel in relations
            if rel[1] == i
                found = true
            end
        end
        if !found
            push!(rootIndices, i)
        end
    end
    @debug "after clear $(size(rootIndices,1)) chamber found"
    return cones[rootIndices]
end

function ChamberComplex(A::Matrix{<:Real}, lib::Polyhedra.Library=DefaultLib)
    dim = size(A, 2)
    bs = Vector[]
    push!(bs, A * convert(Polyhedra.Array{Rational}, zeros(dim)))
    for i = 1:dim
        point = convert(Polyhedra.Array{Rational}, zeros(dim))
        point[i] = 1
        b = A * point
        push!(bs, convert(Polyhedra.Array{Rational}, b))
    end
    b = max.(bs...) + max.(bs[1], bs[2])
    return ChamberComplex(A, b, lib)
end

function ChamberComplex(poly::Polyhedra.Polyhedron, lib::Polyhedra.Library=DefaultLib)
    removehredundancy!(poly)
    halfspaces = collect(Polyhedra.allhalfspaces(poly))
    AT = typeof(first(first(halfspaces).a))
    T = typeof(first(halfspaces).β)
    dim = Polyhedra.fulldim(poly)
    m = size(halfspaces, 1)
    A = Matrix{AT}(undef, m, dim)
    b = Vector{T}(undef, m)
    for i = 1:m
        halfspace = halfspaces[i]
        A[i, :] = halfspace.a
        b[i] = halfspace.β
    end
    return ChamberComplex(A, b, lib)
end

function ChamberComplex(points::Vector{Vector{T}}, lib::Polyhedra.Library=DefaultLib) where {T<:Real}
    poly = Polyhedra.polyhedron(Polyhedra.convexhull(points...), lib)
    return ChamberComplex(poly, lib)
end
