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

function RaysOfFacets(cone)
    coneFacets = GetFacetsOfCone(cone)
    coneRays = collect(Polyhedra.rays(cone))
    M = Matrix{Bool}(undef, size(coneFacets, 1), size(coneRays, 1))
    for f_i in eachindex(coneFacets)
        for r_i in eachindex(coneRays)
            if Polyhedra.in(coneRays[r_i], coneFacets[f_i])
                M[f_i, r_i] = true
            else
                M[f_i, r_i] = false
            end
        end
    end
    return M
end
