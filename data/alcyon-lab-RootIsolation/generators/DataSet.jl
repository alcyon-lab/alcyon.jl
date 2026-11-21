# h sabri, RootIsolation. Consolidation step 2 (2026): moved from benchmark/dataset/DataSet.jl of the alcyon-lab RootIsolation branch; include paths and data
# paths updated (the data is in data/alcyon-lab-RootIsolation/results). Layout restructure of 2026: moved
# here, next to the data, from data_generators/branch/ of the RootIsolation module (git mv).
module DataSet
using JSON

include("../../../benchmarks/Algebra/Polynomials/RootIsolation/FileUtility.jl")
const DATADIR = normpath(joinpath(@__DIR__, "..", "results"))


T = BigInt

RegexRational = r"[+-]?\d+//\d+"
isInteger = (str::AbstractString) -> occursin(r"^\s*[+-]?\d+\s*$", str)
isRational = (str::AbstractString) -> occursin(RegexRational, str)
parseRational = (str::AbstractString) -> (
    spl = split(string(match(RegexRational, str).match), "//");
    denom = parseInteger(spl[2]);
    num = parseInteger(spl[1]);
    return denom == 1 ? num : Rational(num, denom)
)
parseInteger = (str::AbstractString) -> parse(T, strip(str))
parseCoefficient = (s::AbstractString) -> isRational(s) ? parseRational(s) : (isInteger(s) ? parseInteger(s) : nothing)


function parsePolynomial(s::AbstractString)
    spl = split(s, ",")
    vv = []
    type = T
    for i = 1:lastindex(spl)
        prs = parseCoefficient(spl[i])
        if (typeof(prs) <: Rational)
            type = Rational{T}
        end
        push!(vv, prs)
    end
    return Vector{type}(vv)
end


function getCluster(dict, type, cluster)
    t = get(dict, type, 0)
    if (t != 0)
        return get(t, cluster, [])
    end
end

function getClusterLength(dict, type, cluster)
    return length(getCluster(dict, type, cluster))
end
"""
Returns polynomial of type and cluster from dictionary
"""
function getPolynomialCoefficients(dict, type, cluster, index)
    cl = getCluster(dict, type, cluster)
    return parsePolynomial(cl[index])
end
"""
Reads json file and returns dictionary
"""
function readJSONData(sourceFile)
    js = FileUtility.readFromFile(sourceFile)
    dict = JSON.parse(js)
    return dict
end



end







