# h sabri, RootIsolation. Consolidation step 2 (2026): moved from julia/benchmark/dataset/DataSet.jl; include paths and data
# paths updated (the data is in data/rootisolation). Layout restructure of 2026: moved here, next to the
# data, from the data_generators/ folder of the RootIsolation module (git mv).
module DataSet
using JSON

include("../../../benchmarks/Algebra/Polynomials/RootIsolation/FileUtility.jl")
const DATADIR = normpath(joinpath(@__DIR__, ".."))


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
function readJSONData(sourceFile=joinpath(DATADIR, "ds50C.json"))
    js = FileUtility.readFromFile(sourceFile)
    dict = JSON.parse(js)
    return dict
end

end

println((DataSet.getCluster(DataSet.readJSONData(), "irr", "40-250"))[18])

#println("200", ": \n", (DataSet.getCluster(DataSet.readJSONData(), "int", "10-200"))[1])

