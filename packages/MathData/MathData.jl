# alcyon.MathData (packages/MathData): the programming interface from alcyon to math-data
# (https://github.com/zafeirakopoulos/math-data). Module file. Written for alcyon in 2026
# (with Claude) against the math-data API and data formats; math-data itself is by Zafeirakis
# Zafeirakopoulos and contributors (see CREDITS.md). Was packages/MathData/src/MathData.jl
# until consolidation step 5 (2026), git mv. Tests: test/runtests.jl; data: data/math-data/.
"""
    alcyon.MathData

Programming interface from Alcyon to math-data
(https://github.com/zafeirakopoulos/math-data), the repository of mathematical data
written in the *Mathdata Language*.

Two parts:

* **Local data**: read math-data instances (`.json`), datastructure / type
  definitions (`.def`) and DIMACS graph files (`.col`), e.g. the data gathered in
  `data/math-data/`, and convert graph instances to [`Graph`](@ref).
* **Remote server**: a client for the math-data web application's JSON API
  (`/data/api/...`, `/mdl/api/validate/...`). See [`Server`](@ref), [`login!`](@ref),
  [`instances`](@ref), [`instance`](@ref), [`datastructures`](@ref),
  [`definitions`](@ref), [`definition`](@ref), [`pendings`](@ref) and [`validate`](@ref).

Part of Alcyon (subpackage `packages/MathData`). Written for Alcyon in 2026 against
the math-data API and data formats. math-data itself was developed by Zafeirakis
Zafeirakopoulos and contributors (see CREDITS.md).
"""
module MathData

import HTTP
import JSON

export Instance, Graph, read_instance, read_definition, read_col, graph,
       adjacency_matrix, nv, ne, isdirected, local_instances
export Server, login!, set_session!, instances, instance, datastructures,
       definitions, definition, pendings, validate

# ===========================================================================
# Instances (Mathdata Language)
# ===========================================================================

"""
    Instance

A math-data instance: a piece of data together with its datastructure description,
as stored by math-data. Fields mirror the JSON keys:

- `name`, `plural`, `definition`: names and description of the datastructure
- `attribute_types`: which attributes are present (e.g. `"edges" => true`)
- `options`: options per attribute (e.g. `"edges" => {"directed" => false, "weighted" => true}`)
- `size`: sizes (e.g. `"vertices" => 100`)
- `raw_type`: `:dense` or `:sparse`
- `raw`: the data for that raw type, attribute name => value
- `json`: the full parsed JSON object
"""
struct Instance
    name::String
    plural::String
    definition::String
    attribute_types::Dict{String,Any}
    options::Dict{String,Any}
    size::Dict{String,Any}
    raw_type::Symbol
    raw::Dict{String,Any}
    json::Dict{String,Any}
end

todict(x::AbstractDict) = Dict{String,Any}(String(k) => todict(v) for (k, v) in x)
todict(x::AbstractVector) = Any[todict(v) for v in x]
todict(x) = x

"""
    Instance(d::AbstractDict)

Build an [`Instance`](@ref) from a parsed math-data JSON object.
"""
function Instance(d::AbstractDict)
    d = todict(d)
    raw = get(d, "raw", Dict{String,Any}())
    raw isa AbstractDict || throw(ArgumentError("instance has no \"raw\" object"))
    isempty(raw) && throw(ArgumentError("instance has an empty \"raw\" object"))
    # which raw representation is used: from raw_types if present, else the single key
    rt = get(d, "raw_types", Dict{String,Any}())
    chosen = [k for (k, v) in rt if v === true && haskey(raw, k)]
    key = length(chosen) == 1 ? only(chosen) :
          length(raw) == 1 ? only(keys(raw)) :
          throw(ArgumentError("cannot tell which raw type to use among $(collect(keys(raw)))"))
    return Instance(string(get(d, "name", "")), string(get(d, "plural", "")),
                    string(get(d, "definition", "")),
                    get(d, "attribute_types", Dict{String,Any}()),
                    get(d, "options", Dict{String,Any}()),
                    get(d, "size", Dict{String,Any}()),
                    Symbol(key), raw[key], d)
end

Instance(s::AbstractString) = Instance(JSON.parse(s))

Base.show(io::IO, x::Instance) =
    print(io, "MathData.Instance(\"", x.name, "\", ", x.raw_type, ", size=", x.size, ")")

"""
    read_instance(path) -> Instance

Read a math-data instance stored as JSON.
"""
read_instance(path::AbstractString) = Instance(JSON.parsefile(path))

"""
    read_definition(path) -> Dict{String,Any}

Read a math-data datastructure or type definition (`.def`, JSON syntax),
e.g. `local/datastructures/graph.def` or `purge/typesystem/Integer.def`.
"""
read_definition(path::AbstractString) = todict(JSON.parsefile(path))

"""
    local_instances(dir; pattern=r"\\.json\$") -> Vector{String}

Paths of the instance files under `dir` (recursively), sorted.
"""
function local_instances(dir::AbstractString; pattern::Regex = r"\.json$")
    out = String[]
    for (root, _, files) in walkdir(dir), f in files
        occursin(pattern, f) && push!(out, joinpath(root, f))
    end
    return sort!(out)
end

# ===========================================================================
# Graphs
# ===========================================================================

"""
    Graph

A (possibly directed, possibly weighted) graph with vertices `1:nv`.

- `edges`: list of `(u, v)` pairs (for undirected graphs each edge once, as given)
- `edge_weights`: weights aligned with `edges`, or `nothing`
- `vertex_weights`: one weight per vertex, or `nothing`
"""
struct Graph
    nv::Int
    directed::Bool
    edges::Vector{Tuple{Int,Int}}
    edge_weights::Union{Nothing,Vector{Int}}
    vertex_weights::Union{Nothing,Vector{Int}}
end

"""    nv(g::Graph) -- the number of vertices"""
nv(g::Graph) = g.nv
"""    ne(g::Graph) -- the number of edges"""
ne(g::Graph) = length(g.edges)
"""    isdirected(g::Graph) -- whether the graph is directed"""
isdirected(g::Graph) = g.directed

Base.show(io::IO, g::Graph) =
    print(io, "MathData.Graph(", g.nv, " vertices, ", ne(g), " edges",
          g.directed ? ", directed" : "", g.edge_weights === nothing ? "" : ", edge-weighted",
          g.vertex_weights === nothing ? "" : ", vertex-weighted", ")")

"""
    adjacency_matrix(g::Graph) -> Matrix{Int}

Adjacency matrix; entries are edge weights for edge-weighted graphs, 1 otherwise.
Undirected graphs give a symmetric matrix.
"""
function adjacency_matrix(g::Graph)
    A = zeros(Int, g.nv, g.nv)
    for (i, (u, v)) in enumerate(g.edges)
        w = g.edge_weights === nothing ? 1 : g.edge_weights[i]
        A[u, v] = w
        g.directed || (A[v, u] = w)
    end
    return A
end

getopt(inst, attr, key) = get(get(inst.options, attr, Dict{String,Any}()), key, false) === true

"""
    graph(inst::Instance) -> Graph

Convert a math-data graph instance (any of the Graph datastructures: directed or not,
edge and/or vertex weighted, dense or sparse) to a [`Graph`](@ref).
"""
function graph(inst::Instance)
    haskey(inst.raw, "edges") || throw(ArgumentError("instance \"$(inst.name)\" has no edges: not a graph"))
    directed = getopt(inst, "edges", "directed")
    eweighted = getopt(inst, "edges", "weighted")
    vweighted = getopt(inst, "vertices", "weighted")
    E = inst.raw["edges"]
    edges = Tuple{Int,Int}[]
    weights = Int[]
    if inst.raw_type === :sparse
        for e in E
            push!(edges, (Int(e[1]), Int(e[2])))
            eweighted && push!(weights, Int(e[3]))
        end
        n = Int(get(inst.size, "vertices", maximum(max(u, v) for (u, v) in edges; init = 0)))
    elseif inst.raw_type === :dense
        n = length(E)
        for u in 1:n
            row = E[u]
            length(row) == n || throw(ArgumentError("dense adjacency matrix is not square"))
            # undirected: read the upper triangle (including loops) once
            for v in (directed ? (1:n) : (u:n))
                x = Int(row[v])
                x == 0 && continue
                push!(edges, (u, v))
                eweighted && push!(weights, x)
            end
        end
    else
        throw(ArgumentError("unknown raw type $(inst.raw_type)"))
    end
    vw = nothing
    if vweighted && haskey(inst.raw, "vertices")
        vw = Int.(inst.raw["vertices"])
        length(vw) == n || throw(ArgumentError("expected $n vertex weights, got $(length(vw))"))
    end
    return Graph(n, directed, edges, eweighted ? weights : nothing, vw)
end

"""
    read_col(path; directed=false) -> Graph

Read a graph in DIMACS format (`.col`), as used by the DIMACS graph-colouring
benchmarks in `data/math-data/local/third_party/`:
`c` comments, `p <format> <n> <m>`, edges `e u v [w]`, vertex weights `n v w`.
Edge weights are kept if present on every edge.
"""
function read_col(path::AbstractString; directed::Bool = false)
    n = m = -1
    edges = Tuple{Int,Int}[]
    ew = Int[]
    vw = Dict{Int,Int}()
    for line in eachline(path)
        t = split(line)
        isempty(t) && continue
        if t[1] == "p"
            n, m = parse(Int, t[3]), parse(Int, t[4])
        elseif t[1] == "e"
            push!(edges, (parse(Int, t[2]), parse(Int, t[3])))
            length(t) >= 4 && push!(ew, parse(Int, t[4]))
        elseif t[1] == "n"
            vw[parse(Int, t[2])] = parse(Int, t[3])
        end
    end
    n < 0 && throw(ArgumentError("$path: no problem line (p ...)"))
    length(edges) == m || @warn "$path: problem line says $m edges, found $(length(edges))"
    weights = length(ew) == length(edges) && !isempty(ew) ? ew : nothing
    vweights = isempty(vw) ? nothing : [get(vw, i, 0) for i in 1:n]
    return Graph(n, directed, edges, weights, vweights)
end

# ===========================================================================
# Remote server (math-data web application)
# ===========================================================================

"""
    Server(url; session=nothing)

A connection to a math-data server, e.g. `Server("http://0.0.0.0:5000")`
(the address used by the math-data docker setup). Keeps cookies, so after
[`login!`](@ref) (or [`set_session!`](@ref)) the login-protected API can be used.
"""
mutable struct Server
    url::String
    jar::HTTP.Cookies.CookieJar
    headers::Vector{Pair{String,String}}
end

function Server(url::AbstractString; session::Union{Nothing,AbstractString} = nothing)
    s = Server(rstrip(String(url), '/'), HTTP.Cookies.CookieJar(), Pair{String,String}[])
    session === nothing || set_session!(s, session)
    return s
end

Base.show(io::IO, s::Server) = print(io, "MathData.Server(\"", s.url, "\")")

"""
    set_session!(server, cookie)

Use an existing login session, given as the value of the `session` cookie
(copied from a browser), instead of logging in with [`login!`](@ref).
"""
function set_session!(s::Server, cookie::AbstractString)
    filter!(h -> lowercase(first(h)) != "cookie", s.headers)
    push!(s.headers, "Cookie" => "session=" * cookie)
    return s
end

function _request(s::Server, method, path; body = UInt8[], headers = Pair{String,String}[])
    r = HTTP.request(method, s.url * path, vcat(s.headers, headers), body;
                     cookies = true, cookiejar = s.jar, status_exception = false,
                     redirect = true)
    return r
end

"""
    login!(server, email, password) -> server

Log in to a math-data server (Flask-Security form login at `/login`, including its
CSRF token). Throws an error if the credentials are rejected.
"""
function login!(s::Server, email::AbstractString, password::AbstractString)
    r = _request(s, "GET", "/login")
    r.status == 200 || error("GET /login returned HTTP $(r.status)")
    html = String(r.body)
    m = match(r"name=\"csrf_token\"[^>]*value=\"([^\"]*)\"", html)
    m === nothing && (m = match(r"value=\"([^\"]*)\"[^>]*name=\"csrf_token\"", html))
    form = Dict("email" => String(email), "password" => String(password))
    m === nothing || (form["csrf_token"] = m[1])
    r = _request(s, "POST", "/login"; body = HTTP.escapeuri(form),
                 headers = ["Content-Type" => "application/x-www-form-urlencoded"])
    # Flask-Security re-renders the login form (HTTP 200 with the form) on failure,
    # and redirects (followed here) on success.
    ok = r.status == 200 && !occursin("name=\"password\"", String(r.body))
    ok || error("math-data login failed for $email (HTTP $(r.status))")
    return s
end

"GET `path` from the API and return the body as a String (errors on HTTP errors)."
function api_get(s::Server, path::AbstractString)
    r = _request(s, "GET", path)
    r.status == 200 || error("GET $path returned HTTP $(r.status)")
    body = String(r.body)
    # login_required redirects to the login page instead of returning JSON
    startswith(lstrip(body), "<") && error("GET $path returned HTML (not logged in?)")
    return body
end

# The server builds some arrays by joining strings ("[" * join(xs, ",") * "]"),
# which is not valid JSON when the items are bare keys. Accept both.
function parse_list(body::AbstractString)
    try
        return todict(JSON.parse(body))
    catch
        inner = strip(strip(body), ['[', ']'])
        return Any[strip(x, [' ', '\n', '"']) for x in split(inner, ',') if !isempty(strip(x))]
    end
end

"""
    instances(server) -> Vector

Keys (or objects, depending on the server version) of all instances: `GET /data/api/instances`.
"""
instances(s::Server) = parse_list(api_get(s, "/data/api/instances"))

"""
    instance(server, key) -> Instance

One instance: `GET /data/api/instance/<key>`.
"""
instance(s::Server, key::AbstractString) =
    Instance(api_get(s, "/data/api/instance/" * HTTP.escapeuri(key)))

"""
    datastructures(server) -> Vector

All datastructures: `GET /data/api/datastructures`.
"""
datastructures(s::Server) = parse_list(api_get(s, "/data/api/datastructures"))

"""
    definitions(server)

The definition index: `GET /data/api/definitions`.
"""
definitions(s::Server) = parse_list(api_get(s, "/data/api/definitions"))

"""
    definition(server, key) -> Dict{String,Any}

One definition: `GET /data/api/definition/<key>`.
"""
definition(s::Server, key::AbstractString) =
    todict(JSON.parse(api_get(s, "/data/api/definition/" * HTTP.escapeuri(key))))

"""
    pendings(server) -> Dict{String,Any}

Pending (not yet accepted) items grouped by type: `GET /data/api/pendings`.
"""
pendings(s::Server) = todict(JSON.parse(api_get(s, "/data/api/pendings")))

"""
    validate(server, instance_key, datastructure_key)

Ask the server to validate an instance against a datastructure:
`GET /mdl/api/validate/<instance_key>/<datastructure_key>`. Returns the parsed JSON
response, or the raw text if it is not JSON.
"""
function validate(s::Server, instance_key::AbstractString, datastructure_key::AbstractString)
    body = api_get(s, "/mdl/api/validate/" * HTTP.escapeuri(instance_key) * "/" *
                      HTTP.escapeuri(datastructure_key))
    try
        return todict(JSON.parse(body))
    catch
        return body
    end
end

end # module MathData
