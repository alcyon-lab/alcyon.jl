# Merge-integrity tests for the `merging` branch. Written by Zafeirakis Zafeirakopoulos (2026).
#
# Checks, using git itself, that everything imported into this repository is
# present and unchanged, apart from a documented list of intentional changes:
#
#  1. every imported upstream tip is an ancestor of HEAD (history and authorship kept);
#  2. every file an upstream branch/repo contributed is in the merged layout
#     (git tag `merged-layout`, the state right after all merges, before the code was
#     reorganized by mathematical concept) with identical
#     content (following the documented moves), or is listed in EXCEPTIONS with
#     the reason; stale EXCEPTIONS entries also fail;
#  3. every data file copied into data/ matches the git blob recorded from upstream
#     (test/integrity/data_manifest.tsv);
#  4. no merge-conflict markers are left in tracked files.
#
# Run from anywhere:   julia test/integrity/runtests.jl
# Needs only git and the Test standard library. See merge.md for the full story.

using Test

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
# Contents are checked against this tag: after it, code is deliberately refactored
# (see merge.md, "Reorganization by concept"); git history links the two.
const MERGED = "merged-layout"
git(args...) = readchomp(Cmd(`git $(collect(args))`; dir = ROOT))
gitlines(args...) = filter(!isempty, split(git(args...), '\n'))

"blob hash of `path` at `rev`, or `nothing` if it does not exist"
function blob(rev, path)
    try
        return readchomp(pipeline(Cmd(`git rev-parse -q --verify $(rev):$(path)`; dir = ROOT); stderr = devnull))
    catch
        return nothing
    end
end

"all files (path => blob) in the tree of `rev`"
function tree(rev)
    d = Dict{String,String}()
    for l in gitlines("ls-tree", "-r", "-z", rev) |> x -> split(join(x, '\n'), '\0')
        isempty(l) && continue
        meta, path = split(l, '\t'; limit = 2)
        d[path] = split(meta)[3]
    end
    return d
end

"files added/modified on `tip` relative to `base` (path => blob at tip)"
function contribution(tip, base)
    base === nothing && return tree(tip)
    t = tree(tip)
    d = Dict{String,String}()
    out = split(git("diff", "--no-renames", "--name-status", "-z", base, tip), '\0')
    i = 1
    while i < length(out)
        st, p = out[i], out[i+1]
        i += 2
        st in ("A", "M") && (d[p] = t[p])
    end
    return d
end

# ---------------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------------

# Moves done during the merge (old path prefix => new path prefix), applied in order.
const MOVES = [
    "src/Polyhedra/"                       => "packages/Geometry/src/",          # PO restructuring
    "src/Geometry/"                        => "packages/Geometry/src/",          # PO restructuring
    "src/Geometry.jl"                      => "packages/Geometry/src/Geometry.jl",
    "src/Optimization/LinearOptimization.jl" => "packages/Optimization/LinearOptimization.jl",
    "loaded/"                              => "packages/ComputationGraphs/CompGraphEditor/loaded/", # ComputationGraphs
    "src/CompGraphEditor.jl"               => "packages/ComputationGraphs/CompGraphEditor/src/CompGraphEditor.jl",
    "src/editor.html"                      => "packages/ComputationGraphs/CompGraphEditor/src/editor.html",
    "src/empty.json"                       => "packages/ComputationGraphs/CompGraphEditor/src/empty.json",
    "src/json_to_graph.jl"                 => "packages/ComputationGraphs/CompGraphEditor/src/json_to_graph.jl",
    "results/"                             => "data/alcyon-lab-RootIsolation/results/",
    "src/Citation.jl"                      => "packages/Citation/src/Citation.jl",  # Citation subpackage
    # RootIsolation branch -> subpackage alcyon.Algebra.Polynomials.RootIsolationBranch
    "src/AlgebraicNumbers/"                => "packages/Algebra/Polynomials/RootIsolationBranch/src/AlgebraicNumbers/",
    "src/PolynomialUtility/"               => "packages/Algebra/Polynomials/RootIsolationBranch/src/PolynomialUtility/",
    "src/Sturm/"                           => "packages/Algebra/Polynomials/RootIsolationBranch/src/Sturm/",
    "src/Vincent/"                         => "packages/Algebra/Polynomials/RootIsolationBranch/src/Vincent/",
    "Test/"                                => "packages/Algebra/Polynomials/RootIsolationBranch/Test/",
    "benchmark/"                           => "packages/Algebra/Polynomials/RootIsolationBranch/benchmark/",
]
relocate(p) = (for (a, b) in MOVES; startswith(p, a) && return b * p[length(a)+1:end]; end; p)

# (name, upstream tip, base or nothing, prefix in this repo, apply MOVES?)
const IMPORTS = [
    # gitlab.com/alcyon-lab/alcyon.jl  (base = fork point from dev; dev itself = everything)
    ("alcyon-lab/dev",               "3ec5e13fe13df361a1095c3fa3dcbb73359cb4f0", nothing, "", true),
    ("alcyon-lab/master",            "6351db1d5fc61d94db4054636fc3246d9c770f7d", "656feeb516120e4d04dcc31a9761a641fe409b7c", "", true),
    ("alcyon-lab/devtools",          "1c9c016c11f10af6eaff7ee84fcd0695276ed4ae", "3ec5e13fe13df361a1095c3fa3dcbb73359cb4f0", "", true),
    ("alcyon-lab/ML-optimal-method", "dda57c31d7122b9df72f66eda6f94a1f4628b31b", "fe75248e6d354c80132352ba087d97f4734a2af7", "", true),
    ("alcyon-lab/minkDecomp",        "cacb847a3af9f89e88b99b1d309b4b2f89593b4f", "fe75248e6d354c80132352ba087d97f4734a2af7", "", true),
    ("alcyon-lab/gizem",             "414f5156b6e01aa18d2c403b5b7ee68eeb6a585b", "fdade843a33689740b9c025194e02607cea296d5", "", true),
    ("alcyon-lab/ComputationGraphs", "aca792e98b8fff4116526ee2252affb9126b8b9e", "fe75248e6d354c80132352ba087d97f4734a2af7", "", true),
    ("alcyon-lab/citation-project",  "74914d07a2bd491db98cc92354f5a8a7addebb64", "656feeb516120e4d04dcc31a9761a641fe409b7c", "", true),
    # (upstream tip cd7f4754611b40c48b48a98c8103e0c55ad71b35; rewritten 2026-12-04 without the
    # 100.46 MB ds.json of its history, see merge.md, "History rewrite for GitHub")
    ("alcyon-lab/RootIsolation",     "ad84e5acb2f82508c5f720ca5d167992a0737256", "656feeb516120e4d04dcc31a9761a641fe409b7c", "", true),
    ("alcyon-lab/PO",                "59276b56a0cd478792443fdef6a9bd12a030a3f5", "3ec5e13fe13df361a1095c3fa3dcbb73359cb4f0", "", false),
    # github.com/zafeirakopoulos/poga  (PO + İsmail Tapan's po-expr commits)
    ("zafeirakopoulos/poga po-expr", "bdec265621a93a909e870674281250b4243930fc", "59276b56a0cd478792443fdef6a9bd12a030a3f5", "", false),
    # subtree imports (whole upstream tree under a prefix)
    ("ismltpn/minkowski-decomposition", "d618c76d52c6493d521fc0986ab1352032f13e74", nothing, "packages/Geometry/MinkowskiDecomposition/", false),
    ("ismltpn/POGA master",          "439f5c2f4948b81cc1d6f2141528a3acc39db5c9", nothing, "packages/LinearAlgebra/PolyhedralOmega/", false),
    ("ismltpn/POGA symbolic.jl",     "fc1779d944118cf558bf09ee3e829c21ba853b1a", nothing, "packages/LinearAlgebra/POGASymbolic/", false),
    # history filtered to Julia code (.jl, Project.toml, README.md, LICENSE*) before merging
    ("hsabri75/rootisolation (Julia only)", "21942cd2d8ce2f946010634c906f72475faca692", nothing, "packages/Algebra/Polynomials/RootIsolation/", false),
    ("GFofPolyhedraArithmetic main (Julia only)", "b248775ad50d930a323fef7b27e703a285eb4cf6", nothing, "packages/Geometry/GFPolyhedraArithmetic/", false),
    ("GFofPolyhedraArithmetic Test (Julia only)", "46d3d120ce5278adde067c6b4520f55536ea1f37", nothing, "packages/Geometry/GFPolyhedraArithmetic/", false),
]

# Intentional differences: (import name, upstream path) => reason.
# Each must actually differ from upstream (stale entries fail the test).
const EXCEPTIONS = Dict(
    # root files combined with this repository's own versions
    ("alcyon-lab/dev", ".gitignore") => "combined with this repo's .gitignore",
    ("alcyon-lab/dev", "README.md") => "combined with this repo's README.md",
    ("alcyon-lab/dev", "Project.toml") => "dependencies added by later merges (Citation, core deps)",
    ("alcyon-lab/dev", "src/alcyon.jl") => "includes repointed to packages/ (PO) and Citation added",
    ("alcyon-lab/dev", "src/Polyhedra.jl") => "includes repointed to packages/Geometry/src (PO)",
    ("alcyon-lab/dev", "src/Optimization.jl") => "include repointed to packages/Optimization (PO)",
    ("alcyon-lab/dev", "src/Geometry.jl") => "moved and edited by the PO restructuring",
    ("alcyon-lab/dev", "src/Algebra.jl") => "includes subpackages packages/Algebra/Polynomials (alcyon.Algebra.Polynomials)",
    ("alcyon-lab/dev", "src/LinearAlgebra.jl") => "includes subpackages SmithNormalForm, POGA, POGASymbolic (alcyon.LinearAlgebra.*)",
    ("alcyon-lab/dev", "src/Polyhedra/Cone.jl") => "moved and edited by PO / po-expr",
    ("alcyon-lab/dev", "src/Polyhedra/Ray.jl") => "moved and edited by PO / po-expr",
    ("alcyon-lab/dev", "src/Polyhedra/Vertex.jl") => "moved and edited by po-expr",
    ("alcyon-lab/dev", "src/Optimization/LinearOptimization.jl") => "moved to packages/Optimization and edited by PO",
    ("alcyon-lab/gizem", "Project.toml") => "add/add conflict, identical header kept from dev",
    ("alcyon-lab/ComputationGraphs", "Project.toml") => "dropped: subpackage, its deps merged into root Project.toml (Genie as weak dep)",
    ("alcyon-lab/ComputationGraphs", "README.md") => "editor section moved to packages/ComputationGraphs/CompGraphEditor/README.md",
    ("alcyon-lab/citation-project", ".gitignore") => "entries appended to this repo's .gitignore",
    ("alcyon-lab/citation-project", "Manifest.toml") => "dropped: generated file (Manifest*.toml is gitignored)",
    ("alcyon-lab/citation-project", "Project.toml") => "its deps (HTTP, JSON) merged into root Project.toml",
    ("alcyon-lab/citation-project", "README.md") => "Citation.jl section appended to root README.md",
    ("alcyon-lab/citation-project", "src/alcyon.jl") => "Citation include merged into full src/alcyon.jl",
    ("alcyon-lab/RootIsolation", ".~lock.ds.json#") => "dropped: LibreOffice lock file committed by accident",
    ("alcyon-lab/PO", "packages/Geometry/src/Cone.jl") => "edited later by po-expr (İsmail Tapan)",
    ("alcyon-lab/PO", "packages/Geometry/src/Ray.jl") => "edited later by po-expr (İsmail Tapan)",
    ("alcyon-lab/PO", "packages/Geometry/src/Vertex.jl") => "edited later by po-expr (İsmail Tapan)",
    ("alcyon-lab/PO", "packages/LinearAlgebra/PolyhedralOmega.jl") => "removed from the tree (kept in history): prototype superseded by POGA in packages/LinearAlgebra/PolyhedralOmega; its test cases are in packages/LinearAlgebra/PolyhedralOmega/test/prototype_cases.jl",
    ("alcyon-lab/PO", "packages/LinearAlgebra/types.jl") => "removed from the tree (kept in history): NumberOrExpr superseded by POGA's Value, LinearSystem duplicates src/LinearAlgebra/LinearSystem.jl",
    ("zafeirakopoulos/poga po-expr", "packages/LinearAlgebra/PolyhedralOmega.jl") => "removed from the tree (kept in history): prototype superseded by POGA in packages/LinearAlgebra/PolyhedralOmega",
    ("zafeirakopoulos/poga po-expr", "packages/LinearAlgebra/types.jl") => "removed from the tree (kept in history): superseded by POGA's Value / src/LinearAlgebra/LinearSystem.jl",
    ("GFofPolyhedraArithmetic main (Julia only)", "deprecated/LatteExamples.jl") => "data path repointed to data/GFPolyhedraArithmetic",
    ("GFofPolyhedraArithmetic main (Julia only)", "Benchmarks/CubeBenchmarks.jl") => "data path repointed to data/GFPolyhedraArithmetic",
    ("GFofPolyhedraArithmetic main (Julia only)", "Benchmarks/run_cube_bench.jl") => "data path repointed to data/GFPolyhedraArithmetic",
    ("GFofPolyhedraArithmetic Test (Julia only)", "deprecated/LatteExamples.jl") => "data path repointed to data/GFPolyhedraArithmetic",
    ("GFofPolyhedraArithmetic Test (Julia only)", "Benchmarks/CubeBenchmarks.jl") => "data path repointed to data/GFPolyhedraArithmetic",
    ("GFofPolyhedraArithmetic Test (Julia only)", "Benchmarks/run_cube_bench.jl") => "data path repointed to data/GFPolyhedraArithmetic",
    # subpackage integration (modules/ -> packages/): subpackages have no Project.toml
    ("alcyon-lab/ComputationGraphs", "src/CompGraphEditor.jl") => "Genie web server (startEditor body) moved to ext/AlcyonGenieExt.jl; EDITOR_DIR added",
    ("alcyon-lab/ComputationGraphs", "src/json_to_graph.jl") => "graph library path loaded/ made @__DIR__-based",
    ("alcyon-lab/PO", "packages/Geometry/src/Geometry.jl") => "includes subpackages MinkowskiDecomposition, GFPolyhedraArithmetic, PTOPO",
    ("ismltpn/minkowski-decomposition", "Project.toml") => "dropped: subpackage, deps merged into root Project.toml (GLMakie as weak dep)",
    ("ismltpn/minkowski-decomposition", "src/MinkowskiDecomposition.jl") => "GLMakie part (VisualizeDecomposition method) moved to ext/AlcyonGLMakieExt.jl",
    ("ismltpn/minkowski-decomposition", "test/runtests.jl") => "tests alcyon.Geometry.MinkowskiDecomposition",
    ("ismltpn/POGA master", "Project.toml") => "dropped: subpackage, deps merged into root Project.toml",
    ("ismltpn/POGA master", "src/EnumerateFundamentalParallelepiped.jl") => "uses in-tree alcyon.LinearAlgebra.SmithNormalForm",
    ("ismltpn/POGA master", "src/Value.jl") => "first copies of two redefined + methods commented out (method overwriting breaks precompilation)",
    ("ismltpn/POGA master", "test/runtests.jl") => "tests alcyon.LinearAlgebra.POGA; test cases of the removed PO prototype added",
    ("ismltpn/POGA master", "src/POGA.jl") => "comment on the module name added (subpackage folder PolyhedralOmega, module POGA)",
    ("ismltpn/POGA symbolic.jl", "Project.toml") => "dropped: subpackage, deps merged into root Project.toml",
    ("ismltpn/POGA symbolic.jl", "src/POGA.jl") => "module renamed POGA -> POGASymbolic",
    ("ismltpn/POGA symbolic.jl", "src/EnumerateFundamentalParallelepiped.jl") => "uses in-tree alcyon.LinearAlgebra.SmithNormalForm",
    ("ismltpn/POGA symbolic.jl", "test/runtests.jl") => "tests alcyon.LinearAlgebra.POGASymbolic",
    ("hsabri75/rootisolation (Julia only)", "julia/Project.toml") => "dropped: subpackage, deps merged into root Project.toml",
    ("GFofPolyhedraArithmetic main (Julia only)", "Code/becnhmarks/Test.jl") => "superseded by newer version on upstream Test branch (Betsani)",
    ("GFofPolyhedraArithmetic main (Julia only)", "Code/becnhmarks/methods/BoT.jl") => "superseded by newer version on upstream Test branch (Betsani)",
    ("GFofPolyhedraArithmetic main (Julia only)", "Code/becnhmarks/methods/BoTNemo.jl") => "superseded by newer version on upstream Test branch (Betsani)",
)

# ---------------------------------------------------------------------------

@testset "merge integrity" begin
    @testset "history: upstream tips are ancestors of HEAD" begin
        for (name, tip, _, _, _) in IMPORTS
            ok = success(Cmd(`git merge-base --is-ancestor $tip HEAD`; dir = ROOT))
            @test ok || (@info "not an ancestor of HEAD" name tip; false)
        end
    end

    @testset "the merged-layout tag exists and is an ancestor of HEAD" begin
        @test success(Cmd(`git merge-base --is-ancestor $MERGED HEAD`; dir = ROOT))
    end

    @testset "contents: every contributed file present and unchanged (at $MERGED)" begin
        seen = Set{Tuple{String,String}}()
        for (name, tip, base, prefix, moves) in IMPORTS
            @testset "$name" begin
                for (p, h) in sort(collect(contribution(tip, base)))
                    local_path = prefix * (moves ? relocate(p) : p)
                    cur = blob(MERGED, local_path)
                    key = (name, p)
                    if haskey(EXCEPTIONS, key)
                        push!(seen, key)
                        # documented change: must really differ from upstream
                        @test cur != h || (@info "stale exception (file is unchanged)" name p; false)
                    else
                        @test cur == h || (@info "file missing or changed" name p local_path; false)
                    end
                end
            end
        end
        unknown = setdiff(Set(keys(EXCEPTIONS)), seen)
        @test isempty(unknown) || (@info "EXCEPTIONS entries that match no contributed file" unknown; false)
    end

    @testset "data/ matches upstream blobs (data_manifest.tsv)" begin
        rows = [split(l, '\t') for l in eachline(joinpath(@__DIR__, "data_manifest.tsv"))][2:end]
        paths = [r[2] for r in rows]
        @test all(p -> isfile(joinpath(ROOT, p)), paths)
        hashes = split(readchomp(pipeline(Cmd(`git hash-object --stdin-paths`; dir = ROOT);
                                          stdin = IOBuffer(join(paths, '\n')))), '\n')
        bad = [rows[i][2] for i in eachindex(rows) if hashes[i] != rows[i][1]]
        @test isempty(bad) || (@info "data files differing from upstream" first(bad, 20); false)
        @info "checked $(length(rows)) data files"
    end

    @testset "no conflict markers in tracked files" begin
        hits = try
            git("grep", "-I", "-l", "-E", "^(<<<<<<< |>>>>>>> )", "HEAD", "--", ".")
        catch
            ""   # git grep exits 1 when nothing matches
        end
        @test isempty(hits) || (@info "conflict markers found" hits; false)
    end
end
