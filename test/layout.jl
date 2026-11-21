# Layout check: every subpackage in packages/ follows the standard layout of alcyon
# (consolidation step 5, 2026):
#   packages/<Concept>/<Concept>.jl   the module file, <topic>.jl topic files,
#   <Subconcept>/                     nested submodules on the same pattern,
#   test/runtests.jl, and scripts/, benchmarks/, data_generators/ for code that is
#   never loaded (it runs in alcyon's environment: test/jl.sh --project=. <script>).
# No package or editor files below packages/, ext/, src/ (clean-up of 2026, the user's decision:
# alcyon is one package with one Project.toml, at the root, and one LICENSE, at the root): no
# *.toml, .gitignore, .gitkeep, .vscode/, docs/build/ or LICENSE* there (except the
# Project.toml of a test suite that needs its own environment, listed in SEPARATE_SUITES), and no
# tracked file named LICENSE* anywhere except the root LICENSE.
# No README.md under packages/ (documentation step, 2026): the former READMEs became the pages
# of the Documenter documentation (doc/src/<concept>.md); a subpackage is documented by its page,
# its module docstring and the docstrings of its functions.
# Also: no src/ folder under packages/, src/ holds only
# alcyon.jl, ext/ only *Ext.jl, and every packages/**/test/runtests.jl is reachable from the
# root test/runtests.jl (following the include chain textually) or listed in SEPARATE_SUITES.
# Concept tests live in packages/<Concept>/test/ (concept-placement pass, 2026: the former
# test/core/ files moved there): the root test/ folder holds only the runner, layout.jl, the test
# of the root package (toplevel.jl), integrity/ and the scripts (ROOT_TEST_ENTRIES).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test

const LAYOUT_ROOT = normpath(joinpath(@__DIR__, ".."))
const LAYOUT_PKGS = joinpath(LAYOUT_ROOT, "packages")

# test suites that run in their own environment (their folder holds the Project.toml)
const SEPARATE_SUITES = [
    "packages/Geometry/alternatives/test/runtests.jl",   # XLVII-47's alternative (Bijections, Combinatorics)
]
const UNLOADED_FOLDERS = ("scripts", "benchmarks", "data_generators")
# what the root test/ folder may hold (besides what is never committed: the Manifest of its
# environment, coverage / allocation output, hidden files, empty folders)
const ROOT_TEST_ENTRIES = ["runtests.jl", "layout.jl", "toplevel.jl", "integrity",
                           "check_all.sh", "jl.sh", "Project.toml"]
uncommitted_test_entry(f) = startswith(f, ".") || occursin(r"^Manifest.*\.toml$", f) ||
                            endswith(f, ".cov") || endswith(f, ".mem")

rel(p) = replace(relpath(p, LAYOUT_ROOT), '\\' => '/')

"the folders of packages/ that hold a module: packages/X and every nested Y/ with Y/Y.jl"
function module_folders()
    found = String[]
    for d in readdir(LAYOUT_PKGS; join = true)
        isdir(d) || continue
        push!(found, d)
        for (root, dirs, _) in walkdir(d)
            any(u -> occursin("/" * u * "/", rel(root) * "/"), UNLOADED_FOLDERS) && continue
            for sub in dirs
                sub in UNLOADED_FOLDERS && continue
                isfile(joinpath(root, sub, sub * ".jl")) && push!(found, joinpath(root, sub))
            end
        end
    end
    return sort!(unique(found))
end

"the files included by a test file, following include(...) / include_isolated(...) textually"
function included_tests(file)
    dir = dirname(file)
    src = read(file, String)
    out = String[]
    # string literals (incl. the dir names of the root runner's list) and joinpath(...) calls
    literals = [m.captures[1] for m in eachmatch(r"\"([^\"\n]+)\"", src)]
    joins = [join([m2.captures[1] for m2 in eachmatch(r"\"([^\"\n]+)\"", m.captures[1])], "/")
             for m in eachmatch(r"joinpath\(([^()]*(?:\([^()]*\))?[^()]*)\)", src)]
    for s in vcat(literals, joins)
        for cand in (joinpath(dir, s), joinpath(LAYOUT_PKGS, s, "test", "runtests.jl"),
                     joinpath(dir, s, "test", "runtests.jl"), joinpath(LAYOUT_ROOT, s))
            p = normpath(cand)
            endswith(p, ".jl") && isfile(p) && p != file && push!(out, p)
        end
    end
    return unique(out)
end

function reachable_tests()
    seen = Set{String}()
    todo = [normpath(joinpath(@__DIR__, "runtests.jl"))]
    while !isempty(todo)
        f = pop!(todo)
        f in seen && continue
        push!(seen, f)
        basename(f) == "layout.jl" && continue      # this file names the separate suites
        append!(todo, included_tests(f))
    end
    return seen
end

@testset "layout standard (packages/, src/, ext/, test suites)" begin
    folders = module_folders()
    @test !isempty(folders)
    @testset "$(rel(d))" for d in folders
        name = basename(d)
        @test isfile(joinpath(d, name * ".jl"))
        @test isfile(joinpath(d, "test", "runtests.jl"))
        # the module file defines the module of the same name
        @test occursin(Regex("^\\s*module\\s+" * name * "\\b", "m"), read(joinpath(d, name * ".jl"), String))
    end

    @testset "no src/ folders under packages/" begin
        srcs = String[]
        for (root, dirs, _) in walkdir(LAYOUT_PKGS), sub in dirs
            sub == "src" && push!(srcs, rel(joinpath(root, sub)))
        end
        @test isempty(srcs) || (@info "src/ folders under packages/" srcs; false)
    end

    @testset "no package / editor / licence files below packages/, ext/, src/" begin
        # the files git sees (tracked, and untracked but not ignored: a gitignored Manifest.toml
        # of a local environment is not part of the repository)
        files = split(readchomp(Cmd(`git ls-files --cached --others --exclude-standard`; dir = LAYOUT_ROOT)), '\n')
        separate_projects = Set(dirname(s) * "/Project.toml" for s in SEPARATE_SUITES)
        forbidden(f) = (b = basename(f);
                        endswith(b, ".toml") || b in (".gitignore", ".gitkeep") ||
                        startswith(uppercase(b), "LICENSE") ||
                        occursin("/.vscode/", "/" * f) || occursin("/docs/build/", "/" * f))
        bad = [f for f in files if any(t -> startswith(f, t * "/"), ("packages", "ext", "src")) &&
                                   forbidden(f) && !(f in separate_projects)]
        @test isempty(bad) || (@info "files not allowed below packages/, ext/, src/ (*.toml, .gitignore, .gitkeep, .vscode/, docs/build/, LICENSE*)" bad; false)
        # one LICENSE, at the root (tracked files)
        tracked = split(readchomp(Cmd(`git ls-files`; dir = LAYOUT_ROOT)), '\n')
        licences = filter(f -> startswith(uppercase(basename(f)), "LICENSE"), tracked)
        @test licences == ["LICENSE"] || (@info "licence files besides the root LICENSE" licences; false)
    end

    @testset "no README.md under packages/ (the documentation is doc/src)" begin
        readmes = String[]
        for (root, _, files) in walkdir(LAYOUT_PKGS)
            for f in files
                lowercase(f) in ("readme.md", "readme", "readme.txt", "readme.rst") && push!(readmes, rel(joinpath(root, f)))
            end
        end
        @test isempty(readmes) || (@info "README files under packages/ (move their content to doc/src)" readmes; false)
    end

    @testset "src/ holds only alcyon.jl, ext/ only *Ext.jl" begin
        @test readdir(joinpath(LAYOUT_ROOT, "src")) == ["alcyon.jl"]
        exts = readdir(joinpath(LAYOUT_ROOT, "ext"))
        @test !isempty(exts) && all(f -> endswith(f, "Ext.jl"), exts)
    end

    @testset "the root test/ holds no concept tests (they live in packages/<Concept>/test)" begin
        tdir = joinpath(LAYOUT_ROOT, "test")
        extra = [f for f in readdir(tdir) if !(f in ROOT_TEST_ENTRIES) && !uncommitted_test_entry(f) &&
                 !(isdir(joinpath(tdir, f)) && isempty(readdir(joinpath(tdir, f))))]
        @test isempty(extra) || (@info "files in test/ that are not the runner, layout.jl, toplevel.jl, integrity/ or the scripts (move concept tests to packages/<Concept>/test)" extra; false)
        @test isfile(joinpath(LAYOUT_ROOT, "test", "toplevel.jl"))
    end

    @testset "every packages/**/test/runtests.jl is run by the root runner or listed as separate" begin
        all_suites = String[]
        for (root, dirs, files) in walkdir(LAYOUT_PKGS)
            any(u -> u in split(rel(root), '/'), UNLOADED_FOLDERS) && continue
            basename(root) == "test" && "runtests.jl" in files && push!(all_suites, normpath(joinpath(root, "runtests.jl")))
        end
        reached = reachable_tests()
        separate = Set(normpath(joinpath(LAYOUT_ROOT, s)) for s in SEPARATE_SUITES)
        for s in separate
            @test isfile(s) && isfile(joinpath(dirname(s), "Project.toml"))
            @test !(s in reached)     # a separate suite is not also run by the root runner
        end
        missing = [rel(s) for s in all_suites if !(s in reached) && !(s in separate)]
        @test isempty(missing) || (@info "test suites not reachable from test/runtests.jl" missing; false)
        @test length(all_suites) >= length(module_folders())
    end
end
