# Layout check: the repository follows the layout standard of alcyon. One module tree,
# replicated in top-level folders (layout restructure of 2026; until then every submodule was a
# folder packages/<Concept>/ holding its sources, test/, scripts/, benchmarks/):
#   src/alcyon.jl                     the root module
#   src/<M>/<M>.jl                    the module file of alcyon.<M>, beside it its <topic>.jl
#                                     topic files; nested modules on the same pattern,
#                                     src/<M>/<Sub>/<Sub>.jl (the module path follows the folder:
#                                     src/A/B is alcyon.A.B)
#   test/<M>/runtests.jl              the tests of alcyon.<M> (and test/<M>/<Sub>/runtests.jl ...)
#   docs/src/<M>/index.md             the documentation page of alcyon.<M>
#   benchmarks/<M>/, scripts/<M>/     code that is never loaded (it runs in alcyon's
#                                     environment: test/jl.sh --project=. <script>)
# test/, docs/src/, benchmarks/ and scripts/ mirror src/: a CamelCase folder there is a module
# folder of src/ (the same relative path); lowercase folders are auxiliary folders inside a
# module folder (e.g. test/Algebra/Polynomials/RootIsolation/upstream/, benchmarks/.../branch/),
# besides test/integrity/, docs/src/user-guide/ and docs/src/developer-guide/. No packages/ or
# doc/ folder (the documentation is docs/), no test, script or benchmark folders inside src/.
# No package or editor files below src/, ext/ (clean-up of 2026, the user's decision: alcyon is
# one package with one Project.toml, at the root, and one LICENSE, at the root): no *.toml,
# .gitignore, .gitkeep, .vscode/, docs/build/ or LICENSE* there, and no tracked file named
# LICENSE* anywhere except the root LICENSE. Every test runs in alcyon's test environment:
# there are no separate suites with their own environment (the last one, XLVII-47's
# alternatives, was merged into the root suite in the clean-up of 2026).
# No README under src/ (documentation step, 2026): a module is documented by its page
# docs/src/<M>/index.md, its module docstring and the docstrings of its functions.
# Every .jl file of src/ other than the module files <M>/<M>.jl (and src/alcyon.jl) has a
# lowercase (snake_case) name (the owner's decision of 2026: the five CamelCase topic files were
# renamed). Every `module X` of src/ is a folder module, a deprecated alias module (in a
# compat.jl, or with a docstring "Deprecated alias module ..."), or one of INLINE_MODULES (small
# internal modules in a topic file).
# ext/ holds only *Ext.jl, and every test/**/*.jl is reached from the root test/runtests.jl
# (following the include chain textually; the upstream scripts that a runner runs by name count
# as reached when the runner names them; test/integrity/ and NOT_RUN_TESTS are exempt). The root test/ folder holds only the
# runner, layout.jl, the test of the root package (toplevel.jl), integrity/, the scripts
# (ROOT_TEST_ENTRIES) and the module folders: no concept tests at its root (concept-placement
# pass, 2026: the former test/core/ files moved to the modules' test folders).
#
# Run as part of the root suite:   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'

using Test

const LAYOUT_ROOT = normpath(joinpath(@__DIR__, ".."))
const LAYOUT_SRC = joinpath(LAYOUT_ROOT, "src")

# the trees that mirror src/, with their own top-level auxiliary folders
const MIRRORS = Dict("test" => ["integrity"], "docs/src" => ["user-guide", "developer-guide"],
                     "benchmarks" => String[], "scripts" => String[])
# folders that never appear inside src/ (code that is not loaded, documentation)
const NOT_IN_SRC = ("test", "tests", "scripts", "benchmarks", "data_generators", "docs", "doc", "src")
# what the root test/ folder may hold besides the module folders (and besides what is never
# committed: the Manifest of its environment, coverage / allocation output, hidden files, empty
# folders)
const ROOT_TEST_ENTRIES = ["runtests.jl", "layout.jl", "toplevel.jl", "integrity",
                           "check_all.sh", "jl.sh", "Project.toml"]
uncommitted_test_entry(f) = startswith(f, ".") || occursin(r"^Manifest.*\.toml$", f) ||
                            endswith(f, ".cov") || endswith(f, ".mem")

# modules defined inside a topic file (not a folder module, not a deprecated alias): small internal
# modules, documented on the page of their parent and tested in its test folder
const INLINE_MODULES = Dict("SturmModule" => "src/Algebra/Polynomials/RootIsolation/sturm.jl",
                            "VincentModule" => "src/Algebra/Polynomials/RootIsolation/vincent.jl",
                            "PRS" => "src/Algebra/Polynomials/subresultants.jl")
# test files that are not run by the suite: upstream's own runner (the suite runs the scripts it
# lists one by one)
const NOT_RUN_TESTS = ["test/Algebra/Polynomials/RootIsolation/upstream/runAllTests.jl"]

rel(p) = replace(relpath(p, LAYOUT_ROOT), '\\' => '/')
iscamel(name) = occursin(r"^[A-Z]", name)

"the files git sees (tracked, and untracked but not ignored), relative to the root"
repo_files() = filter(!isempty, split(readchomp(Cmd(`git ls-files --cached --others --exclude-standard`; dir = LAYOUT_ROOT)), '\n'))

"the folders (relative paths) holding the files of `files` below `top`, relative to `top`"
function folders_below(files, top)
    out = Set{String}()
    for f in files
        startswith(f, top * "/") || continue
        parts = split(f[length(top)+2:end], '/')[1:end-1]
        for i in 1:length(parts)
            push!(out, join(parts[1:i], "/"))
        end
    end
    return sort!(collect(out))
end

"the module folders of src/, as paths relative to src/ (\"Geometry\", \"Geometry/Curves\", ...)"
module_paths() = [p for p in folders_below(repo_files(), "src")
                  if iscamel(basename(p)) && isfile(joinpath(LAYOUT_SRC, p, basename(p) * ".jl"))]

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
        for cand in (joinpath(dir, s), joinpath(dir, s, "runtests.jl"), joinpath(LAYOUT_ROOT, s))
            p = normpath(cand)
            endswith(p, ".jl") && isfile(p) && p != file && push!(out, p)
        end
    end
    return unique(out)
end

"""
the docstring right before position `i` of `src` (`""` if the text before `i` is not a
docstring)
"""
function docstring_before(src, i)
    pre = rstrip(src[1:prevind(src, i)])
    endswith(pre, "\"\"\"") || return ""
    body = pre[1:end-3]
    k = findlast("\"\"\"", body)
    return k === nothing ? "" : body[last(k)+1:end]
end

"the modules defined in the .jl files of src/: (name, file relative to the root, docstring)"
function defined_modules(files)
    out = Tuple{String,String,String}[]
    for f in files
        (startswith(f, "src/") && endswith(f, ".jl")) || continue
        src = read(joinpath(LAYOUT_ROOT, f), String)
        for m in eachmatch(r"^[ \t]*(?:bare)?module[ \t]+(\w+)"m, src)
            push!(out, (m.captures[1], f, docstring_before(src, m.offset)))
        end
    end
    return out
end

function reachable_tests()
    seen = Set{String}()
    todo = [normpath(joinpath(@__DIR__, "runtests.jl"))]
    while !isempty(todo)
        f = pop!(todo)
        f in seen && continue
        push!(seen, f)
        basename(f) == "layout.jl" && continue      # this file names test files only as examples
        append!(todo, included_tests(f))
    end
    return seen
end

@testset "layout standard (src/, test/, docs/, benchmarks/, scripts/, ext/)" begin
    files = repo_files()
    mods = module_paths()
    @test !isempty(mods)

    @testset "src/$p" for p in mods
        name = basename(p)
        # the module file defines the module of the same name
        @test occursin(Regex("^\\s*module\\s+" * name * "\\b", "m"), read(joinpath(LAYOUT_SRC, p, name * ".jl"), String))
        # and its tests are in the mirrored folder of test/
        @test isfile(joinpath(LAYOUT_ROOT, "test", p, "runtests.jl")) ||
              (@info "module without test/$p/runtests.jl" p; false)
    end

    @testset "src/ holds alcyon.jl and module folders; every CamelCase folder is a module" begin
        top = readdir(LAYOUT_SRC)
        @test "alcyon.jl" in top
        stray = [f for f in top if f != "alcyon.jl" && !(f in mods)]
        @test isempty(stray) || (@info "entries of src/ that are not alcyon.jl or a module folder" stray; false)
        bad = [p for p in folders_below(files, "src") if iscamel(basename(p)) && !(p in mods)]
        @test isempty(bad) || (@info "CamelCase folders of src/ without their module file <Name>/<Name>.jl" bad; false)
        # auxiliary (lowercase) folders are data of a module (e.g. src/ComputationGraphs/assets/),
        # never tests, scripts, benchmarks or documentation
        notsrc = [p for p in folders_below(files, "src") if lowercase(basename(p)) in NOT_IN_SRC]
        @test isempty(notsrc) || (@info "test / script / benchmark / documentation folders inside src/ (they go to test/, scripts/, benchmarks/, docs/src/)" notsrc; false)
    end

    @testset "topic files of src/ are lowercase (only module files <M>/<M>.jl are CamelCase)" begin
        srcjl = [f for f in files if startswith(f, "src/") && endswith(f, ".jl") && f != "src/alcyon.jl"]
        @test !isempty(srcjl)
        modfile(f) = (parts = split(f, '/'); length(parts) >= 3 && parts[end] == parts[end-1] * ".jl")
        bad = [f for f in srcjl if !modfile(f) && !occursin(r"^[a-z][a-z0-9_]*\.jl$", basename(f))]
        @test isempty(bad) || (@info "topic files of src/ whose name is not lowercase (snake_case)" bad; false)
    end

    @testset "every module of src/ is a folder module, a deprecated alias or an allowed inline module" begin
        defs = defined_modules(files)
        @test !isempty(defs)
        folder(name, f) = f == "src/alcyon.jl" ? name == "alcyon" :
                          (basename(f) == name * ".jl" && basename(dirname(f)) == name)
        alias(f, doc) = basename(f) == "compat.jl" || occursin("Deprecated alias module", doc)
        bad = [(name, f) for (name, f, doc) in defs
               if !folder(name, f) && !alias(f, doc) && get(INLINE_MODULES, name, "") != f]
        @test isempty(bad) || (@info "modules of src/ that are not a folder module (src/.../X/X.jl), a deprecated alias module (compat.jl, or a docstring \"Deprecated alias module\") or in INLINE_MODULES" bad; false)
        # the allowlist is not stale
        stale = [n for (n, f) in INLINE_MODULES if !any(d -> d[1] == n && d[2] == f, defs)]
        @test isempty(stale) || (@info "INLINE_MODULES entries without such a module" stale; false)
    end

    @testset "$top/ mirrors src/" for (top, aux) in MIRRORS
        dirs = folders_below(files, top)
        # a CamelCase folder is a module folder of src/ (same relative path)
        nomod = [p for p in dirs if iscamel(basename(p)) && !(p in mods)]
        @test isempty(nomod) || (@info "folders of $top/ that are not a module folder of src/" nomod; false)
        # a lowercase folder is an auxiliary folder inside a module folder (or a top-level one of `aux`)
        inside_module(p) = (parts = split(p, '/'); any(i -> join(parts[1:i], "/") in mods, 1:length(parts)-1))
        loose = [p for p in dirs if !iscamel(basename(p)) && !(split(p, '/')[1] in aux) && !inside_module(p)]
        @test isempty(loose) || (@info "lowercase folders of $top/ outside the module folders" loose; false)
    end

    @testset "no packages/ or doc/ folder (the module tree is src/ ..., the documentation docs/)" begin
        @test !any(f -> startswith(f, "packages/") || startswith(f, "doc/"), files)
    end

    @testset "every module page is docs/src/<M>/index.md" begin
        pages = [p for p in folders_below(files, "docs/src") if p in mods]
        @test !isempty(pages)
        missingindex = [p for p in pages if !isfile(joinpath(LAYOUT_ROOT, "docs", "src", p, "index.md"))]
        @test isempty(missingindex) || (@info "module folders of docs/src/ without index.md" missingindex; false)
    end

    @testset "no package / editor / licence files below src/, ext/" begin
        forbidden(f) = (b = basename(f);
                        endswith(b, ".toml") || b in (".gitignore", ".gitkeep") ||
                        startswith(uppercase(b), "LICENSE") ||
                        occursin("/.vscode/", "/" * f) || occursin("/docs/build/", "/" * f))
        bad = [f for f in files if any(t -> startswith(f, t * "/"), ("src", "ext")) && forbidden(f)]
        @test isempty(bad) || (@info "files not allowed below src/, ext/ (*.toml, .gitignore, .gitkeep, .vscode/, docs/build/, LICENSE*)" bad; false)
        # one LICENSE, at the root (tracked files)
        tracked = split(readchomp(Cmd(`git ls-files`; dir = LAYOUT_ROOT)), '\n')
        licences = filter(f -> startswith(uppercase(basename(f)), "LICENSE"), tracked)
        @test licences == ["LICENSE"] || (@info "licence files besides the root LICENSE" licences; false)
    end

    @testset "no README under src/ (the documentation is docs/src)" begin
        readmes = [f for f in files if startswith(f, "src/") &&
                   lowercase(basename(f)) in ("readme.md", "readme", "readme.txt", "readme.rst")]
        @test isempty(readmes) || (@info "README files under src/ (move their content to docs/src/<M>/index.md)" readmes; false)
    end

    @testset "ext/ holds only *Ext.jl" begin
        exts = readdir(joinpath(LAYOUT_ROOT, "ext"))
        @test !isempty(exts) && all(f -> endswith(f, "Ext.jl"), exts)
    end

    @testset "the root test/ holds no concept tests (they live in test/<M>/)" begin
        tdir = joinpath(LAYOUT_ROOT, "test")
        extra = [f for f in readdir(tdir) if !(f in ROOT_TEST_ENTRIES) && !(f in mods) &&
                 !uncommitted_test_entry(f) &&
                 !(isdir(joinpath(tdir, f)) && isempty(readdir(joinpath(tdir, f))))]
        @test isempty(extra) || (@info "entries of test/ that are not the runner, layout.jl, toplevel.jl, integrity/, the scripts or a module folder (move concept tests to test/<M>/)" extra; false)
        @test isfile(joinpath(LAYOUT_ROOT, "test", "toplevel.jl"))
    end

    @testset "every test/**/runtests.jl is run by the root runner" begin
        root_runner = normpath(joinpath(@__DIR__, "runtests.jl"))
        all_suites = [normpath(joinpath(LAYOUT_ROOT, f)) for f in files
                      if startswith(f, "test/") && basename(f) == "runtests.jl" &&
                         !startswith(f, "test/integrity/")]
        filter!(!=(root_runner), all_suites)
        reached = reachable_tests()
        missing = [rel(s) for s in all_suites if !(s in reached)]
        @test isempty(missing) || (@info "test suites not reachable from test/runtests.jl" missing; false)
        @test length(all_suites) >= length(mods)
    end

    @testset "every test/**/*.jl is reached from the root runner" begin
        reached = reachable_tests()
        tests = [f for f in files if startswith(f, "test/") && endswith(f, ".jl") &&
                 !startswith(f, "test/integrity/") && !(f in NOT_RUN_TESTS)]
        # a script that a reached runner runs by name (e.g. run_script(joinpath(TESTDIR, f)) for
        # f in ("DataSetTest.jl", ...)): its runner is in its folder or the folder above
        named_by_runner(p) = any(r -> dirname(r) in (dirname(p), dirname(dirname(p))) &&
                                      occursin("\"" * basename(p) * "\"", read(r, String)), reached)
        missing = [f for f in tests
                   if !(normpath(joinpath(LAYOUT_ROOT, f)) in reached) &&
                      !named_by_runner(normpath(joinpath(LAYOUT_ROOT, f)))]
        @test isempty(missing) || (@info "test files not reached from test/runtests.jl (include them from their runner, or list them in NOT_RUN_TESTS)" missing; false)
        stale = [f for f in NOT_RUN_TESTS if !(f in files)]
        @test isempty(stale) || (@info "NOT_RUN_TESTS entries that do not exist" stale; false)
    end
end
