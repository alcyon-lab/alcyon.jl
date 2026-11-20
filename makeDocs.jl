# Entry point of the documentation build: runs doc/make.jl (Documenter + DocumenterCitations).
# Run it in the documentation environment, from the repository root:
#   test/jl.sh --project=doc makeDocs.jl        (same as: test/jl.sh --project=doc doc/make.jl)
include(joinpath(@__DIR__, "doc", "make.jl"))
