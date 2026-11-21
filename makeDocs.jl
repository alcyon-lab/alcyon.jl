# Written by Zafeirakis Zafeirakopoulos for alcyon (2026).
# Entry point of the documentation build: runs docs/make.jl (Documenter + DocumenterCitations).
# Run it in the documentation environment, from the repository root:
#   test/jl.sh --project=docs makeDocs.jl        (same as: test/jl.sh --project=docs docs/make.jl)
include(joinpath(@__DIR__, "docs", "make.jl"))
