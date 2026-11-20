# Documenter configuration of the standalone MinkowskiDecomposition package (İsmail Tapan,
# https://gitlab.com/ismltpn/minkowski-decomposition, GPL-3.0). NOT adapted to alcyon: it
# expects a package `MinkowskiDecomposition` in ./src/, which does not exist here (the code is
# in alcyon.Geometry, packages/Geometry/minkowski_decomposition.jl; the visualization in
# alcyon.Visualization). Kept with src/index.md and the built pages in build/ as the record of
# the original documentation; the Documenter docs of alcyon (doc/, makeDocs.jl) are the place
# for the adapted version. (Note added in consolidation step 5, 2026.)
push!(LOAD_PATH, "./src/")
using Documenter, MinkowskiDecomposition

makedocs(
    sitename="Minkowski Decomposition"
)