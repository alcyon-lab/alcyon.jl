 include(joinpath(@__DIR__, "methods", "Functions.jl"))

rf = parse_rat(joinpath(@__DIR__, "example3.rat"))
# println(rf)


binary_search_for_full_rank_via_dets(rf, rf.nvars)