using Documenter
using DocStringExtensions
include("../src/alcyon.jl")
using .alcyon

makedocs(
    source  = "./src",
    build   = "../documentation",
    clean   = false,
    sitename = "ALCYON",
)