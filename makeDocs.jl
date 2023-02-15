using Documenter
using DocStringExtensions
using Test
include("../src/alcyon.jl")
using .alcyon

#DocMeta.setdocmeta!(alcyon, :DocTestSetup, :(using .alcyon); recursive = true)

#=DocMeta.setdocmeta!(
  "../src/alcyon.jl",
  :DocTestSetup,
  :(using .alcyon);
  recursive = true
)
doctest(alcyon)=#

makedocs(source  = "./src",
         build   = "../documentation",
         clean   = false,
         modules = [alcyon],
         doctest = true,
         sitename = "ALCYON",
         pages = ["Home" => "index.md",
                  "Libraries" => [
                    "AI" => "lib/ai.md",
                    "Algebra" => "lib/algebra.md",
                    "Combinatorics" => "lib/combinatorics.md",  
                    "Geometry" => "lib/geometry.md",
                    "Linear Algebra" => "lib/linearalgebra.md",
                    "Optimization" => "lib/optimization.md", 
                    "Polyhedra" => "lib/polyhedra.md", 
                    "Symbolics" => "lib/symbolics.md",],
                  "Contributor Guidelines" => "contributorguidelines/contributorguidelines.md",
                ], 
                format = Documenter.HTML(
                    analytics = "UA-36890222-9",
                    prettyurls = get(ENV, "CI", nothing) == "true"),
        )