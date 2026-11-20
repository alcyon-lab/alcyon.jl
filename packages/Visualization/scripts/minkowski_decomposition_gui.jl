# Interactive GUI (GLMakie) of the Minkowski decomposition, from MinkowskiDecomposition (İsmail Tapan,
# https://gitlab.com/ismltpn/minkowski-decomposition, GPL-3.0, see
# packages/Geometry/MinkowskiDecomposition/LICENSE). Standalone script, not loaded by alcyon.
# Consolidation step 3: moved from packages/Geometry/MinkowskiDecomposition/ (git mv; gui.jl); the
# package MinkowskiDecomposition is now part of alcyon.Geometry and reached through the
# deprecated alias module alcyon.Geometry.MinkowskiDecomposition. Consolidation step 5: moved
# to packages/Visualization/scripts/ (git mv) and made to call alcyon.Visualization: the
# decomposition is computed as a DecompositionDrawing (`decomposition_drawing`) and plotted with
# the GLMakie backend (`makie_plot!` of the package extension AlcyonGLMakieExt, loaded by
# `using GLMakie`); the model / view / controller structure, the polytopes, the libraries and the
# colours are İsmail Tapan's. Needs, besides alcyon, the packages loaded below (not dependencies
# of alcyon).
using alcyon
using alcyon.Visualization
using alcyon.Geometry.MinkowskiDecomposition
using GLMakie
using CDDLib
using LRSLib
using GLPK
using Polyhedra

GLMakie.activate!()
# View

avaiablePolytopes = [
    "2d5m" => ([
            [1 0]
            [-1 0]
            [1 1]
            [0 -1]
            [-1 1]
        ], [6, -2, 11, -1, 3]),
    "2d6m" => ([
            [0 1]
            [-1 -1]
            [-1 0]
            [0 -1]
            [1 0]
            [1 1]
        ], [2, 1, 1, 1, 2, 3]),
    "3d10m" => ([
            [0 1 1]
            [1 0 1]
            [1 0 0]
            [0 1 0]
            [0 0 -1]
            [0 0 1]
            [0 -1 0]
            [0 -1 1]
            [-1 0 0]
            [-1 0 1]
        ], [4, 4, 3, 3, 0, 2, 0, 1, 0, 1]),
    "4d6m" => (-[
            [0 0 1 0]
            [-1 -1 -1 1]
            [-1 1 -1 -1]
            [1 0 0 0]
            [1 1 1 1]
            [-1 -1 -1 -1]
        ], [0, 1, 1, 0, -1, 3]),
    "10d12m" => ([
            [-1 -1 -1 -1 -1 -1 -1 -1 9 -1]
            [-1 -1 -1 -1 -1 -1 -1 -1 -1 9]
            [-1 -1 -1 -1 -1 -1 -1 9 -1 -1]
            [-1 -1 -1 -1 -1 -1 9 -1 -1 -1]
            [-1 -1 -1 -1 -1 9 -1 -1 -1 -1]
            [-1 -1 -1 -1 9 -1 -1 -1 -1 -1]
            [-1 -1 -1 9 -1 -1 -1 -1 -1 -1]
            [-1 -1 9 -1 -1 -1 -1 -1 -1 -1]
            [-1 9 -1 -1 -1 -1 -1 -1 -1 -1]
            [9 -1 -1 -1 -1 -1 -1 -1 -1 -1]
            [1 1 1 1 1 1 1 1 1 1]
            [-1 -1 -1 -1 -1 -1 -1 -1 -1 -1]
        ], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, 11]
    )
]

availableLibraries = [
    "CDDLib(:exact)" => CDDLib.Library(:exact),
    "CDDLib(:float)" => CDDLib.Library(:float),
    "LRSLib()" => LRSLib.Library(GLPK.Optimizer),
]

availableColors = [
    "red" => :red,
    "blue" => :blue,
    "green" => :green,
]

f = Figure(
    backgroundcolor=RGBf0(0.98, 0.98, 0.98),
    resolution=(2000, 1000),
    clear=true)

menuColumn = f[1, 1] = GridLayout()
resultColumn = f[0:2, 2:4] = GridLayout()

## Control

toggleRow = menuColumn[4, 1] = GridLayout()
Label(toggleRow[1, 1], "First Version")
toggle = Toggle(toggleRow[1, 2], active=true)
Label(toggleRow[1, 3], "Second Version")
button = Button(menuColumn[5, 1], label="Compute Summands")
polytopeMenu = Menu(menuColumn[3, 1],
    options=map(ap -> (ap[1], ap[2]), avaiablePolytopes),
    default=avaiablePolytopes[1][1],
)
colorMenu = Menu(menuColumn[2, 1], options=map(ap -> (ap[1], ap[2]), availableColors), default=availableColors[1][1])
libMenu = Menu(menuColumn[1, 1], options=map(ap -> (ap[1], ap[2]), availableLibraries), default=availableLibraries[1][1])

## Output
inputAx = Axis3(resultColumn[1:3, 1:3])
summandAxs = Axis3[]
for i = 1:15
    figR = (i - 1) % 3 + 1
    figC = Int(floor((i - 1) / 3)) + 4
    push!(summandAxs, Axis3(resultColumn[figR, figC]))
end
sumofSummandAx = Axis3(resultColumn[1:3, 9:11])

# Model

mutable struct SummandCalculationSettings
    A::Polyhedra.Matrix{<:Real}
    b::Polyhedra.Vector{<:Real}
    lib::Polyhedra.Library
    # ignoreScaling::Bool

    function SummandCalculationSettings(A::Polyhedra.Matrix{<:Real}, b::Polyhedra.Vector{<:Real}, lib::Polyhedra.Library=MinkowskiDecomposition.DefaultLib) #; ignoreScaling::Bool=false)
        new(A, b, lib)#, ignoreScaling)
    end
end

# alcyon.Visualization (consolidation step 5): the result is the decomposition's drawing data
struct SummandCalculationResult
    loading::Bool
    dim::Integer
    drawing::Union{Nothing,alcyon.Visualization.DecompositionDrawing}

    function SummandCalculationResult(dim::Integer, drawing::alcyon.Visualization.DecompositionDrawing)
        new(false, dim, drawing)
    end
    function SummandCalculationResult()
        new(true, 0, nothing)
    end
end

settings = Observable{SummandCalculationSettings}(SummandCalculationSettings(avaiablePolytopes[1][2][1], avaiablePolytopes[1][2][2]))
results = Observable{SummandCalculationResult}(SummandCalculationResult())
color = Observable{Any}(:red)

# Controller
on(settings) do a
    println("Settings changed: $a")
end

on(button.clicks) do _
    results[] = SummandCalculationResult()
    dim = size(settings[].A, 2)
    if dim == 2 || dim == 3
        # the polytope {x : A x ≤ b}, its summands (ignoreScaling from the toggle) and their sum
        dd = alcyon.Visualization.decomposition_drawing(settings[].A, settings[].b, settings[].lib,
                                                        ignoreScaling=toggle.active[])
        results[] = SummandCalculationResult(dim, dd)
    else
        println("not 2d 3d")
    end
end

toggle

listenersresult = onany(results, color) do result, c
    println("Computing Outputs")
    try
        delete!(inputAx)
        for i = 1:15
            delete!(summandAxs[i])
        end
        delete!(sumofSummandAx)
    catch e
        println("Error while clearing: $e")
    end
    if result.loading
        return
    end
    dd = result.drawing
    alcyon.Visualization.makie_plot!(inputAx, dd.polytope, color=c)
    for i = 1:min(length(dd.summands), 15)
        alcyon.Visualization.makie_plot!(summandAxs[i], dd.summands[i], color=c)
    end
    alcyon.Visualization.makie_plot!(sumofSummandAx, dd.sum, color=c)
end

on(libMenu.selection) do lib
    settings[].lib = lib
    notify(settings)
end

on(colorMenu.selection) do c
    color[] = c
end

on(polytopeMenu.selection) do polytope
    A, b = polytope
    settings[].A = A
    settings[].b = b
    notify(settings)
end
display(f)
# display(GLMakie.Screen(), f)
# gl_screen = display(f)
# wait(gl_screen)
