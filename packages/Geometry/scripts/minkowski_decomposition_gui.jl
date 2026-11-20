# Interactive GUI (GLMakie) of the Minkowski decomposition, from MinkowskiDecomposition (İsmail Tapan,
# https://gitlab.com/ismltpn/minkowski-decomposition, GPL-3.0, see
# packages/Geometry/MinkowskiDecomposition/LICENSE). Standalone script, not loaded by alcyon.
# Consolidation step 3: moved from packages/Geometry/MinkowskiDecomposition/ (git mv); the
# package MinkowskiDecomposition is now part of alcyon.Geometry and reached through the
# deprecated alias module alcyon.Geometry.MinkowskiDecomposition. Needs, besides alcyon, the
# packages loaded below (not dependencies of alcyon).
using alcyon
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

struct SummandCalculationResult
    loading::Bool
    dim::Integer
    input::Polyhedra.Polyhedron
    summands::Array{Polyhedra.Polyhedron}
    sumOfSummands::Polyhedra.Polyhedron

    function SummandCalculationResult(
        dim::Integer,
        input::Polyhedra.Polyhedron,
        summands::Array{Polyhedra.Polyhedron},
        sumOfSummands::Polyhedra.Polyhedron,
    )
        new(false, dim, input, summands, sumOfSummands)
    end
    function SummandCalculationResult()
        new(true)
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
    input = MinkowskiDecomposition.BuildPolyhedraPolytope(settings[].A, settings[].b, settings[].lib)
    summands = CalculateSummands(settings[].A, settings[].b, settings[].lib, ignoreScaling=toggle.active[])
    results[] = SummandCalculationResult(dim, input, summands, MinkowskiDecomposition.CalculateSumOfSummands(summands, settings[].lib))
end

toggle

resultsAxis = Makie.AxisPlot[]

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
        # ax = LScene(resultColumn[0, 0], show_axis=false)
        # text!(ax, 1, 1, 1, text="Loading", align=(:center, :center))
        # push!(resultsAxis, ax)
        return
    end
    if result.dim == 3 || result.dim == 2
        GLMakie.mesh!(inputAx, Polyhedra.Mesh(result.input), color=c, shading=true)
        #elseif result.dim == 2
        #    ax = Axis(resultColumn[0:2, 0:2])
        #    GLMakie.mesh!(ax, Polyhedra.Mesh(result.input), color=c, shading=true)
        #    push!(resultsAxis, ax)
    else
        println("not 2d 3d")
    end
    summandCount = size(result.summands, 1)
    for i = 1:summandCount
        summand = result.summands[i]
        ax = summandAxs[i]
        vertices = collect(Polyhedra.points(summand))
        if result.dim == 3 || result.dim == 2
            if size(vertices, 1) > 2
                GLMakie.mesh!(ax, Polyhedra.Mesh(summand), color=c, shading=true)
            elseif size(vertices, 1) == 2
                GLMakie.lines!(ax, eachrow(hcat(vertices...))..., color=c)
            elseif size(vertices, 1) == 1
                GLMakie.scatter!(ax, vertices[1], color=c)
            end
            #elseif result.dim == 2
            #    ax = Axis(resultColumn[figR, figC])
            #    push!(resultsAxis, ax)
            #    if size(vertices, 1) > 2
            #        GLMakie.mesh!(ax, Polyhedra.Mesh(summand), color=c, shading=true)
            #    elseif size(vertices, 1) == 2
            #        GLMakie.lines!(ax, eachrow(hcat(vertices...))..., color=c)
            #    elseif size(vertices, 1) == 1
            #        GLMakie.scatter!(ax, eachrow(hcat(vertices...))..., color=c)
            #    end
        else
            println("not 2d 3d")
        end
    end
    if result.dim == 3 || result.dim == 2
        GLMakie.mesh!(sumofSummandAx, Polyhedra.Mesh(result.sumOfSummands), color=c, shading=true)
        #elseif result.dim == 2
        #    ax = Axis(resultColumn[0:2, endCol:endCol+2])
        #    GLMakie.mesh!(ax, Polyhedra.Mesh(result.sumOfSummands), color=c, shading=true)
        #    push!(resultsAxis, ax)
    else
        println("not 2d 3d")
    end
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
# display(GLMakie.Screen(), f)
# gl_screen = display(f)
# wait(gl_screen)


