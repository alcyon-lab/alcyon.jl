# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation), graph/Plotter.jl.
# consolidation step 2: the data of these plots is in data/rootisolation/graph/data
const GRAPHDATA = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "..", "data", "rootisolation", "graph", "data"))
using BenchmarkTools
using Plots
using JSON
include("../../../../../benchmarks/Algebra/Polynomials/RootIsolation/FileUtility.jl")   # the one copy of h sabri's FileUtility (review fix, 2026)


pars = Dict(
    "type" => ["coe"],
    "deg" => [5, 10, 15, 20, 25],
    "bs" => [1000, 2000, 3000, 4000, 5000],
    "solver" => ["m", "o", "s", "g"],
    "count" => 30
)
#
axisLong = Dict("deg" => "Degree", "bs" => "Bitsize")
solverLong = Dict("m" => "MPSolve", "s" => "SLV", "o" => "OSCAR", "g" => "SageMath")
longForm = (short) -> (short in pars["solver"]) ? solverLong[short] : short
function _getDict(ss)
    js = FileUtility.readFromFile(ss)
    dString = JSON.parse(js)
    dint = Dict()
    for (kt, vt) in dString
        dint[kt] = Dict()
        for (ks, vs) in vt
            dint[kt][ks] = Dict()
            for (kd, vd) in vs
                dint[kt][ks][parse(Int, kd)] = Dict()
                for (kb, vb) in vd
                    dint[kt][ks][parse(Int, kd)][parse(Int, kb)] = vb
                end
            end
        end
    end
    return return dint
end

function plotBM(dict, ft, fx)
    fvar = (fx in pars["deg"]) ? "bs" : "deg"
    svar = (ft in pars["solver"]) ? "type" : "solver"
    xd = pars[fvar]
    td = pars[svar]
    xs = []
    ys = []
    for (i, q) in enumerate(td)
        push!(xs, [])
        push!(ys, [])
        for (j, m) in enumerate(xd)
            (p1, p2) = (svar == "solver") ? (ft, q) : (q, ft)
            (p3, p4) = (fvar == "deg") ? (m, fx) : (fx, m)
            v = getVal(dict, p1, p2, p3, p4)
            #println("$p1 $p2 $p3 $p4 $v")
            if (v != "empty")
                push!(xs[i], m)
                push!(ys[i], v)
            end
        end
    end
    if (length(ys[1]) == 0)
        maxFirst = ys[2][1]
        maxIndex = 2
    else
        maxFirst = ys[1][1]
        maxIndex = 1
    end
    println(ys)

    vlast = []

    for (i, data) in enumerate(ys)
        if (length(data) > 1)
            if (length(data) > length(ys[maxIndex]))
                maxIndex = i
            end
            (data[1] > maxFirst) && (maxFirst = data[1])
            push!(vlast, last(data))
        end
    end
    sort!(vlast, rev=true)
    vl2 = length(vlast) > 1 ? vlast[2] : vlast[1]
    vmax = min((2 * max(maxFirst, vl2)), vlast[1]) * 1.1
    Plots.plot(xs[maxIndex], ys[maxIndex], ylims=(0, vmax), title=longForm(ft), xlabel=axisLong[fvar], ylabel="time(ns)", label=longForm(td[maxIndex]), linewidth=3, thickness_scaling=1, xticks=xs[maxIndex])
    for i = 1:length(xs)
        if (length(xs[i]) > 1 && i != maxIndex)
            Plots.plot!(xs[i], ys[i], label=longForm(td[i]), linewidth=3, thickness_scaling=1)
        end
    end
    Plots.savefig("out/fig/$(longForm(ft))$fx.png")
end

function plot3D(dict, tp, solver)
    if (tp in keys(dict))
        if (solver in keys(dict[tp]))
            dd = dict[tp][solver]
            z = zeros(Float64, length(pars["deg"]), length(pars["bs"]))
            for (i, degree) in enumerate(pars["deg"])
                for (j, bs) in enumerate(pars["bs"])
                    if (degree in keys(dd))
                        if (bs in keys(dd[degree]))
                            z[i, j] = dd[degree][bs]
                        end
                    end
                end
            end
            fl = "$(tp)-$(longForm(solver))"
            Plots.surface(pars["deg"], pars["bs"], z, title=fl, xlabel="Degree", ylabel="Bitsize", zlabel="time(ns)")
            Plots.savefig("out/fig/P3d-$fl.png")
        end
    end
end


function getVal(dict, type, solver, degree, bs)
    if (type in keys(dict))
        if (solver in keys(dict[type]))
            if (degree in keys(dict[type][solver]))
                if (bs in keys(dict[type][solver][degree]))
                    return dict[type][solver][degree][bs]
                end
            end
        end
    end
    return "empty"
end

function plot2d(file)
    dict = _getDict(file)
    for ss in ["type", "solver"]
        for s in pars[ss]
            #for s in ["int"]
            for tt in ["deg", "bs"]
                for bs in pars[tt]
                    println("plotting ", s, "-", bs, "-", tt, "-", ss)
                    plotBM(dict, s, bs)
                end
            end
        end
    end
end

function plot3d(file)
    dict = _getDict(file)
    for tp in pars["type"]
        for slv in pars["solver"]
            plot3D(dict, tp, slv)
        end
    end

end

plot3d(joinpath(GRAPHDATA, "combined-dataBig2.json"))
plot2d(joinpath(GRAPHDATA, "combined-dataBig2.json"))
