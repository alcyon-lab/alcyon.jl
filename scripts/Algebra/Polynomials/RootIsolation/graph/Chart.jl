# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation), graph/Chart.jl.
# consolidation step 2: the data of these plots is in data/rootisolation/graph/data
const GRAPHDATA = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "..", "data", "rootisolation", "graph", "data"))
using BenchmarkTools
using DataFrames
using JSON
using PlotlyJS


function SturmOnlySequence()
    res = BenchmarkTools.load(joinpath(GRAPHDATA, "chartdata/t[mix]d[12-15-20]b[70-100-150]s[s-s2][100][5-20].json"))[1]
    t = "mix"
    namerow = String[]
    v1 = []
    v2 = []
    for di in [12, 15, 20]
        for bi in [70, 100, 150]
            c1 = "$(di)-$(bi)"
            tot = time(median(res[t]["$(c1)s"]))
            seq = time(median(res[t]["$(c1)s2"]))
            rem = tot - seq
            push!(namerow, c1)
            push!(v1, seq)
            push!(v2, rem)
        end
    end
    df = DataFrame(name=namerow, Sequence=v1, Remaining=v2)
    println(df)
    PlotlyJS.savefig(PlotlyJS.plot(
            [PlotlyJS.bar(df, x=:name, y=y, name=String(y)) for y in [:Sequence, :Remaining]],
            Layout(title="Sturm Sequence", barmode="stack", xtitle="degree-bitsize")
        ), "out/chart/bar_sturm.png")
end

function integerCoeff()
    rrat = BenchmarkTools.load(joinpath(GRAPHDATA, "chartdata/ratcoef-t[rat-mix-coe]d[12-15-20]b[70-100-150]s[v-s-o][100][5-20].json"))[1]
    rint = BenchmarkTools.load(joinpath(GRAPHDATA, "chartdata/intcoef-t[rat-mix-coe]d[12-15-20]b[70-100-150]s[v-s-o][100][5-20].json"))[1]

    for t = ["rat", "mix", "coe"]
        for s in ["v", "s", "o"]
            namerow = String[]
            vrat = []
            vint = []
            for di in [12, 15, 20]
                for bi in [70, 100, 150]
                    c1 = "$(di)-$(bi)"
                    vr = time(median(rrat[t]["$(c1)$s"]))
                    vi = time(median(rint[t]["$(c1)$s"]))
                    push!(namerow, c1)
                    push!(vrat, vr)
                    push!(vint, vi)
                end
            end
            println("$t-$s")
            df = DataFrame(name=namerow, int=vrat, rat=vint)
            println(df)
            PlotlyJS.savefig(PlotlyJS.plot(
                    [PlotlyJS.bar(df, x=:name, y=y, name=String(y)) for y in [:int, :rat]],
                    Layout(title="Rational-Integer coefficient")
                ), "out/chart/int_effect-$t-$s.png")
        end
    end

end
function summaryBenchmark()
    res = BenchmarkTools.load(joinpath(GRAPHDATA, "chartdata/RI_t(rat)d(20)bs(130)i(1).json"))[1]
    for ki in keys(res)
        println(ki, res[ki])
        #=for k2i in keys(res[ki])
            println(k2i)
        end=#
    end
end
function boundsEffect()
    rcau = BenchmarkTools.load(joinpath(GRAPHDATA, "chartdata/Cauc-t[mix]d[12-15-20]b[70-100-150]s[v-s][100][5-20].json"))[1]
    rkio = BenchmarkTools.load(joinpath(GRAPHDATA, "chartdata/Kious-t[mix]d[12-15-20]b[70-100-150]s[v-s][100][5-20].json"))[1]

    for t = ["mix"]
        for s in ["v", "s"]
            namerow = String[]
            vcau = []
            vkio = []
            println("$t-$s")
            for di in [12, 15, 20]
                for bi in [70, 100, 150]
                    c1 = "$(di)-$(bi)"
                    push!(namerow, c1)
                    push!(vcau, time(median(rcau[t]["$(c1)$s"])))
                    push!(vkio, time(median(rkio[t]["$(c1)$s"])))
                end
            end
            println("$t-$s")
            df = DataFrame(name=namerow, cauchy=vcau, kioustelidis=vkio)
            println(df)
            PlotlyJS.savefig(PlotlyJS.plot(
                    [PlotlyJS.bar(df, x=:name, y=y, name=String(y)) for y in [:cauchy, :kioustelidis]],
                    Layout(title="Bound Effect ($(s))")
                ), "out/chart/bound-effect-$t-$s.png")
        end
    end

end

boundsEffect()
integerCoeff()
SturmOnlySequence()
summaryBenchmark()