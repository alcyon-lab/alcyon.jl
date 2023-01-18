module FigIsolation
using BenchmarkTools
using Plots
    function createFig(degreeMin, degreeMax , bitSizeMin, bitSizeMax)
        bitStep = (bitSizeMin==bitSizeMax) ? 1 : 5
        tt =["int", "rat", "irr" ,"coe", "mig"]
        shortDescription = "d($(degreeMin)_1_$(degreeMax))bs($(bitSizeMin)_$(bitStep)_$(bitSizeMax))"
        tString = join(tt, "-")
        fileName ="t($(tString))$shortDescription"

        res = BenchmarkTools.load("$fileName.json")
        r = res[1]
        x = []
        dicts =[Dict(),Dict(),Dict()]
        typeShort = ["v", "s", "o"]
        for (i, _type) in enumerate(tt)
            [ di[_type] =[] for di in dicts]
            for degree=degreeMin:degreeMax
                for bs=bitSizeMin:5:bitSizeMax
                    if(_type=="int")
                        (degreeMin==degreeMax) ? (push!(x, bs)) : (push!(x, degree))
                    end
                    [push!(dicts[i][_type], time(median(r[_type]["$(degree)-$(bs)$(typeShort[i])"]))) for i =1: length(typeShort) ]
                end
            end
        end
        [println(di) for di in dicts]

        solvers=["Vincent", "Sturm", "Oscar"]
        xlabelName = (degreeMin==degreeMax) ? "bitSize" : "degree"

        for (i, di) in enumerate(dicts)
            for tj in tt
                if(tj=="int")
                    plot(x, di[tj], title= solvers[i], xlabel= xlabelName, ylabel="time(ns)", label = "$(tj)")
                else
                    plot!(x, di[tj], label = "$(tj)")
                end
            end
            savefig("fig/$(shortDescription)_$(solvers[i]).png")
        end

        for tj in tt
            for (i, di) in enumerate(dicts)
                if(i==1)
                    plot(x, di[tj], title= tj, xlabel= xlabelName, ylabel="time(ns)", label = "$(solvers[i])")
                else
                    plot!(x, di[tj], label = "$(solvers[i])")
                end
            end
            savefig("fig/$(shortDescription)_$(tj).png")
        end
    end

end

degreeMin = 10
degreeMax =20 #10
bitSizeMin = 100#80
bitSizeMax = 100 #130
#FigIsolation.createFig(degreeMin, degreeMax , bitSizeMin, bitSizeMax)
FigIsolation.createFig(10, 10 , 80, 130)