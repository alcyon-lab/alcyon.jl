module DataPrepare
using BenchmarkTools
using Plots
using JSON
include("FileUtility.jl")

types = ["int", "rat", "irr", "mix", "coe", "mig"]
solversShort = ["v", "s", "o", "g"]
degs = [10, 12, 15, 20, 30]
bss = [50, 70, 100, 150, 200]
mainDir = "data/juliadata/"
dsolver = Dict("v" => "Vincent", "s" => "Sturm", "o" => "Oscar", "g" => "Sage")

function findFile(type, degreeMin, degreeMax, bsMin, bsMax, solver)
    files = readdir(mainDir)
    for file in files
        rf = Regex("t\\[.*$type.*\\].*d\\[.*$degreeMin.*$degreeMax.*\\].*b\\[.*$bsMin.*$bsMax.*\\].*s\\[.*$solver.*\\].*")
        if (occursin(rf, file))
            return file
        end
    end
    return "nofile"
end


function getDict()
    dict = Dict()
    for type in types
        dict[type] = Dict()
        for solver in solversShort
            fileName = findFile(type, 10, 30, 50, 200, solver)
            if (fileName != "nofile")
                dict[type][solver] = Dict()
                res = BenchmarkTools.load("$mainDir$fileName")[1]
                for degree in degs
                    dict[type][solver][degree] = Dict()
                    for bs in bss
                        if ("$(degree)-$(bs)$(solver)" in keys(res[type]))
                            dict[type][solver][degree][bs] = time(median(res[type]["$(degree)-$(bs)$(solver)"]))
                        else
                            println("$(degree)-$(bs)$(solver) missing in $type")
                        end
                    end
                end
            end
        end
    end
    FileUtility.writeToFile("data/plot-data.json", JSON.json(dict))
    return dict
end

function combineSage()
    dict = getDict()

    ts = ["int", "irr", "mig"]
    for ti in ts
        sourceFile = "data/sagedata/sage-t($(ti))d(10-12-15-20-30)b(50-70-100-150-200)(100).json"
        js = FileUtility.readFromFile(sourceFile)
        dictSage = JSON.parse(js)
        dd = dictSage[ti]
        dict[ti]["g"] = Dict()
        for (k, v) in dd
            spl = split(k, "-")
            degree = parse(Int, spl[1])
            bs = parse(Int, match(r"\d*(?=g)", spl[2]).match)
            if (!(degree in keys(dict[ti]["g"])))
                dict[ti]["g"][degree] = Dict()
            end
            if (!(bs in keys(dict[ti]["g"][degree])))
                dict[ti]["g"][degree][bs] = Dict()
            end
            convertSectoNanosec = 1e9
            dict[ti]["g"][degree][bs] = v * convertSectoNanosec
        end
    end
    FileUtility.writeToFile("data/comb2.json", JSON.json(dict))
end

end

DataPrepare.combineSage()