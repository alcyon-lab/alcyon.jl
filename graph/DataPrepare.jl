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


function generateJuliaDict()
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
end

function combineSage()
    dict = _getDict("data/plot-data.json")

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

function _getDict(fname)
    js = FileUtility.readFromFile(fname)
    dict = JSON.parse(js)
    return dict
end

function getAverage(valSeperatedComma)
    vi = split(valSeperatedComma, ",")
    vals = Int64[]
    for ti in vi
        trm = strip(ti)
        if (trm != "")
            push!(vals, parse(Int64, trm))
        end
    end
    return mean(vals)
end
function parseFields(typedegreebyte)
    type = SubString(typedegreebyte, 22, 24)
    db = SubString(typedegreebyte, 26, length(typedegreebyte))
    sp = split(db, "-")
    deg = strip(sp[1])
    bs = strip(sp[2])
    return [type, deg, bs]
end

function combineMpsolve()
    dict = _getDict("data/comb2.json")

    ts = ["int", "irr", "mig", "coe", "mix", "mig"]
    for ti in ts
        sourceFile = "data/mpsolvedata/f-all.txt"
        fileContent = FileUtility.readFromFile(sourceFile)
        spl = split(fileContent, "\n")

        for si in spl
            if (contains(si, ">>"))
                s2 = split(si, ">>")

                count = s2[3]
                if (strip(count) == "100")
                    fs = parseFields(s2[1])
                    ave = getAverage(s2[2])
                    type = fs[1]
                    deg = fs[2]
                    bs = fs[3]
                    if (!("m" in keys(dict[type])))
                        dict[type]["m"] = Dict()
                    end
                    if (!(deg in keys(dict[type]["m"])))
                        dict[type]["m"][deg] = Dict()
                    end
                    if (!(bs in keys(dict[type]["m"][deg])))
                        dict[type]["m"][deg][bs] = Dict()
                    end
                    mili2Nano = 1e6
                    dict[type]["m"][deg][bs] = ave * mili2Nano
                end
            end
        end
    end
    FileUtility.writeToFile("data/comb3.json", JSON.json(dict))
end


end

DataPrepare.tryme()