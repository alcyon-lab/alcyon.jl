module DataPrepare
using BenchmarkTools
using Plots
using JSON
include("FileUtility.jl")

types = ["int", "irr", "coe", "mig"]
solversShort = ["o", "g"]
degs = [20, 40, 60, 80, 100]
bss = [50, 100, 150, 200, 250]
mainDir = "data/juliadata/"
dsolver = Dict("o" => "Oscar", "g" => "Sage")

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


function generateJuliaData()
    dict = Dict()
    for type in types
        dict[type] = Dict()
        for solver in solversShort
            fileName = findFile(type, 20, 80, 50, 250, solver)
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
    FileUtility.writeToFile("data/julia-data10.json", JSON.json(dict))
end

function combineSage()
    dict = _getDict("data/julia-data10.json")

    ts = ["int", "mig", "irr", "coe"]
    for ti in ts
        sourceFile = "data/sagedata/DSsage-t(int-irr-coe-mig)d(20-40-60-80-100)b(50-100-150-200-250)(30).json"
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
    FileUtility.writeToFile("data/combined-data10.json", JSON.json(dict))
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
    spl = split(string(typedegreebyte), "/")
    last = length(spl)

    type = strip(spl[last-1])
    db = strip(spl[last])
    sp = split(db, "-")
    deg = strip(sp[1])
    bs = strip(sp[2])
    return [type, deg, bs]
end

function combineTxtData(dict, sourceFile, solver)
    #dict = _getDict("data/comb4.json")

    ts = ["int", "irr", "mig", "coe"]
    for ti in ts
        #sourceFile = "data/mpsolvedata/f.txt"
        fileContent = FileUtility.readFromFile(sourceFile)
        spl = split(fileContent, "\n")

        for si in spl
            if (contains(si, ">>"))
                s2 = split(si, ">>")

                count = s2[3]
                if (strip(count) == "30")
                    fs = parseFields(s2[1])
                    ave = getAverage(s2[2])
                    type = fs[1]
                    deg = fs[2]
                    bs = fs[3]
                    println("$type $deg $bs ave: $ave ")
                    if (!(solver in keys(dict[type])))
                        dict[type][solver] = Dict()
                    end
                    if (!(deg in keys(dict[type][solver])))
                        dict[type][solver][deg] = Dict()
                    end
                    if (!(bs in keys(dict[type][solver][deg])))
                        dict[type][solver][deg][bs] = Dict()
                    end
                    mili2Nano = 1e6
                    dict[type][solver][deg][bs] = ave * mili2Nano
                end
            end
        end
    end
    #FileUtility.writeToFile("data/comb5.json", JSON.json(dict))
    return dict
end
function combineMpsolveSLV()
    dict = _getDict("data/combined-data10.json")
    dict = combineTxtData(dict, "data/mpsolvedata/f.txt", "m")
    dict = combineTxtData(dict, "data/slvdata/f-slv.txt", "s")
    FileUtility.writeToFile("data/combined-data11.json", JSON.json(dict))
end


end

#DataPrepare.generateJuliaData()
#DataPrepare.combineSage()
#DataPrepare.combineMpsolveSLV()