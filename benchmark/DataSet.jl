module DataSet

using JSON

include("FileUtility.jl")


T = BigInt

RegexRational=r"[+-]?\d+//\d+"
isInteger = (str::AbstractString) -> occursin(r"^\s*[+-]?\d+\s*$", str) 
isRational = (str::AbstractString) -> occursin(RegexRational, str)
parseRational = (str::AbstractString) -> (spl= split(string(match(RegexRational,str).match),"//"); 
denom = parseInteger(spl[2]);
num = parseInteger(spl[1]);
return denom==1 ? num : Rational(num, denom) ;
) 
parseInteger = (str::AbstractString) ->  parse(T, strip(str))
parseCoefficient = (s::AbstractString) -> isRational(s) ? parseRational(s) : (isInteger(s) ? parseInteger(s) : nothing)


function parsePolynomial(s::AbstractString) 
    spl = split(s, ",")
    vv =[]
    type= BigInt
    for i=1:lastindex(spl)
        prs = parseCoefficient(spl[i])
        if(typeof(prs)<:Rational)
            type= Rational{BigInt}
        end
        push!(vv, prs)
    end
    return Vector{type}(vv)
end


function getCluster(dict, type, cluster)
    t = get(dict, type, 0)
    if(t != 0)
        return get(t, cluster, [])
    end
end

function getClusterLength(dict, type, cluster)
    return length(getCluster(dict,type,cluster))
end

function getPolynomialCoefficients(dict, type, cluster, index)
    cl = getCluster(dict,type,cluster)
    return parsePolynomial(cl[index])
end


function readJSONData(sourceFile)
    js = FileUtility.readFromFile(sourceFile)
    dict = JSON.parse(js)
    return dict
end


#=
function checkAllDataset(dict, checker:: Function)
    # !! LONG RUNNING FUNCTION. ALREADY CHECKED FOR "ds.json". !!
    for type in ["int", "rat", "irr", "coe", "mig"]
        println(type)
        for degree =10:20
            println("degree: $degree")
            for bitSize=80:130    
                cluster = getCluster(dict, type, "$degree-$bitSize")
                for (i, ci) in  enumerate(cluster)
                    coeffVector = parsePolynomial(ci)
                    if(!checker(coeffVector))
                        println("NOT SQUARE FREE type:$type degree:$degree bitSize:$bitSize index:$i")
                        println(coeff)
                        return false
                    end
                end
            end
        end
    end
    return true
end=#
function summaryDataset()
    dict = readJSONData("ds4/ds5.json")
    ts = ["int", "rat", "irr", "coe", "mig", "mix"]
    ds = [10, 12, 15, 20, 30]
    bs = [50,70,100,150,200]
    mrg =join(map(i->string(i),bs),"\t")
    for ti in ts
        println("$ti \t\t $mrg ")
        println("------------------------------------------------------------------")
        for di in ds
            print("$di\t\t")
            for bi in bs
                cluster = "$di-$bi"
                ri = get(dict[ti],cluster,[])
                cnt = min(100, length(ri))
                print("$cnt\t")
            end
            print("\n")
        end
        print("\n")
    end
end

function demofunction()
    dict = readJSONData("ds4/ds4.json")
    for i=1:50
    cfs = getPolynomialCoefficients(dict,"rat","20-70",i)
    println("$i $cfs")
    end
end

#demofunction()
end
DataSet.summaryDataset()
#DataSet.demofunction()

#DataSet.fillJSONData("ds.json")





