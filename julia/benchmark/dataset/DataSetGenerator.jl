using JSON
using Oscar
using Polynomials

include("../FileUtility.jl")
include("PolynomialWithRoots.jl")
include("RootGenerator.jl")
include("../../src/PolynomialUtility/PolynomialUtility.jl")



function getRandomIntegerCoefficientPolynomial(pRing, degree::Int, bitSize::Int)
    coeffBound = BigInt(2)^(bitSize + 1)
    p = rand(pRing, degree, -coeffBound:coeffBound)
    return (p, coe::PolyType)
end









function fillRandomCoefficientData(dict, degree, repeat)
    RRing, x = PolynomialRing(QQ, "x")
    count = 0
    for bitSize = 40:120
        for i = 1:repeat
            polynom, type = getRandomIntegerCoefficientPolynomial(RRing, degree, bitSize)
            tryAddToDict(dict, polynom, type, []) && (count = count + 1)
        end
    end
    return count
end

function fillRationalRootData(dict, degree, repeat)
    RRing, x = PolynomialRing(QQ, "x")
    count = 0
    for bitSize = 3:15
        numBound = 2^bitSize
        denBound = numBound
        indexBound = 1
        for i = 1:repeat
            set = RootGenerator.generateUniqueRoots(degree, numBound, denBound, indexBound)
            polynom = RRing(PolynomialWithRoots.getPolynomialCoefficients(set))
            type = rat::PolyType
            tryAddToDict(dict, polynom, type, []) && (count = count + 1)
        end
    end
    return count
end
function serializeCoefficientVector(cfs)
    return join(map(item -> string(item), cfs), ", ")
end
function deserializeCoefficientVector(cfs)
    return map(i -> parse(BigInt, strip(i)), split(cfs, ","))
end

function isInSet(deg, bs)
    return (deg in pars["deg"] && bs in pars["bs"])
end
function tryAddToDict(dict, cfs, type, roots)
    bitsize = PolynomialUtility.getBitSizeOfVector(cfs)
    deg = length(cfs) - 1
    ds = "$deg-$bitsize"
    if (isInSet(deg, bitsize))
        di = get(dict, type, 0)
        v = get(di, ds, 0)
        if v != 0
            if (length(v) < pars["count"])
                push!(v, [serializeCoefficientVector(cfs), serializeCoefficientVector(roots)])
                return true
            end
        else
            di[ds] = [[serializeCoefficientVector(cfs), serializeCoefficientVector(roots)]]
            return true
        end
        return false
    else
        #println("not in set $ds")
        return false
    end
end
function pritnDictTree(dict, types=pars["type"], dgs=pars["deg"])
    for (key, d2) in dict
        println(key)
        if (key in types)
            for d in dgs
                for b in pars["bs"]
                    cls = "$d-$b"
                    v = get(d2, cls, 0)
                    if (v != 0)
                        println("\t$cls \t\t $(length(v))")
                    else
                        #println("\t$cls \t\t ****** empty") 
                    end
                end
            end
        end
    end
end


function writeLog(textToLog, logFile="log.txt")
    rd = FileUtility.readFromFile(logFile)
    FileUtility.writeToFile(logFile, "$rd$textToLog")
end

pars = Dict(
    "type" => ["int", "irr", "coe", "mig", "mix"],
    "deg" => [20, 40, 60, 80, 100],
    "bs" => [50, 100, 150, 200, 250],
    "alg" => ["v", "s", "o"],
    "count" => 35
)
function getEmptyDictionary()
    dict = Dict()
    for tp in pars["type"]
        dict[tp] = Dict()
    end
    return dict
end
function getPolynom(dict, type, deg, bs, index)
    p = dict[type]["$deg-$bs"][index]
    return deserializeCoefficientVector(p)
end

function fillMixData(dict, degree, repeat, strType)
    RRing, x = PolynomialRing(QQ, "x")
    count = 0
    for i = 1:repeat
        perc = floor(Int, degree / 5)
        numBound = 10#2^(4)
        irrRoot = RootGenerator.generateIrrationalRoots(perc, numBound, 4)
        p1 = PolynomialWithRoots.getPolynomialCoefficients(irrRoot)
        intRoot = RootGenerator.generateIntegerRoots(perc, numBound)
        p2 = PolynomialWithRoots.getPolynomialCoefficients(intRoot)
        p3Oscar = rand(RRing, perc, -numBound:numBound)
        p3 = coefficients(p3Oscar)
        p4 = Polynomial(p1) * Polynomial(p2) * Polynomial(p3)
        cfsi = Polynomials.coeffs(p4)
        deg = length(cfsi) - 1
        remDeg = degree - deg
        degRat = perc
        if ((remDeg - degRat) % 2 == 1)
            degRat = degRat + 1
        end
        ratRoot = RootGenerator.generateRationalRoots(degRat, numBound, 1)
        p5 = PolynomialWithRoots.getPolynomialCoefficients(ratRoot)

        halfDeg = floor(Int, (remDeg - degRat) / 2)
        cr = RootGenerator.generateComplexRoots(halfDeg, numBound)
        p6 = PolynomialWithRoots.getPolynomialWitComplexRoots(cr)
        p7 = p4 * Polynomial(p5) * Polynomial(p6)
        cfs = Polynomials.coeffs(p7)
        bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)
        #println(p7)   
        println("degree: $degree repeat: $i  bsPolynom: $bsPolynom dg: $(length(cfs)-1) ")
        tryAddToDict(dict, cfs, strType, []) && (count = count + 1)
    end
    println("$count polynoms added to dataset")
    return count

end

function fillMignotteData(dict, degree, bitSize, repeat, strType)
    RRing, x = PolynomialRing(QQ, "x")
    count = 0
    for i = 1:repeat
        cfs = getMignottePolynomial(RRing, degree, bitSize)
        bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)
        deg = length(cfs) - 1
        println("degree: $degree repeat: $i bsRoots: $bitSize  bsPolynom: $bsPolynom dg: $deg ")
        tryAddToDict(dict, cfs, strType, []) && (count = count + 1)
    end
    println("$count polynoms added to dataset")
    return count
end



function isDictUnique(dict)
    for (t, tv) in dict
        println(t, ": ")
        for (db, dv) in tv
            spl = split(db, "-")
            d = spl[1]
            b = spl[2]
            #println(t, "//", d, "//", b)
            set = Set{String}()
            for pi in dv
                push!(set, pi[1])
                if (t == "mig")
                    #println(t, "-", d, "-", b, ":", pi[1])
                end

            end
            if (length(set) != length(dv))
                println("NOT UNIQUE ", t, "-", db, ":", length(set))
                #return false
            end
        end
        println(t, " checked\n")
    end
    #println("UNIQUE")
    #return true

end


function callDictFunction(dict, func, types=pars["type"], dgs=pars["deg"])
    for (key, d2) in dict
        println(key)
        if (key in types)
            for d in dgs
                for b in pars["bs"]
                    cls = "$d-$b"
                    v = get(d2, cls, 0)
                    if (v != 0)
                        for vi in v
                            func(d, b, vi)
                        end
                    end
                end
            end
        end
    end
end


function checkDict()
    dict = JSON.parse(FileUtility.readFromFile("ds50.json"))

    callDictFunction(dict, (deg, bs, arr) -> PolynomialUtility.getBitSizeOfVector(deserializeCoefficientVector(arr[1])) != bs && println("ERROR BS", deg, " ", bs))
    callDictFunction(dict, (deg, bs, arr) -> length(deserializeCoefficientVector(arr[1])) != deg + 1 && println("ERROR DEG", deg, " ", bs))
    pritnDictTree(dict)
    isDictUnique(dict)
end




function fillIntData(dict)
    d1 = [20, 40, 60, 80, 100]
    bs = [250, 100, 150, 200, 250]
    #[15, 90, 500, 2500, 15000]
    #nb = [[15], [10, 11, 12], [10, 11, 12], [10, 11, 12], [10, 11, 12]]
    repeat = 1000
    for (index, degree) in enumerate(d1)
        println("DEG:", degree)

        #nbs = nb[index]
        count = 0
        numBound = 10
        for bi in bs
            iteration = 0
            v = get(dict["int"], "$degree-$bi", 0)
            while (v == 0 || length(v) < 35) && iteration < 500
                rootSet = RootGenerator.generateIntegerRoots(degree, numBound, 5)
                cfs = PolynomialWithRoots.getPolynomialCoefficients(rootSet)
                bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)
                println("degree: $degree repeat: $iteration bs: $bi bsPolynom: $bsPolynom dg: $degree nb: $numBound")
                tryAddToDict(dict, cfs, "int", rootSet) && (count = count + 1)
                numBound = numBound * bi / bsPolynom
                iteration += 1
            end
        end
        detail = "t(int)d($degree) fillRootData repeat:$repeat  $count polynoms added to ds4\n"
        println(detail)
        writeLog(detail)
    end

end

function fillCoeData(dict,)
    count = 0
    repeat = 50
    for degree in [20, 40, 60, 80, 100]
        bs = [51, 101, 151, 201, 251]
        for bitSize in bs
            numBound = BigInt(2)^bitSize
            for i = 1:repeat
                cfs = RootGenerator.generateIntegerRoots(degree + 1, numBound)
                bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)
                println("degree: $degree repeat: $i bsRandomLimit:$bitSize  bsPolynom: $bsPolynom nb: $numBound")
                tryAddToDict(dict, cfs, "coe", []) && (count = count + 1)
            end
        end
    end

    println("$count polynoms added to dataset")
    return count
end

function getMignottePolynomial(degree, bitSize)
    aBound = BigInt(2)^bitSize
    a = RootGenerator.integerGenerator(aBound, 2)
    c = zeros(BigInt, degree + 1)
    c[1] = -2
    c[2] = 4 * a
    c[3] = -2 * a * a
    c[degree+1] = 1
    return c
end

function fillMignotteData(dict)
    repeat = 100
    count = 0
    for degree in [20, 40, 60, 80, 100]
        for bitSize in [25, 50, 75, 100, 125]
            for i = 1:repeat
                cfs = getMignottePolynomial(degree, bitSize)
                tryAddToDict(dict, cfs, "mig", []) && (count = count + 1)
            end
        end
    end
    return count
end
function isClusterFull(dict, type, degree, bs)
    if (type in keys(dict))
        cls = "$degree-$bs"
        if (cls in keys(dict[type]))
            v = dict[type][cls]
            return length(v) == pars["count"]
        end
    end
    return false
end

function fillIrrationalRootData(dict)
    count = 0
    repeat = 500
    for degree in [20, 40, 60, 80, 100]
        for bitSize in [25, 50, 75, 100, 125]
            numBound = BigInt(2)^(bitSize / 5)
            indexBound = 5
            for i = 1:repeat
                if isClusterFull(dict, "irr", degree, bitSize)
                    i = repeat
                else
                    set = RootGenerator.generateIrrationalRoots(degree, numBound, indexBound)
                    cfs = PolynomialWithRoots.getPolynomialCoefficients(set)
                    bsPolynom = PolynomialUtility.getBitSizeOfVector(cfs)
                    #println("degree: $degree repeat: $i bs: $bitSize bsPolynom: $bsPolynom nb: $numBound")
                    tryAddToDict(dict, cfs, "irr", collect(set)) && (count = count + 1)
                    numBound = numBound * bitSize / bsPolynom
                end
            end
        end
    end
    println(count, " irr roots added")
end


function fillJSONData()
    dict = JSON.parse(FileUtility.readFromFile("ds50.json"))
    #fillIntData(dict)
    #fillCoeData(dict)
    #fillMignotteData(dict)
    fillIrrationalRootData(dict)

    FileUtility.writeToFile("ds50.json", JSON.json(dict))
    pritnDictTree(dict, ["irr"])
    checkDict()
end


#fillJSONData()
#v = get(dict["int"], "$degree-$bi", 0)
#pritnDictTree(JSON.parse(FileUtility.readFromFile("ds50.json")))
#fillJSONData()
#isDictUnique(JSON.parse(FileUtility.readFromFile("ds50.json")))
#pritnDictTree(JSON.parse(FileUtility.readFromFile("ds50.json")), ["irr"])
checkDict()

