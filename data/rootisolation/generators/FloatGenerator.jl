# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation),
# julia/benchmark/dataset/FloatGenerator.jl.
using Test
using Polynomials
using SpecialPolynomials
using JSON

generateCoefficient = (bound, digits)-> rand(1:bound) * Float64(rand(1:(10^digits)))/(10^digits)
signGenerator = () -> rand(0:1)==1 ? 1 : -1 
complexToString = (cr) -> "($(cr[1]) +-i$(cr[2]))"

function writeToFile(fileName:: String, data:: String)    
    file = open(fileName, "w")
    write(file, data)    
    close(file)
end

function getPolynomialWitRealRoots(realRoots::Set{Float64})
    p =Polynomial([1])
    for item in realRoots
        p= p * Polynomial([-item,1])
    end
    return p
end

function getPolynomialWitComplexRoots(complexRoots::Set{Vector{Float64}})
    p =Polynomial([1])
    for item in complexRoots
        re = item[1]
        im = item[2]
        p= p * Polynomial([re*re+im*im, -2*re ,1])
    end
    return p
end

function generatePolynomial(complexPairCount:: Int64, realRootCount:: Int64, coefficientBound:: Int64, digits:: Int64 )
    realRootSet = Set{Float64}()    
    for i = 1:realRootCount             
        push!(realRootSet, signGenerator() * generateCoefficient(coefficientBound, digits))
    end
    complexRootSet = Set{Vector{Float64}}()
    for i = 1:complexPairCount
        coefficientReal = signGenerator() * generateCoefficient(coefficientBound, digits)
        coefficientImg = generateCoefficient(coefficientBound, digits)
        push!(complexRootSet,[coefficientReal, coefficientImg])
    end
    polynom = getPolynomialWitRealRoots(realRootSet) * getPolynomialWitComplexRoots(complexRootSet)
    return (polynom, realRootSet, complexRootSet) 
end
function createDataset(dmin, dmax, count)
    dict = Dict()
    for degree = dmin:dmax
        d1 =Dict()
        d2 = Dict()
        for complexPairCount = 0:floor(Int16,degree/2)
        #complexPairCount = 2
        realRootCount = degree- 2*complexPairCount
        coefficientBound = 5 #(random coefficients between -5,5 excluding 0)
        numberOfDigits = 10 
        vn=[]
        vb=[]
        for j= 1:count 
            (polynom, realRootSet, complexRootSet) = generatePolynomial(complexPairCount, realRootCount, coefficientBound, numberOfDigits)
            berns = convert(Bernstein,polynom)
            push!(vn, coeffs(polynom))
            push!(vb, coeffs(berns))
        end
        d2["normal"] = vn
        d2["bernstein"] = vb
        d1["$realRootCount"]=d2
        end  
        dict["$degree"] = d1      
    end
    writeToFile("ds-degree($dmin-$dmax)-count($count).json", JSON.json(dict)) 
    return dict

end
function sample()
    complexPairCount = 2
    realRootCount = 6
    coefficientBound = 5 #(random coefficients between -5,5 excluding 0)
    numberOfDigits = 10 
    (polynom, realRootSet, complexRootSet) = generatePolynomial(complexPairCount, realRootCount, coefficientBound, numberOfDigits)
    #println("degree: $(2*complexPairCount+realRootCount), # real roots: $(realRootCount) , coeff. bound: $(coefficientBound), digits: $(numberOfDigits)")
    #println("polynom: $polynom")
    println("coefficients: $(coeffs(polynom))")
    #println("real roots: $(join(map(i->"$i",collect(realRootSet)),", "))")
    #println("complex roots: $(join(map(i->complexToString(i),collect(complexRootSet)),", "))")
    b = convert(Bernstein,polynom)

    #println("Bernstein: $b")
    println("Bernstein: $(coeffs(b))")

end
function sampleDs()
    fromDegree = 1
    toDegree = 10
    numberOfPolynomials = 100
    dict =createDataset(fromDegree, toDegree, numberOfPolynomials)
    n = dict["10"]["4"]["normal"] #[degree as string] [root_count as string] [type as string ("normal" or "bernstein")]
    println("second polynom: $(n[2])") 


end
sampleDs()


# @test getPolynomialWitRealRoots(Set([1.0])) == Polynomial([-1, 1])
# @test getPolynomialWitRealRoots(Set([-1.0])) == Polynomial([1, 1])
# @test getPolynomialWitRealRoots(Set([-2.0])) == Polynomial([2, 1])
# @test getPolynomialWitRealRoots(Set([1.0 ,-1])) == Polynomial([-1, 0, 1])
# @test getPolynomialWitRealRoots(Set([2.0 ,3])) == Polynomial([6, -5, 1])
# @test getPolynomialWitRealRoots(Set([-2.0 ,3])) == Polynomial([-6, -1, 1])

# @test getPolynomialWitComplexRoots(Set([[0.0 ,1]])) == Polynomial([1, 0, 1])
# @test getPolynomialWitComplexRoots(Set([[0.0 ,-1]])) == Polynomial([1, 0, 1])
# @test getPolynomialWitComplexRoots(Set([[1.0 ,1]])) == Polynomial([2, -2 , 1])
# @test getPolynomialWitComplexRoots(Set([[1.0 ,-1]])) == Polynomial([2, -2 , 1])
# @test getPolynomialWitComplexRoots(Set([[3.0 ,2]])) == Polynomial([13, -6 , 1])
# @test getPolynomialWitComplexRoots(Set([[3.0 ,-2]])) == Polynomial([13, -6 , 1])
