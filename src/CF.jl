using Polynomials
"""
    signCount(polynom::Polynomial)
Counts the sign variations of polynomial
# Examples
```julia-repl
julia> signCount(Polynomial([7,-7,0,1]))
2
```
"""
function signCount(polynom::Polynomial)
    prevSign=polynom[0]
    count=0
    for i=1:length(polynom)
        if(polynom[i]!=0)
            if(prevSign*polynom[i]<0)
                count=count+1
            end
            prevSign=polynom[i]
        end
    end
    return count
end
"""
    leading(polynom::Polynomial)
returns leading coefficient of polynomial
# Examples
```julia-repl
julia> leading(Polynomial([7,-7,0,1]))
1
```
"""
function leading(polynom::Polynomial)
    return polynom[length(polynom)-1]
end
"""
    syntheticDivision(polynom::Polynomial,a)
returns quotient and remainder of division by (x+a)
# Examples
```julia-repl
julia> syntheticDivision(Polynomial([1,0,-2,3,-5]),1)
(Polynomial(-6 + x + x^2), 1)
```
"""
function syntheticDivision(polynom::Polynomial,a)
    degree=length(polynom)
    coefficientVector=Vector{Int128}(undef, degree-1)
    coefficientVector[degree-1]=leading(polynom)
    for i=degree-2:-1:1
        coefficientVector[i]=coefficientVector[i+1]*a+polynom[i]
    end
    remainder=coefficientVector[1]*a+polynom[0]
    quotient=Polynomial(coefficientVector)
    return quotient,remainder
end
"""
    transformation(polynom::Polynomial,a)
returns (x+a) trasformation of polynomial
# Examples
```julia-repl
julia> transformation(Polynomial([7, -7, 0, 1]),1)
Polynomial(1 - 4*x + 3*x^2 + x^3)
```
"""
function transformation(polynom::Polynomial,a::Integer)
    degree=length(polynom)
    coefficientVector=Vector{Int128}(undef, degree)
    quotient=polynom
    for i=degree:-1:2
        quotient,rem=syntheticDivision(quotient,a)
        coefficientVector[degree+1-i]=rem
    end
    coefficientVector[degree]=quotient[0]
    return Polynomial(coefficientVector)
end
"""
    revPolynomial(polynom::Polynomial)
returns (1/x) trasformation of polynomial
# Examples
```julia-repl
julia> revPolynomial(Polynomial([7, -7, 0, 1]))
Polynomial(1 - 7*x^2 + 7*x^3)
```
"""
function revPolynomial(polynom::Polynomial)
    return Polynomial(reverse(coeffs(polynom)))
end
"""
    revTransformation(polynom::Polynomial,a)
returns (1/(x+a)) trasformation of polynomial
# Examples
```julia-repl
julia> revTransformation(Polynomial([7,-7, 0,1]),1)
Polynomial(1 + 7*x + 14*x^2 + 7*x^3)
```
"""
function revTransformation(polynom::Polynomial,a)
    return transformation(revPolynomial(polynom),a)
end
"""
    minusPolynomial(polynom::Polynomial)
returns p(-x) polynomial
# Examples
```julia-repl
julia> minusPolynomial(Polynomial([7,-7, 0,1]))
Polynomial(7 + 7*x - x^3)
```
"""
function minusPolynomial(polynom::Polynomial)
    coefficients=coeffs(polynom)
    T=typeof(coefficients[1])
    minusPolynomCoeffs=Vector{T}(undef, length(coefficients))
    for i=1:length(coefficients)
        minusPolynomCoeffs[i]=(-1)^(i+1)*coefficients[i]
    end
    return Polynomial(minusPolynomCoeffs)
end
"""
    getFraction(contFraction::Vector)
evaluates and returns continued fraction at points 0 and infinity
# Examples
```julia-repl
julia> getFractionLimits([1,2,1])
(3//2, 4//3)
```
"""
function getFractionLimits(contFraction::Vector)
    f0= contFraction[1] // 1
    if(length(contFraction)==1)
        f1=Inf
        return f0,f1
    else
        f1= (contFraction[2]* contFraction[1]+ 1) // contFraction[2]
        if(length(contFraction)==2)
            return f0,f1
        else
            for i=3:length(contFraction)
                p=contFraction[i]* numerator(f1)   + numerator(f0)
                q=contFraction[i]* denominator(f1) + denominator(f0)
                f0=f1
                f1=p//q
            end
            return f0, f1
        end
    end
end
"""
    divideX(polynom::Polynomial)
divides polynomial by X assuming constant coefficient is zero
# Examples
```julia-repl
julia> divideX(Polynomial([0,1,2]))
Polynomial(1 + 2*x)
```
"""
function divideX(polynom::Polynomial)
    coefficientVector=deepcopy(coeffs(polynom))
    popfirst!(coefficientVector)
    return Polynomial(coefficientVector)
end

"""
    PLB(polynom::Polynomial)
calculates positive lower bound of polynomial
# Examples
```julia-repl
julia> PLB(Polynomial([1,0,-2,6,3]))
1//7
```
"""
function PLB(polynom::Polynomial)
    revPoly= revPolynomial(polynom)
    return 1 // Int(PUB(revPoly))
end
"""
    PUB(polynom::Polynomial)
calculates positive lower upper of polynomial (Cauchy bound)
# Examples
```julia-repl
julia> PUB(Polynomial([1,0,-2,6,3]))
3//1
```
"""
function PUB(polynom::Polynomial)
    coefficients=coeffs(polynom)
    lead=leading(polynom)
    maxValue=0
    for i=1:length(coefficients)
        rate=abs(coefficients[i]//lead)
        if(maxValue<rate)
            maxValue=rate
        end
    end
    return maxValue+1
end

"""
    isolatePositive(polynom::Polynomial)
isolates positive roots of polynomial and returns list of intervals.
1//0 represents +infinity. If there is no positive root, empty array is returned.
# Examples
```julia-repl
julia> isolatePositive(Polynomial([7,-7, 0,1]))
2-element Vector{Vector{Rational}}:
 [1//1, 3//2]
 [3//2, 2//1]
```
"""
function isolatePositive(polynom::Polynomial)
    contFraction::Vector{Integer}=[0]
    polynomialList=[[polynom, contFraction]]
    isolationList::Vector{Vector{Rational}}=[]
    while(length(polynomialList)>0)
        pl,cf=pop!(polynomialList)
        count=signCount(pl)
        if(count==1)
            f0,f1=getFractionLimits(cf)
            push!(isolationList,[f0,f1])
        elseif(count>1)
            plb=PLB(pl)
            b=1
            if plb>1
                b= floor(plb)
            end
            transPolynom=transformation(pl,b)
            cfTrans=deepcopy(cf)
            cfTrans[end]=cfTrans[end]+1
            isZeroARoot=false
            if(transPolynom[0]==0)
                isZeroARoot=true
                transPolynom=divideX(transPolynom)
                f0,f1=getFractionLimits(cfTrans)
                push!(isolationList,[f0,f0])
            end
            push!(polynomialList,[transPolynom,cfTrans])
            countRemaining=count-signCount(transPolynom)
            if(countRemaining==1 && isZeroARoot==false)
                cfRev=deepcopy(cf)
                push!(cfRev,1)
                f0,f1=getFractionLimits(cfRev)
                push!(isolationList,[f1,f0])
            elseif(countRemaining>1)
                revPolynom=revTransformation(pl,1)
                cfRev=deepcopy(cf)
                push!(cfRev,1)
                push!(polynomialList,[revPolynom,cfRev])
            end
        end
    end
    sort!(isolationList)
    return isolationList
end
"""
    IsolateByCF(polynom::Polynomial)
isolates, merges and returns all (positive and negative) intervals including roots.
# Examples
```julia-repl
julia> IsolateByCF(Polynomial([7,-7, 0,1]))
3-element Vector{Vector{Rational}}:
 [-1//0, 0//1]
 [1//1, 3//2]
 [3//2, 2//1]
```
"""
function IsolateByCF(polynom::Polynomial)
    intervalP= isolatePositive(polynom)
    intervalN= -1*isolatePositive(minusPolynomial(polynom))
    merged=vcat(intervalP,intervalN)
    sorted=[sort(merged[i]) for i=1:length(merged)]
    return sort!(sorted)
end

function CFDemo()
    println("CF Demo")
    polynom=Polynomial([7,-7, 0,1])
    intervals=IsolateByCF(polynom)
    println(polynom)
    println("There are ", length(intervals), " roots in following intervals")
    println(intervals)
end

#CFDemo()
