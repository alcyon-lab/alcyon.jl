using Polynomials

include("CF_Polynomial_Int.jl")

T = BigInt

# cuberoot (2)
sqrt_base=2
polynom2 = Polynomials.Polynomial{BigInt}([-sqrt_base,0,0,1])
println(polynom2)
c = ContinuedFractions.ContinuedFraction(polynom2)
ra = ContinuedFractions.to_rational(c)
buffer = IOBuffer()

for i=0:49
    st=i*20
    print(buffer, string(st) * " " * string(c.convergents[st+1:st+10]) * string(c.convergents[st+11:st+20]) * "\n")
    if(i%10==9)
        print(buffer,  "\n")
    end
end
_s=String(take!(buffer))
println(_s)
open("CF_out"*string(sqrt_base) *".txt", "w") do io
    write(io, _s)
end
