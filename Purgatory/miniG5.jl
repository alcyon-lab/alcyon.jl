include("benortiwariaa.jl")

#It needs to be a laurent polynomial ring otherwise it gives error for negative exponents
R, (a, b, c, x, y, z) = laurent_polynomial_ring(AbstractAlgebra.ZZ, [:a, :b, :c, :x, :y, :z])

G5=[[-1*c^8*x^-1*z^7+2*a^-1*b^2*c^7*x^-1*z^7+-1*a^-2*b^4*c^6*x^-1*z^7,-1*a*c^8*x^-1*z^7+2*b^2*c^7*x^-1*z^7+-1*a^-1*b^4*c^6*x^-1*z^7+1*a^-1*b*c^8*x^-1*z^7+-1*a^-2*b^3*c^7*x^-1*z^7,1*a^-1*c^9*z^7],
[-1*a*c^8*x^-1*z^7+2*b^2*c^7*x^-1*z^7+-1*a^-1*b^4*c^6*x^-1*z^7+1*a^-1*b*c^8*x^-1*z^7+-1*a^-2*b^3*c^7*x^-1*z^7,-1*a^2*c^8*x^-1*z^7+2*a*b^2*c^7*x^-1*z^7+-1*b^4*c^6*x^-1*z^7+2*b*c^8*x^-1*z^7+-2*a^-1*b^3*c^7*x^-1*z^7+-1*a^-2*b^2*c^8*x^-1*z^7,1*c^9*z^7+1*a^-1*b^-1*c^10*z^7],
[1*a^-1*c^9*z^7,1*c^9*z^7+1*a^-1*b^-1*c^10*z^7,0]]

find_det(G5,R)
