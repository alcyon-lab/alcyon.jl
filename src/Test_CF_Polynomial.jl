using Test
using Polynomials

include("CF_Polynomial.jl")

T = Int128

@test ContinuedFractions.to_rational(ContinuedFractions.ContinuedFraction(T(1)))==1//1
@test ContinuedFractions.to_rational(ContinuedFractions.ContinuedFraction(T(1),T(2)))==1//2
@test ContinuedFractions.to_rational(ContinuedFractions.ContinuedFraction(T(127),T(50)))==127//50
@test ContinuedFractions.to_rational(ContinuedFractions.ContinuedFraction(T(5000),T(127)))==5000//127
@test ContinuedFractions.to_rational(ContinuedFractions.ContinuedFraction(T(773),T(195)))==773//195

a = ContinuedFractions.ContinuedFraction(T(773),T(195))
b = ContinuedFractions.ContinuedFraction(T(127),T(50))

@test ContinuedFractions.to_rational(ContinuedFractions.multiply(a,b))==98171//9750
@test ContinuedFractions.to_rational(ContinuedFractions.add(a,b))==12683//1950
@test ContinuedFractions.to_rational(ContinuedFractions.subtract(a,b))==2777//1950
@test ContinuedFractions.to_rational(ContinuedFractions.divide(a,b))==7730//4953

polynom3 = Polynomials.Polynomial{Rational{Int128}}([-3,0,1])
polynom5 = Polynomials.Polynomial{Rational{Int128}}([-5,0,1])

# sqrt (3)
c = ContinuedFractions.ContinuedFraction(polynom3)
# sqrt (5)
d = ContinuedFractions.ContinuedFraction(polynom5)

# 773/195
ra = ContinuedFractions.to_rational(a)
# 127/50
rb = ContinuedFractions.to_rational(b)
rc = ContinuedFractions.to_rational(c)
rd = ContinuedFractions.to_rational(d)
# sqrt (3) + sqrt (5)
rcd = rc+rd
# 773/195 + sqrt (5)
rad = ra+rd

# sqrt (3) + # sqrt (5)
cd = ContinuedFractions.to_rational(ContinuedFractions.add(c,d))
# 773/195 + sqrt (5)
ad = ContinuedFractions.to_rational(ContinuedFractions.add(a,d))
# sqrt (5) + 773/195
da = ContinuedFractions.to_rational(ContinuedFractions.add(d,a))

epsilon = 1e-6

@test abs(sqrt(3) - rc)  < epsilon
@test abs(sqrt(5) - rd)  < epsilon
@test abs(cd - rcd) < epsilon
@test abs(ad - rad) < epsilon
@test abs(da - rad) < epsilon

# sqrt(5) - sqrt(3)
rd_c = rd - rc
# 773/195 - sqrt(5)
ra_d = ra - rd
# sqrt (5) - sqrt (3)
d_c = ContinuedFractions.to_rational(ContinuedFractions.subtract(d,c))
# 773/195 - sqrt (5)
a_d = ContinuedFractions.to_rational(ContinuedFractions.subtract(a,d))

@test abs(d_c - rd_c) < epsilon
@test abs(a_d - ra_d) < epsilon

# sqrt(5) * sqrt(3)
rd_m_c = rd * rc
# 773/195 * sqrt(5)
ra_m_d = ra * rd
# sqrt (5) * sqrt (3)
d_m_c = ContinuedFractions.to_rational(ContinuedFractions.multiply(d,c))
# 773/195 * sqrt (5)
a_m_d = ContinuedFractions.to_rational(ContinuedFractions.multiply(a,d))
d_m_a = ContinuedFractions.to_rational(ContinuedFractions.multiply(d,a))

@test abs(d_m_c - rd_m_c) < epsilon
@test abs(a_m_d - ra_m_d) < epsilon
@test abs(d_m_a - ra_m_d) < epsilon

# sqrt(5) / sqrt(3)
rd_d_c = rd / rc
# 773/195 / sqrt(5)
ra_d_d = ra / rd
# 773/195 / sqrt(5)
rd_d_a = rd / ra
# sqrt (5) / sqrt (3)
d_d_c = ContinuedFractions.to_rational(ContinuedFractions.divide(d,c))
# 773/195 / sqrt (5)
a_d_d = ContinuedFractions.to_rational(ContinuedFractions.divide(a,d))
d_d_a = ContinuedFractions.to_rational(ContinuedFractions.divide(d,a))

@test abs(d_d_c - rd_d_c) < epsilon
@test abs(a_d_d - ra_d_d) < epsilon
@test abs(d_d_a - rd_d_a) < epsilon
