"""Exact bounds for the LV5 lazy ladder rounds; all values are multiples of p.

Unsigned REDC(T) < p+T/R. Signed REDC adds pR only for negative T;
its input must satisfy T >= -pR. Correlated products must be bounded
before invoking that rule, rather than multiplying independent maxima.
"""
from fractions import Fraction as F

p = 2**256 * 3**324 * 5**36 * 547 - 1
rho = F(2**867, p)
r = 1 + 64 / rho
i = 1 + 50 / rho
checks = 0


def below(value, bound):
    global checks
    assert value < bound, (float(value), float(bound))
    checks += 1


# X<2, Z<3: sums and differences biased by 3 are <5.
# M5x5 has real numerator in (-25,25), imaginary <50.
below(25, rho)
below(i, 3)

# After M, addition's sum/difference have re<4 and im<3+i.
# S6 real numerator <=(4+3)^2; imaginary <=8(3+i).
ar = 1 + 49 / rho
ai = 1 + 8 * (3 + i) / rho
below(ar, 3)
below(ai, 3)
below(2 * max(ar, ai), rho)
below(2 * (ar + ai), rho)  # A final fixed <2p factor yields <2p.

# S6 on each <5p linear form has real <=(5+3)^2=64,
# imaginary <=50. For u,v<(r,i), put d=u-v+4.
below(r, 4)
below(i, 4)
below(r + i, rho)
below(max(r*r, i*i), rho)
below(2*r*i, rho)  # Cubical X=u*v remains <2p.

# t=A*d has re<2 and im<j, for A<2p. Bound v*d using
# d=u-v+4; bounding v and d independently loses this correlation.
j = 1 + 2 * (r + i + 8) / rho
negative = 4*i + j*(i+4)
positive = (r+4)**2 / 4 + 2*(r+4)
mixed = max(r*(i+4), i*(r+4), 4*(r+i))
imaginary = 2*(i+4) + j*(r+4) + mixed
below(negative, rho)
below(positive, 2*rho)
below(imaginary, 2*rho)  # Cubical Z=(A*d+v)*d remains <3p.

# Generic projective doubling: t=C*v+A*d; t.re<4, t.im<j0+j.
j0 = 1 + 2*(r+i)/rho
below(2*r, rho)
below(2*(r+i), rho)
below(2*r, rho)
below(j0*i, rho)
below(2*i+j0*r, rho)  # X=u*(C*v) <2p.
below((j0+j)*(i+4), rho)
below(4*(r+4), 2*rho)
below(4*(i+4)+(j0+j)*(r+4), 2*rho)  # Z<3p.

# Fused round: contract only sq0.re to <2, retaining sq0.im<i.
# sigma=a+b, epsilon=a-b+(2,3). Both real parts <4;
# imaginary parts <2i and <i+3, hence the same second S6 bounds ar,ai.
below(r, 4)  # A single conditional subtraction of 2p gives <2p.
below(2*i, 6)
below(i+3, 6)
# sigma.re*epsilon.re <= (2+1)^2; imaginary product <= (i+3/2)^2.
below(F(9), rho)
below((i+F(3, 2))**2, rho)
# Cross term: 2a_r*a_i-2b_r*b_i+3(a_r+b_r)+2(a_i+b_i).
# The maximum over b is a corner of its rectangle; a increases the bound.
cross = 4*i + 6 + 2*i + max(F(6), 2*i, 6-2*i)
f_im = 1 + cross/rho
g_im = 1 + 2*(ar+ai)/rho
below(2*f_im+g_im, 6)
below(ar+3, 6)
below(ai+3, 6)
# D<6p -> condsub(3p) gives <3p -> condsub(2p) gives <2p.
# Addition X<2p, Z<3p: the invariant survives any point selection/swap.

# E0 strict <2p input: S4 gives (e,f); keep v raw and bias d by 4p.
e = 1 + 36/rho
f = 1 + 32/rho
below(2*e*e, rho)
below(2*f*f, rho)
below(4*e*f, rho)  # X=2uv <2p.
below((e+2)**2, rho)
below((f+2)**2, rho)
below(2*e*f + 4*(e+f) + max(4*e, 4*f, 4*(e+f)-2*e*f), 2*rho)
# Z.re<2p, Z.im<3p -> a single condsub(p) on the imaginary part.

# All carried component sums used by Karatsuba stay <R; each product is
# <=144p^2. With 17 radix-51 limbs, the raw column additions stay <2^63.
below(5+5, rho)
below(r+i+8, rho)
below(2+r+j+i, rho)
below(4+j0+j, rho)
below(4+2*i, rho)
below(4+i+3, rho)
below((r+2)*(r+4), 144)
below((i+j)*(i+4), 144)
below(8*17*2**52, 2**63)

print(f"LV5 exact ladder range proof: PASS ({checks} inequalities)")
print("loop invariant: X<2p, Z<3p; signed REDC inputs >=-pR")
