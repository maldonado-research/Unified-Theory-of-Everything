"""Volume comparison for the quiet marker data in CLOCKS.md."""
from sympy import (Matrix, Poly, Rational, cancel, catalan, chebyshevu, diag, diff, expand,
                   sqrt, symbols)

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(x):
    assert cancel(x) == 0, x


def coefficient(f, x, j):
    return expand(f).coeff(x, j)


# At a point take an orthogonal spatial frame, with arbitrary covariant shift.
h = diag(*symbols("h1:4", positive=True))
beta = Matrix(symbols("b1:4"))
q = Matrix([[-1]]).row_join(beta.T).col_join(beta.row_join(h))
zero(q.det() + (h + beta*beta.T).det())
zero(q.det() + h.det() * (1 + (beta.T*h.inv()*beta)[0]))

# Exact covariance identity with arbitrary evolving positive cell volumes.
V = Matrix(symbols("V0:3", positive=True))
G = Matrix(symbols("Gamma0:3", positive=True))
W = Matrix(symbols("W0:3"))
T = Matrix(symbols("Theta0:3"))
Vr = V.dot(G)
Vs = sum(V)
M = V.dot(G.multiply_elementwise(T))/Vr
S = V.dot(T - W/3)/Vs
cov = V.dot(G.multiply_elementwise(T))/Vs - V.dot(G)*V.dot(T)/Vs**2
zero(M-S-cov*Vs/Vr-V.dot(W)/(3*Vs))

# Spatially differentiate the energy equation in material coordinates.
# Variables dr2, db represent spatial derivatives of R''(0), B respectively.
u, R, db, t, h0, dh2, df2, dphi2 = symbols("u R db t H0 dh2 df2 dphi2")
dF = -u*db*t + df2*t**2
# Both Theta(0) and Theta'(0) are uniform. R'(0) = -4RH0.
dRdot = -4*(R*dh2*t**2 + h0*symbols("r2")*t**2/2) - dF*u
dr2 = coefficient(dRdot, t, 1)
zero(dr2-u**2*db)
b3, a, c = symbols("b3 a c")
F = a*t
dr = dr2*t**2/2 + c*t**3
Ri = R-4*R*h0*t
euler = (3*F*(dphi2*t**2 + b3*t**3*u) - dr
         - b3*t**3*diff(Ri, t) - 4*Ri*diff(b3*t**3, t))
beta3 = -dr2/(24*R)
for j in range(3):
    zero(coefficient(euler, t, j).subs(b3, beta3))

# A log-volume difference of order six gives a rate difference of order five.
J = symbols("J", positive=True)
ratio = 1 + J*t**6/2 + c*t**7
zero(coefficient(diff(ratio, t)/3-ratio*J*t**5, t, 5))

# Unit S^3 averages. The moments of z=cos(chi) are Catalan(j)/4^j for z^(2j).
def mean(P, z):
    return sum(a*catalan(j//2)/4**(j//2) for (j,),a in Poly(P,z).terms()
               if j%2==0)


z, d = symbols("z d")
q2, q4 = [chebyshevu(j,z)/(j+1) for j in (2,4)]
for j, Q in ((2,q2),(4,q4)):
    zero(Q.subs(z,1)-1)
    zero(mean(Q,z))
    zero(mean(Q**2,z)-1/(j+1)**2)
    zero((1-z**2)*diff(Q,z,2)-3*z*diff(Q,z)+j*(j+2)*Q)
zero(mean((1-z**2)*diff(-q2+d*q4,z)**2,z) - Rational(8,9) - 24*d**2/25)

# Write delta = y**2 to keep all proper-time scalings polynomial.
k, s, r, y = symbols("k s r y", positive=True)
delta = y**2
h = t-delta
slice_rate = s*delta**3*h - k*h**2/2 + a*delta*h**2 + c*h**3
pole_rate = (-r*delta**3 + db*delta**4)*h - k*h**2/2 + c*delta*h**2 + a*h**3
rest_rate = slice_rate + (J+a*delta)*t**5 + c*t**6
for rate, scale, power, expected, roots in (
    (slice_rate, 6, 12, s*z-k*z**2/2, ((0,s),(2*s/k,-s))),
    (pole_rate, 6, 12, -r*z-k*z**2/2, ((-2*r/k,r),(0,-r))),
    (rest_rate, 5, 10, J-k*z**2/2,
     ((-sqrt(2*J/k),sqrt(2*k*J)), (sqrt(2*J/k),-sqrt(2*k*J))))):
    tay = rate.subs(t, delta + z*y**scale)
    assert min(j for (j,),_ in Poly(tay,y).terms()) == power
    zero(coefficient(tay,y,power)-expected)
    for root,slope in roots:
        zero(expected.subs(z,root))
        zero(diff(expected,z).subs(z,root)-slope)

# For the alternative tuning complete the concavity bound's square.
p = symbols("p")
zero(p*h-k*h**2/4 - (p**2/k-k*(h-2*p/k)**2/4))
gap = rest_rate-slice_rate
upper = -gap.subs(t,delta) + (s*delta**3-diff(gap,t).subs(t,delta))**2/k
zero(coefficient(upper,y,10)+J)
print("Synchronized slices, rest-volume shifts, six extrema and concavity checked.")
