"""Scalar master energy on a finite interval, ENERGY.md."""
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expression):
    assert s.cancel(expression) == 0, expression


r, mu, l, m = s.symbols("r mu ell m", positive=True)
x, y, n = mu/r**2, -r**2, 3
f = 1-x-y
q = m+6*x

# Kodama–Ishibashi hep-th/0305147 (3.7), K=1, 2M=mu.
Q = (-(n**3*(n+2)*(n+1)**2*x**2 - 12*n**2*(n+1)*(n-2)*m*x
       + 4*(n-2)*(n-4)*m**2)*y
     + n**4*(n+1)**2*x**3
     + n*(n+1)*(4*(2*n**2-3*n+4)*m+n*(n-2)*(n-4)*(n+1))*x**2
     - 12*n*((n-4)*m+n*(n+1)*(n-2))*m*x + 16*m**3 + 4*n*(n+2)*m*m)
V = f*Q/(16*r**2*q**2)
# The master equation for the independently rescaled field Omega = g Phi.
g = r**s.Rational(3, 2)*q
G = s.cancel(r*g.diff(r)/g)
D = q/(3*r**2)-f.diff(r)/(2*r)
U = 2*((G-1)*D-r*D.diff(r)-q/(3*r**2))
zero(V/f - (U-f*(g.diff(r,2)/g-2*(G/r)**2)-f.diff(r)*G/r))
# Pure AdS gravity, Ishibashi–Wald (124)–(127).
zero(V.subs({mu:0, m:l*(l+2)-3}) -
     (1+r**2)*(((l+1)**2-s.Rational(1,4))/r**2-s.Rational(1,4)))


def deform(c):
    S = f/r*(s.Rational(1,2)-c*x/q)
    return S, s.cancel(V+f*S.diff(r)-S**2)


_, W12 = deform(12)
zero(W12-f*(m+3)*(m-2*x)/(r**2*q))
# Static-region counterexample for c=12.
example = {mu:s.Rational(47,5), m:5, r:s.Rational(9,5)}
assert f.subs(example) > 0 and W12.subs(example) < 0
S, W = deform(10)
h = s.sqrt(r)*q**s.Rational(5,6)
zero(S - f*h.diff(r)/h)
a = 1-2*x/q
zero(S-f*G/r+f*a/r)
A = m*(m*(m+3)-4*mu)+4*x*(m*m+m+11*mu+(x-2)**2-4)
zero(r**2*q**2*W/f-A)
# Coercivity certificate, x<4 follows from mu=x r²>x(x−1).
cap = s.Rational(9402,1000)
assert cap < 4*(4-1)
gap = A - q*q*(m+3)/20
B = s.Rational(17,5)*m*m - 5*m - s.Rational(188,5)
zero(gap - (m*(s.Rational(19,20)*m*(m+3)-4*mu)
            + x*(B+44*mu+4*(x-2)**2+s.Rational(9,5)*(4-x)*(m+3))))
assert s.Rational(19,20)*5*8 > 4*cap
assert B.subs(m,5)>0 and B.diff(m).subs(m,5)>0 and B.diff(m,2)>0

# Differential conservation law and exact boundary correction.
u, p, v, vx, px, t, tx, potential = s.symbols("u p v vx px S Sx V")
d = v+t*u
w = potential+tx-t*t
energy = (p*p+d*d+w*u*u)/2
zero(energy - (p*p+v*v+potential*u*u)/2 - tx*u*u/2 - t*u*v)
zero(p*(vx-potential*u)+d*(px+t*p)+w*u*p - px*d - p*(vx+tx*u+t*v))
# dT/ds = b/f, dR/ds = k, f = b²−k².
b, k, P, Qn, F = s.symbols("b k P Qn F")
P0, D0 = b*P-k*Qn, b*Qn-k*P
boundary = b*P0*D0+k*(P0**2+D0**2+F*w*u*u)/2
zero((boundary-F*(b*P*Qn-k*(P**2+Qn**2)/2+k*w*u*u/2)).subs(F,b*b-k*k))
print("Scalar potential, S-deformation, uniform lower bound and moving flux passed")
