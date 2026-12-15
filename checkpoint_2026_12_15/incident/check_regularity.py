"""Curvature, regularity of the null front, and tidal rate estimates."""
from pathlib import Path
import sys

import numpy as np
import sympy as s


if not __debug__:
    raise RuntimeError('Enable assertions')


def zero(expression):
    assert s.simplify(expression) == 0, expression


# Select the coefficient of a trace-free angular Hessian at a point.
# Set the value and first angular derivatives of the harmonic to zero.
# Then h=dh=0 and only its angular second derivatives survive.
a, q, k, J, H = s.symbols('a q k J H', positive=True)
x, y, z, u, v = s.symbols('x y z u v')
Q = s.Matrix([[x, y, z], [y, u, v], [z, v, -x-u]])


def curvature(orbit, angular):
    n = orbit.rows
    h = s.diag(orbit, angular*s.eye(3))
    hess = s.diag(s.zeros(n), Q)

    def riem(i, j, m, l):
        return (h[i, l]*hess[j, m] + h[j, m]*hess[i, l]
                - h[j, l]*hess[i, m] - h[i, m]*hess[j, l])/2

    return riem


A, P, B, C = s.symbols('A Psi B C')
base = s.Matrix([[-2*A, B], [B, 2*C]])
bulk = curvature(base, -2*a**2*P)
for i in range(3):
    for j in range(3):
        for b in range(2):
            for c in range(2):
                zero(bulk(i+2, b, j+2, c) + base[b, c]*Q[i, j]/2)

wall = curvature(s.Matrix([[-2*A]]), -2*a**2*P)
inverse = [-1, a**-2, a**-2, a**-2]
ric = s.Matrix(4, 4, lambda i, j: sum(inverse[m]*wall(m, i, m, j) for m in range(4)))
for i in range(3):
    for j in range(3):
        zero(ric[i+1, j+1] - (P-A)*Q[i, j])
        electric = wall(i+1, 0, j+1, 0) + ric[i+1, j+1]/2
        zero(electric - (P+A)*Q[i, j]/2)

# Check the distributional gauge reduction in an orthonormal orbit frame.
# Compute all terms multiplying first and second derivatives of Omega.
L = 1/(2*a*q)
g = a**s.Rational(3, 2)*q
G, Lr, R0, R1, O0, O1 = s.symbols('G Lr R0 R1 O0 O1')
eta = s.diag(-1, 1)
R, O = s.Matrix([R0, R1]), s.Matrix([O0, O1])
Tr = (R.T*eta*O)[0]/a
H00, H01, H11 = s.symbols('H00 H01 H11')
hess = s.Matrix([[H00, H01], [H01, H11]])
gab = 2*L*hess-L*(2*G+1)*Tr*eta
d_xi = L*hess + Lr*(R*O.T - O*R.T)
for entry in gab-d_xi-d_xi.T+L*(2*G+1)*Tr*eta:
    zero(entry)
for entry in L*O+a**2*(-L*O/a**2):
    zero(entry)
zero(L*Tr-(R.T*eta*(L*O))[0]/a)
# A conformal orbit kink has zero singular curvature for either null direction.
for parity in (1, -1):
    null = s.Matrix([1, parity])
    zero((null.T*eta*null)[0])
    kink = null*null.T
    for i, j, m, l in np.ndindex(2, 2, 2, 2):
        zero(eta[i, l]*kink[j, m] + eta[j, m]*kink[i, l]
             - eta[j, l]*kink[i, m] - eta[i, m]*kink[j, l])
    zero(-L*g*J/a**2 + J/(2*a**s.Rational(3, 2)))

Y2 = 2*g*J
A_jump = -L*Y2
W_jump = -A_jump/a**2
zero(W_jump - J/a**s.Rational(3, 2))
zero(L*H*Y2 + H*A_jump)
gain = k*(k-3)/(3*a**3*q**2)
theta3 = q*gain*Y2/(3*a**2)
zero(theta3/6 - k*(k-3)*W_jump/(27*a**2))

# Fourth difference on the cubic primitive and the cost of a C^3 blend
# of the leading quadratic corner at unit width and jump.
zero(sum(w*s.Rational(max(i, 0)**3, 6) for i, w in
         zip(range(-2, 3), (1, -4, 6, -4, 1))) - s.Rational(2, 3))
t = s.Symbol('t')
r = (1+t)/2
blend = t**2*r**4*(35-84*r+70*r**2-20*r**3)/2
for j in range(4):
    zero(blend.diff(t, j).subs(t, -1))
    zero((blend-t**2/2).diff(t, j).subs(t, 1))
error = s.integrate(blend, (t, -1, 0)) + s.integrate(t**2/2-blend, (t, 0, 1))
cost = s.integrate(blend.diff(t, 3)**2, (t, -1, 1))
print('Unit corner L1 error, squared L2 derivative cost', error, cost)
assert error == s.Rational(7, 768) and cost == s.Rational(2835, 572)

# The four box convolutions have truncated-power representation given by
# the fourth-difference weights. Check normalization, positivity of each
# half by monotonicity from the center, and the explicit lower bound.
chi1 = s.expand(((t+2)**3 - 4*(t+1)**3 + 6*t**3)/6)
chi2 = s.expand(chi1 - 4*(t-1)**3/6)
zero(chi1.subs(t, 0) - s.Rational(2, 3))
zero(chi1.diff(t) - t*(3*t-4)/2)
zero(chi2 - (2-t)**3/6)
zero(2*(s.integrate(chi1, (t, 0, 1)) + s.integrate(chi2, (t, 1, 2))) - 1)
assert sum(abs((-1)**i*s.binomial(4, i)) for i in range(5)) == 16
M = s.symbols('M', positive=True)
P0 = 9*a**2/(2*k*(k-3))
zero(W_jump/P0 - theta3)
h = W_jump/(2*M)
lower = M**3 * (2*W_jump/3 - M*h) * h**3/(16*P0)
zero(lower - theta3/6 * W_jump**3/128)

# Verify the jump scale and sign using one-sided estimates of
# the inverse solution from the previous edition on the finer grid.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'causal'))
from check_jump_trace import MU, jump, trajectory

geometry = trajectory(0, 2, early=True)
_, data, _, report = geometry
radius = data[np.searchsorted([d[-1] for d in data], report['joins'][1])][0]
for ell, target in [(2, 91360.40246), (20, 854.702225), (48, 155.29586)]:
    lam = ell*(ell+2)
    scale = 2*radius**3*(lam-3+6*MU/radius**2)
    predicted, measured = jump(2, ell, geometry)[:2]
    amp = predicted/scale
    rms = np.sqrt(2*lam*(lam-3)/3)*amp
    coeff = lam*(lam-3)*amp/(27*radius**2)
    assert abs(amp/target-1) < 1.e-7
    assert abs(measured/scale/amp-1) < 3.e-6
    assert coeff > 800
    if ell == 20:
        assert 306010 < rms < 306011 and 275616 < coeff < 275617
        assert 1.344e12 < coeff*amp**3/128 < 1.345e12
    print('degree, jump, tensor RMS, cubic coefficient', ell, amp, rms, coeff)
