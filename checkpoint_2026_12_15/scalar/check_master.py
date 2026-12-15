"""Scalar master wave, moving boundary elimination, gauge change and propagation."""
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

r, m, mu = s.symbols('r m mu', positive=True)
x = mu/r**2
q = m+6*x
f = 1+r**2-x
g = r**s.Rational(3, 2)*q
G = s.factor(r*g.diff(r)/g)
D = s.factor(q/(3*r**2)-f.diff(r)/(2*r))
L = 1/(2*r*q)
# KI (3.7), with m = ell(ell+2)-3, x=mu/r^2, y=-r^2, n=3.
Q = ((2160*x**2-432*m*x-4*m**2)*r**2 + 1296*x**3 +
     12*(52*m-12)*x**2 - 36*(12-m)*m*x + 16*m**3+60*m**2)
U = s.factor(Q/(16*r**2*q**2)+f*(g.diff(r, 2)/g-2*(G/r)**2)+G*f.diff(r)/r)
assert s.factor((G-1)*D-r*D.diff(r)-U/2-q/(3*r**2)) == 0

Y, w, z, P, S, H, b, h, j, E = s.symbols("Y w z P S H b h Jbar debar")
alpha = b+3*h
K = (m+3)/r**2
T = -H*w+b*z
box = 2*G*T + U*Y
F = L*(D*Y+T)
A = -F/2-L*(P+box/2)
C = -F/2+L*(P+box/2)
B = 2*L*S
assert s.expand(A+C+F)==0

# Normal derivative computed before imposing the boundary conditions.
Tn = (f.diff(r)/(2*r))*z-b*T-H*S+b*(P+box)
Fn = b*r*L.diff(r)*(D*Y+T)+L*(b*r*D.diff(r)*Y+D*z+Tn)
density = -Fn+b*C-H*B
J = -B/6
assert s.factor(density-3*H*J-(b*Y-z)/(6*r**3))==0

# Switch the wall time slicing and write the metric without second derivatives.
shift = -L*w
shift_t = -r*H*L.diff(r)*w-L*(P+alpha*z)
Abar = L*(-(D+U)*Y/2+(alpha-(G+s.Rational(1, 2))*b)*z+H*w)
psi = -L*(D*Y+b*z)
assert s.factor(A-shift_t-Abar)==0
assert s.cancel(-F+H*shift-psi)==0
zdot = b*w-6*r*q*j
assert s.cancel((J+h*shift-j).subs(S, zdot-alpha*w)) == 0
dpsi = (psi.diff(Y)*w+psi.diff(r)*H*r+psi.diff(b)*3*H*h+psi.diff(z)*zdot)
dH = (1-2*x)/r**2+3*b*h
# Polynomial reductions modulo the background Friedmann constraint.
def reduce(expr):
    return s.cancel(s.expand(expr).subs(b**2, H**2+f/r**2))


combo = dpsi+H*Abar-K*shift/3
assert reduce(combo-H*Y/(6*r**3)-3*b*j) == 0
pressure = s.Symbol("delta_p")
edot = -3*H*(E+pressure)+3*h*dpsi+K*(j-h*shift)
jdot = -3*H*j-pressure-h*Abar
residual = (zdot-3*H*h*Y-b*w+6*r**3*(
            edot-3*dH*j-3*H*jdot+3*H*(E-3*H*j)))
assert reduce(residual)==0
# Deliberate incorrect signs and omissions must fail as identities.
assert s.cancel(density+3*H*J-(b*Y-z)/(6*r**3)) != 0
assert s.cancel(A+shift_t-Abar) != 0
assert reduce(residual+6*r**3*K*h*shift) != 0
assert reduce(residual+18*r**3*H*pressure) != 0
print("KI wave rescaling, moving density, lapse, momentum and conserved residual passed")
