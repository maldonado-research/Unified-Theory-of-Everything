"""Exact pointwise checks for the outgoing radiation and receiver in SYMMETRY.md."""
from functools import cache
import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def zero(expr):
    assert s.cancel(expr) == 0, expr


# Apply one time-independent conformal map so P=1 on the current cut.
# Stereographic coordinates have unit spatial metric and zero connection
# there at x=0. Keep arbitrary time derivatives of the boost direction.
u, r, *angles = coords = s.symbols("u r x y z")
X = s.Matrix(angles)
o = {u: 0, **dict.fromkeys(angles, 0)}
col = lambda name: s.Matrix(s.symbols(name + "1:4"))
g, w = col("g"), col("w")
p, q = s.symbols("p q")
c = 1 / (1 + X.dot(X) / 4)
# Four sphere coordinates through order two are (1 - X^2/2, X).
pu = p * (1 - X.dot(X)/2) + g.dot(X)
puu = p**2 + g.dot(g) + q * (1 - X.dot(X)/2) + w.dot(X)
P = 1 + u*pu + u**2*puu/2
mu, md = s.symbols("mu md")
m, b = col("m"), col("b")
hxx, hxy, hxz, hyy, hyz, hzz = s.symbols("hxx hxy hxz hyy hyz hzz")
H = s.Matrix([[hxx, hxy, hxz], [hxy, hyy, hyz], [hxz, hyz, hzz]])
mass = mu + md*u + m.dot(X) + u*b.dot(X) + X.dot(H*X)/2
F = 1 + r**2 - mass/r**2 - 2*r*P.diff(u)/P
metric = s.diag(-F, 0, (r*c/P)**2*s.eye(3))
metric[0, 1] = metric[1, 0] = -1
I, J = range(5), range(2, 5)


@cache
def jet(i=None, j=None):
    f = metric
    for a in (i, j):
        if a is not None:
            f = f.diff(coords[a])
    return f.xreplace(o)


inv = jet().inv()


@cache
def Gamma(i, j, k, d=None):
    def c1(a, t):
        return (jet(j, t)[a, k] + jet(k, t)[a, j] - jet(a, t)[j, k])/2
    value = sum(inv[i, a]*c1(a, d) for a in I)
    if d is not None:
        value -= sum(inv[i, a]*jet(d)[a, b]*Gamma(b, j, k) for a in I for b in I)
    return s.cancel(value)


def ricci(i, j):
    return sum(Gamma(a, i, j, a) - Gamma(a, i, a, j)
               + sum(Gamma(a, a, b)*Gamma(b, i, j) - Gamma(a, j, b)*Gamma(b, i, a)
                     for b in I) for a in I)


stress = s.zeros(5)
for i in I:
    for j in range(i, 5):
        stress[i, j] = stress[j, i] = s.cancel((ricci(i, j) + 4*jet()[i, j])/6)
zero((inv*stress).trace())
expected = s.zeros(5)
expected[0, 0] = (4*mu*p-md)/(4*r**3) - H.trace()/(12*r**4)
for i in J:
    expected[i, 0] = expected[0, i] = m[i-2]/(12*r**3)
assert (stress - expected).applyfunc(s.cancel) == s.zeros(5)

# Select a null direction with arbitrarily negative contraction whenever
# there is a nonzero angular mass gradient. A gradient-free mass gives
# the pure radiation formula in the same check.
t = s.Symbol("t")
W = s.Matrix([1, (r**2*t**2*m.dot(m)-F.xreplace(o))/2, *(-t*m)])
zero(W.dot(jet()*W))
zero(W.dot(stress*W) - stress[0, 0] + t*m.dot(m)/(6*r**3))

# Pull back to the graph r=a(u,x), at r=a. The symbol r stands for
# that value but remains independent when taking bulk derivatives.
au, C = s.symbols("au C")
da, dau = col("a"), col("au")
normal = s.Matrix([-au, 1, *(-da)])
L2 = normal.dot(inv*normal)
zero(L2 - F.xreplace(o) - 2*au - da.dot(da)/r**2)
tangent = {i: s.eye(5)[:, i] + normal[i]*inv[:, 0] for i in (0, *J)}
for e in tangent.values():
    zero(normal.dot(e))


def LK(i, j, dd):
    # L times curvature, using the outward spacelike normal.
    return s.cancel(-dd - sum(normal[a]*tangent[i][b]*tangent[j][c]*Gamma(a, b, c)
                               for a in I for b in I for c in I
                               if tangent[i][b] and tangent[j][c]))


# Universal trace-free equation before imposing isotropy.
S0 = F.xreplace(o) + au + r*p
for i in J:
    for j in J:
        k, l = i-2, j-2
        zero(LK(i, j, H[k, l]) + H[k, l] - 2*da[k]*da[l]/r - r*S0*int(i == j))

# Set D_i D_j a = C h_ij + 2 a_i a_j/a, impose the angular-stress
# constraint, and check the projected mixed identity.
hess_a = C*s.eye(3) + 2*da*da.T/r
Ls = S0/r - C/r**2
for i in J:
    k = i-2
    F_i = F.diff(angles[k]).xreplace(o) + F.diff(r).xreplace(o)*da[k]
    LdL = F_i/2 + dau[k] + da.dot(hess_a[:, k])/r**2 - da.dot(da)*da[k]/r**3
    zero(LK(i, i, hess_a[k, k]) - r**2*Ls)
    zero(LK(0, i, dau[k]) + da[k]*Ls + LdL - L2*da[k]/r)
zero(L2/r**2 - (1 + 1/r**2 + da.dot(da)/r**4
                 - 2*(p/r-au/r**2) - mu/r**4))

# Constant plus first harmonics on a unit S^3 in the ambient R^4.
# A boost along one axis suffices by spatial rotations.
x, A, B, v = s.symbols("x A B v")
ch, sh = (1+v*v)/(1-v*v), 2*v/(1-v*v)
P0, n1 = ch + x*sh, (x*ch+sh)/(ch+x*sh)
zero(n1**2 + (1-x**2)/P0**2 - 1)
zero(n1.diff(x) - P0**(-2))
zero((ch-sh*n1) - 1/P0)
zero((ch*n1-sh) - x/P0)
y = A + B*x
q0, q1 = s.symbols("q0 q1")
poly = 1 + y**2 + B**2*(1-x**2) - 2*(q0+q1*x) - mu*y**4
zero(s.expand(poly).coeff(x, 4) + mu*B**4)
assert poly.subs(B, 0).diff(x) == -2*q1

# Tilted-dust interpretation on a radiating spherical background.
rho = -md/(4*r**3)
dm, dmd, eps = s.symbols("dm dmd eps")
drho = -dmd/(4*r**3) - H.trace()/(12*r**4)
k = s.Matrix([-1, 0, *(eps*m/(3*md))])
zero((k.dot(inv*k)).diff(eps).subs(eps, 0))
for i in I:
    for j in I:
        first = ((rho + eps*drho)*k[i]*k[j]).diff(eps).subs(eps, 0)
        change = stress[i, j].subs({p: 0, md: dmd})
        zero(first - change)

# Pull back both diagonal curvatures on a round tube. K^u_u=Kt,
# K^i_j=Ks delta^i_j. The angular dependence in F itself is retained.
auu = s.Symbol("auu")
tube = dict.fromkeys(da, 0)
Fr, Fu, F0 = F.diff(r).xreplace(o), F.diff(u).xreplace(o), F.xreplace(o)
numerator = auu + Fu/2 + (F0+3*au)*Fr/2
zero(-LK(0, 0, auu).subs(tube) - numerator)
zero(LK(2, 2, 0).subs(tube)/r**2 - (F0+au)/r - p)

# On the spherical background vary only mu, holding r=a(u) fixed.
f = F0.subs(p, 0)
D = f + 2*au
Kt = numerator.subs({p: 0, q: 0, **dict.fromkeys(g, 0)}) / D**s.Rational(3, 2)
Ks = (f+au)/(r*s.sqrt(D))
trace_condition = Kt + 3*Ks
variation = trace_condition.diff(mu)*dm + trace_condition.diff(md)*dmd
rate = f.diff(r) + (f+3*au)/r - 3*Kt*s.sqrt(D)
zero(-2*r**2 * D**s.Rational(3, 2) * variation - dmd - rate*dm)
print("PASS radiation tensor (15), null-energy test, graph Israel identities, cut harmonics, tilted dust and wall transport")
