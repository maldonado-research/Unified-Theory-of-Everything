"""Mixed Israel law, gauge change and vacuum scalar constraints in JUNCTION.md."""
from functools import cache

import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expr):
    assert s.cancel(s.expand(expr)) == 0, expr


# The independent jets are evaluated at one wall event. Angular coordinates
# are stereographic on the unit three-sphere, centered on the event.
t, n, x, y, z = coords = s.symbols("t n x y z")
a, H, alpha, beta, an, bn, at, bt = s.symbols("a H alpha beta an bn at bt")
N = 1 + alpha*n + (an+alpha**2)*n*n/2 + at*n*t
r = a*(1 + H*t + beta*n + (bn+beta**2)*n*n/2 + (bt+H*beta)*n*t)
conformal = 1/(1+(x*x+y*y+z*z)/4)
angles = s.Matrix([x, y, z])
Y = s.Symbol("Y")
grad = s.Matrix(s.symbols("Y1:4"))
xx, xy, xz, yy, yz, zz = s.symbols("Y11 Y12 Y13 Y22 Y23 Y33")
hess = s.Matrix([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
harmonic = Y + grad.dot(angles) + angles.dot(hess*angles)/2
A, B, C, P = s.symbols("A B C Psi")
Ad, Bd, Cd, Pd = s.symbols("Ad Bd Cd Psid")
An, Bn, Cn, Pn = s.symbols("An Bn Cn Psin")
am, bm, cm, pm = (u+t*d+n*j for u, d, j in zip(
    (A, B, C, P), (Ad, Bd, Cd, Pd), (An, Bn, Cn, Pn)))
h0 = s.diag(-N*N, 1, (r*conformal)**2*s.eye(3))
h1 = harmonic*s.diag(-2*N*N*am, 2*cm, -2*(r*conformal)**2*pm*s.eye(3))
h1[0, 1] = h1[1, 0] = N*bm*harmonic
indices = range(5)
wall = (0, 2, 3, 4)
origin = dict.fromkeys(coords, 0)


def ev(expr):
    return expr.xreplace(origin)


# A derivative index of None means an undifferentiated value.
@cache
def g(order, i=None, j=None):
    field = (h0, h1)[order]
    for key in (i, j):
        if key is not None:
            field = field.diff(coords[key])
    return ev(field)


@cache
def inv(order, i=None):
    if i is not None:
        if order:
            return -(inv(1)*g(0, i)*inv(0) + inv(0)*g(1, i)*inv(0)
                     + inv(0)*g(0, i)*inv(1))
        return -inv(0)*g(0, i)*inv(0)
    if order:
        return -inv(0)*g(1)*inv(0)
    return g(0).inv()


def splits(order):
    return [(0, 1), (1, 0)] if order else [(0, 0)]


@cache
def connection(i, j, k, order, derivative=None):
    derivs = [(None, None)] if derivative is None else [(derivative, None), (None, derivative)]
    return sum(inv(p, l)[i, m]*(g(q, j, b)[m, k] + g(q, k, b)[m, j]
                                - g(q, m, b)[j, k])/2
               for p, q in splits(order) for l, b in derivs for m in indices
               if inv(p, l)[i, m] != 0)


# Direct pullback of the perturbed metric and curvature to n = zeta(t) Y.
u, ud, udd = s.symbols("zeta zetad zetadd")
tangent = s.eye(5)[:, list(wall)]
dtangent = s.zeros(5, 4)
dtangent[1, :] = (s.Matrix([ud*Y]).col_join(u*grad)).T
normal = s.eye(5)[:, 1]                 # inward normal covector
dnorm = s.Matrix([-ud*Y, C*Y]).col_join(-u*grad)
embedded = g(1)+u*Y*g(0, 1)
for term in dtangent.T*normal+tangent.T*dnorm:
    zero(term)
zero(2*normal.dot(inv(0)*dnorm)-normal.dot(inv(0)*embedded*inv(0)*normal))
q = tangent.T*g(0)*tangent
dq = tangent.T*embedded*tangent+dtangent.T*g(0)*tangent+tangent.T*g(0)*dtangent
for term in dq-s.diag(-2*(A+alpha*u)*Y, -2*a*a*(P-beta*u)*Y*s.eye(3)):
    zero(term)
d2embed = s.Matrix([[udd*Y]]).row_join(ud*grad.T).col_join((ud*grad).row_join(u*hess))
K = s.Matrix(4, 4, lambda i, j: -connection(1, wall[i], wall[j], 0))
dK = -d2embed
for i, mu in enumerate(wall):
    for j, nu in enumerate(wall):
        dK[i, j] -= (connection(1, mu, nu, 1) + u*Y*connection(1, mu, nu, 0, 1)
                     + sum(dnorm[k]*connection(k, mu, nu, 0) for k in indices)
                     + dtangent[1, i]*connection(1, 1, nu, 0)
                     + dtangent[1, j]*connection(1, mu, 1, 0))

mixed = q.inv()*(dK-dq*q.inv()*K)
temporal = An-alpha*C+Bd+an*u+udd
tilt = B/2 + ud-H*u
spatial = -Pn-beta*C+H*B+bn*u+H*ud
expected = s.diag(temporal*Y, spatial*Y*s.eye(3)-u*hess/a**2)
expected[0, 1:] = tilt*grad.T
expected[1:, 0] = -tilt*grad/a**2
for term in mixed-expected:
    zero(term)

# Independently use Gaussian normal perturbations with the shell held fixed.
# The coordinate shift solves the three normal gauge conditions at n=0.
Z, Zd, Zn, Tn, Tnd, Ln, Lnd = -u, -ud, C, -ud-B, -udd-Bd, u/a**2, (ud-2*H*u)/a**2
zero(C-Zn)
zero(B-Zd+Tn)
zero(-a*a*Ln-Z)
dgn = s.diag((An-Tnd-an*Z-alpha*Zn)*Y,
             -(Pn+H*Tn+bn*Z+beta*Zn)*Y*s.eye(3)-Ln*hess)
dgn[0, 1:] = ((a*a*Lnd-Tn)/2)*grad.T
dgn[1:, 0] = -dgn[0, 1:].T/a**2
for term in mixed-dgn:
    zero(term)


# Full five-dimensional Ricci variation, without assuming a vacuum background
# beyond the specified metric form. Pure base derivatives of second order
# can only affect the angular trace or the base block, neither used below.
def ricci(i, j):
    return sum(connection(k, i, j, 1, k)-connection(k, i, k, 1, j)
               for k in indices) + sum(
                   connection(k, k, m, v)*connection(m, i, j, w)
                   - connection(k, j, m, v)*connection(m, i, k, w)
                   for v, w in splits(1) for k in indices for m in indices)


def tf(mat):
    return mat-s.eye(3)*mat.trace()/3


angular = s.Matrix(3, 3, lambda i, j: ricci(i+2, j+2))
for term in tf(angular)+(A+C-P)*tf(hess):
    zero(term)
vac = {C: P-A, Cn: Pn-An, Cd: Pd-Ad}
ct = Ad+Pd+H*(A+P)+(Bn+(2*alpha+beta)*B)/2
cn = Cn+Pn+(alpha+beta)*C-alpha*A+beta*P-(Bd+H*B)/2
for i in range(3):
    zero((ricci(0, 2+i)-ct*grad[i]).subs(vac))
    zero((ricci(1, 2+i)-cn*grad[i]).subs(vac))

# Mixed Israel source, reflection symmetry, tension units.
e, p, de, dp, J, Jd = s.symbols("e p de dp J Jd")
background = {alpha: -1+2*e+3*p, beta: -1-e}
density = s.diag(-1-e, *([p-1]*3))
stress = s.diag(-de*Y, dp*Y*s.eye(3))
stress[0, 1:] = J*grad.T
stress[1:, 0] = -J*grad/a**2


def israel(source):
    return -3*source+source.trace()*s.eye(4)


for term in (q.inv()*K).subs(background)-israel(density):
    zero(term)
fixed = {u: 0, ud: 0, udd: 0}
data = {An: 2*de+3*dp+alpha*C-Bd, Pn: de-beta*C+H*B}
momentum = {B: -6*J, Bd: -6*Jd}
for term in (mixed.subs(fixed).subs(data).subs(momentum)-israel(stress)):
    zero(term)
zero(cn.subs(vac).subs(data).subs(vac).subs(momentum).subs(background)
     + 3*(Jd+3*H*J+dp+(e+p)*A))

# Regular algebraic reconstruction at H=0, even if the enthalpy vanishes.
unknowns = [C, B, An, Pn, Bn]
rows = [A+C-P, B/2+3*J, An-alpha*C+Bd-2*de-3*dp, -Pn-beta*C+H*B+de, ct]
det = s.Matrix(rows).jacobian(unknowns).det()
zero(det+s.Rational(1, 4))
ell = s.symbols("ell", integer=True, nonnegative=True)
eigen = ell*(ell+2)
norm = eigen**2-2*eigen-eigen**2/3
zero(norm-2*ell*(ell+2)*(ell-1)*(ell+3)/3)
print("Displaced and fixed wall, bulk scalar constraints, mixed Israel and momentum checks passed")
