"""Wall Gauss, Bianchi, local turn and finite expansion tests in INTRINSIC.md."""
from fractions import Fraction as Q
from itertools import product

import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expr):
    if s.cancel(expr) != 0:
        raise AssertionError(expr)


# Exact extrinsic curvature in an arbitrary wall orthonormal frame.
e, p, de, dp, J, rho, drho, jw = s.symbols('e p de dp J rho drho jw')
q1, q2, q3, s1, s2, s3, s4, s5 = s.symbols('q1 q2 q3 s1 s2 s3 s4 s5')
flux2 = q1*q1 + q2*q2 + q3*q3
r, w = 1+e, e+p
eta = s.diag(-1, 1, 1, 1)
stress = s.Matrix([[e, -q1, -q2, -q3],
                   [-q1, p+s1, s3, s4],
                   [-q2, s3, p+s2, s5],
                   [-q3, s4, s5, p-s1-s2]])
layer = stress-eta
K = -3*layer + (eta*layer).trace()*eta
ric = -3*eta + (eta*K).trace()*K - K*eta*K  # add W separately
zero(ric[0, 0] - 3*(e+3*p+2*e**2+3*e*p) + 9*flux2)
lin = {s1: 0, s2: 0, s3: 0, s4: 0, s5: 0, q1: 0, q2: 0, q3: 0}
scalar = (eta*ric).trace()
ein = eta*ric - s.eye(4)*scalar/2
zero(scalar.subs(lin)/6 - (e-3*p-e**2-3*e*p))
zero(ein[0, 0].subs(lin) + 3*e*(2+e))
zero((ein[1, 1].diff(e)*de + ein[1, 1].diff(p)*dp).subs(lin) - 6*(r*dp+w*de))
zero(ein[0, 1].diff(q1).subs(lin)-6*r)

# Differentiate the diagonal metric in a stereographic chart of S^3
# with gamma_ij=(1+|x|^2/4)^(-2) delta_ij. Evaluate general jets at x=0.
a, H, Hd, A, Ad, Add, P, Pd, Pdd, k2 = s.symbols('a H Hd A Ad Add P Pd Pdd k2')
eps, Y, y1, y2, y3, b11, b22, b12, b13, b23 = s.symbols(
    'eps Y y1 y2 y3 b11 b22 b12 b13 b23')
grad = (0, y1, y2, y3)
hess = s.Matrix([[b11, b12, b13], [b12, b22, b23], [b13, b23, -k2*Y-b11-b22]])
idx = range(4)
space = range(1, 4)
g, gi, dg, ddg = {}, {}, {}, {}
for i in idx:
    if i == 0:
        base, first, second = -1, 0, 0
        f, fd, fdd = -2*A, -2*Ad, -2*Add
    else:
        base, first, second = a**2, 2*H*a**2, (2*Hd+4*H**2)*a**2
        f = -2*P*base
        fd = -2*(Pd*base+P*first)
        fdd = -2*(Pdd*base+2*Pd*first+P*second)
    g[i] = base+eps*f*Y
    gi[i] = s.S.One/base-eps*f*Y/base**2
    dg[i, 0] = first+eps*fd*Y
    ddg[i, 0, 0] = second+eps*fdd*Y
    for j in space:
        dg[i, j] = eps*f*grad[j]
        ddg[i, j, 0] = ddg[i, 0, j] = eps*fd*grad[j]
        for l in space:
            ddg[i, j, l] = eps*f*hess[j-1, l-1] - (g[i] if i and j == l else 0)


def trunc(expr):
    z = s.expand(expr)
    return z.coeff(eps, 0)+eps*z.coeff(eps, 1)


def var(expr):
    return s.expand(expr).coeff(eps, 1)


def terms(i, j, l, *der):
    return ((dg if not der else ddg)[i, l, *der] if i == j else 0) + (
        (dg if not der else ddg)[i, j, *der] if i == l else 0) - (
        (dg if not der else ddg)[j, i, *der] if j == l else 0)


G, dG = {}, {}
for i, j, l in product(idx, repeat=3):
    G[i, j, l] = trunc(gi[i]*terms(i, j, l)/2)
    for m in idx:
        dG[i, j, l, m] = trunc(gi[i]*terms(i, j, l, m)/2 - gi[i]*dg[i, m]*G[i, j, l])

Ric = {}
for j, l in product(idx, repeat=2):
    Ric[j, l] = trunc(sum(dG[i, j, l, i]-dG[i, j, i, l] + sum(
        G[i, i, m]*G[m, j, l]-G[i, l, m]*G[m, j, i] for m in idx) for i in idx))
R4 = trunc(sum(gi[i]*Ric[i, i] for i in idx))
h = -Pd-H*A
dh = -Pdd-Hd*A-H*Ad
curv = (3-k2)/a**2
zero(R4.subs(eps, 0)/6-Hd-2*H**2-1/a**2)
zero(var(R4)/6-Y*(dh+4*H*h-Hd*A+(2*curv*P+k2*A/a**2)/3))
zero(var(gi[0]*Ric[0, 0]-R4/2)+Y*(6*H*h+2*curv*P))
zero(var(gi[0]*Ric[0, 1])-2*h*y1)
zero(var(gi[1]*Ric[1, 2])-(P-A)*b12/a**2)

# Check the expansion and force directly using the metric connection.
v, vd = s.symbols('v vd')
Ut = 1-eps*A*Y
spatial = [Ut]+[eps*v*grad[i]/a**2 for i in space]
expansion = -eps*Ad*Y-eps*k2*v*Y/a**2 + sum(
    G[i, i, j]*spatial[j] for i, j in product(idx, repeat=2))
zero(var(expansion)-Y*(3*h-k2*v/a**2))
cov = [-1-eps*A*Y]+[eps*v*grad[i] for i in space]
acc = eps*vd*y1-sum(spatial[j]*G[i, j, 1]*cov[i] for i, j in product(idx, repeat=2))
zero(var(acc)-(vd+A)*y1)

# Intrinsic identities for arbitrary scalar pressure and slip.
z = s.Symbol("z")  # stand-in for h
ed = -3*H*w
Hd0 = 1/a**2-2*rho/3-3*r*w
Pd0 = -z-H*A
zd = (1-2*e-3*p)*de-3*r*dp-4*H*z+Hd0*A-(2*curv*P+k2*A/a**2)/3
ded = -3*H*(de+dp)+3*w*Pd0+k2*J/a**2
Jd = -3*H*J-dp-w*A
density = 6*H*z+2*curv*P-6*r*de
current = 2*z-6*r*J
d_density = 6*(Hd0*z+H*zd)+2*curv*(Pd0-2*H*P)-6*(ed*de+r*ded)
d_current = 2*zd-6*(ed*J+r*Jd)
zero(d_density+4*H*density-4*rho*Pd0-k2*current/a**2)
zero(d_current+3*H*current+density/3+4*rho*A/3+2*curv*(P-A)/3+6*w*(de-3*H*J))
zero(density-3*H*current+6*r*(de-3*H*J)-2*curv*P)

# Event correction from Gauss trace at a homogeneous turn. Compare the
# Raychaudhuri prediction, including the acceleration divergence.
pd, T, u, df = s.symbols("pd T u df")
hv = z-k2*v/(3*a**2)
ddH = -3*r*pd
event = zd.subs(H, 0) - k2*vd/(3*a**2) - Hd0*A - ddH*hv/Hd0
ray = -(1+4*e+3*p)*de-3*r*(dp-pd*hv/Hd0)-density.subs(H, 0)/3-k2*(A+vd)/(3*a**2)
zero(event-ray)
zero((df-u*T)-u*(hv-Hd0*T)/Hd0 - (df-u*hv/Hd0))
zero((dp-pd*T)-pd*(hv-Hd0*T)/Hd0 - (dp-pd*hv/Hd0))
zero((dp-pd*T)+pd*(v+T)-(dp+pd*v))

# Weyl obstruction and explicit positive lower pressure derivative.
mu, F, Vp = s.symbols("mu F Vp")
zero((-(Vp*u)+u*(F-Vp)-u*F/3)-2*u*(F/3-Vp))
zero(4*mu*P/a**4+6*w*curv*P/(3*r) -
     (2*w*P/(a**2*r))*(2*mu*r/(a**2*w)-(k2-3)))
assert Q("1.97")-Q(".044") > Q("1.92")
assert 8*Q("1.92") > 15
assert Q(".0086")/8 + Q(".028")/2**15 < Q(".001076")
assert 1-4*Q("2.829")/100 > Q(".8868")
assert Q("2.829")*(4*Q(".001076")/Q(".8868")+Q(".000162"))/Q(".966")**4 < Q(".0164")
assert 3*Q(".007925") > Q(".0164")
assert 2*Q("9.391")/(Q("4.7")**2*Q(".00102")) > 27*29-3

for ell, threshold in [(2, Q(".075")), (27, Q(".0048"))]:
    bracket = 2*Q("9.391") - Q("4.7")**2 * Q(".00102")*(ell*(ell+2)-3)
    assert 2*bracket/(Q("1.016")*Q("4.7")**4) > threshold

# Finite comparison for an arbitrary smooth family of material worldlines.
early, turn, late = Q(".1"), Q(".06"), Q("5.5")
delta, first, slope = Q(".00015"), Q(".00002"), Q(".000152")
peak = Q(".01332")*early
b0 = Q(".000036")
bmax = b0+slope*late
assert first+slope*early < b0
assert delta+2*peak*b0+b0**2 < slope and delta+bmax**2 < slope
assert Q(".004289")-3*Q("1.016")*(Q(".032")+Q(".008")*early)**2 > Q(".001")
assert Q(".004289")-3*Q("1.016")*(Q(".032")+Q(".008")*Q(".48"))**2 > Q(".00033")
assert Q(".00226")*turn > b0 and Q(".001")*turn > b0+slope*turn
assert Q(".00033") > delta
assert (Q(".00027")-slope)*Q(".48") > b0
de_max, dp_max = Q(".00004"), Q(".000015")
assert ((1+7*Q(".016"))*de_max+2*de_max**2+
        3*(1+Q(".016")+de_max)*dp_max+Q(".00009")/3+Q(".00008")/3) < delta
print("Wall Gauss and Ricci variations, Weyl compatibility, event shift and finite comparison passed")
