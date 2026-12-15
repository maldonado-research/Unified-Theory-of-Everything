"""Two vacuum master fields joined by a pressureless surface, DONOR.md."""
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expr):
    assert s.cancel(expr) == 0, expr


R, Md, mu, k2 = s.symbols("R Md mu k2", positive=True)
H = s.Symbol("H")
rho = Md/R**3
d = 2*rho
K = k2/R**2
xo = mu/R**2
bo = mu/(4*Md*R)-rho
bi = bo+d
ao, ai = d, -d
fo = 1 + R**2 - xo
fi = 1 + R**2
Hd = (1-2*xo)/R**2 + bo*(ao-bo)
zero((bo**2-bi**2)*R**2-fo+fi)
zero(Hd - 1/R**2 - bi*(ai-bi))
for b0, a0, f0 in ((bi, ai, fi), (bo, ao, fo)):
    zero(R*b0.diff(R) - a0 + b0)
    zero(R*(Hd+b0**2 - f0/R**2) + f0.diff(R)/2 - a0*b0*R)
    # Normal along increasing r. Time and normal derivatives of U,V.
    tp, np = b0*R/f0, H*R/f0
    for sign in (-1, 1):
        null_t = tp + sign*H*R/f0
        null_n = np + sign*b0*R/f0
        zero(null_n - sign*null_t)
        zero(s.expand(null_t * R*(b0-sign*H)-1).subs(H**2, b0**2-f0/R**2))

bn_jump = (fo.diff(R)-fi.diff(R))/(2*R) - bo**2 + bi**2
an_jump = (fo.diff(R, 2)-fi.diff(R, 2))/2 - ao**2 + ai**2
zero(bn_jump - 2*mu/R**4)
zero(an_jump + 3*mu/R**4)
zero(bo-bi+2*rho)
zero(ao-ai-4*rho)

# Work on either side with arbitrary logarithmic curvatures b and alpha.
Y, w, z, wd, zd = s.symbols("Y w z wd zd")
b, alpha = s.symbols("beta alpha")
x = mu/R**2
f = 1+R**2-x
q = k2-3+6*x
g = R**s.Rational(3, 2)*q
G = s.cancel(R*g.diff(R)/g)
D = q/(3*R**2)-f.diff(R)/(2*R)
L = 1/(2*R*q)
U = 2*((G-1)*D-R*D.diff(R)-q/(3*R**2))
zero(U - 2*((G-1)*D+q/(3*R**2)))
zero(L*g - s.sqrt(R)/2)
h = 12*x/q
zero(G - s.Rational(3, 2) + h)
zero(R*L.diff(R)-(h-1)*L)

# Reconstruct local curvature and lapse with independent master derivatives.
T = -H*w+b*z
box = 2*G*T + U*Y
P = wd-alpha*z
S = zd-alpha*w
M = L*S
F = L*(D*Y+T)
psi = -F
A = -F/2-L*(P+box/2)
C = -F/2+L*(P+box/2)
B = 2*M
Tn = f.diff(R)*z/(2*R)-b*T-H*S+b*(P+box)
Fn = b*R*L.diff(R)*(D*Y+T)+L*(b*R*D.diff(R)*Y+D*z+Tn)
spatial = Fn-b*C+H*B
zero(spatial - (z-b*Y)/(6*R**3) - H*M)
abar = H*L*w - ((1-h)*D+q/(3*R**2))*L*Y + (alpha-(2-h)*b)*L*z
zero(A+L*wd+R*H*L.diff(R)*w-abar)
zero(abar-2*psi - (-H*L*w+(-1-x/R**2+h*D)*L*Y+(alpha+h*b)*L*z))
psidot = (psi.diff(R)*H*R + psi.diff(Y)*w + psi.diff(w)*wd
          + psi.diff(z)*zd + psi.diff(b)*H*(alpha-b)
          + psi.diff(H)*((1-2*x)/R**2 + b*(alpha-b)))
# Eliminate b^2 by the background trajectory constraint after expanding.
cone = psidot + H*A - (H*Y-w)/(6*R**3) + b*M
zero(s.expand(cone).subs(b*b, H**2+f/R**2))

# Normal-angular vacuum equation, independent of the trace ODE.
An, psin, Md1 = s.symbols("An psin dot_M")
Cn = psin-An
vac = Cn+psin+(alpha+b)*C-alpha*A+b*psi-Md1-H*M
temporal = An-alpha*C+2*Md1
spatial0 = -psin-b*C+2*H*M
zero(temporal+2*spatial0+vac-(b-alpha)*A-Md1-3*H*M)
# The two displaced traces T+2S give the same identity on taking the
# jump. All common terms cancel. These are the coefficients of zeta and A.
zero(an_jump+2*bn_jump+ao*(ao-bo)-ai*(ai-bi))
zero((bo-ao)-(bi-ai)+6*rho)


# Energy conservation from the dust-frame spatial conditions. Differentiate
# the comoving density using P0=Psi_dot + H A and W0=zetadot-H*zeta.
Po, W0, Mo, Mi = s.symbols("Po W0 Mo Mi")
J = -(Mo-Mi)/6


def omega_dot(a0, b0, x0, M0):
    w_minus_HY = -6*R**3*(Po + b0*M0 + b0*W0)
    return 2*R*(k2-3+6*x0)*M0 + (a0-b0)*w_minus_HY


Delta_dil = -(omega_dot(ao, bo, xo, Mo)-omega_dot(ai, bi, 0, Mi))/(12*R**3)
Delta_dil -= mu*W0/R**4
zero(Delta_dil-3*rho*Po-(K-3*Hd)*J)

# Input-output map, shifted variables and the two first-order jump equations.
Io, Ii, yo, yi, a, bjump, j = s.symbols("Io Ii yo yi a bjump j")
ho, hi = s.symbols("ho hi")
Go, Gi = s.Rational(3, 2)-ho, s.Rational(3, 2)-hi
Co = Io + Go*(H+bo)*yo
Ci = Ii + Gi*(H-bi)*yi
p = (Co+Ci-bjump)/2
ro, ri = p+a/2, p-a/2
so, si = Co-ro, ri-Ci
zero(ro-ri-a)
zero(so-si-bjump)
zero(ro-so-Go*(H-bo)*yo - (Ii+a-bjump-Go*(H-bo)*yo+Gi*(H-bi)*yi))
zero(ri+si-Gi*(H+bi)*yi - (Io-a-bjump+Go*(H+bo)*yo-Gi*(H+bi)*yi))

Ao, Ai, Xo, Xi, pd, zeta = s.symbols("Abar_o Abar_i psi_o psi_i pd zeta")
ad = Ao-Ai-2*(Xo-Xi)
bd = -H*bjump + H*(ho*so-hi*si) - 2*rho*p - 6*j
Aouter = Ao - pd - ad/2 + ao*zeta
Ainner = Ai - pd + ad/2 + ai*zeta
bend = -(Xo-Xi)/d
zero((Aouter-Ainner).subs(zeta, bend))
zero((Xo-bo*zeta-Xi+bi*zeta).subs(zeta, bend))
Amean = (Aouter+Ainner)/2
zero(Amean + pd - (Ao+Ai)/2)
Bjump_half = bd-H*((ho-1)*so-(hi-1)*si)-ao*ro+ai*ri
zero(Bjump_half+6*(j+rho*p))
jd = -3*H*j-rho*(Ao+Ai)/2
Jd = jd-3*H*rho*p+rho*pd
zero(Jd+3*H*(j+rho*p)+rho*Amean)

# Self-reflection coefficient at first arrival with no initial perturbation.
# Hold incoming amplitudes independent and read the zero-state response.
base = {yo: 0, yi: 0, a: 0, bjump: 0, j: 0}
ad0 = ((ao+ho*bo)*so-(ai+hi*bi)*si).subs(base)
bd0 = bd.subs(base)
ref_o = ad0-bd0-(Go*(H-bo)*ro-Gi*(H-bi)*ri).subs(base)
ref_i = -ad0-bd0+(Go*(H+bo)*ro-Gi*(H+bi)*ri).subs(base)
zero(ref_o.diff(Io)-3*rho/2)
zero(ref_i.diff(Ii)-3*rho/2)

# Deliberate errors. Each would survive a trivial zero-data test.
assert s.cancel((Aouter-Ainner).subs(zeta, -bend)) != 0
assert s.cancel(Bjump_half + 6*j) != 0
assert s.cancel(Delta_dil + mu*W0/R**4 - 3*rho*Po - (K-3*Hd)*J) != 0
assert s.cancel(ref_i.diff(Ii)+3*rho/2) != 0
print("PASS two-sided scalar junction, bending, momentum, energy and first reflection")
