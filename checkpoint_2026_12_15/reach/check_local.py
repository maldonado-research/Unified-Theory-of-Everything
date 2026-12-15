"""Local analytic wall construction, equations (1), (3), (5), (6)."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(x):
    if isinstance(x, s.MatrixBase):
        for elt in x:
            zero(elt)
        return
    assert s.expand(x) == 0, x


# Full 4D flux and anisotropic stress. Compute the tangential Gauss terms.
e, p = s.symbols("e p")
flux = s.Matrix(s.symbols("q:3"))
a, b, d, f, j = s.symbols("a b d f j")
Pi = s.Matrix([[a, d, f], [d, b, j], [f, j, -a-b]])
eta = s.diag(-1, 1, 1, 1)
stress = s.diag(e, p, p, p)
stress[1:, 1:] += Pi
stress[1:, 0] = -flux
stress[0, 1:] = -flux.T
surf = stress-eta
K = -3*surf+(eta*surf).trace()*eta
ric = -3*eta+(eta*K).trace()*K-K*eta*K
scalar = (eta*ric).trace()
zero(scalar-6*(e-e**2-3*p-3*e*p+3*flux.dot(flux))+9*(Pi*Pi).trace())
zero(ric[0, 0]+scalar/2-3*e*(2+e)+s.Rational(9, 2)*(Pi*Pi).trace())
zero(ric[1:, 0]+6*(1+e)*flux-9*Pi*flux)
iso = ric[1:, 1:]-(6-3*e-9*p)*Pi+9*(Pi*Pi)-9*flux*flux.T
zero(iso-iso.trace()*s.eye(3)/3)

# The pressure block in an orthonormal rest frame.
nu, m = s.symbols("nu m", positive=True)
k = s.Matrix(s.symbols("k:3"))
B = s.diag(nu/m, 3*m*nu, 3*m*nu, 3*m*nu)
B[1:, 0] = k
B[0, 1:] = k.T
zero(B.det()-9*m**2*nu**2*(3*nu**2-k.dot(k)))
zero(B-B.T)

# Ratio of rest to equal proper-time section volumes with shift w(0)=0.
t, x, y, z = s.symbols("t x y z")
acc, rate, rate1 = s.symbols("A H H1")
rest = s.exp(3*rate*t+3*rate1*t**2/2)
slice_volume = rest/s.sqrt(1+acc**2*t**2)
zero((rest-slice_volume).diff(t).subs(t, 0))
zero((rest-slice_volume).diff(t, 2).subs(t, 0)-acc**2)
r3, ell, shear, div = s.symbols("r3 ell shear div")
jet = ell-r3/6-2*rate**2-shear/6+(div+acc**2)/3
zero(slice_volume.diff(t, 2).subs(t, 0).subs(rate1, jet)
     -3*ell+r3/2-3*rate**2+shear/2-div)

# A Gaussian chart with arbitrary spatial profiles of the initial scale,
# expansion and force derivative. Compute curvature from Christoffel symbols.
coords = (t, x, y, z)
b0, H, H1, H2, Fx, phi, v2 = [
    s.Function(name)(x) for name in ("b", "H", "H1", "H2", "F1", "phi", "v2")]
scale = b0+t*H+t**2*H1/2+t**3*H2/6
h = s.exp(2*scale)
q = s.diag(-1, h, h, h)
I = range(4)
G = {(i, k, l): (q[i, l].diff(coords[k])+q[i, k].diff(coords[l])
                    -q[k, l].diff(coords[i]))/(2*q[i, i])
     for i in I for k in I for l in I}


def ricci(k, l, indices):
    return sum(G[i, k, l].diff(coords[i])-G[i, i, k].diff(coords[l])
               +sum(G[i, i, a]*G[a, k, l]-G[i, l, a]*G[a, i, k]
                    for a in indices) for i in indices)


space = range(1, 4)
R3 = sum(ricci(i, i, space)/h for i in space)
R4 = sum(ricci(i, i, I)/q[i, i] for i in I)
zero(R4-R3-6*scale.diff(t, 2)-12*scale.diff(t)**2)
zero(ricci(0, 1, I)+2*scale.diff(t, x))

# Velocity normal through first order. Read its second derivative from Euler.
v = t**2*v2/2
Ut = s.sqrt(1+h*v**2)
R0 = s.symbols("R0", positive=True)
R = R0*(1-4*t*H)
F = t*Fx
ax = Ut*v.diff(t)+v*v.diff(x)+2*G[1, 0, 1]*Ut*v+G[1, 1, 1]*v**2
res = 4*R*ax + v*Ut*R.diff(t) - (1/h+v**2)*(3*F*phi.diff(x)-R.diff(x))
vtt, = s.solve(res.diff(t).subs(t, 0), v2)
theta = Ut.diff(t)+3*scale.diff(t)*Ut+v.diff(x)+3*scale.diff(x)*v
d2 = theta.diff(t, 2).subs(t, 0).subs(v2, vtt).doit()/3
lapH = (H.diff(x, 2)+b0.diff(x)*H.diff(x))*s.exp(-2*b0)
grad = Fx*phi.diff(x)
force_div = (grad.diff(x)+b0.diff(x)*grad)*s.exp(-2*b0)
zero(d2-R4.diff(t).subs(t, 0)/6-H*R3.subs(t, 0)/3+4*H*H1-lapH-force_div/(4*R0))
print("Gauss contractions, fluid symbol, volume, curvature and proper derivatives checked.")
