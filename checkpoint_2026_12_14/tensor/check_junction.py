"""Angular, bulk, surface and time-coordinate checks for JUNCTION.md."""
from functools import cache

import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def zero(expr):
    assert s.cancel(s.expand(expr)) == 0, expr


T, r, mu, ell, theta, phi, psi = s.symbols('T r mu ell theta phi psi')
F = 1 + r**2 - mu/r**2
L = ell*(ell + 2)
h = s.Function('h')(T, r)
half = s.Rational(1, 2)

# Spin 0, 1 and 2 homogeneous bundles with |j_L-j_R| equal to the spin.
for spin in range(3):
    j, k = (ell+spin)/2, (ell-spin)/2
    casimir = 2*(j*(j+1)+k*(k+1))-spin*(spin+1)
    zero(casimir - (L-spin))
    zero((2*j+1)*(2*k+1) - ((ell+1)**2-spin**2))
zero(-(L-2)-2*F-2*(1-F)+L)

# Independent local Einstein equation check at ell=2. In Hopf coordinates
# eta=(d psi + cos(theta) d phi)/2 is a unit Killing form. The tensor
# gamma - 3 eta^2 is homogeneous. All theta derivatives precede evaluation.
coords = (T, r, theta, phi, psi)
idx = range(5)
gamma = s.Matrix([[1, 0, 0], [0, 1, s.cos(theta)], [0, s.cos(theta), 1]])/4
eta = s.Matrix([0, s.cos(theta), 1])/2
Q = gamma - 3*eta*eta.T
g = s.diag(-F, 1/F, r**2*gamma)
inv = g.inv()
dg = s.diag(0, 0, 2*r**2*h*Q)
dinv = -inv*dg*inv
assert s.trigsimp((inv*dg).trace()) == 0


@cache
def connection(a, b, c, linear):
    def part(m, source):
        return sum(m[a,d]*(s.diff(source[d,c], coords[b])
                           + s.diff(source[b,d], coords[c])
                           - s.diff(source[b,c], coords[d]))
                   for d in idx if m[a,d] != 0)/2
    if linear:
        return part(inv, dg)+part(dinv, g)
    return part(inv, g)


def equator(expr):
    return expr.subs(theta, s.pi/2)


@cache
def at(a, b, c, linear):
    return equator(connection(a, b, c, linear))


def ricci(i, j, linear):
    out = sum(equator(s.diff(connection(k,i,j,linear), coords[k])
                       - s.diff(connection(k,i,k,linear), coords[j])) for k in idx)
    orders = [(0,1), (1,0)] if linear else [(0,0)]
    return out + sum(at(k,k,m,a)*at(m,i,j,b) - at(k,j,m,a)*at(m,i,k,b)
                     for a,b in orders for k in idx for m in idx)


def wave(z):
    return -s.diff(z,T,2)/F + s.diff(r**3*F*s.diff(z,r),r)/r**3 - L*z/r**2


q5 = s.diag(0, 0, Q)
for i in idx:
    # Full perturbed divergence with the background connection.
    div = sum(equator(inv[j,k])*(
        equator(s.diff(dg[k,i],coords[j])) -
        sum(at(m,j,k,0)*equator(dg[m,i])+at(m,j,i,0)*equator(dg[k,m]) for m in idx)
    ) for j in idx for k in idx if inv[j,k] != 0)
    zero(div)
    for j in range(i, 5):
        zero(ricci(i,j,0) + 4*equator(g[i,j]))
        zero(ricci(i,j,1) + 4*equator(dg[i,j]) +
             r**2*equator(q5[i,j])*wave(h).subs(ell,2))

# The time component of Israel's equation gives the acceleration even at H=0.
e, p, H, a = s.symbols('e p H a')
st, si = -1-e, p-1
trace = st+3*si
zero(-3*(si-trace/3)+(1+e))
zero(-3*(st-trace/3)+(1-2*e-3*p))
H2 = e*(2+e)+mu/a**4-1/a**2
zero(F.subs(r,a)+a**2*H2-a**2*(1+e)**2)
accel = (1+e)*(1-2*e-3*p)-s.diff(F,r).subs(r,a)/(2*a)
zero(accel-H2-(1/a**2-2*mu/a**4-3*(1+e)*(e+p)))

v, d, A, B = s.symbols('v d A B')
beta = s.sqrt(F+d**2)
U = s.Matrix([beta/F, d])
normal = s.Matrix([-d/F, -beta])
base = s.diag(-F,1/F)
zero(U.dot(base*U)+1)
zero(normal.dot(base*normal)-1)
zero(U.dot(base*normal))
zero(normal.dot(s.Matrix([A,B/F]))+beta/F*(B+d/beta*A))
zero(U.dot(s.Matrix([A,B/F]))-beta/F*(A+d/beta*B))

# Metric and inverse variations both enter mixed extrinsic curvature.
K0 = normal[1]*r*gamma
nh = normal[0]*s.diff(h,T)+normal[1]*s.diff(h,r)
dK = (2*normal[1]*r*h+r**2*nh)*Q
gi = gamma.inv()
mixed = gi*dK/r**2-2*h*gi*Q*gi*K0/r**2
for z in mixed-nh*gi*Q:
    zero(z)

# The canonically rescaled equation and its Robin boundary term.
z = s.Function('z')(T,r)
def dx(expr):
    return F*s.diff(expr,r)
V = F*(L/r**2+3*s.diff(F,r)/(2*r)+3*F/(4*r**2))
zero(-F*r**(3*half)*wave(z/r**(3*half)) -
     (s.diff(z,T,2)-dx(dx(z))+V*z))
def boundary(expr):
    return dx(expr)+v*s.diff(expr,T)
zero(r**(3*half)*boundary(z/r**(3*half))-boundary(z)+3*F*z/(2*r))
zero((beta/F*(A+d/beta*B)-A/beta).subs(B,-d*A/beta))
zero(V/F - s.Rational(15,4) - (L+s.Rational(3,4))/r**2 - 9*mu/(4*r**4))
assert s.Rational('1.62')**2*(1+s.Rational('1.62')**2)>s.Rational('9.402')

# Remaining donor. d now denotes its radial proper velocity. beta_i and
# beta_o are measured with the same normal towards increasing radius.
m, D, Ux, b, alpha, xi, w = s.symbols('m D B beta_i alpha xi w')
bo = b-2*m/r**2
mass = 4*m*(b-m/r**2)
zero(bo**2-(b**2-mass/r**2))
zero((bo-b)/r+2*m/r**3)
zero(s.diff(bo-b,r)-4*m/r**3)
zero((-ell-2)*(-ell)-L)

# h_T and h_x on either side of the donor. F=beta_j^2-d^2.
def flux(bj, tangent, outward):
    f = bj**2-d**2
    ht = bj*D-d*Ux
    hx = bj*Ux-d*D
    zero((bj*ht+d*hx)/f-D)
    zero((d*ht+bj*hx)/f-Ux)
    dot = ((d*ht+bj*hx)/f)
    square = (-ht**2+hx**2)/f
    zero(square+D**2-Ux**2)
    return r**3*(dot*(tangent*D+outward*Ux)-outward*(square+L*w**2/r**2)/2)


zero(flux(b,alpha,xi)-r**3*(alpha*D*Ux+xi*(D**2+Ux**2-L*w**2/r**2)/2))
zero(flux(bo,alpha,xi)-flux(b,alpha,xi))
zero(flux(bo,bo,-d)-flux(b,b,-d)+2*m*r*D*Ux)
print('Angular factors, ell=2 Einstein variation, wall and dust tensor junctions passed')
