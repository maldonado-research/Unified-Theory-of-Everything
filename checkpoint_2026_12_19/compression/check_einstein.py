"""Source, constraints and Bianchi consistency in the longitudinal AdS5 chart."""
from functools import cache
from itertools import combinations_with_replacement

import sympy as sy


if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(expr):
    residual = sy.cancel(sy.expand(expr))
    assert residual == 0, sy.factor(residual)


T, r, x, y, z, k = sy.symbols('T r x y z k')
coords = T, r, x, y, z
m = k-3
f = 1+r*r
A, B, C, H = (sy.Function(q)(T, r) for q in ('A', 'B', 'C', 'H'))
Y = sy.Function('Y')(x)
D = range(5)


def direct():
    """Compute δ(G_ab−6g_ab) directly. Here x is the zonal angle, not atan(r)."""
    sin = sy.sin
    gamma = sy.diag(1, sin(x)**2, sin(x)**2*sin(y)**2)
    g = sy.diag(-f, 1/f, r*r*gamma)
    u = g.inv()
    h = Y*sy.diag(sy.Matrix([[-2*f*A, B], [B, 2*C/f]]), 2*r*r*H*gamma)
    du = -u*h*u
    # At the equator the harmonic Hessian is diag(-kY,0,0).
    y0, y1 = sy.symbols('y0 y1')
    point = {x: sy.pi/2, y: sy.pi/2, Y: y0, Y.diff(x): y1, Y.diff(x, 2): -k*y0}

    @cache
    def gamma5(a, b, c, order):
        terms = [(u, g)] if order == 0 else [(u, h), (du, g)]
        return sum(G[a, d]*(F[b, d].diff(coords[c])+F[c, d].diff(coords[b])
                            - F[b, c].diff(coords[d]))/2
                   for G, F in terms for d in D if G[a, d] != 0)

    @cache
    def val(a, b, c, order):
        return sy.sympify(gamma5(a, b, c, order)).xreplace(point)

    def ricci(a, b, order):
        out = sum((sy.diff(gamma5(j, a, b, order), coords[j])
                   - sy.diff(gamma5(j, a, j, order), coords[b])).xreplace(point)
                  for j in D)
        for i in range(order+1):
            for j in D:
                for l in D:
                    out += (val(l, j, l, i)*val(j, a, b, order-i)
                            - val(l, j, b, i)*val(j, a, l, order-i))
        return out

    rows = sy.zeros(5)
    for a, b in combinations_with_replacement(D, 2):
        zero(ricci(a, b, 0)+4*g[a, b].xreplace(point))
        rows[a, b] = rows[b, a] = ricci(a, b, 1)+4*h[a, b].xreplace(point)
    E = u.xreplace(point)*rows
    E -= sy.eye(5)*E.trace()/2
    E = E.applyfunc(sy.expand)
    density = -E[0, 0].coeff(y0)
    flux = E[1, 0].coeff(y0)
    momentum = E[0, 2].coeff(y1)
    radial = E[1, 1].coeff(y0)
    tilt = E[1, 2].coeff(y1)
    pressure = E[3, 3].coeff(y0)
    shear = (pressure-E[2, 2].coeff(y0))/k
    expected = y0*sy.diag(-density, radial, pressure-k*shear, pressure, pressure)
    expected[1, 0], expected[0, 1] = y0*flux, -y0*flux/f**2
    expected[1, 2], expected[2, 1] = y1*tilt, y1*tilt/(f*r*r)
    expected[0, 2], expected[2, 0] = y1*momentum, -y1*momentum*f/r**2
    for v in E-expected:
        zero(v)
    return tuple(map(sy.cancel, (density, flux, momentum, radial, tilt, pressure, shear)))


def check():
    density, flux, momentum, radial, tilt, pressure, shear = direct()
    fields = C+2*H
    zero(momentum-(fields.diff(T)-(r*f*B).diff(r)/(2*r))/f)
    zero(flux-f*(k*B/(2*r**2)+3*(C.diff(T)-H.diff(T)/f)/r-3*H.diff(T,r)))
    zero(shear+(A+C+H)/r**2)
    # Test the differential identities for generic metric amplitudes.
    zero(-density.diff(T)+flux.diff(r)+3*flux/r+k*f*momentum/r**2)
    zero(-flux.diff(T)/f**2+radial.diff(r)+r*(density+radial)/f
         +(3*radial-3*pressure+k*shear)/r-k*tilt/(f*r**2))
    zero(momentum.diff(T)+tilt.diff(r)+3*tilt/r+pressure+(2-k)*shear)
    print("Five-dimensional Einstein tensor, constraint projections and Bianchi identities passed")

    O, S, J, a, p, t = (sy.Function(q)(T, r) for q in ('O', 'S', 'J', 'a', 'p', 't'))
    U = (O.diff(r)-r*O/f-6*r**2*f*J-2*r**3*S/f)/(r*m)
    h = O/(6*r**3)+f*U/(2*r)
    c = (r*f*U).diff(r)/(2*r)+f*J-2*h
    fields = {A: -c-h-r**2*a, B: U.diff(T), C: c, H: h}

    def put(expr):
        return expr.xreplace(fields).doit()

    d = -S.diff(r)-3*S/r+k*f*J/r**2
    zero(put(density)-d)
    zero(put(flux)+S.diff(T))
    zero(put(momentum)-J.diff(T))
    zero(put(shear)-a)
    P = O.diff(T,2)-f*(f*O.diff(r,2)-(r+3/r)*O.diff(r)+(1-m/r**2)*O)
    source = (-2*r**3*f*S.diff(r)-6*r**2*f*(f**2*J).diff(r)+2*r*k*f**2*J
              -6*r**2*f*t-2*r**3*f*p+2*m*r**3*f*a)
    combo = sy.cancel(radial+3*tilt/r)
    zero(2*r**3*f*(put(combo)-p-3*t/r)+P-source)
    # Eliminate two remaining components of a conserved difference.
    b, v = (sy.Function(q)(T, r) for q in ('b', 'v'))
    u = -3*v/r
    radial_ward = u.diff(r)+r*u/f+3*(u-b)/r-k*v/(f*r**2)
    angular_ward = v.diff(r)+3*v/r+b
    zero(radial_ward+3*angular_ward/r+m*v/(f*r**2))
    print("Exact sourced reconstruction, general pressure, tilt and shear passed")

    # Vacuum normalization, scalar harmonic k, radial direction dx/dr = 1/f.
    vacuum = {S: sy.S.Zero, J: sy.S.Zero, a: sy.S.Zero}
    hv = h.xreplace(vacuum).doit()
    zero(hv-((2*m-6*r*r)*O+6*r*f*O.diff(r))/(12*r**3*m))
    zero(U.diff(T).xreplace(vacuum).doit()-(O.diff(T,r)-r*O.diff(T)/f)/(r*m))
    W = (O.diff(T,2)+f**2*O.diff(r,2))/(2*r*m)
    zero(2*f*c.xreplace(vacuum).doit()-W+f*hv+P/(2*r*m))
    phi = O/(m*r**sy.Rational(3,2))
    V = f*(k+sy.Rational(3,4)-r**2/4)/r**2
    zero((phi.diff(T,2)-f*(f*phi.diff(r)).diff(r)+V*phi)*m*r**sy.Rational(3,2)-P)
    # Fluid layers. Check the source divergence and vacuum collar flux.
    sheet = source.xreplace({t: r**2*S/(3*f), p: sy.S.Zero, a: sy.S.Zero})
    Q = 2*r*sy.sqrt(r)*S+6*sy.sqrt(r)*f**2*J
    R = sy.sqrt(r)*(3+r**2)*S+(2*k+3*f)*f**2*J/sy.sqrt(r)
    zero(sheet/(r*sy.sqrt(r))+f*Q.diff(r)-R)
    print("Vacuum normalization and divergence form of sheet source passed")


if __name__ == '__main__':
    check()
