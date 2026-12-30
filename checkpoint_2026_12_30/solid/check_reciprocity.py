"""Exact weak Einstein source, independently evaluated from mixed momentum moments."""
import sympy as sp
from functools import cache

r, k, s = sp.symbols('r k s', positive=True)
f, m = 1+r**2, k-3
V = f/r**2*(k+sp.Rational(3, 4)-r**2/4)


def weights(y, q):
    """Coefficients of S, J, p_r, t for vacuum test data (y, y_x)."""
    return (
        sp.sqrt(r)*(2*r*(2+3*r**2)*q+(2*r**2*s**2+3*r**4+13*r**2+6)*y)/(2*m*f**2),
        (6*r*f*q+(k*(2+3*r**2)+3*f**2+3*r**2*s**2)*y)/(m*sp.sqrt(r)),
        -r*sp.sqrt(r)*(2*r*q+(r**2+3)*y)/(2*m*f),
        -sp.sqrt(r)*(6*r*q+(2*k+3*f)*y)/(2*m*f),
    )


@cache
def local_functions():
    x, p, y, q = sp.symbols('X P Y Q')

    def radial(u, field=x, slope=p):
        return sp.diff(u, r)+(sp.diff(u, field)*slope+sp.diff(u, slope)*(s**2+V)*field)/f

    # Independent direct vacuum formulas from SCALAR, with unscaled metric.
    omega = m*r*sp.sqrt(r)*x
    b = 1/(2*r*m)
    H = b*((m/(3*r**2)-1)*omega+f*radial(omega)/r)
    A = -b*((s**2/f+2*m/(3*r**2)-1)*omega+(r+2/r)*radial(omega))
    B = 2*b*s*(radial(omega)-r*omega/f)
    ds, dj, _, dt = weights(y, q)
    return (x, p, y, q), (A, B, H, radial(A), radial(H), ds, dj, dt, radial(dj/r**3, y, q))


def moment_shell(ell, radius, frequency, field, slope, test, test_slope):
    """Stream-minus-soft coefficient per dM. Arguments in shell order."""
    args, formulas = local_functions()
    K = sp.Integer(ell*(ell+2))
    R, S = map(sp.sympify, (radius, frequency))
    F = 1+R**2
    sub = {r:R, s:S, k:K, **dict(zip(args, map(sp.sympify, (field, slope, test, test_slope))))}
    A, B, H, dA, dH, ds, dj, dt, gradient = [v.xreplace(sub) for v in formulas]
    # Circular canonical Hamiltonian perturbation and partials at fixed momenta.
    h = F*A-R**2*H
    hr = F*dA-R**2*dH+2*R*H/F
    hj = A-(2-R**2/F)*H
    stream = 0
    for n in range(-ell, ell+1, 2):
        N = sp.I*n
        z = S+N
        j = -N*h/z
        xi = (2*j/R-F*hr-F*z*B)/(z**2+4)
        theta = (-2*xi/(R*F)+j/(R**2*F)+hj)/z
        perp = -2*h*N/(R**2*z)
        radial_flux = z*xi/S
        tilt = -R**2*N*z*xi/(F*K)
        angular = (-N*j+R**2*N**2*theta+R**2*S*perp)/(F*K*S)
        edge = -R**5*N*xi/(F*K*S)
        stream += sp.expand_complex(ds*radial_flux+dt*tilt+dj*angular+gradient*edge)
    # Original layer displacement equations (2) in SCALAR with zero slope.
    w = R**2/(3*F)
    u, v = sp.symbols('xi eta')
    Z = -3*H-3*u/R+K*v
    radial = (S**2*u+F*S*B+(2-K/3)*u)/F**2+(1+w)*R/F*Z+dA-3*w*dH
    angular = R**2/F*S**2*v+A+R/F*u
    soft = sp.solve([radial, angular], [u, v], dict=True)[0]
    layer = (ds+w*dt)*soft[u]+dj*(1+w)*R**2/F*soft[v]
    return sp.cancel(3/(2*R**3)*(stream/(ell+1)-layer))


def source_identity():
    """Eliminate the density and angular stresses by conservation, then integrate by parts."""
    y = sp.Function("y")(r)
    S, J, g, t = fields = [sp.Function(u)(r) for u in ("S", "J", "p_r", "t")]

    def dr(u):
        return sp.diff(u, r)

    d = -dr(S)-3*S/r+k*f*J/r**2
    trace = r*s**2*S/f**2+r*dr(g)+r**2*(d+g)/f+3*g-k*t/(f*r)
    a = (trace+3*s**2*J+3*dr(t)+9*t/r)/(2*m)
    src = (-2*r**3*f*dr(S)-6*r**2*f*dr(f**2*J)+2*r*k*f**2*J
           -6*r**2*f*t-2*r**3*f*g+2*m*r**3*f*a)
    master = y*src/(f*m*r*sp.sqrt(r))
    omega = m*r*sp.sqrt(r)*y
    U = (dr(omega)-r*omega/f)/(r*m)
    H = omega/(6*r**3)+f*U/(2*r)
    C = dr(r*f*U)/(2*r)-2*H
    A = -C-H
    pairing = r**3*(-A*d-s**2*U*S/f+C*g+H*trace)
    second = ((s**2+V)*y-f*2*r*dr(y))/f**2
    for field, expected in zip(fields, weights(y, f*dr(y))):
        for density in (master, 6*pairing/(k*m)):
            coefficient = sp.diff(density, field)-dr(sp.diff(density, dr(field)))
            reduced = coefficient.subs(dr(dr(dr(y))), dr(second)).subs(dr(dr(y)), second)
            assert sp.factor(sp.together(reduced-expected)) == 0, field


def contact_identity():
    """Mixed metric derivative at fixed phase coordinates or fluid labels."""
    A, B, C, H, v = sp.symbols("A B C H v")  # v = speed squared
    stream = -sp.sqrt((1+2*A+B**2/(1+2*C))*(1-v+v/(1+2*H)))
    sheet = -sp.sqrt(1+2*A)*(1+v/3-v*(1+2*H)**sp.Rational(3, 2)/3)
    fields = (A, B, C, H)
    hessian = sp.hessian(stream-sheet, fields).subs(dict.fromkeys(fields, 0))
    assert sp.simplify(hessian-sp.diag(0, -1, 0, -v*(5-v))) == sp.zeros(4)


def compare():
    from kinetic import shell

    count = 0
    for ell, radius, frequency in ((2, 1, 5), (3, 2, 9), (4, 1, 7), (20, sp.Rational(117, 25), 25)):
        for x, p in ((1, 0), (0, 1)):
            for y, q in ((1, 0), (0, 1)):
                data = (ell, radius, frequency, x, p, y, q)
                direct = moment_shell(*data)
                assert sp.cancel(direct-shell(*data)) == 0, data
                count += 1
    print(f"All four weak Einstein weights, contact Hessian and {count} exact shell comparisons passed.")


if __name__ == '__main__':
    source_identity()
    contact_identity()
    compare()
