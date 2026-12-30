"""Exact checks for circular probe motion and the scalar impulse, see STABILITY.md."""
from math import comb

from sympy import (
    Function, Matrix, Poly, Rational, chebyshevu, cos, diff, eye, factor, sin,
    sqrt, symbols,
)


def zero(expr):
    remainder = factor(expr)
    if remainder != 0:
        raise AssertionError(remainder)


def static_orbits():
    r, j = symbols("r j", positive=True)
    p = symbols("p", real=True)
    mass, slope, clock = symbols("M Mprime exp_minus_beta")
    N = Function("N")(r)
    f = 1+r**2
    F = f-mass/r**2
    nu = (r+mass/r**3)/F

    def along(expr):
        return (diff(expr, r) + slope*diff(expr, mass)
                + clock*slope/(2*r**2*F)*diff(expr, clock))

    circ = (r**4+mass)/(1-2*mass/r**2)
    w = r*nu
    zero(circ/(r**2+circ)-w)
    zero(along(F)/(2*F)+along(clock)/clock-nu)
    # Derivative jets at a fixed phase point, with N'/N set by the
    # static equations. Use H^2 for the radial derivatives since H_r=0.
    U = N**2*(1+F*p**2+j**2/r**2)

    def at_orbit(expr):
        val = expr.subs({p: 0, N.diff(r, 2): N*(along(nu)+nu**2),
                         N.diff(r): N*nu})
        return factor(val.subs({N: clock*sqrt(F), j**2: circ}))

    zero(at_orbit(U.diff(r)))
    zero(at_orbit(U.diff(p)))
    zero(at_orbit(U.diff(p, 2)-2*N**2*F))
    kappa2 = at_orbit(U.diff(p, 2)*U.diff(r, 2)/(4*U))
    zero(kappa2-clock**2*(4*(1-3*mass/r**2-mass**2/r**6)
                          +(1+2*r**2)*slope/r**3))
    omega2 = at_orbit(U.diff(j)**2/(4*U))
    zero(omega2-clock**2*(1+mass/r**4))
    zero(along(omega2)-clock**2*((1+2*r**2)*slope/(F*r**4)-4*mass/r**5))
    # First-order splitting along M=q*P, beta=q*integral+O(q^2).
    q, profile, integral = symbols("q profile integral")
    perturbed = omega2.subs({mass: q*profile, clock: 1-q*integral})
    zero(perturbed.diff(q).subs(q, 0)/2-(profile/(2*r**4)-integral))
    zero(at_orbit(U.diff(r, j)/U.diff(j))-2*(nu-1/r))
    zero(at_orbit(U.diff(j, 2)/2-U.diff(j)**2/(4*U)
                  -N**2/(r**2*(1+j**2/r**2))))
    # d = -H_rj/H_rr, G = H_jj - H_rj^2/H_rr.
    zero(at_orbit(-U.diff(r, j)*along(circ)/(2*j))-at_orbit(U.diff(r, 2)))
    zero(at_orbit((U.diff(j, 2)/2-U.diff(j)**2/(4*U)
                   -U.diff(r, j)**2/(2*U.diff(r, 2))) * U.diff(j)
                  * along(circ)/(2*j*U))-along(omega2))
    # Stable and unstable examples in an exterior vacuum collar.
    for m, sign in [(1, 1), (9, -1)]:
        value = kappa2.subs({mass: m, slope: 0, clock: 1, r: Rational(469, 100)})
        if sign*value <= 0:
            raise AssertionError(value)


def propagator():
    D, K, omega, t = symbols("D K Omega t", positive=True)
    B, L, hp, hr, hj, hn = symbols("B L hp hr hj hn")
    d, G = -B/K, L-B**2/K
    # Order (r, p, theta, j). Direct Hessian flow and canonical shear.
    J = Matrix([[0, 1], [-1, 0]])
    form = Matrix.diag(J, J)
    hessian = Matrix([[K, 0, 0, B], [0, D, 0, 0],
                      [0, 0, 0, 0], [B, 0, 0, L]])
    shear = eye(4)
    shear[0, 3] = shear[2, 1] = -d
    if shear.T*form*shear != form:
        raise AssertionError("noncanonical")
    source = Matrix([hp, -hr, hj, -hn])
    if shear*source != Matrix([hp+d*hn, -hr, hj+d*hr, -hn]):
        raise AssertionError("force")
    k = sqrt(D*K)
    R = Matrix([[cos(k*t), D*sin(k*t)/k], [-K*sin(k*t)/k, cos(k*t)]])
    angular = Matrix([[1, G*t], [0, 1]])
    normal = eye(2)*cos(omega*t)+J*sin(omega*t)
    prop = Matrix.diag(R, angular, normal)
    generator = Matrix.diag(shear*form*hessian*shear.inv(), omega*J)
    if prop.subs(t, 0) != eye(6):
        raise AssertionError("impulse")
    for term in prop.diff(t)-generator*prop:
        zero(term)


def probe_force():
    r, j = symbols("r j", positive=True)
    p = symbols("p", real=True)
    A, B, C, H = [Function(x)(r) for x in "ABCH"]
    f = 1+r**2
    energy = sqrt(f*(1+f*p**2+j**2/r**2))
    dotT, dotr, speed = energy/f, f*p, j/r  # proper time velocities
    h = -(-2*f*A*dotT**2+2*B*dotT*dotr+2*C*dotr**2/f+2*H*speed**2)/(2*dotT)
    checks = [(energy, f), (energy.diff(r), 0), (energy.diff(j), 1),
              (energy.diff(p, 2), f), (energy.diff(r, 2), 4/f),
              (energy.diff(r, j), -2/(r*f)), (energy.diff(j, 2), 1/(r**2*f)),
              (h, f*A-r**2*H), (h.diff(p), -f*B),
              (h.diff(r), f*A.diff(r)-r**2*H.diff(r)+2*r*H/f),
              (h.diff(j), A-(2-r**2/f)*H)]
    for expr, target in checks:
        zero((expr-target).subs({p: 0, j: r**2}))


def scalar_means():
    x, a, b = symbols("x a b")
    # Points rotated independently into a common normal e.
    dot = x*cos(a)*cos(b)+sin(a)*sin(b)
    kernel = Function("P")
    zero(kernel(dot).diff(a, b).subs({a: 0, b: 0}).doit()-kernel(x).diff(x))
    for ell in [*range(13), 25, 48, 101]:
        k = ell*(ell+2)
        P = Poly(chebyshevu(ell, x)/(ell+1), x)
        if not ((1-x**2)*P.diff().diff()-3*x*P.diff()+k*P).is_zero:
            raise AssertionError(ell)
        zero(P.eval(1)-1)
        zero(3*P.diff().eval(1)-k)
        # Compare Laurent coefficients after x=(z+z^-1)/2 via binomials.
        coeff = [0]*(2*ell+1)
        for (degree,), c in P.terms():
            for i in range(degree+1):
                coeff[ell+degree-2*i] += c*comb(degree, i)/2**degree
        for i, c in enumerate(coeff):
            zero(c - (1-i%2)*Rational(1, ell+1))


if __name__ == "__main__":
    static_orbits()
    propagator()
    probe_force()
    scalar_means()
    print("Circular orbits, shear, impulse, scalar means and transverse average passed.")
