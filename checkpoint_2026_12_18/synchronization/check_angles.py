"""Independent finite checks of the angular identities and bounds in ANGLES.md."""

from fractions import Fraction as Q
from math import pi, prod, sin

import numpy as np


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def target(n, b, d):
    x = n*n - 1
    return (b + d*x) / (x*(x-3))


def newton(nodes, values):
    coeff = list(values)
    for order in range(1, len(nodes)):
        for j in range(len(nodes)-1, order-1, -1):
            coeff[j] = (coeff[j]-coeff[j-1])/(nodes[j]-nodes[j-order])
    return coeff


def evaluate(nodes, coeff, x):
    value = coeff[-1]
    for i in range(len(coeff)-2, -1, -1):
        value = value*(x-nodes[i]) + coeff[i]
    return value


def check_interpolation(ns, b, d):
    xs = [n*n-1 for n in ns]
    sigma = [target(n, b, d) for n in ns]
    weights = [Q(1, prod(x-y for y in xs if x != y)) for x in xs]
    leading = (-1)**(len(xs)-1) * (
        (d+b/3)/prod(x-3 for x in xs) - (b/3)/prod(xs)
    )
    coeff = newton(xs, sigma)
    require(leading == coeff[-1] != 0, "highest divided difference")
    require(all(evaluate(xs, coeff, x) == s for x, s in zip(xs, sigma)),
            "exact band recovery")
    require(b > 0 and b + 3*d > 0, "coprime seed factors")
    for x, s in zip(xs, sigma):
        seed = Q(7-x, x+4)
        marker = x*(x-3)*seed
        require(-s*marker == (-b-d*x)*seed, "signed common seed")
        require(s == (d+b/3)/(x-3)-(b/3)/x, "partial fraction")
    if len(ns) == 1:
        return
    scale = leading / sum(abs(w)*s for w, s in zip(weights, sigma))
    fitted = [s*(1-scale*(1 if w > 0 else -1)) for w, s in zip(weights, sigma)]
    shorter = newton(xs, fitted)
    require(shorter[-1] == 0 and 0 < abs(scale) < 1, "order reduction")
    errors = [1-evaluate(xs, shorter[:-1], x)/s for x, s in zip(xs, sigma)]
    require(all(abs(err) == abs(scale) for err in errors), "alternating errors")
    constant = 2*sigma[0]*sigma[-1]/(sigma[0]+sigma[-1])
    worst = max(abs(1-constant/s) for s in sigma)
    require(worst == (sigma[0]-sigma[-1])/(sigma[0]+sigma[-1]), "constant fit")
    if ns == list(range(3, 50)):
        require(2*(len(coeff)-1) == 92 and worst > Q(2392, 2402), "2 to 48 band")


def check_wave(b, d):
    # Direct quadrature of the local histories, without using their multipliers.
    nodes, weights = np.polynomial.legendre.leggauss(192)
    t = (nodes+1)/2
    s = pi*t
    full = (1-t)*((b/3)*np.sin(s) - (d+b/3)*np.sin(2*s)/2)
    for n in (3, 4, 7, 15, 21, 49, 72):
        value = (pi/2)*np.dot(weights, full*np.cos(n*s))
        require(abs(value/target(n, b, d)-1) < 1e-9, "full wave integral")
        for r in (0.00272, 0.1, 1/3):
            observed = d*r*r/4*np.dot(weights, (1-t)**2*np.cos(n*r*t))
            expected = d*(1-sin(n*r)/(n*r))/(n*n)
            require(abs(observed/expected-1) < 1e-9, "finite wave integral")
            require(abs(1-observed/target(n, b, d)) <= 1-19*r*r/(24*(1+b/(8*d))),
                    "local construction bound")
    # Check the radial averaging identity and the circle pullback at sample angles.
    for theta in (0.00272, 0.2, 2.8):
        for n in (1, 2, 3, 5, 49):
            radial = sin(n*theta)/(n*sin(theta))
            integral = theta/sin(theta)*np.dot(weights, np.cos(n*theta*nodes))/2
            require(abs(radial-integral) < 1e-12, "zonal pullback")


def check_constants():
    r = Q(272, 100000)
    # Conservative rational lower bound for pi gives an upper bound on C.
    cap = 36*r*r/(Q(314159, 100000)-5*r**3)
    require((1-cap)/(1+cap) > Q(99983, 100000), "reach example")
    for n in range(3, 500):
        require(Q(5, n*n-4) <= Q(9, n*n), "tail majorant")
    require(Q(2392, 2402) > Q(9958, 10000), "constant example")
    # Check that the two resonances obstruct an exact compact kernel.
    for n in (1, 2):
        require((n*n-1)*(n*n-4) == 0 and 1 + 2*(n*n-1) != 0, "resonance")


def check_identity():
    """Exact angular identities, including both shell terms and the time rank."""
    import sympy as s
    x, r, m, beta, H, hm = s.symbols("x r m beta H hm")
    f = 1+r**2-x
    eta = 12*x/(m+6*x)
    W = f*eta/r
    B = -(m+s.Rational(15,4))/r+13*x/(4*r)-r/4
    numerator = ((2160*x*x-432*m*x-4*m*m)*r*r+1296*x**3
                 +(624*m-144)*x*x+36*(m-12)*m*x+16*m**3+60*m*m)
    potential = numerator/(16*r*r*(m+6*x)**2)
    primitive = 2*W+B
    derivative = primitive.diff(r)-2*x/r*primitive.diff(x)
    require(s.cancel(potential-derivative) == 0, "vacuum potential derivative")
    require(s.cancel(potential-derivative+W.diff(x)) != 0, "lost angular denominator")
    for sign in (1, -1):
        # The two orientations use b_normal = -beta (wall), +beta_o (dust).
        normal = sign*beta
        shift = (normal**2-H**2)/(normal+H)
        require(s.cancel(shift*eta-(normal-H)*eta) == 0, "oriented endpoint")

    S, Sp, I, J, l, z, gamma = s.symbols("S Sp I J l z gamma")
    u1p = -3*H*I-(gamma+4*H)*z*S-gamma*z*z*Sp
    u1 = (H-gamma)*J+(gamma-4*H)*z*I-gamma*z*z*S
    s1 = l*((gamma-4*H)*z*S-gamma*z*z*Sp-(gamma-H)*I)
    psi1 = l*((3*gamma-4*H)*z*I+(5*H-4*gamma)*J-gamma*z*z*S)
    for val, der in ((u1, u1p), (psi1, s1)):
        actual = val.diff(z) + val.diff(I)*S + val.diff(S)*Sp + val.diff(J)*I
        require(s.expand(actual-der) == 0, "primitive at fixed l")
    j, jp = -l*I*I/3, -2*l*I*S/3
    M, Mp = -2*j, -2*jp
    jp1 = -4*H*j-2*(u1*l*S+I*s1)/3
    Mp1 = jp1+S*psi1+I*s1+u1p*l*I+u1*l*S
    T1p = -3*beta*jp1-9*H*hm*(j+z*jp)-3*beta*(Mp1+2*H*(M+z*Mp))/2
    sw = 2*I-4*z*S/3
    psiw = (10*J-4*z*I)/3
    adjust = (2*beta-beta/2)*I*sw-3*beta*S*psiw/2
    c = 3*beta+l*(3*H*hm-(2*H+3*gamma/2)*beta)
    reduced = (c*I*I+beta*(-5+3*l*(3*gamma-4*H)/2)*S*J
               +2*H*l*(3*hm-2*beta)*z*I*S)
    require(s.expand(adjust+T1p-reduced) == 0, "constant at the shifted origin")

    # Integrate the actual order-four rounded ramp polynomial near its onset.
    v = s.Symbol("v")
    t = -1+42*z*v
    y = s.Rational(21,20)*z*(1-v)
    integrand = s.Poly(42*z*(1-t*t)**4*y*y*(3-2*y), z, v)
    onset = s.Poly(sum(k*z**i/(j+1) for (i, j), k in integrand.terms()), z)
    require(all(onset.nth(i) == 0 for i in range(7)), "rounded order")
    e, g = onset.nth(8)/onset.nth(7), onset.nth(9)/onset.nth(7)
    require((e, g) == (-s.Rational(4221,80), s.Rational(4459,4)), "rounded shape")
    for power, e1, e2, formula in (
        (7, e, g, e*(55*e**2-81*g)/1847577600),
        (2, -s.Rational(2,3), 0, -s.Rational(2,3)**3*15/518400),
    ):
        gate = z**power*(1+e1*z+e2*z*z)
        first = s.integrate(gate, z)
        second = s.integrate(first, z)
        rows = [[s.expand(term).coeff(z, k+2*power+2) for k in range(3)]
                for term in (first**2, gate*second, z*gate*first)]
        require(s.Matrix(rows).det() == formula != 0, "three time profiles")


def check_diagonal():
    """Compare to the launch code with unsimplified propagation contributions."""
    from next_order import MU, PATH, propagation
    from predict import experiment, coefficients, launch

    with experiment(ell=2, n=200) as (r, _):
        a, H = r.init[:2]
        R, r0 = r.R[0], np.tan(-r.Ui[0])
        beta = coefficients(r)[2]
        uw, ui, sd = 1/(a*(H-beta)), r.dui[0], r.ds[0]
        require(r0 < R < a and H < 0, "orientation on benchmark")
        for ell in (2, 3, 8, 20, 48):
            k2 = ell*(ell+2)
            r.m = k2-3  # Angular parameter only. Keep the same background.
            exterior, dust, core, _ = propagation(r)
            eta = 12*MU/(r.m*a*a+6*MU)
            raw = exterior+dust+core-(0.5-eta)*beta+(2+eta)*H

            def B(rad, mass):
                return -(k2+0.75)/rad+13*mass/(4*rad**3)-rad/4

            local = (2*H-beta/2+5*sd*PATH['m']/(2*R**3)
                     +uw*(B(a, MU)-B(R, MU))/2+ui*(B(R, 0)-B(r0, 0))/2)
            require(abs(raw-local) < 1e-10, "launch geometric coefficient")
            require(abs(raw-local-eta*(beta+H)) > 1e-5, "omitted endpoint")


        # One background for four angular parameters. Hold out degree 12.
        lambdas = [ell*(ell+2) for ell in (2, 20, 48, 12)]
        traces = []
        for k2 in lambdas:
            r.m = k2-3
            traces.append(launch(r, 'local')[0])
        subset = np.array(traces[:3])
        subset /= np.max(abs(subset), axis=1, keepdims=True)
        for step, reference in ((4, 1.76201e-7), (2, 1.75635e-7), (1, 1.75236e-7)):
            values = np.linalg.svd(subset[:, ::step], compute_uv=False)
            require(abs(values[2]/values[0]-reference) < 2e-11, "material third shape")
        x = lambdas[-1]
        fit = np.zeros_like(traces[-1])
        for k, pulse in zip(lambdas[:3], traces[:3]):
            w = prod((x-y)/(k-y) for y in lambdas[:3] if y != k)
            fit += w*k*(k-3)*pulse/(x*(x-3))
        relative = np.max(abs(fit-traces[-1]))/np.max(abs(traces[-1]))
        require(relative < 1e-11, "material held-out angular profile")


if __name__ == "__main__":
    check_identity()
    check_diagonal()
    check_constants()
    for b, d in ((Q(1), Q(1)), (Q(1013, 1000), Q(3, 5)), (Q(9), Q(1, 37))):
        for ns in ([3], [3, 12], [3, 7, 21, 95], list(range(3, 50))):
            check_interpolation(ns, b, d)
        check_wave(float(b), float(d))
    print("Angular seed, both endpoints, rank three, interpolation through degree 48 and wave bounds checked")
