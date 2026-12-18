"""Check a second scalar gauge, trace reversal and the narrow pulse bound."""

import numpy as np
import sympy as sy
from scipy.special import betainc, beta
from numpy.polynomial.legendre import leggauss


def check(condition, description):
    if not condition:
        raise AssertionError(description)


def algebra():
    r, k = sy.symbols("r k", positive=True)
    f = 1+r**2
    N = sy.sqrt(f)
    u, w, U, C, A = sy.symbols("u w U C A")
    dr_u, dr_w = sy.symbols("u_r w_r")
    # Covariant components uY, w grad Y. Use dx = f dr, and
    # Gamma^x_xx = r, Gamma^x_AB = -r sigma_AB, Gamma^A_xB = f/r delta^A_B.
    radial = -2*k*U/3 + (f*dr_u-r*u)/f
    shell = u/r-k*w/(3*r**2)
    mixed = -N*U+(f*dr_w+u-2*f*w/r)/(2*N*r)
    hess = U+w/r**2
    trace = C+3*A
    expected = 9*A**2+3*(C+2*A)**2
    check(sy.expand((C-trace)**2+3*(A-trace)**2-expected) == 0, "trace reversal")
    check(sy.expand(expected-(C**2+3*A**2)-2*trace**2) == 0, "positive norm")
    check(sy.expand(k*(k-2)-k**2/3-2*k*(k-3)/3) == 0, "Bochner")
    # Encode the radial mismatch C, allowing a nonzero derivative of the cutoff.
    rule = {w: 3*r*u/k, dr_w: 3*(r*dr_u+u)/k}
    velocity = {dr_u: r*u/f+2*k*U/3+C}
    solution = [C, 0, (k-3)*u/(2*k*N*r)+3*N*C/(2*k), U+3*u/(k*r)]
    for expr, target in zip((radial, shell, mixed, hess), solution):
        check(sy.simplify(expr.subs(rule).subs(velocity)-target) == 0, "second gauge")
    check(sy.simplify(mixed.subs(rule).subs({dr_u: r*u/f+2*k*U/(3*f)})
                      -solution[2].subs(C, 0)) != 0, "missing radial factor")
    chi, J = sy.Function("chi")(r), sy.Function("J")(r)
    profile = N*chi*J
    value = radial.subs({dr_u: profile.diff(r), u: profile}).subs(J.diff(r), 2*k*U/(3*N))
    check(sy.simplify(value-N*J*chi.diff(r)-(chi-1)*2*k*U/3) == 0, "primitive")
    # Recover a first-order system from the measured radial and mixed entries.
    M = sy.Symbol("M")
    solved = sy.solve((radial-C, mixed-M), (dr_u, dr_w))
    check(sy.simplify(solved[dr_u]-r*u/f-C-2*k*U/3) == 0, "control of u")
    check(sy.simplify(solved[dr_w]-2*w/r+u/f-2*r*(M+N*U)/N) == 0, "control of w")
    # Peak-one degree two. Radial and angular Hessian eigenvalues differ by
    # (1-z^2)Y_zz on the sphere, the latter eigenvalue with multiplicity two.
    z = sy.Symbol("z")
    Y = (4*z**2-1)/3
    X = 1-z**2
    check(sy.simplify(X*Y.diff(z)**2-64*X*(1-X)/9) == 0, "zonal gradient")
    check(sy.simplify(sy.Rational(2,3)*(X*Y.diff(z, 2))**2-128*X**2/27) == 0,
          "zonal Hessian")


def example(width, n):
    """Cost inside 3.5 < r < 4.5, compact degree-two test case."""
    k = 8
    nodes, weights = leggauss(n)

    def integrate(fun, a, b):
        half = (np.asarray(b)-a)/2
        return half*(fun(a+half[..., None]*(1+nodes)) @ weights)

    def pulse(r):
        return np.maximum(0., 1-((r-4)/width)**2)**8

    def integrand(r):
        U = pulse(r)/(2*r**1.5)
        return 2*k*U/(3*np.sqrt(1+r*r))

    def density(r):
        f, N = 1+r*r, np.sqrt(1+r*r)
        J = integrate(integrand, 4-width, np.minimum(r, 4+width))
        t = np.clip((r-4.25)/0.20, 0., 1.)
        # Smoothstep derivative proportional to [t(1-t)]^8.
        chi = betainc(9, 9, 1-t)
        dchi = -(t*(1-t))**8/(0.20*beta(9, 9))
        u = N*chi*J
        C = N*dchi*J
        B = pulse(r)/(2*r**1.5)+3*u/(k*r)
        M = (k-3)*u/(2*k*N*r)+3*N*C/(2*k)
        # Maximize the exact quadratic over X = sin^2(theta).
        c0 = 3*C*C
        c1 = -8*C*C+128*M*M/9
        c2 = 16*C*C/3+128*B*B/27-128*M*M/9
        q = np.maximum(c0, c0+c1+c2)
        x = np.clip(-c1/(2*np.where(c2 < 0, c2, -1)), 0., 1.)
        q = np.maximum(q, c0+x*(c1+c2*x))
        return q*r**3/f**2

    cost = sum(integrate(density, lo, hi) for lo, hi in
               ((4-width, 4+width), (4+width, 4.25), (4.25, 4.45)))
    limit = (128/27)/4*integrate(lambda r: pulse(r)**2/(1+r*r)**2, 4-width, 4+width)
    return cost, limit


if __name__ == "__main__":
    algebra()
    for width in (0.01, 0.005, 0.0025, 0.00125):
        coarse = np.array(example(width, 48))
        fine = np.array(example(width, 96))
        check(max(abs(coarse/fine-1)) < 1e-6, "quadrature convergence")
        cost, limit = fine
        remainder = (cost-limit)/width**2
        check(0.37567 < remainder < 0.37570, "collar and pulse correction")
        print(f"{width:.5g}  {cost:.8g}  {limit:.8g}  {remainder:.8g}")
    print("Narrow pulse gauge, angular shear, radial identities and four quadratures checked")
