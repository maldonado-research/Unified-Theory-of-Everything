"""Exact angular summation and signatures of the orbit pole coefficients."""
import sympy as sp
from kinetic import I, P, Q, X, Y, f, k, metric, orbit_amplitudes, r, s

ell, j, gap = sp.symbols("ell j gap", positive=True)


def division():
    """Use formal Hamiltonian entries to verify the division before averaging."""
    a, b, h, d, u, v, w, y, z = sp.symbols("a b h d u v w y z")
    N = z-s
    A, U = a/(2*r), u/(2*r)
    F, T = b+N*A, v-N*U
    J = -N*a/z
    L = (-4*F/f-z*h)/(z**2+4)
    R = (z*F-f*h)/(z**2+4)+J/(2*r)
    theta = (d+h/(2*r))/z+L/(2*r)
    raw = w*R+v*L+y*J+u*(-N*theta-2*a*N/(r**2*z))
    g2, g1, g0, e = terms((a, b, h, d), (u, v, w, y))
    assert sp.cancel(raw-(g2*z**2+g1*z+g0)/(z**2+4)+N*e/z) == 0
    assert sp.cancel(1/(z**2+4)-(1/(z-2*I)-1/(z+2*I))/(4*I)) == 0
    assert sp.cancel(z/(z**2+4)-(1/(z-2*I)+1/(z+2*I))/2) == 0


def terms(data, test):
    a, b, h, d = data
    u, v, w, y = test
    A, U = a/(2*r), u/(2*r)
    B, W = b-s*A, v+s*U
    return (w*A+U*h+4*A*U/f,
            w*B-W*h-4*(W*A-U*B)/f,
            -f*w*h-4*W*B/f,
            (y+w/(2*r))*a+u*(d+h/(2*r))+2*u*a/r**2)


def positive(poly, count, constant, *variables):
    p = sp.Poly(sp.cancel(poly), *variables, domain=sp.QQ)
    assert len(p.coeffs()) == count and p.TC() == constant
    assert all(c > 0 for c in p.coeffs())


def matrix(expr):
    out = sp.Matrix([expr]).jacobian([X, P]).T.jacobian([Y, Q]).applyfunc(sp.cancel)
    assert out == out.T
    assert sp.cancel(expr-(sp.Matrix([[X, P]])*out*sp.Matrix([Y, Q]))[0]) == 0
    return out


def signatures():
    data = orbit_amplitudes(metric(X, P, 1))
    test = orbit_amplitudes(metric(Y, Q, -1))
    g2, g1, g0, e = terms(data, test)
    D = sp.factor((g1+s*e)/s)
    assert D.subs(s, -s) == D
    # Interior matrix. k >= (j+2)(j+4), gap may vanish.
    M = matrix(D)
    sub = {s: I*j, k: (j+2)*(j+4)+gap}
    positive((3*f*M[1, 1]/r**2).subs(sub), 8, 46, r, j, gap)
    positive(sp.cancel(9*f**2*M.det()/r**2).subs(sub), 54, 700, r, j, gap)

    # At j=ell, test the negative of the coefficient in -f*(ell+1)*kinetic.
    sub = {s: I*ell, k: ell*(ell+2)}
    M = matrix(sp.factor((-2*s**2*D+s*g1-ell*(g0-4*g2)/2).subs(sub)))
    positive(18*f*M[1, 1]/ell, 11, 36, r, ell)
    positive(27*f**2*M.det()/(4*ell**5*(ell-1)**2), 15, 36, r, ell)

    # At j=ell+2 the coefficient is an outer product.
    sub = {s: I*(ell+2), k: ell*(ell+2)}
    edge = (-s*g1-(ell+2)*(g0-4*g2)/2).subs(sub)
    slope = (2*ell+3-r**2)/(2*r)
    expected = ell**2*(ell-1)**2*(ell+2)/(18*f)*(P-slope*X)*(Q-slope*Y)
    assert sp.cancel(edge-expected) == 0
    V = f*(ell*(ell+2)+sp.Rational(3, 4)-r**2/4)/r**2
    assert sp.cancel(f*sp.diff(slope, r)+slope**2-V+(ell+2)**2) == 0


if __name__ == "__main__":
    division()
    signatures()
    print("Orbit sum, definite interior and degree poles, rank-one upper pole and mode passed.")
