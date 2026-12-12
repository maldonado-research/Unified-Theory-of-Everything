"""Compressional sign, conservation, harmonic correction and flat-wall tests."""
import sympy as sp


def zero(value):
    if sp.simplify(value) != 0:
        raise ArithmeticError(value)


def check():
    C, G, b, r, u, t, d, M, gp = sp.symbols('C G b r u theta d M gp')
    T, L, Z = G-b*C, -G-b*C, b*u+t*C
    F, p = -(1+b*b)*u+t*L, r/3-t*C*C+T*u
    dr = Z*Z+u*u-4*t*r/3
    zero(dr+t*(r+p)+u*F)
    zero(p.diff(t)+C*C)
    B = 4*r/9-2*C*Z/3-(u*gp+t*C)*d+M*u/4
    zero(T*L+dr.diff(t)/3+(-u*gp-t*C)*(-d)-u*M/4-(T*L-B))
    s, H, v, w, lag = sp.symbols('s H v w lag')
    rhs = -5*H+s*(2*H+v-2*w)+lag*(sp.exp(s)-1)
    zero(sp.integrate(rhs,(s,0,1))-v-(-4*H-v/2-w+lag*(sp.E-2)))
    # Sphere kernel scaling and the off-support sign in three dimensions.
    coords = sp.symbols('x y z')
    tau = sp.Symbol('tau', positive=True)
    dist2 = sum(x*x for x in coords)
    gauss = sp.exp(-dist2/(4*tau))/(4*sp.pi*tau)**sp.Rational(3,2)
    lap = sum(gauss.diff(x,2) for x in coords)
    zero(lap-gauss*(dist2-6*tau)/(4*tau**2))
    zero(lap-gauss.diff(tau))
    # Flat compressed transfer. Use a positive imaginary wave number i*k.
    k, B0, K, nu = sp.symbols('k B K nu', positive=True)
    pole = (nu*k*k+sp.sqrt(nu**2*k**4+4*K*B0*k*k))/(2*K)
    zero(K*pole**2-nu*k*k*pole-B0*k*k)
    zero(sp.limit(pole/k**2, k, sp.oo)-nu/K)
    for sign in (-1,1):
        z = (7+sign*sp.sqrt(37))/6
        zero((sp.Rational(1,3)-z)*(1-z)-z)
    print("PASS  Material energy, compression, first correction, heat kernel and two flat limits")


if __name__ == '__main__':
    check()
