"""Exact polynomial tests of the tangential range and weighted stability identity."""
from fractions import Fraction
from math import comb, factorial, prod

import sympy as sp

y, s, x = sp.symbols('y s x', positive=True)
half = sp.Rational(1, 2)


def integral(coeffs, shift):
    """Integral of y^shift times the input polynomial on [0,1]."""
    return sum(c/(j+shift+1) for j,c in enumerate(coeffs))


def norm(coeffs, shift):
    """Squared norm of a real polynomial with weight y^shift."""
    return sum(c*integral(coeffs, shift+j) for j,c in enumerate(coeffs))


def derivative(coeffs, n):
    return [c*(factorial(j)//factorial(j-n)) for j,c in enumerate(coeffs) if j >= n]


def test(n):
    K = prod(j-half for j in range(1, n+1))
    assert K == sp.factorial2(2*n-1)/2**n
    # In U_j = x^(-j+3/2) M_j, the x equation loses its zeroth-order term.
    radial = x**(n-3*half)*sp.Function('U')(x)
    projected = ((2*n-3)*radial-2*x*radial.diff(x))/(2*n-1)
    assert sp.simplify(projected/x**(n-1-3*half) +
                       2*x**2*sp.Function('U')(x).diff(x)/(2*n-1)) == 0
    assert (2*n-1)*half * (4*K/(2*n-1)) == 2*K

    # Independently apply the angular operator to the off-curve integrand.
    kernel = (y-s)**n
    for i in range(1, n+1):
        kernel = sp.expand(y*kernel.diff(y)+i*kernel)
    assert sp.expand(kernel - factorial(n)*s**n*sp.legendre(n, 2*y/s-1)) == 0
    poly = sp.Poly(kernel, y, s)
    tangential = [int(poly.coeff_monomial(y**j*s**(n-j))) for j in range(n+1)]

    # Reproducing kernel for endpoint evaluation on shifted Legendre polynomials.
    kernel = sum((2*j+1)*sp.legendre(j, 2*y-1) for j in range(n))
    weights = [Fraction(int(w)) for w in reversed(sp.Poly(kernel, y).all_coeffs())]
    assert norm(weights, 0) == n**2
    assert all(integral(weights, j) == 1 for j in range(n))
    if n == 2:
        assert weights == [-2,6]
        def primitive(z):
            return weights[0]*z + weights[1]*z**2/2
        assert primitive(1) - 2*primitive(-weights[0]/weights[1]) == Fraction(5,3)

    # Upper support endpoint 1, with a high but finite order zero.
    for a, b in [(1,0), (0,1), (1,-2)]:
        h = list(reversed(sp.Poly((1-s)**(2*n+6)*(a+b*s),s).all_coeffs()))
        h = [Fraction(int(w)) for w in h]
        R = [Fraction(0)]*(len(h)+n+1)
        C = R.copy()
        for k, weight in enumerate(h):
            for j in range(n+1):
                # Integrate y^j s^(k+n-j) for y < s < 1.
                scale = weight/(k+n-j+1)
                for target, factor in [(R,(-1)**(n-j)*comb(n,j)), (C,2*tangential[j])]:
                    target[j] += scale*factor
                    target[k+n+1] -= scale*factor
        assert C == derivative([0]*n+[2*r for r in R], n)
        assert all(integral(C,j) == 0 for j in range(n))
        # Reconstruct via the beta integral, then invert the Volterra kernel.
        R_back = [v*factorial(j)/(2*factorial(j+n)) for j,v in enumerate(C)]
        assert R_back == R
        assert derivative(R_back,n+1) == [-factorial(n)*w for w in h]
        # Tail from the profile inward of y vs direct integration outward to 1.
        residual = [v*(1-integral(weights, j)) for j,v in enumerate(C)]
        tail = [integral(h, 0)] + [-w/(j+1) for j,w in enumerate(h)]
        assert residual == [0]*n+[2*factorial(n)*v for v in tail]
        base = norm(derivative(C,1),1)
        assert base == (2*factorial(n))**2 * norm(h,2*n+1) > 0

        # Simulate the calibrated combination using the transport recurrence.
        u = [2*Fraction(K)*v for v in R]
        phi = [Fraction(0)]*len(u)
        for m in range(n):
            u = [2*(j+m+1)*v/(2*n-2*m-1) for j,v in enumerate(u)]
            phi = [w+comb(n-1,m)*v for w,v in zip(phi,u)]
        assert u == C
        exponents = [1]+[Fraction(2*j+3,2) for j in range(1,n)]
        assert all(integral(phi, p-1) == 0 for p in exponents)
        assert [v/(2*prod(j+p for p in exponents)) for j,v in enumerate(phi)] == R
        loss = prod(Fraction(2*j+3,2*j+2) for j in range(1,n))
        assert base <= norm(derivative(phi,1),1) <= loss**2 * base


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    for order in range(2, 8):
        test(order)
    print('Tangential range, Legendre kernel, tail, calibrated profile and weighted norms passed for n=2 through 7.')
