"""Exact angular checks for circular streams in four spacetime dimensions."""
from itertools import product

from sympy import (
    Matrix, Poly, Rational, S, binomial, cancel,
    legendre, symbols, zeros,
)


def c(h):
    return binomial(2*h, h)/4**h if h >= 0 else S.Zero


def spectra():
    # Generate Legendre polynomials independently of the Fourier expansion.
    z = symbols('z')
    recipes = {
        0: lambda h: c(h)**2,
        1: lambda h: c(h)*c(h+1),
        2: lambda h: (c(h)**2+c(h-1)*c(h+1))/2,
        4: lambda h: (3*c(h)**2+4*c(h-1)*c(h+1)+c(h-2)*c(h+2))/8,
    }
    for ell in range(33):
        coeff = Poly(legendre(ell,z), z).as_dict()
        for j, recipe in recipes.items():
            # Integral of cos^(2p) over a circle equals binomial(2p,p)/4^p.
            direct = sum(a*c((p+j)//2) for (p,), a in coeff.items() if (p+j)%2 == 0)
            assert direct == (0 if (ell+j)%2 else recipe(ell//2))
        if ell%2 == 0:
            h = ell//2
            assert legendre(ell,0) == (-1)**h*c(h)
    assert legendre(4,0) == Rational(3,8)
    assert [recipes[4](h)/recipes[0](h) for h in range(3)] == [
        Rational(3,8), Rational(9,8), Rational(169,144)]
    assert recipes[2](1)/recipes[0](1) == Rational(5,4)
    assert c(0)*c(4)/(8*c(2)**2) == Rational(35,144)
    h = symbols("h", positive=True, integer=True)
    def ratio(n):
        return 1+1/((2*n-1)*(n+1))
    # Step c_n / c_(n-1) = (2n-1)/(2n) by the central binomial formula.
    step = lambda n: (2*n-1)/(2*n)
    assert cancel(ratio(h)-step(h+1)/step(h)) == 0
    assert cancel(ratio(h-1)*ratio(h)**2*ratio(h+1)
                  -step(h+1)*step(h+2)/(step(h-1)*step(h))) == 0
    assert cancel(ratio(h)-ratio(h+1)
                  -(4*h+3)/((2*h-1)*(h+1)*(2*h+1)*(h+2))) == 0


def tangent():
    # Frobenius orthogonal projection of a direction power onto trace-free tensors.
    x,y = symbols("x y")
    indices = list(product(range(2),repeat=4))
    rows = [(a,b) for a in (0,1) for b in (0,1)]
    def symtrace(a,b,i):
        return sum(int(sorted((a,b,j,j))==sorted(i)) for j in (0,1))
    # Use a symmetrized basis with one column per possible number of y indices.
    lift = Matrix([[int(sum(i)==j) for j in range(5)] for i in indices])
    trace = Matrix([[symtrace(a,b,(1,)*j+(0,)*(4-j)) for j in range(5)]
                    for a,b in rows])
    ker = lift * Matrix.hstack(*trace.nullspace())
    assert ker.shape == (16,2)
    proj = ker * (ker.T*ker).inv() * ker.T
    ref = Matrix([int(sum(i)==0) for i in indices])
    target = Matrix([x**(4-sum(i))*y**sum(i) for i in indices])
    kernel = ref.dot(proj*target)
    assert cancel(kernel-(x**4-6*x*x*y*y+y**4)/8) == 0
    assert cancel(kernel.subs({y**2:1-x*x})-(8*x**4-8*x*x+1)/8) == 0
    mean4 = Matrix([c(2) if sum(i) in (0,4)
                    else Rational(1,8) if sum(i)==2 else 0 for i in indices])
    assert mean4.dot(mean4) == Rational(3,8)
    assert proj*mean4 == zeros(16,1)
    # Uniform directions, mono-speed versus symmetric spread in speed squared.
    u,d = symbols("u d", positive=True)
    mono = u**2*mean4
    spread = ((u-d)**2+(u+d)**2)*mean4/2
    assert cancel((spread-mono).dot(spread-mono)-3*d**4/8) == 0


if __name__ == '__main__':
    spectra()
    tangent()
    print('Even and odd orbit transforms, fourth-moment gains and speed variance passed.')
