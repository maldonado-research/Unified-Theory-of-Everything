"""Moment hierarchy and the single spherical preparation. No wave evolution solver."""
from math import comb, prod
from fractions import Fraction as Q
import sympy as sp


def kinetic():
    # Fixed momenta, variable volume, W and inverse metric in Gaussian time.
    W, w, V, h, l = sp.symbols('W w V h l', positive=True)
    sample = W**(1-l)/V
    dot = sp.diff(sample,W)*w/W-sp.diff(sample,V)*V*h
    assert sp.simplify(dot-h*sample+(l-1)*w*sample/W**2) == 0
    # In each step of (1), count rank 0,1,2 increments. Keep the sole
    # path that reaches two ranks per step, with its actual coefficient.
    weights={2:1}
    for j in range(1,14):
        new={}
        for rank,c in weights.items():
            for jump,coef in enumerate((1,-1,1-rank)):
                new[rank+jump]=new.get(rank+jump,0)+coef*c
        assert max(new)==2+2*j
        assert new[2+2*j]==(-1)**j*prod(range(1,2*j,2))
        weights=new


def inverse():
    D,p,z = sp.symbols('D p z')
    for n in range(1,11):
        contracted=(p+z)**(n-1)
        trace=(p+z)*contracted
        rr=trace/2-p*contracted
        tt=trace/2-z*contracted/2
        phi=2*(rr+tt)
        terms=sp.Poly(phi,p,z)
        assert terms.coeff_monomial(p**n)==0
        for b in range(1,n+1):
            assert terms.coeff_monomial(p**(n-b)*z**b)==comb(n-1,b-1)
        def P(k,b):
            return prod((D+2*j+2)/(2*k-2*j-1) for j in range(b))
        total=sum(comb(n-1,b-1)*P(n,b) for b in range(1,n+1))
        symbol=(D+2)*prod(D+2*j+3 for j in range(1,n))/prod(range(1,2*n,2))
        assert sp.cancel(total-symbol)==0
        # On regular radial monomials with exponent D, R_c multiplies by 1/(D+c).
        assert sp.cancel(1/symbol.subs(D,0))==sp.Rational(3,2*(2*n+1))
        for b in range(1,n+1):
            assert sp.cancel((2*n+1)*(P(n+1,b)+P(n+1,b+1))-(D+2*n+3)*P(n,b))==0
            factor=prod(range(1,2*(n-b),2))
            inv=(factor*prod(1-1/(D+2*j+3) for j in range(1,b))
                 /prod(D+2*j+3 for j in range(b,n)))
            assert sp.cancel(inv*symbol-P(n,b))==0
            assert Q(factor,prod(2*j+3 for j in range(b,n)))<=1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    kinetic()
    inverse()
    print('Transport rank, spherical tide, Pascal identity and radial inversions passed.')
