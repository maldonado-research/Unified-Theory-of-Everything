"""Projection signs, coefficient recurrences and characteristic powers."""
from math import factorial
import sympy as s


def check():
    v,a,b,p,w,y=s.symbols('v a b p w y',real=True)
    plus=-(a/(1-v)+2*b)/2
    minus=-(a/(1+v)+2*b)/2
    K=(v*plus-(1+v)*minus/2)/(1-v)
    assert s.cancel(K+plus/2+v*a/(2*(1-v)**2))==0
    mismatch=(minus-plus-a*v*v/(1-v*v))/(1-v)
    assert s.cancel(mismatch+mismatch.subs(v,-v))==0
    E=s.sqrt(1+p*p+w)
    assert s.simplify(s.diff((E-p)**(-2),p)-2/(E**3*(1-p/E)**2))==0
    # Total derivative on polynomials of J, g and H.
    J,W,g,g0,gp,H=s.symbols('J W g g0 gp H')
    Dz=lambda x:W*s.diff(x,J)+gp*s.diff(x,g)+W*g*s.diff(x,H)
    A=lambda n:(-J)**n/s.factorial(n)
    def B(n):
        if n==0:
            return s.Integer(0)
        return (g0+g)*A(n-1)-(2*H*A(n-2) if n>1 else 0)
    for n in range(13):
        assert Dz(A(n+1))==-W*A(n) or s.expand(Dz(A(n+1))+W*A(n))==0
        assert s.expand(Dz(B(n+1))+W*B(n)-gp*A(n)-2*g*Dz(A(n)))==0
        assert s.cancel(B(n+1)/A(n)-(g0+g+2*n*H/J))==0
        assert B(n+1).subs({J:0,H:0,g:g0})==(2*g0 if n==0 else 0)
        for degree in (3,4,6):
            P=lambda j:s.Rational(factorial(degree-1),factorial(degree-1+j))*y**(degree-1+j)
            assert P(n+1).diff(y)==P(n)
    print('Transport projection, initial mismatch and 13 coefficient equations passed.')


if __name__=='__main__':
    check()
