"""Compare two forms of the moment kernels and test the diagonal, including skipped indices."""
import sympy as s
from math import factorial, prod


def check():
    u,h,y,z0,z1,z2=s.symbols('u h y z0 z1 z2')
    for l in range(2,10):
        # h=u-v. Fixed u along the integration by parts.
        diff=y-z0+z1*h-z2*h*h
        A=s.diff(y*y*diff**l,y,2).subs(y,z0)
        pol=s.Poly(A,h)
        assert min(i for i, in pol.monoms())==l-2
        for j in range(9):
            b=s.Poly(h**j*pol.as_expr(),h).diff((h,l-2))
            assert min(i for i, in b.monoms())==j
            assert b.nth(j)*factorial(j)==z0**2*z1**(l-2)*l*(l-1)*factorial(j+l-2)
            # angular multipliers and radial constant of M_(j+2,0)
            C=s.factorial2(2*j+3)/(2**(j+1)*s.factorial(j))
            assert C*4/((2*j+3)*(2*j+1))==s.factorial2(2*j-1)*2/(2**j*s.factorial(j))
    for n in range(1,13):
        for offset in (0,1):
            rows=[i*i+offset for i in range(n)]
            V=s.Matrix([[factorial(j+b)//factorial(j) for b in range(n)] for j in rows])
            assert V.det()==prod(j-i for i in rows for j in rows if j>i)
    # Actual twice integrated kernel against the fourth-degree column, Z curved.
    v=s.Symbol('v')
    Z=lambda a:1-a**2
    f=v*(1-v)
    F=s.integrate((v-h)*f.subs(v,h),(h,0,v))
    for j in (0,1,3):
        K=(u-v)**j*s.diff(y**2*(y-Z(v))**4,y,2).subs(y,Z(u))
        d=s.integrate(s.expand(K*f),(v,0,u))
        H=s.diff(K,v,2)
        boundary=12*Z(u)**2*(-2*u)**2*factorial(j+2)*F.subs(v,u)
        tail=s.integrate(s.expand(s.diff(H,u,j+1)*F),(v,0,u))
        assert s.expand(s.diff(d,u,j+1)-boundary-tail)==0
    print('Angular constants, exact Volterra reduction and 24 leading determinants passed.')


if __name__=='__main__':
    check()
