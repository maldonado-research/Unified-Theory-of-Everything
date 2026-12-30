"""Sign count, exact root isolation and sharp examples of matched profiles."""
import sympy as sp


def check():
    y=sp.symbols('y')
    for n in range(2,11):
        for s in (2*n+6,3*n+7):
            m=(1-y)**(n+s+1)
            radial=m
            for b in range(n):
                m=sp.expand(y*sp.diff(m,y)+(b+1)*m)
            assert sp.expand(m-sp.diff(y**n*radial,y,n))==0
            q=sp.Poly(sp.cancel(m/(1-y)**(s+1)),y)
            assert q.degree()==n and q.eval(0)*q.eval(1)!=0
            assert q.count_roots(0,1)==n
            assert sp.gcd(q,q.diff()).degree()==0
            coeffs=sp.Poly(m,y).as_dict()
            for j in range(n):
                assert sum(a/(i+j+1) for (i,),a in coeffs.items())==0
    print('Orthogonality, multiplicity and exact interior count verified for 18 Jacobi examples.')


if __name__=='__main__':
    check()
