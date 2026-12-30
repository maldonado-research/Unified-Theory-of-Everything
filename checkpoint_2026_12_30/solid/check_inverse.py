"""Test all trace-free quartics, one-probe degeneracy and the radial flux algebra."""
from itertools import combinations_with_replacement as tuples, product
from math import prod
import sympy as sp

def angular():
    indices=range(3)
    cols=list(tuples(indices,4))
    basis=sp.eye(len(cols))
    def D(*args):
        return basis[cols.index(tuple(sorted(args))),:]
    def pair(weights):
        return sp.Matrix.vstack(*(sum((weights[a]*D(i,j,a,a) for a in indices),
                                     sp.zeros(1,len(cols))) for i,j in product(indices,repeat=2)))
    traces=pair([1,1,1])
    ker=sp.Matrix.hstack(*traces.nullspace())
    assert ker.shape==(15,9)
    a=pair([-1,-1,2])*ker
    b=pair([1,-1,0])*ker
    assert a.rank()==b.rank()==5 and a.col_join(b).rank()==9
    all_entries=sp.Matrix.vstack(*(D(*idx)*ker for idx in product(indices,repeat=4)))
    measured=a.T*a/6+b.T*b/2
    # Rayleigh quotient, squared singular values with Frobenius norms.
    gram=all_entries.T*all_entries
    rates=(gram.inv()*measured).eigenvals()
    assert rates=={sp.Rational(3,14):3,sp.Rational(3,7):2,sp.Rational(1,2):3,sp.Rational(3,5):1}
    print('Squared singular values and multiplicities',sorted(rates.items()))
    def avg(idx):
        if any(idx.count(i)%2 for i in indices):
            return 0
        return sp.Rational(prod(sp.factorial2(idx.count(i)-1) for i in indices),
                           sp.factorial2(len(idx)+1))
    for rank in (0,2,4):
        transform=sp.Matrix([[avg(idx+term) for term in product(indices,repeat=4)]
                             for idx in tuples(indices,rank)])*all_entries
        target=8*ker/315 if rank==4 else sp.zeros(transform.rows,9)
        assert transform==target

def flux():
    # No commutative assumption between media. Different symmetric matrices
    # may couple the polarizations in each medium.
    s,b,V,K=sp.symbols('s b V K')
    X,Y,P,Q=map(sp.Matrix,[sp.symbols(prefix+'1:3') for prefix in 'XYPQ'])
    A=sp.Matrix([[2,1],[1,4]])
    B=sp.Matrix([[1,2],[2,6]])
    assert A*B!=B*A
    def local(M,x,p):
        h=p-b*x
        correction=M*h/(s*s+K)
        flux=p-correction
        grad=(s*s+V)*x-M*x+b*correction
        return flux,grad
    Z,G=local(A,X,P)
    W,H=local(B,Y,Q)
    terms=Y.dot((A-B)*X)+(Q-b*Y).dot((A-B)*(P-b*X))/(s*s+K)
    assert sp.cancel(Q.dot(Z)+Y.dot(G)-H.dot(X)-W.dot(P)+terms)==0
    # Traveling amplitudes used for the small transmission split.
    a,R=sp.symbols('a R')
    J=a/(s*s+K-a)
    wave,flux=1+R,s*(R-1)
    mem=J*(flux-b*wave)
    dw=flux+mem
    df=(s*s+V-a)*wave+b*mem
    d=(V-J*(K+b*b-a))/(2*s)
    e=d+(b-s)*J
    assert sp.cancel((dw-df/s)/2+s+d+e*R)==0
    assert sp.cancel((dw+df/s)/2-(s+d)*R-d+(b+s)*J)==0

if __name__=='__main__':
    angular()
    flux()
    print('Quartic inversion, invisible perturbations, reciprocity and flux tests passed.')
