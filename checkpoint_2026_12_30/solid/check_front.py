"""Finite Laurent expansion before orbit averaging. Work at arbitrary k and r."""
import sympy as sp
from kinetic import (s, X,P,Y,Q, r,k,n, f,c,m, metric,orbit_amplitudes)

def coefficients(u):
    return sp.Poly(u,s,domain='EX').as_dict()

def series(num,den,power):
    den={i:v for (i,),v in coefficients(den).items()}
    num={i:v for (i,),v in coefficients(num).items()}
    d=max(den)
    assert den[d]==1
    values={}
    for i in range(max(num)-d,power-1,-1):
        values[i]=sp.cancel(num.get(d+i,0)-sum(den[j]*values.get(d+i-j,0) for j in den if j!=d))
    return values

def average(v):
    a=sp.Poly(v,n,domain='EX')
    moments=[1,0,k/3,0,k*(3*k-4)/15,0,k*(3*k**2-12*k+16)/21]
    return sum(moments[i]*z for (i,),z in a.as_dict().items())

def compute(x,p,y,q):
    gi,gt=(tuple(v.xreplace({X:x,P:p,Y:y,Q:q}) for v in g)
           for g in (metric(X,P,1),metric(Y,Q,-1)))
    h,hp,hr,hj=orbit_amplitudes(gi)
    v,vp,vr,vj=orbit_amplitudes(gt)
    z=s+sp.I*n
    a=sp.I*n*h/(2*r)+hp
    L=-4*a/f-z*hr
    R=z*a-f*hr
    zero=-sp.I*n*(h*(vj+vr/(2*r))+v*(hj+hr/(2*r)+2*h/r**2))
    kin=series(-((vp-sp.I*n*v/(2*r))*L+vr*R)/f,z**2+4,-2)
    pole=series(-zero/f,z,-2)
    def F(g,sign):
        A,B,H,dA,dH=g
        return sp.cancel(-sign*s*B/f-dA+r**2/f*dH+3*c*r/f*H)
    a=F(gi,1)
    b=F(gt,-1)
    d=s**2-1-4*r**2-k/3
    u=gi[0]
    w=gt[0]
    fluid=series(b*(s**2*f**2*a+k*c*f**2*u/r)+k*c*w*(f**2*a/r+f*d*u/r**2),
                 s**2*d-k*c*f,-2)
    contact={i:v for (i,),v in coefficients(-(5-r**2/f)*r**2/f*gi[2]*gt[2]-gi[1]*gt[1]).items()}
    out={}
    for j in range(4,-3,-1):
        v=average(kin.get(j,0)+pole.get(j,0))-fluid.get(j,0)+contact.get(j,0)
        out[j]=sp.factor(9*v/(k*m*r**3))
    return out

def check():
    # The averages used here follow from the uniform S^3 orbit sum.
    ell,i=sp.symbols('ell i',integer=True,positive=True)
    for j in range(7):
        moment=sp.summation((2*i-ell)**j,(i,0,ell))/(ell+1)
        assert sp.cancel(moment-average(n**j).subs(k,ell*(ell+2)))==0
    a=compute(1,0,1,0)
    b=compute(1,0,0,1)
    c11=compute(0,1,0,1)
    assert b==compute(0,1,1,0)
    assert all(row[j]==0 for j in [1,2,3,4,-1] for row in (a,b,c11))
    assert b[0]==c11[0]==0
    assert sp.cancel(b[-2]+(15*r**4+39*r**2+20)/(10*r**2*f**2))==0
    assert sp.cancel(a[0]+c11[-2]+(3*r**2+5)/(5*r*f**2))==0
    assert sp.cancel(a[0]-c11[-2]+1/(r*f))==0


if __name__=='__main__':
    check()
    print('Scalar cancellation and opposite-direction fronts passed for symbolic k,r.')
