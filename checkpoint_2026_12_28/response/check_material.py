"""Independent forced layer. Evolve the two full displacements by a power series."""
from fractions import Fraction as F
from math import comb
import numpy as np
from tides import grid, material, relaxing


def trajectories(k,d,rate,depth,n):
    # r=1, f=2, f(1+w)=7/3. Force with wave value P and derivative -P'/d.
    # Input is a polynomial along one layer, not an imposed global vacuum field.
    m=k-3
    p=[F(0)]*(n+3)
    for j in range(6):
        p[5+j]=F((-1)**j*1024*comb(5,j))
    xi,z,u=[[F(0)]*(n+3) for _ in range(3)]
    for j in range(n):
        f1=F(2*k,3)*(2*p[j]-(j+1)*p[j+1]/d)
        f2=F(2*k*m,3)*p[j]
        pressure=(z[j]-depth*u[j]) if depth is not None else 0
        radial=F(7,3)*(z[j]-6*pressure)
        g=d*d/((j+1)*(j+2))
        xi[j+2]=g*(F(k-6,3)*xi[j]-radial+f1)
        z[j+2]=g*(-2*m*xi[j]+3*radial-2*k*pressure+f2)
        u[j+1]=rate*(z[j]-u[j])/(j+1)
    return xi[:n],z[:n]


def reference(t,k,d,rate,depth,n):
    m=k-3
    x,z=trajectories(k,d,rate,depth,n)
    x0,z0=trajectories(k,d,rate,None,n)
    D,E=[],[]
    for u,v,w,y in zip(x,z,x0,z0,strict=True):
        X=u-w
        L=X+7*(v-y+3*X)/k
        D.append(float(-2*L/m))
        E.append(float(4*L/m+2*(L-X)/3))
    return np.array([np.polynomial.polynomial.polyval(t,c) for c in (D,E)])


if __name__=='__main__':
    d=F(1,6000)
    x=np.array([np.pi/4])
    t,J,_,_=grid(32)
    v=t[:,None]
    y=(4*v*(1-v))**5
    yx=-20*(1-2*v)*(4*v*(1-v))**4/float(d)
    for k in (440,2400,9408):
        args=k,x,float(d),J,y,yx
        for rate,depth in [(0,F(3,4)),(4,F(0)),(4,F(3,4)),(4,F(1))]:
            V=np.array(relaxing(*args,rate,float(depth)))[:,:,0]
            ref=reference(t,k,d,rate,depth,72)
            other=reference(t,k,d,rate,depth,88)
            peak=np.max(abs(ref),axis=1)
            assert (np.max(abs(ref-other),axis=1)<1e-13*peak).all()
            error=np.max(abs(ref-V),axis=1)/peak
            print(k,rate,depth,'relative errors in D and E',error)
            assert max(error)<2.e-11
            if rate==0 or depth==0:
                static=np.array(material(*args))[:,:,0]
                assert (np.max(abs(static-V),axis=1)<2.e-13*peak).all()
