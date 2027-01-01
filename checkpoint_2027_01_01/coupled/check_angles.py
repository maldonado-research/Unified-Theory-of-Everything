"""Angular projection and canonical transport checks for one axial harmonic."""
from math import comb

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.integrate import solve_ivp
import sympy as sp


def algebra():
    t,p,m=sp.symbols('theta P_theta P_phi',real=True)
    B=m*sp.cos(t)
    Y=-m*p*sp.sin(t)
    J=p*p+(m/sp.sin(t))**2
    def flow(a):
        return (a.diff(t)*J.diff(p)-a.diff(p)*J.diff(t))/2
    assert sp.simplify(flow(B)-Y)==0
    assert sp.simplify(flow(Y)+J*B)==0

    x,z=sp.symbols("x z")
    def c(i):
        return sp.Rational((2*i+1)*comb(2*i,i),4**i)
    for ell in range(2,13):
        lam=(ell-1)*(ell+2)
        prime=sp.legendre(ell,x).diff(x)
        weights=[c(i)*c(ell-1-i)/prime.subs(x,1) for i in range(ell)]
        assert sum(weights)==1 and all(w>0 for w in weights)
        frequencies=[2*i-ell+1 for i in range(ell)]
        assert sum(w*m*m for w,m in zip(weights,frequencies))==sp.Rational(lam,4)
        K=sum(w*z**m for w,m in zip(weights,frequencies))
        assert sp.expand(K-prime.subs(x,(z+1/z)/2)/prime.subs(x,1))==0

        if ell==2:
            assert sp.expand(K-(z+1/z)/2)==0

    # Radial canonical Liouville measure at fixed J.
    n,r,p,j=sp.symbols('N r P_z J',positive=True)
    E=sp.sqrt(p*p+n*n*(1+j/r**2))
    nz,rz=sp.symbols('N_z r_z')
    Dz=lambda a:a.diff(n)*nz+a.diff(r)*rz
    assert sp.simplify(Dz(p/E)-Dz(E).diff(p))==0
    # The b equation supplies exactly -lambda/2 times the shear term in conservation.
    for lam in [4,10,18]:
        h=n*n/(E*r*r)
        assert sp.simplify(-j/2*(lam/4)*j*h+lam*n*n/2*j**2/(4*E*r*r))==0


def angular_projection():
    # Endpoint is the Cartesian north pole. Tilt the harmonic axis away from it.
    alpha=2*np.pi*np.arange(64)/64
    tang=np.column_stack((np.cos(alpha),np.sin(alpha),np.zeros_like(alpha)))
    pos=np.array([0.,0.,1.])
    worst=0.
    for axis in [[1.,2.,.4],[-.9,.5,-.73],[.3,.8,1.1]]:
        axis=np.array(axis)/np.linalg.norm(axis)
        axis_cross=np.cross(axis,pos)[:2]
        normal=np.cross(pos,tang)@axis
        for ell in range(2,10):
            P=Legendre.basis(ell)
            lam=(ell-1)*(ell+2)
            X=axis_cross*P.deriv(1)(axis[2])
            X2=np.outer(axis_cross,axis[:2])*P.deriv(2)(axis[2])
            X2=(X2+X2.T)/2
            for chi in [0.,.17,.73,1.58,2.43,3.14,4.91]:
                co,si=np.cos(chi),np.sin(chi)
                past_pos=co*pos-si*tang
                past_tangent=si*pos+co*tang
                # Direct evaluation at the source, including both angular channels.
                J=1.73
                B=np.sqrt(J)*normal*P.deriv(1)(past_pos@axis)
                Y=J*normal*(past_tangent@axis)*P.deriv(2)(past_pos@axis)
                C=P.deriv(1)(1.)
                K=P.deriv(1)(co)/C
                Kp=-si*P.deriv(2)(co)/C
                Kpp=(si**2*P.deriv(3)(co)-co*P.deriv(2)(co))/C
                for src,b,a in [(B,K,4*Kp/(lam*np.sqrt(J))),
                                (Y,-np.sqrt(J)*Kp,-4*Kpp/lam)]:
                    p=np.sqrt(J)*tang[:,:2]
                    vector=p.T@src/len(src)
                    tensor=p.T@(src[:,None]*p)/len(src)
                    worst=max(worst,np.max(abs(vector-b*J/2*X)),
                              np.max(abs(tensor-a*J**2/4*X2)))
    print('Direct angular averages, maximum absolute error',format(worst,'.3g'))
    assert worst<2e-11


def test_orbit(pz0):
    """Use the original canonical angular equations, an independent radial quadrature and a rotation."""
    m=.417
    def metric(z):
        return 1.12+.23*z+.05*z*z,.23+.1*z,1.6+.71*z,.71
    def source(t,z):
        # Prescribed differentiated metric channels to excite both momentum factors.
        return np.cos(3*t+z),t-.5*z*z,np.sin(2*z-t)
    def derivs(E,J):
        return -2*E*(1+.35*J),.35*(5-E*E)
    def canonical(t,state):
        z,p,th,pt,g=state
        n,nz,r,rz=metric(z)
        J=pt**2+(m/np.sin(th))**2
        E=np.sqrt(p*p+n*n*(1+J/r**2))
        v=p/E
        fE,fJ=derivs(E,J)
        dt,ds,dZ=source(t,z)
        dAt,dAz=(dt+ds)/(2*r),(ds-dt)/(2*r)
        dzp=(n*n*J*rz/r**3-n*nz*(1+J/r**2))/E
        dtheta=n*n*pt/(E*r**2)
        dpt=n*n*m**2*np.cos(th)/(E*r**2*np.sin(th)**3)
        B=m*np.cos(th)
        DB=-m*np.sin(th)*dtheta
        # {f,B} uses the full p_theta dependence at fixed canonical P_z.
        bracket=(fE*dtheta+2*pt*fJ)*m*np.sin(th)
        dg=v*fE*B*n*n*dZ/r**4+bracket*(dAt+v*dAz)+v*fE*dAz*DB
        return [v,dzp,dtheta,dpt,dg]
    z0,th0,pt0=.22,1.25,-.56
    J=pt0**2+(m/np.sin(th0))**2
    n,_,r,_=metric(z0)
    E=np.sqrt(pz0**2+n*n*(1+J/r**2))
    fE,fJ=derivs(E,J)
    # Common initial metric profile h_t=1/2 (r^2 L)', Z=-2r^2 L with L=r^-1.
    b0=pz0/E*fE*n*n*(-2*r)/r**4
    a0=-(n*n*fE/(E*r*r)+2*fJ)*.71/(2*r*r)
    g0=m*(np.cos(th0)*b0-np.sin(th0)*pt0*a0)
    orbit=solve_ivp(canonical,[0.,1.6],[z0,pz0,th0,pt0,g0],
                    method='DOP853',atol=2e-14,rtol=1e-13,dense_output=True,max_step=.06)
    assert orbit.success
    nodes,weights=leggauss(32)
    errors=[]
    for T in [.2,.56,1.,1.6]:
        t=(1+nodes)*T/2
        z,p=orbit.sol(t)[:2]
        n,_,r,_=metric(z)
        v=p/E
        h=n*n/(E*r*r)
        dR,dS,dZ=source(t,z)
        b=v*fE*n*n*dZ/r**4
        a=-(h*fE*(dR+dS)+2*fJ*((1-v)*dR+(1+v)*dS))/(2*r)
        def phase(times):
            s=times[:,None]+(T-times[:,None])*(1+nodes)/2
            z=orbit.sol(s.ravel())[0].reshape(s.shape)
            n,_,r,_=metric(z)
            return np.sqrt(J)*(T-times)/2*((n*n/(E*r*r))@weights)
        chi=phase(np.r_[0.,t])
        B,A=np.r_[b0,b*T*weights/2],np.r_[a0,a*T*weights/2]
        out_b=np.cos(chi)@B+np.sqrt(J)*np.sin(chi)@A
        out_a=np.cos(chi)@A-np.sin(chi)@B/np.sqrt(J)
        z,p,th,pt,g=orbit.sol(T)
        n,_,r,_=metric(z)
        prediction=m*(np.cos(th)*out_b-np.sin(th)*pt*out_a)
        errors.extend([abs(prediction-g),abs(J-pt**2-(m/np.sin(th))**2),
                       abs(E*E-p*p-n*n*(1+J/r**2))])
    print('Canonical comparison at initial P_z',pz0,'largest discrepancy',format(max(errors),'.3g'))
    assert max(errors)<5e-12


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    algebra()
    angular_projection()
    for pz in [-.57,.1,.63]:
        test_orbit(pz)
