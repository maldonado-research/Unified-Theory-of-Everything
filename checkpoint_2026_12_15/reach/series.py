"""Nonlinear wall Taylor solution in Gaussian time. See SERIES.md."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from scipy.optimize import brentq

if not __debug__:
    raise RuntimeError('Enable scientific assertions')

T = np.longdouble
pi = np.arccos(T(-1))
g = np.sqrt(T(8))
phi0, u0, R0 = map(T,('.006','.001','.00037'))
mass = T('.0025')
star = T('.001215')+np.sqrt(2*T('.01272')/mass)
v = mass*(star-phi0)
V0 = v*v/(2*mass)
e0, p0 = V0+u0*u0/2+R0, -V0+u0*u0/2+R0/3
l = 1+e0
L0 = e0-e0**2-3*l*p0
kappa = 6*l*u0*v
omega = (2*np.arange(16384,dtype=T)+1)*pi/6
weights = 40000/(6*(omega**2+10000))
B0 = 8*sum(weights)
P3 = l*(mass*u0**2-v**2+B0*u0**2/3)


def sphere(size):
    """Lobatto grid in x=cos(chi), integration with S^3 probability weight."""
    idx = np.arange(size+1)
    angles = pi*idx/size
    x = np.cos(angles)
    c = (-1)**idx
    c[0] *= 2
    c[-1] *= 2
    D = (c[:,None]/c[None,:]).astype(T)/(x[:,None]-x[None,:]+np.eye(size+1))
    D -= np.diag(D.sum(1))
    wt = 2*np.sin(angles)**2/size
    wt[[0,-1]] = 0
    assert max(abs(D@x-1)) < 1.e-11
    assert abs(wt@(x*x)-T('.25')) < 1.e-14
    return x,D,wt


def initial(delta,size,uniform=False):
    x,D,wt = sphere(size)
    shape = 1-T('.01')*(4*x*x-1)/3
    norm = wt@shape**T('.75')
    Bbar = B0/norm**(T(4)/3)
    contrast = -Bbar*T('.01')*u0**2/3*(l+8*L0/(24*R0))
    shift = l*(Bbar-B0)*u0**2/3
    # Set the same initial expansion and curvature for both launches.
    H0 = -kappa*delta**2/2-(P3+shift+contrast/2)*delta**3
    curvature = L0-kappa*delta
    N = np.ones_like(x) if uniform else shape**T('.25')/norm**(T(1)/3)
    assert abs(wt@N**3-1)<1.e-14
    return x,D,wt,N,H0,curvature,contrast,shift


def solution(delta=T('0.0001'),order=20,size=32,uniform=False):
    """Time coefficients are in t/delta. Each entry holds all angular nodes."""
    x,D,wt,N0,H0,curv,C,shift = initial(delta,size,uniform)
    one = np.ones_like(x)
    # Moments use delta^j to keep the high frequency powers bounded.
    mu = np.array([weights@((-1)**(j//2)*(delta*omega)**j) if j%2==0 else 0
                   for j in range(order+1)],dtype=T)[:,None]
    ops = []

    class Series:
        __array_priority__ = 1000

        def __init__(self,init=0,formula=None):
            self.data = np.zeros((order+1,)+np.broadcast_arrays(init,one)[0].shape,dtype=T)
            self.data[0] = init
            if formula is not None:
                ops.append((self.data,formula))

        def __add__(self,y):
            b = val(y)
            return Series(self.data[0]+b[0],lambda k: self.data[k]+b[k])

        __radd__ = __add__

        def __neg__(self):
            return self*(-1)

        def __sub__(self,y):
            return self+(-y)

        def __rsub__(self,y):
            return y+(-self)

        def __mul__(self,y):
            b = val(y)
            return Series(self.data[0]*b[0],lambda k: np.sum(
                convolve(self.data[:k+1],b[k::-1]),axis=0))

        __rmul__ = __mul__

        def __truediv__(self,y):
            if not isinstance(y,Series):
                return self*(T(1)/y)
            b = y.data
            z = Series(self.data[0]/b[0],lambda k: (self.data[k]-np.sum(
                convolve(z.data[:k],b[k:0:-1]),axis=0))/b[0] if k else self.data[0]/b[0])
            return z

        def dx(self):
            def diff(k):
                a = self.data[k]
                return (a-a[...,0:1])@D.T
            return Series(diff(0),diff)

        def next_moment(self):
            def shifted(k):
                a = np.zeros_like(self.data[k])
                a[:-1] = self.data[k,1:]
                return a
            return Series(shifted(0),shifted)

    def convolve(a,b):
        if a.ndim < b.ndim:
            a = a[:,None,:]
        elif b.ndim < a.ndim:
            b = b[:,None,:]
        return a*b

    def val(y):
        return y.data if isinstance(y,Series) else Series(y).data

    # b is log of local scale relative to initial radius, h is inverse
    # squared scale, J is the spatial volume factor, tau is proper time.
    b,H,h,J = Series(),Series(H0),Series(curv),Series(1)
    phi,u,R,N = Series(phi0),Series(u0),Series(R0),Series(N0)
    w,Gamma,tau = Series(),Series(1),Series()
    moments = Series(np.zeros_like(mu))
    E = Series()
    y = 1-x*x
    f = h*y
    Ux = f*w
    P = u*Gamma+Ux*phi.dx()
    Z = Series(0,lambda k: moments.data[k,0])
    F = -g*N*N*N*N*Z
    div = h*(y*(w.dx()+b.dx()*w)-3*x*w)
    W = f*w*w
    theta0 = 3*H*Gamma+div-H*W/Gamma
    wt_rhs = (-Ux*w.dx()+(f*b.dx()+h*x)*w*w+
              (F*(3*phi.dx()+4*w*P)-R.dx())/(4*R)+w*theta0/3)/(Gamma-W/(3*Gamma))
    Gt = Ux*(wt_rhs-H*w)/Gamma
    theta = 3*H*Gamma+div+Gt
    def flow(a,source):
        return (source-Ux*a.dx())/Gamma
    Rt = flow(R,-4*R*theta/3-F*P)
    Nt = flow(N,-N*theta/3)
    V = mass*(phi-star)*(phi-star)/2
    z = P*P
    grad = z-u*u+f*phi.dx()*phi.dx()
    e = V+(z+grad)/2+R
    p = -V+z/2-grad/6+R/3
    L = e-e*e-3*(1+e)*p+3*z*grad-grad*grad
    def lap(a):
        return y*a.dx().dx()-3*x*a.dx()
    Ht = L-2*H*H-h*(1-2*lap(b)/3-y*b.dx()*b.dx()/3)
    ut = -3*H*u+h*(lap(phi)+y*b.dx()*phi.dx())+F-mass*(phi-star)
    # Multiplying the moment equation by delta cancels one inverse delta.
    Mt = flow(moments,N*moments.next_moment()/delta+g*P*mu)
    states = [(b,H),(H,Ht),(h,-2*h*H),(J,3*H*J),(phi,u),(u,ut),(w,wt_rhs),
              (Gamma,Gt),(R,Rt),(N,Nt),(tau,flow(tau,1)),(moments,Mt),
              (E,flow(E,g*P*Z))]
    # This combination should vanish to all computed orders.
    number = Gamma*N*N*N*J
    energy_test = R*N0**4-N*N*N*N*(R0+E*N0**4)
    gamma_test = Gamma*Gamma-W-1
    for k in range(order+1):
        for out,formula in ops:
            out[k] = formula(k)
        if k == 0:
            # Evaluate the near-critical initial difference without subtraction.
            Ht.data[0] = kappa*delta-2*H0**2
        if k < order:
            for a,rhs in states:
                a.data[k+1] = delta*rhs.data[k]/(k+1)
    # The advected label Q varies initially. Check work at the pole, where
    # the flow stays put by symmetry. Integrate the conserved current globally.
    errors = [max(abs(energy_test.data[:,0])),np.max(abs(gamma_test.data)),
              max(abs(number.data[1:]@wt))]
    assert max(errors)<1.e-13
    return dict(delta=delta,x=x,wt=wt,H=H.data,J=J.data,Phi=phi.data,
                theta=theta.data/3,tau=tau.data,errors=errors,C=C,shift=shift,
                w=w.data,Gamma=Gamma.data,h=h.data,force=F.data,
                H0=H0,curv=curv,N=N.data,R=R.data,energy=E.data)


def evaluate(array,s):
    return np.polynomial.polynomial.polyval(T(s),array)


def summary(row):
    delta = row['delta']
    def rates(s):
        J = evaluate(row['J'],s)
        return np.array([row['wt']@(J*evaluate(row['H'],s))/(row['wt']@J),
                         evaluate(row['theta'][:,0],s)])
    def zero(i,lo,hi):
        return brentq(lambda s: rates(s)[i],lo,hi,xtol=1.e-14)
    central = rates(1)/delta**3
    roots = [zero(0,.8,1),zero(0,1,1.2)]
    return central,roots
