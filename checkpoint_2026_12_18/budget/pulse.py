"""Full compact Cauchy data and characteristic stress evolution.

AdS length and kappa_5 squared are one. All stresses refer to unit
linear marker normalization. The switch ends at static core time zero.
"""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
from scipy.special import beta, betainc
from scipy.interpolate import make_interp_spline
from scipy.integrate import simpson

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'synchronization'))
from predict import Free, rr
from material import local

B0 = 2.4e-5
K = 440


@lru_cache(maxsize=1)
def reference():
    r = Free(20,.025,800)
    r.h = rr.WIDTH/(.01*r.init[4]**2)
    return r


class Launch:
    """The same material trajectory past the last ray, times a smooth taper."""
    def __init__(self, tail=1., order=7, samples=1600):
        assert 0 < tail <= 2.5 and order >= 7
        self.tail,self.order = tail,order
        rec = reference()
        self.width = rec.h*rec.dui[0]
        self.front = -rec.Ui[0]
        self.last = -rec.Ui[-1]
        self.start = self.last-tail*self.width
        zmax = (self.front-self.start)/self.width
        z = np.linspace(0,zmax,int(np.ceil(samples*zmax))+1)
        p,_ = local(rec,z)
        self.raw = make_interp_spline(z,p,k=5)

    def cauchy(self,x):
        """Return p, p_x and p_xx. Velocity is -p_x."""
        z = (self.front-x)/self.width
        s = (x-self.start)/(self.width*self.tail)
        inside = (x>self.start)&(x<self.front)
        z = np.where(inside,z,0.)
        s = np.clip(s,0.,1.)
        p = self.raw(z)
        px = -self.raw(z,1)/self.width
        pxx = self.raw(z,2)/self.width**2
        t,tx,txx = switch(s,self.width*self.tail,self.order)
        return np.array([p*t,px*t+p*tx,pxx*t+2*px*tx+p*txx])*inside


def switch(s,width,order):
    """Symmetric beta CDF and its first two derivatives in length units."""
    g = s*(1-s)
    norm = beta(order,order)
    return (betainc(order,order,s),g**(order-1)/(width*norm),
            (order-1)*(1-2*s)*g**(order-2)/(width**2*norm))


def rise(t,b,order):
    s = np.clip(1+t/b,0.,1.)
    g = s*(1-s)
    _,d,dd = switch(s,b,order)
    ddd = ((order-1)*g**(order-3)*((order-2)*(1-2*s)**2-2*g)
           /(b**3*beta(order,order)))
    return d,dd,ddd


def potential(x):
    # V and two derivatives in x=atan(r).
    m = K-3
    sn,cs = np.sin(x),np.cos(x)
    c = m+3.75
    return np.array([c/sn**2-.25/cs**2,-2*c*cs/sn**3-.5*sn/cs**3,
                     c*(6/sn**4-4/sn**2)-.25*(6/cs**4-4/cs**2)])


def product(V,A):
    return np.array([V[0]*A[0],V[1]*A[0]+V[0]*A[1],
                     V[2]*A[0]+2*V[1]*A[1]+V[0]*A[2]])


def history(launch,n,b=B0):
    """Yield (x,T,A,C,V) in reverse time. A=Phi, C=Phi_T+Phi_x.
    Each has two extra rows for spatial derivatives. The exterior halo
    is identically zero by domain of dependence at every step.
    """
    h = b/n
    j = int(np.ceil((launch.front-launch.start)/h))
    x = launch.front+h*np.arange(-j-n-2,n+3)
    A = launch.cauchy(x)
    C = np.zeros_like(A)
    V = potential(x)
    half = h/2
    den = 1+half**2*V[0]
    for i in range(n+1):
        yield x,-i*h,A,C,V
        if i==n:
            break
        # Trapezoids along the two null lines. Use the triangular jet
        # equations at the new time, with the same scalar determinant.
        v = np.roll(A-half*C,-1,axis=1)
        w = np.roll(C+half*product(V,A),1,axis=1)
        for d in range(3):
            if d==1:
                w[d] += half*V[1]*A[0]
            if d==2:
                w[d] += half*(V[2]*A[0]+2*V[1]*A[1])
            A[d] = (v[d]-half*w[d])/den
            C[d] = w[d]+half*V[0]*A[d]
        assert not np.any(A[:,[0,-1]]) and not np.any(C[:,[0,-1]])


def components(r,A,C):
    """P and Q in S=P q''+Q q' for the c=1 design in DESIGN.md.
    Order R, B, T, M, nr, nA. Use the outgoing variable to avoid
    subtracting large derivatives. Vectorized in radius.
    """
    f = 1+r*r
    N = np.sqrt(f)
    a = 1.5*f/r
    u = .5/r**1.5
    U = u*A[0]
    Ux = u*(A[1]-a*A[0])
    Ut = u*(C[0]-A[1])
    W = u*(C[0]-.5*f/r*A[0])
    Wx = u*(C[1]-a*C[0])-.5*(f/r*Ux+f*(1-1/r**2)*U)
    D = 2*r*N*W
    Dx = 2*N*((f+r*r)*W+r*Wx)
    E,Ex = 2*f*U,2*f*(Ux+2*r*U)
    zero = np.zeros_like(U)
    P = np.array([zero,K*U/f,U/f,-U/N,zero,zero])
    Q = np.array([(3*N*D-K*E)/(r*f),
                  (2*K*Ut+Dx/N+2*N*D/r-K*E/r)/f,
                  (2*Ut-E/r)/f,
                  -2*Ut/N-(Ex/N+D/r-N*E/r)/(2*f),
                  -K*U/r,-Ux/N-4*N*U/r+2*U/(N*r)])
    return P,Q


def frames(launch,n,b=B0,order=9):
    for x,t,A,C,V in history(launch,n,b):
        r = np.tan(x)
        P,Q = components(r,A,C)
        Pt,Qt = components(r,C[:2]-A[1:],C[1:]-product(V,A)[:2])
        d,dd,ddd = rise(t,b,order)
        yield r,t,P*dd+Q*d,P*ddd+(Pt+Q)*dd+Qt*d


def blocks(S):
    """Squared norm at the pole, vector block and angular shear block."""
    R,B,T,M,j,h = S
    return (R**2+3*(B-K*T/3)**2+2*j**2,
            (2*K/3)*(M**2+h**2),(2*K*(K-3)/15)*T**2)


def integrate(r,rho):
    return (2/3)*simpson(r**3*rho,x=r,axis=-1)


def evaluate(launch,n,b=B0,order=9,dec=False):
    """Sample history in bounded memory, retaining radial envelopes."""
    if dec:
        from envelope import bounds
    rows = []
    for i,(r,t,S,St) in enumerate(frames(launch,n,b,order)):
        if not i:
            peaks = np.zeros((6,len(r)))
            lower = np.zeros_like(r)
            upper = np.zeros_like(r)
        peaks = np.maximum(peaks,np.array(blocks(S)+blocks(St)))
        if dec:
            rows.append(S)
            if len(rows)==16 or i==n:
                lo,hi = bounds(r,np.stack(rows,axis=1))
                lower = np.maximum(lower,lo)
                upper = np.maximum(upper,hi)
                rows.clear()
    return r,peaks,lower,upper
