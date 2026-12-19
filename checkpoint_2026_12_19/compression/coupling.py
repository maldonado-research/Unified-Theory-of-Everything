"""Mixed mass x marker response. Fixed scalar degree, AdS length and kappa^2 = 1."""
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import beta

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_18'/'budget'))
from pulse import Launch, K, potential
from response import transfer, norm


def density(z,profile='middle'):
    """Mass per unit fractional depth in the launch band."""
    if callable(profile):
        return profile(z)
    a,b = dict(middle=(7,7),outer=(4,10),inner=(10,4))[profile]
    return z**(a-1)*(1-z)**(b-1)/beta(a,b)


def oscillator(y,v,g,h,H,old,new):
    """y,v taken one time step by the implicit trapezoid rule, 2 by 2 solve."""
    a,b,c,d = H
    q = h*h/4
    u = y+h*v
    A = u[0]+q*(a*y[0]+b*y[1]+old[0]+new[0])
    B = u[1]+q*(c*y[0]+d*y[1]+old[1]+new[1])
    det = (1-q*a)*(1-q*d)-q*q*b*c
    assert min(det)>.99
    w = np.array([((1-q*d)*A+q*b*B)/det, (q*c*A+(1-q*a)*B)/det])
    p = v+g*np.array([a*(w[0]+y[0])+b*(w[1]+y[1])+old[0]+new[0],
                      c*(w[0]+y[0])+d*(w[1]+y[1])+old[1]+new[1]])
    return w,p


def master_source(launch,n,s0,s1,initial,profile,diagnostics):
    """At T=j*h, return D and D_T+E in the matter strip. The full source is D_x+E."""
    assert n%2==0 and 0<=s0<=1 and 0<=s1<=1
    k,m = K,K-3
    width = launch.front-launch.last
    z = np.linspace(0.,1.,n+1)
    x = launch.front-width*z
    h = width/n
    g = h/2
    r = np.tan(x)
    f = 1+r*r
    a = 1+r*r/(3*f)
    rho = 1.5*density(z,profile)/(width*r**3*f)
    factor = 2*r**1.5*rho/m
    V = potential(x)[0]
    phi,px,pxx = launch.cauchy(x)
    # p = Phi_T+Phi_x and q = Phi_T-Phi_x.
    p,q = np.zeros_like(phi),-2*px
    def forcing(y,yx):
        return (k*f/(3*r**1.5)*(yx+(.5*r+1.5/r)*y), f*k*m/(3*r**3.5)*y)
    def cancel(y,yx):
        shift = .5*np.sqrt(r)*(yx+.5*f/r*y)
        return np.array([shift,-.5*k*r**(-1.5)*y-3*shift/r])
    mat = np.zeros((2,n+1))
    vel = np.zeros_like(mat)
    if initial=='fixed':
        mat = cancel(phi,px)
        vel = cancel(-px,-pxx)
    elif initial!='prepared':
        raise ValueError(initial)
    delta = np.zeros_like(mat)
    speed = np.zeros_like(mat)
    b0,b1 = (f*a*(r-3*f*s/r) for s in (s0,s1))
    g1 = k/(3*r*f*a)
    H = (np.full_like(r,(k-6)/3), -b0, -2*m/r, 3*b0/r-k*f*s0/r**2)
    Hdiff = ((k-6)/3+b1*(g1+3/r), -b1*g1, np.full_like(r,2*m/3), np.full_like(r,-k/3))
    for j in range(n+1):
        # Matter coordinates with outgoing label index <= n.
        N = n+1-j
        L = delta[1]
        D = -factor[:N]*L
        E = factor[:N]*((1.5*f[:N]/r[:N]-r[:N])*L +
                         m*(L-delta[0])/(3*r[:N]))
        if diagnostics is not None:
            diagnostics(j,phi,mat,delta,speed)
        yield D,E-factor[:N]*speed[1]
        if N==1:
            break
        # Trapezoids along both unperturbed vacuum characteristics.
        # The outer region remains quiet ahead of the front, but can backscatter.
        old = forcing(phi[j:],(p[j:]-q[j:])/2) if j==0 else new
        V1 = potential(launch.front+h*(j+1-np.arange(n+1)))[0]
        inc = np.zeros_like(phi)
        inc[2:] = p[:-2]-g*V[:-2]*phi[:-2]
        phi1 = (phi+g*(p+inc))/(1+g*g*V1)
        phi1[1] = (phi[1]+g*p[1])/(1+g*g*V1[1]/2)
        p1 = inc-g*V1*phi1
        p1[1] /= 2
        q1 = q-g*(V*phi+V1*phi1)
        phi,p,q,V = phi1,p1,q1,V1
        N -= 1
        sy = slice(0,N)
        y = phi[j+1:]
        yx = (p[j+1:]-q[j+1:])/2
        new = (k*f[sy]/(3*r[sy]**1.5)*(yx+(.5*r[sy]+1.5/r[sy])*y),
               f[sy]*k*m/(3*r[sy]**3.5)*y)
        def cut(rows):
            return tuple(v[:N] for v in rows)
        before = (3*f[sy]**2*a[sy]/r[sy]*(s1-s0)*mat[1,:N],0.)
        mat,vel = oscillator(mat[:,:N],vel[:,:N],g,h,cut(H),cut(old),new)
        after = (3*f[sy]**2*a[sy]/r[sy]*(s1-s0)*mat[1],0.)
        delta,speed = oscillator(delta[:,:N],speed[:,:N],g,h,cut(Hdiff),before,after)


def trace(launch,tr,n,initial='prepared',profile='middle',s0=0.,s1=1.,diagnostics=None):
    """Propagate the difference to a quiet collar, interpolate to receiver labels."""
    h = (launch.front-launch.last)/n
    g = h/2
    u = np.linspace(-launch.front,-launch.last,n+1)
    target = (tr.vcore[-1]+u)/(2*h)
    assert min(target)>n
    source = master_source(launch,n,s0,s1,initial,profile,diagnostics)
    def values(j):
        D,R = np.zeros((2,n+1))
        if j<=n:
            D[j:],R[j:] = next(source)
        return D,R,potential(j*h-u)[0]
    D,R,V = values(0)
    y = np.zeros_like(u)
    p = np.zeros_like(u)
    out = np.full_like(u,np.nan)
    for j in range(int(max(target))+1):
        D1,R1,V1 = values(j+1)
        left = R-V*y
        inc = np.zeros_like(u)
        inc[2:] = p[:-2]+g*left[:-2]
        inc += g*R1
        inc[1] *= .5
        raw = y+g*(p-D+inc-D1)
        y1 = raw/(1+g*g*V1)
        y1[1] = raw[1]/(1+g*g*V1[1]/2)
        p = inc-g*V1*y1
        p[1] += .5*g*V1[1]*y1[1]
        take = (target>=j)&(target<j+1)
        out[take] = y[take]+(target[take]-j)*(y1-y)[take]
        D,R,V,y = D1,R1,V1,y1
    assert np.isfinite(out).all() and out[0]==0
    assert np.max(np.abs(u[[0,-1]]-tr.r.Ui[[0,-1]]))<1.e-12
    return CubicSpline((u-u[0])/(u[-1]-u[0]),out)((tr.r.Ui-u[0])/(u[-1]-u[0]))
