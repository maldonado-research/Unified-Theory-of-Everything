"""Direct integrals over launch radius and time, without differentiating the matter.

Returns the collar response per unit mass parameter of a sheet at s=-atan(r).
Retains the first potential correction in both incident wave and retarded kernel.
"""
from functools import lru_cache

import numpy as np
from numpy.polynomial import legendre as lg
from coupling import K, density


@lru_cache(maxsize=None)
def rule(n):
    x,w = lg.leggauss(n)
    return (x+1)/2,w/2


@lru_cache(maxsize=None)
def twice(n):
    """Double antiderivative from 0 at Gauss nodes and the right endpoint."""
    t,_ = rule(n)
    z = 2*t-1
    basis = lg.legvander(z,n-1)
    coeff = lg.legint(np.linalg.inv(basis),m=2,lbnd=-1,scl=.5)
    return lg.legvander(np.r_[z,1.],n+1)@coeff


def F(x):
    return -(K+.75)*np.log(np.sin(x))+.25*np.log(np.cos(x))


def Fx(x):
    return -(K+.75)/np.tan(x)-.25*np.tan(x)


def V(x):
    return (K+.75)/np.sin(x)**2-.25/np.cos(x)**2


def incident(launch,x,t,n):
    """One Duhamel iteration from purely outgoing Cauchy data."""
    foot = x-t
    p,px,_ = launch.cauchy(foot)
    y,w = rule(n)
    # Cut off at the quiet front before applying quadrature.
    span = np.minimum(x+t,launch.front)-foot
    q = foot[...,None]+span[...,None]*y
    mid = (q+(x+t)[...,None])/2
    weighted = launch.cauchy(q)[0]*w
    a = (weighted*(Fx(mid)-Fx(q))).sum(-1)
    b = (weighted*V(mid)).sum(-1)
    return p-span*a/2, px+p*(Fx(x)-Fx(foot))/2-span*b/4


def kernel(launch,u,v,s,initial='prepared',n=24,s0=0.,s1=1.):
    """Vector of mass kernels. u >= s. v lies outside all active matter."""
    s = np.asarray(s).reshape(-1,1)
    x = -s
    length = u-s
    assert min(length[:,0])>=0 and v>np.max(u+2*x)
    k,m = K,K-3
    r = np.tan(x)
    f = 1+r*r
    a = 1+r*r/(3*f)
    b,_ = rule(n)
    t = length*b
    p,px = incident(launch,x,t,n)
    O = m*r**1.5*p
    Ox = m*r**1.5*(px+1.5*f/r*p)
    F1 = k*f*(Ox-r*O)/(3*r**3*m)
    F2 = f*k*O/(3*r**5)
    # Integrate zeta and psi, with Z=k psi-3 zeta/r.
    F3 = (F2+3*F1/r)/k
    U = W = 0.
    if initial=='fixed':
        p0,px0,pxx0 = launch.cauchy(x)
        U = np.sqrt(r)/2*(px0+.5*f/r*p0-t*(pxx0+.5*f/r*px0))
        W = -(p0-t*px0)/(2*r**1.5)
    elif initial!='prepared':
        raise ValueError(initial)
    J = twice(n)
    def integrate(y):
        return length**2*(y@J.T)
    z,w = U+0*t,W+0*t
    for _ in range(5):
        Z = k*w-3*z/r
        z1 = integrate(F1+(k-6)*z/3-f*a*(r-3*f*s0/r)*Z)
        w1 = integrate(F3-z/r-s0*f*Z/r**2)
        z,w = U+z1[:,:-1],W+w1[:,:-1]
    # Subtract the right-hand sides algebraically, preserving small differences.
    Z = k*w-3*z/r
    dz = dw = np.zeros_like(Z)
    for _ in range(5):
        diff = k*dw-3*dz/r
        pressure = (s1-s0)*Z+s1*diff
        X = integrate((k-6)*dz/3-f*a*(r*diff-3*f*pressure/r))
        angular = integrate(-dz/r-f*pressure/r**2)
        dz,dw = X[:,:-1],angular[:,:-1]
    Y = a*angular
    D = -(2*r**1.5*X+6*r**2.5*f*Y)/m
    E = np.sqrt(r)*((3+r*r)*X+(2*k+3*f)*r*f*Y)/m
    # First correction to the backward Riemann function, differentiated at fixed t.
    c = (v-t+x)/2
    d = (t+x-u)/2
    R = 1+F((v-u)/2)-F(c)-F(d)+F(x)
    Rx = Fx(x)-.5*(Fx(c)+Fx(d))
    y = length*((E[:,:-1]*R-D[:,:-1]*Rx)@rule(n)[1])[:,None]-D[:,[-1]]
    return (.75*y/(f*r**3))[:,0]


def column(launch,u,v,initial,profile,n=24,s0=0.,s1=1.):
    h = launch.front-launch.last
    span = (u+launch.front)/h
    z,w = rule(n)
    response = kernel(launch,u,v,span*h*z-launch.front,initial,n,s0,s1)
    return span*(w*density(span*z,profile))@response
