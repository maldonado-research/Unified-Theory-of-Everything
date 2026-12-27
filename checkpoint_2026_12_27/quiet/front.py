"""Retarded scalar experiment in the five-dimensional AdS core, to mixed order."""
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import legendre as leg
from scipy.special import beta
from scipy.interpolate import BarycentricInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_19'/'compression'))
from response import transfer, norm
from predict import experiment

U0 = -1.3606566873456074
WIDTH = 0.00016857444798801247
COLLAR = (1.3611806159131705-U0)/2
CLOUD = (.40,1.30)
EMIT = .30
PROFILES = [(5,15),(10,10),(15,5)]   # inner to outer


def grid(n,lo=0.,hi=1.):
    """Interior Legendre nodes, integration, derivative and quadrature."""
    t,w = leg.leggauss(n)
    a = (hi-lo)/2
    C = leg.legvander(t,n-1)
    inv = np.linalg.inv(C)
    integ = leg.legint(np.eye(n),lbnd=-1)
    J = a*leg.legvander(t,n)@integ@inv
    D = C[:,:-1]@leg.legder(np.eye(n))@inv/a
    return lo+a*(1+t), J, D, a*w


def potential(x,k):
    return (k+.75)/np.sin(x)**2-.25/np.cos(x)**2


def mass(t):
    return np.array([t**(a-1)*(1-t)**(b-1)/beta(a,b) for a,b in PROFILES])


def pulse(z):
    p = 4*z*(1-z)
    return p**5, 20*(1-2*z)*p**4


def iterate(fun,first,tol=2.e-15):
    y = first
    for _ in range(80):
        nxt = fun(y)
        if np.max(np.abs(nxt-y)) <= tol*np.max(np.abs(nxt)):
            return nxt
        y = nxt
    raise ArithmeticError('No convergence')


def vacuum(k,n,ns,d=WIDTH,span=1.):
    """Incident solution and spatial derivative on (z,s), s=(v-u0)/2."""
    z,J,_,w = grid(n,0.,span)
    s,Q,_,_ = grid(ns,EMIT,COLLAR)
    x = s[None,:]-d*z[:,None]/2
    V = potential(x,k)
    g,gp = pulse(z[:,None])
    y = iterate(lambda a: g-.5*d*J@(V*a)@Q.T,g+0*x)
    yx = -.25*d*J@(V*y) - gp/d + .5*(V*y)@Q.T
    return z,J,w,s,y,yx


def interpolate(nodes,y,x):
    """Each row evaluated at a different set of s coordinates."""
    # Legendre projection avoids products of large barycentric weights.
    t = 2*(nodes-EMIT)/(COLLAR-EMIT)-1
    c = np.linalg.solve(leg.legvander(t,len(t)-1),y.T)
    xx = 2*(x-EMIT)/(COLLAR-EMIT)-1
    return np.array([leg.legval(r,coeff) for r,coeff in zip(xx,c.T)])


def material(k,x,d,J,y,yx):
    """Solution on fixed x, zero initial states, soft to stiff difference."""
    m = k-3
    r = np.tan(x)
    f = 1+r*r
    a = 1+r*r/(3*f)
    B = f*a*r
    C = f*a*(r-3*f/r)
    G = k/(3*r*f*a)
    F = np.stack([k*f/(3*r**1.5)*(yx+(.5*r+1.5/r)*y),
                  f*k*m/(3*r**3.5)*y])
    J2 = d*d*(J@J)
    def osc(force,aa,ab,ba,bb):
        def update(q):
            return J2@(force+np.stack([aa*q[0]+ab*q[1],ba*q[0]+bb*q[1]]))
        return iterate(update,J2@force)
    _,Z = osc(F,(k-6)/3,-B,-2*m/r,3*B/r)
    X,L = osc(np.stack([3*f*f*a*Z/r,np.zeros_like(Z)]),
              (k-6)/3+C*(G+3/r), -C*G, 2*m/3,-k/3)
    return -2*r**1.5*L/m, 2*r**1.5/m*((1.5*f/r-r)*L+m*(L-X)/(3*r))


def forward(ell=20,n=22,ns=64,d=WIDTH):
    """Return z, raw collar contrasts and incident trace via tensor quadrature."""
    k = ell*(ell+2)
    z,J,w,s,y,yx = vacuum(k,n,ns,d)
    V = potential(s[None,:]-.5*d*z[:,None],k)
    _,_,_,weights = grid(ns,EMIT,COLLAR)
    incident = pulse(z)[0]-.5*d*(J@(V*y)@weights)
    l,h = CLOUD
    # Diffracted field is zero for s < l. Use separate cloud and outer vacuum panels.
    a,Q,_,wa = grid(ns,l,h+d/2)
    b,R,_,wb = grid(n,h+d/2,COLLAR)
    q = np.block([[Q, np.zeros((ns,n))],[np.tile(wa,(n,1)),R]])
    outer = np.r_[wa,wb]
    shifted = a[None,:]+d*z[:,None]/2
    D,E = material(k,a,d,J,interpolate(s,y,shifted),interpolate(s,yx,shifted))
    x = a[None,:]-d*z[:,None]/2
    # The material coefficients are analytic continuations, compact density applied last.
    t = 2*(x-l)/(h+d/2-l)-1
    mat = leg.legvander(2*(a-l)/(h+d/2-l)-1,ns-1)
    def retime(Y):
        c = np.linalg.solve(mat,Y.T)
        return np.array([leg.legval(row,ci) for row,ci in zip(t,c.T)])
    rho = 1.5*mass(np.clip((x-l)/(h-l),0,1))/((h-l)*np.tan(x)**3*(1+np.tan(x)**2))
    D,E = [np.pad(rho*retime(Y),((0,0),(0,0),(0,n))) for Y in (D,E)]
    V = potential(np.r_[a,b][None,:]-.5*d*z[:,None],k)
    free = .25*d*J@D + .5*(d*J@E-D)@q.T
    phi = iterate(lambda u: free-.5*d*J@(V*u)@q.T,free)
    return z,.5*(d*J@(E-V*phi)-D)@outer,incident


def wall(ell,n=22,ns=64,nt=160):
    with experiment(ell=ell,n=nt) as (r,tr):
        assert abs(tr.vcore[-1]-(2*COLLAR+U0)) < 1.e-12
        assert np.max(np.abs(r.Ui[[0,-1]]-[U0,U0+WIDTH])) < 1.e-12
        z,signal,_ = forward(ell,n,ns)
        u = (r.Ui-r.Ui[0])/(r.Ui[-1]-r.Ui[0])
        trace = BarycentricInterpolator(z,signal,axis=1,rng=0)(u)
        trace[:,0] = 0.
        expansion = np.array([transfer(tr,row) for row in trace])
        return r.t,trace,expansion
