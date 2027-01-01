"""Static integrals for the leading signal and first feedback correction."""
from functools import lru_cache
import sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_30'/'phase'))
from sphere import solve, pressure, a


@lru_cache(None)
def star():
    return solve(1/512,2e-13)


@lru_cache(None)
def rule(n):
    q,w=leggauss(n)
    return (q+1)/2,w/2


def profile(x,n=72):
    # g = x delta I. Integrate over independent pressure argument at fixed y.
    x=np.asarray(x)
    c,w=rule(n)
    y=star()(x.ravel())[0][:,None]
    t=x.reshape(-1,1)+(a-x.reshape(-1,1))*c
    s=star()(t.ravel())[0].reshape(t.shape)
    h=(6*y*y-6*y*s+s*s)*(a-t)**8/(22*t**4)
    return (a-x)*np.reshape(h@w,x.shape)


def predict(x,n=72):
    s,w=rule(n)
    # y = r^2, dy/dx = F/[x(D+P/2)]. dz/dx = y'/(2r sqrt(xF)).
    def weight(t):
        y,m=star()(t)
        F=1-2*y*m
        return pressure(t)*np.sqrt(F/(t*y))/(2*(m+pressure(t)/2))
    # Square map clusters samples near the launch point.
    t=x+(2-x)*s*s
    path=2*(2-x)*(w@(s*weight(t)))
    t=x+(a-x)*s*s
    overlap=2*(a-x)*(w@(s*weight(t)*profile(t,n)))
    g=profile(x,n)
    slope=-(g*path+2*overlap)/(5*x)
    return float(g/x),float(path),float(overlap),float(slope)


if __name__=='__main__':
    xs=[1.005,1.025,1.07]
    for lo in (1.005,1.05):
        xs.append(brentq(profile,lo,lo+.005,xtol=1e-15))
    for x in xs:
        print('x, leading term, pressure column, overlap, feedback slope',x,*predict(x))
