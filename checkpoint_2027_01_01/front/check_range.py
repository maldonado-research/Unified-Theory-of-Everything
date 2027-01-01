"""Continuous weighted sum tests for the geometry experiment."""
from pathlib import Path

import numpy as np
import sympy as s
from geometry import values, solve, leggauss, a


def exact():
    y,t=s.symbols('y t',positive=True)
    f=2/s.sqrt(1-t)
    assert s.simplify(f+2*t*s.diff(f,t)-2/(1-t)**s.Rational(3,2))==0
    for n in (12,15):
        R=(1-y)**n
        T=2*s.diff(y**2*R,y,2)
        assert s.simplify(T/2-(1-y)**(n-2)*(2-4*(n+1)*y+(n+1)*(n+2)*y**2))==0
        assert all(s.integrate(s.expand(y**i*T),(y,0,1))==0 for i in [0,1])
        assert s.expand(s.integrate((1-t)*T.subs(y,y*t),(t,0,1))/2-R)==0
        H=-s.diff(R,y,3)/2
        assert s.expand(s.integrate((y-t)**2*H.subs(y,t),(t,y,1))-R)==0
        assert s.integrate(s.expand(y*T.diff(y)**2-16*y**5*H**2),(y,0,1))==0


def continuous():
    profile=solve(1/512,2e-13)
    z,w=leggauss(96)
    x=1+(a-1)*(z+1)/2
    y,d=profile(x)
    dy=(1-2*y*d)/(x*(d+(2-x)**4/(22*x*x)))
    t=x[:,None]+(a-x[:,None])*(z+1)/2
    Y=profile(t.flatten())[0].reshape(t.shape)
    h=(a-t)**8/(88*t**4)
    T=2*(a-x)*((h*(6*y[:,None]**2-6*y[:,None]*Y+Y**2))@w)
    for j in (0,1):
        weights=w*dy*y**j
        err=abs(weights@T)/(weights@abs(T))
        print('Sum rule',j,'relative residual',format(err,'.3g'))
        assert err < 1e-10
    table=np.loadtxt(Path(__file__).with_name('geometry.csv'),delimiter=',',skiprows=1)
    np.testing.assert_allclose(values(1/512,2e-13,96),table,atol=0,rtol=2e-10)
    assert np.array_equal(np.sign(table[[0,4,35],4]),[1,-1,1])


if __name__=='__main__':
    exact()
    continuous()
