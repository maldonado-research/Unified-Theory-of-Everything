"""Test the echo quadrature, changes of grid and the short-time limit."""
from pathlib import Path
from math import factorial

import numpy as np
from echo import echo
from front import WIDTH, EMIT, mass, pulse, grid


if __name__=='__main__':
    data = np.loadtxt(Path(__file__).with_name('echo.csv'),delimiter=',',skiprows=1)
    body = data[:,1:]
    I = [64,76,80]
    for n,ns in ((20,56),(26,74)):
        t,fine = echo(n=n,ns=ns)
        assert np.max(abs(t-data[:,0]))<1.e-15
        assert np.max(abs(fine.T-body),axis=0).max() < 1.e-10*np.max(abs(body))
        B = np.linalg.solve(body[I],fine.T[I]) - np.eye(3)
        worst = max(B.clip(min=0).sum(axis=1).max(),-B.clip(max=0).sum(axis=1).min())
        print(n,'cross-grid error on unit cube',worst)
        assert worst<1.e-8
    # Shrink the whole experiment in proportion at fixed inner edge.
    r=np.tan(.8)
    f=1+r*r
    a=1+r*r/(3*f)
    g=440*437*f*f*a/(2*r**7)
    for shrink in (1,10,100):
        d = WIDTH/shrink
        _,fields = echo(n=21,ns=58,d=d,count=1)
        # At Y=1 use exact polynomial convolution in the frozen limit.
        # ∫_0^1 db m(b) ∫_0^(1-b) dz (1-b-z)^4 [4z(1-z)]^5/4!
        b,_,_,w=grid(32)
        z=(1-b[:,None])*b[None,:]
        m = (mass(b)*w) @ (((1-b[:,None]-z)**4*pulse(z)[0])@w*(1-b))
        defect=max(abs(fields[:,-1]/(-g*d**5*m/factorial(4))-1))
        print(shrink,'relative error from frozen limit',defect)
        # Keep position dependence and the first correction to the incoming
        # wave and to the returning transfer, before the O(d^2) propagation tail.
        R = np.tan(.8+d*b/2)
        F = 1+R*R
        A = 440*437*F**2*(1+R*R/(3*F))/(2*R**7)
        h = 4*R-.5*((440+.75)*(1/np.tan(EMIT)-1/R)-(R-np.tan(EMIT))/4)
        q = 1-b[:,None]-z
        integral = ((q**4*(1+d*h[:,None]*q/5)*pulse(z)[0])@w)*(1-b)
        approx = -d**5*(mass(b)@(w*A*integral))/factorial(4)
        residual = max(abs(fields[:,-1]/approx-1))
        print('first correction error',residual)
        assert .008 < shrink*defect < .0083
        assert 2.6e-5 < shrink**2*residual < 2.8e-5
