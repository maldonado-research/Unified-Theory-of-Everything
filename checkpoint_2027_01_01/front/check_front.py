"""Angular stress and an independent causal integration for a frozen streaming source."""
from math import factorial

import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as s


def angular():
    # Fourier mean, exact Laurent constant over the momentum azimuth.
    z,a,b=s.symbols('z a b')
    x=(z+1/z)/2
    y=(z-1/z)/(2*s.I)
    mean=lambda p:s.expand(p*(a*(x*x-y*y)+2*b*x*y)).coeff(z,0)
    assert all(mean(p)==0 for p in [1,x,y,x*x+y*y])
    assert [mean(p) for p in [x*x,x*y,y*y]]==[a/4,b/4,-a/4]
    v=s.Symbol('v')
    for j in range(1,10):
        drive=v**(2*j-1)*(1-v**2)
        assert drive+drive.subs(v,-v)==0
        assert s.cancel((drive/(1-v)-drive/(1+v))/2-v**(2*j))==0


def wave():
    # Integrate q_tt-q_zz=2 S with zero data over the backward light triangle.
    # Radius and lapse frozen at one. Each advected stress has a(velocity)/4.
    # z_o=2. The original initial edge is z=0 and has a subleading term too.
    nodes,weights=leggauss(10)
    speeds=np.array([-.72,-.25,.25,.72])
    mass=np.array([.6,.4,.4,.6])
    for p in (2,3,5):
        for j in (1,2,4):
            drive=speeds**(2*j-1)*(1-speeds**2)
            assert abs(mass@drive)<1e-16
            def metric(delay):
                total=0.
                for v,coef in zip(speeds,mass*drive/4):
                    limit=delay/(1-v)
                    t=limit*(1+nodes)/2
                    # free source at (t,z) is supported up to z=v*t
                    left=t-delay
                    width=v*t-left
                    assert np.all(2+(2+delay-t)>v*t)
                    z=left[:,None]+width[:,None]*(1+nodes)/2
                    depth=v*t[:,None]-z
                    integrand=depth**p*(1+.3*depth)
                    total+=coef*limit/4*(weights@(width*(integrand@weights)))
                return total
            # Extract the first coefficient from the metric before converting to tide.
            leading=2*metric(.01)/.01**(p+2)-metric(.02)/.02**(p+2)
            tide=-leading*factorial(p+2)/factorial(p)/2
            assert abs(tide/(-mass@(speeds**(2*j))/8)-1)<1e-12
    print('Angular stress, nine causal front integrals and the sixth moment passed.')


if __name__=='__main__':
    angular()
    wave()
