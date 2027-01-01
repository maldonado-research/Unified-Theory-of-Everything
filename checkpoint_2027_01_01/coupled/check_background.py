"""Cross-check optical evolution against integration in x=N² and the vacuum solution."""
import numpy as np
from numpy.polynomial.legendre import leggauss

from evolve import background, times_for
from sphere import solve


def compare(x0,profile):
    D=.01
    dz=1/4096
    fetch,edge,zlo,table=background(x0,D,dz)
    z=np.r_[np.linspace(zlo,0,19),np.linspace(0,edge,65)]
    r,x,rp,n=fetch(z)
    assert np.min(x)>1 and abs(x[-1]-2)<1e-11
    y,d=profile(x)
    F=1-2*y*d
    np.testing.assert_allclose(r**2,y,rtol=1e-10)
    np.testing.assert_allclose(rp**2,x*F,rtol=1e-10)
    P=(2-x)**4/(11*x**2)
    np.testing.assert_allclose(n,np.sqrt(x*y/F)*(d+P/2),rtol=1e-10)
    # Integrate dz/dx directly from the launch. The square map resolves the inner core.
    q,w=leggauss(64)
    s=(1+q)/2
    t=x0+(x[:,None]-x0)*s**2
    Y,B=profile(t.ravel()).reshape(2,*t.shape)
    derivative=np.sqrt((1-2*Y*B)/(Y*t**3))/(2*(B+(2-t)**4/(22*t**2)))
    optical=(x-x0)*(derivative@(w*s))
    error=np.max(abs(optical-z))
    assert error<2e-10
    # Match the asymptotic clock and the exact Schwarzschild optical distance.
    y,d=profile(2.)
    R=np.sqrt(y)
    M=d*R**3
    Ninf=np.sqrt(2/(1-2*M/R))
    offsets=np.r_[0.,.25,1.25,2.,3.]
    assert edge+offsets[-1]<9
    r,x,rp,n=fetch(edge+offsets)
    F=1-2*M/r
    optical=(r-R+2*M*np.log((r-2*M)/(R-2*M)))/Ninf
    np.testing.assert_allclose(optical,offsets,atol=2e-10,rtol=0)
    np.testing.assert_allclose(x,Ninf**2*F,rtol=1e-10)
    np.testing.assert_allclose(rp,Ninf*F,rtol=1e-10)
    np.testing.assert_allclose(n,Ninf*M/r**2,rtol=1e-10)
    # C++ table columns, padding, station placement and front timing.
    assert table.flags.c_contiguous and table.shape[1]==4
    idx=np.arange(0,len(table),211)
    np.testing.assert_allclose(table[idx],np.array(fetch(zlo+idx*dz)).T,atol=1e-13,rtol=0)
    for delay in (D,D/8):
        times=times_for(delay,edge,8)
        for station in (.25,1.25):
            assert np.min(abs(times-delay-edge-station))<2e-15
        assert zlo+2*dz < -4*delay and times[-1]+4*delay < zlo+(len(table)-3)*dz
    print('Launch',x0,'maximum interior optical difference',format(error,'.4g'))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    profile=solve(1/512,2e-13)
    for launch in (1.005,1.025,1.07):
        compare(launch,profile)
