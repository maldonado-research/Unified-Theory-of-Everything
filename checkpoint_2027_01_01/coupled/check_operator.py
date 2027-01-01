"""Weighted quadrature, interpolation and manufactured transport on nonuniform time grids."""
from math import comb

import numpy as np
from scipy.special import beta

from evolve import operators, rule, times_for, weights


def quadrature():
    for size in (4,6,9,12,18):
        for left,right in [(0.,0.),(.5,.5),(.5,2.5)]:
            x,w=rule(size,right,left).T
            assert np.all((x>0)&(x<1)&(w>0))
            for j in range(2*size):
                value=w@(x**j)
                exact=beta(j+left+1,right+1)
                assert abs(value/exact-1)<1.e-12


def check(order,D):
    times=times_for(D,4.781,8)
    depth=np.linspace(0,D,9)
    assert np.ptp(np.diff(times))>D
    T=times[-1]
    sample=np.concatenate([times,(times[1:]+times[:-1])/2])
    index,w=weights(times,sample,order)
    assert index.min()>=0 and index.max()<len(times)
    for power in range(order):
        value=np.sum(w*(times[index]/T)**power,axis=-1)
        np.testing.assert_allclose(value,(sample/T)**power,rtol=0,atol=1e-11)
    t,d,outward,inward,vertical=operators(times,depth,order)
    # For sources t^a d^b integrate the binomial expansion along each past path.
    worst=0.
    for a,b in [(0,0),(1,0),(0,1),(2,3),(order-1,order-1)]:
        source=(t/T)**a*(d/D)**b
        direct=t*source/(a+1)
        worst=max(worst,np.max(abs(outward(source)-direct))/T)
        for speed,integrate in [(2,inward),(1,vertical)]:
            span=np.minimum(t,d/speed)
            total=np.zeros_like(t)
            for i in range(a+1):
                tx=comb(a,i)*(t/T)**(a-i)*(-span/T)**i
                for j in range(b+1):
                    dx=comb(b,j)*(d/D)**(b-j)*(-speed*span/D)**j
                    total+=tx*dx/(1+i+j)
            exact=span*total
            worst=max(worst,np.max(abs(integrate(source)-exact))/D)
    print('Order',order,'delay',D,'largest normalized error',format(worst,'.3g'))
    assert worst<3e-11


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    quadrature()
    for order in (4,6,8):
        for delay in (.01,.00125):
            check(order,delay)
