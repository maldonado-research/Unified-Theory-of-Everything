"""Schwarzschild characteristic grid including the compactified endpoint."""
import numpy as np
from scipy.integrate import cumulative_trapezoid


def solve(n,delay,L=4.):
    # M=N_infinity=1. At u=0, w=w0, r=5. Compactify w-w0=2L s/(1-s)^2.
    s=np.arange(n,dtype=np.float64)/n
    u=np.linspace(0,delay,n+1)[:,None]
    tortoise=5+2*np.log(1.5)+L*s/(1-s)**2-u/2
    r=tortoise.copy()
    for _ in range(8):
        r-=(r+2*np.log(r/2-1)-tortoise)*(1-2/r)
    assert np.allclose(r+2*np.log(r/2-1),tortoise,rtol=1e-14,atol=1e-14)
    V=(1-2/r)*(6/r**2-6/r**3)
    kernel=np.empty((n+1,n+1))
    kernel[:,:-1]=V*L*(1+s)/(2*(1-s)**3)
    kernel[:,-1]=0.
    def integrate(a,axis,step):
        return cumulative_trapezoid(a,dx=step,axis=axis,initial=0.)
    B=integrate(kernel,1,1/n)[:,-1]
    assert np.max(np.abs(B-3/r[:,0]+1.5/r[:,0]**2))<1/n**2
    g=(u/delay)**4
    psi=g
    for _ in range(9):
        next_psi=g-integrate(integrate(kernel*psi,1,1/n),0,delay/n)
        err=np.max(abs(next_psi-psi))
        psi=next_psi
    assert err<1e-14
    return (1-psi[-1,-1])/delay


if __name__=='__main__':
    target=(3/5-1.5/25)/5
    series=[]
    for delay in (.08,.04,.02,.01):
        a,b,c=[solve(n,delay) for n in (96,192,384)]
        assert 3.9<(a-b)/(b-c)<4.1
        series.append((4*c-b)/3)
    print('First vacuum correction, normalized',series,'limit',target)
    assert abs(2*series[-1]-series[-2]-target)<2e-7
    assert np.all(np.diff(np.abs(np.array(series)-target))<0)
