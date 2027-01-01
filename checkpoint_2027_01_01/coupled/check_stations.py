"""Two-radius transfer test for the integrated tide. No launch moments as inputs."""
import csv
from pathlib import Path
from math import sqrt, log

import numpy as np
import sympy as sp

from evolve import initial_sphere


def coefficients(r1,r2,N,M):
    def terms(r):
        a=N*(3*M/r**2-1/r)
        V=N*N*(1-2*M/r)*(6/r**2-6*M/r**3)
        return N*(2/r+1.5*M/r**2),V/4-a*a/2
    g1,h1=terms(r1)
    g2,h2=terms(r2)
    A=g2-g1
    B=h2-h1+A*A/2
    return A,B


def symbolic():
    r,M,N=sp.symbols('r M N',positive=True)
    F=1-2*M/r
    D=lambda expr:N*F*sp.diff(expr,r)
    a=D(N*sp.sqrt(F))/(N*sp.sqrt(F))-D(r)/r
    V=N*N*F*(6/r**2-6*M/r**3)
    assert sp.simplify(D(N*(2/r+3*M/(2*r**2)))-D(a)+V/2)==0
    # Unmeasured coefficients cancel in the spatial transfer.
    assert sp.simplify(-a*(D(a)-V/2)-a*V/2+D(V)/4-D(V/4-a**2/2))==0


def compare(D,trace,A,B,power):
    # Reconstruct the raw integrated response by undoing the D^-4 normalization.
    slope=(trace[:,1]/trace[:,0]-1)/D
    limit=A/(power+1)
    distances=np.abs(slope-limit)
    assert np.all(np.diff(distances)<0)
    assert distances[-1]<.006*abs(limit)
    # Only the first detector enters the interpolant. The second tests it.
    u=D/D[0]
    amplitudes=trace[:,0]*u**(4-power)
    coeff=np.linalg.solve(np.vander(u,4,increasing=True),amplitudes)
    k=power+1+np.arange(4)
    first=A*D[0]*np.sum(coeff/k)
    second=B*D[0]**2*np.sum(coeff/(k*(k+1)))
    gap=trace[0,1]-trace[0,0]
    e1=abs((gap-first)/gap)
    e2=abs((gap-first-second)/gap)
    print('power',power,'first and last slope, limit, fractional gap residuals',
          *[format(f,'.9g') for f in (slope[0],slope[-1],limit,e1,e2)])
    assert e1<.0004 and e2<.000015 and e2<e1/15


def run():
    symbolic()
    R,_,M=initial_sphere(2.)
    N=sqrt(2/(1-2*M/R))
    with Path(__file__).with_name('results.csv').open(encoding='utf-8') as stream:
        rows=list(csv.DictReader(stream))
    D=np.array([.01,.005,.0025,.00125])
    for x in (1.005,1.025,1.07):
        selected=[row for row in rows if float(row['x'])==x and int(row['res'])==24]
        def values(key):
            return np.array([float(row[key]) for row in selected]).reshape(4,2)
        np.testing.assert_allclose(values('D'),np.column_stack((D,D)),atol=0,rtol=1e-14)
        radii=values('radius')
        assert np.max(np.ptp(radii,axis=0))<1e-10
        r1,r2=radii[0]
        assert R<r1<r2
        # Independently infer the optical separation from areal radii.
        distance=(r2-r1+2*M*log((r2-2*M)/(r1-2*M)))/N
        assert abs(distance-1)<1e-10
        A,B=coefficients(r1,r2,N,M)
        print('x',x,'A and B',format(A,'.10g'),format(B,'.10g'))
        compare(D,values('full'),A,B,4)
        compare(D,values('common'),A,B,2)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run()
