"""Recreate the curve and check a second integration in areal radius."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from sphere import names, solve, data, density, pressure


def edge():
    # Evolve the mass directly from a small-radius regular expansion.
    e=1e-5
    def rhs(r,z):
        x,m=z
        return [2*x*(m+r**3*pressure(x)/2)/(r*(r-2*m)),r*r*density(x)/2]

    def surface(r,z):
        return z[0]-2
    surface.terminal=True
    sol=solve_ivp(rhs,(e,8.),(1+7*e**2/33,e**3/6),events=surface,
                  method='DOP853',max_step=0.01,rtol=1e-13,atol=1e-18)
    assert sol.status==1
    return sol.t[-1],sol.y[1,-1]


if __name__=='__main__':
    table=Path(__file__).with_name('velocities.csv')
    assert table.read_text().splitlines()[0].split(',')==names
    raw=np.loadtxt(table,delimiter=',',skiprows=1)
    assert raw.shape==(41,9)
    r,m=edge()
    assert abs(r-5.618235511335)<1e-9 and abs(m-0.350656745590)<1e-10
    for step,tol,n in [(1/256,5e-13,64),(1/512,1e-13,96)]:
        profile=solve(step,tol)
        y,d=profile(2.)
        assert abs(r-y**.5)<1e-9 and abs(m-d*y**1.5)<1e-10
        vals=data(profile,n)
        assert np.allclose(vals,raw,rtol=1e-10,atol=0)
        x,y,F,rho,P,A,B,C,tail=vals.T
        assert np.all(np.diff(y)>0) and np.all(F>=x**-2-1e-14)
        assert np.all(np.diff(rho)<0) and np.all(np.diff(tail)<0)
        assert np.all(A[:-1]>0) and A[-1]==B[-1]==C[-1]==tail[-1]==0
        assert np.flatnonzero(B[:-1]*B[1:]<0).tolist()==[3]
        assert np.flatnonzero(C[:-1]*C[1:]<0).tolist()==[1,10]
        recovered=(A-3*B+3*C/8)[1:]/(1.5*np.sqrt(x[1:])*y[1:]**2)
        assert np.allclose(recovered,tail[1:],rtol=1e-10,atol=0)
    print('Areal radius and mass',r,m,'surface F',1-2*m/r)
    print('Both numerical grids, signs and reconstructed tails passed.')
