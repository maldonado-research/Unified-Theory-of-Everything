"""Radial inversion, null propagation on synthetic tubes and calibrated table."""
import csv
from math import comb
from pathlib import Path

import sympy as sp
from scipy.integrate import solve_ivp


def radial():
    r,t=sp.symbols('r t')
    for n in range(2,14):
        u=sp.symbols('u0:'+str(n+1))
        T=sum(comb(n-1,b)*u[b] for b in range(n))
        Phi=sum(comb(n-1,b-1)*u[b] for b in range(1,n+1))
        LT=sum(comb(n-1,b)*((2*n-2*b-1)*u[b+1]-(2*b+2)*u[b]) for b in range(n))
        assert sp.expand(LT+2*T-Phi)==0
        # Generate a smooth nonconstant radial profile and all its angular
        # components by transport, then reconstruct from the radial tide.
        moments=[sp.Poly((1-r*r)**(n+3),r)]
        for b in range(n):
            m=moments[-1]
            moments.append(sp.Poly((r*m.diff().as_expr()+(2*b+2)*m.as_expr())/(2*n-2*b-1),r))
        values=dict(zip(u,[m.as_expr() for m in moments]))
        g=sp.expand((Phi-T).xreplace(values))
        back=sp.integrate(g.subs(r,r*t),(t,0,1))
        assert sp.expand(back-T.xreplace(values))==0
        assert sp.expand(g+back-Phi.xreplace(values))==0
        if n==2:
            assert sp.expand((Phi-T)*(-1)/2-(u[0]-u[2])/2)==0


def tube(ell,n,legs):
    # a0 = 1 + B(s) t + C(s) t^2. a1 = a0 - H(s) t^(n+1).
    # E1-E0 = (n+1)n H t^(n-1) + O(t^n), j at emission = (n+1)!.
    # Evolve t0 and the differences directly to avoid subtracting almost equal times.
    # The used coordinate is initial path length z. Direction reverses on leg two.
    start=[0.,0.,0.]
    for leg in range(legs):
        def rhs(z,state):
            t,dt,dlog=state
            s=z if not leg else 2*ell-z
            B,C,H=-.31+.2*s,.17-.1*s,1+.4*s
            t1=t+dt
            return (1+B*t+C*t*t,dt*(B+C*(t1+t))-H*t1**(n+1),
                    -2*C*dt+(n+1)*H*t1**n)
        sol=solve_ivp(rhs,(leg*ell,(leg+1)*ell),start,method='DOP853',
                      atol=1e-45,rtol=5e-13,max_step=ell/12)
        assert sol.success
        start=sol.y[:,-1]
    _,time,freq=start
    length=legs*ell
    assert time<0<freq
    return (freq/length**(n+1),-time*(n+2)/length**(n+2),
            -time/(length*freq)*(n+2))


def check():
    for n in range(2,8):
        for legs in [1,2]:
            # The first neglected term in each normalized result is O(ell).
            rows=[tube(ell,n,legs) for ell in [1e-3,5e-4,2.5e-4]]
            for a,b,c in zip(*rows):
                assert abs(c-1)<.001 and abs(2*c-b-1)<2e-6
                assert abs(2*b-a-1)<8e-6
    with Path(__file__).with_name('velocities.csv').open() as f:
        coeff=[(float(d['A'])-float(d['C']))/96 for d in csv.DictReader(f)]
    assert [i for i,(a,b) in enumerate(zip(coeff,coeff[1:])) if a*b<0]==[1,10]
    assert abs(coeff[0]+1.75653331e-12)<1e-20 and coeff[-1]==0
    print('Short-link coefficients at x = 1, 1.010, 1.055',coeff[0],coeff[2],coeff[11])


if __name__=='__main__':
    radial()
    check()
    print('Radial inversion and one-way and reflected null tests passed.')
