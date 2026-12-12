"""Static barriers from exact polynomials. A separate fixed-energy stress test."""
import json
from math import sqrt
from fractions import Fraction as Q

from scipy.integrate import solve_ivp
from sympy import Rational, symbols, diff, Poly

from autonomous import HERE, W, START, donor, b_field, LAMBDA


def barrier(gap, bracket, energy):
    # Guarded volume law in a frozen element with M=1 and the gate closed.
    p = symbols("p")
    z = p/Rational('.0012')
    V = Rational('.01272')*z**2*(3-2*z)
    w=Rational('.00004')
    v=(p/w-gap)/(1-gap)
    g=Rational('.161')*v**3*(10-15*v+6*v**2)
    U=V-Rational('.161')*g+g*g/2
    d=Poly(diff(U,p),p)
    lo,hi=map(Rational,bracket)
    left,right=map(Rational,energy)
    assert d.eval(lo)>0 and d.eval(hi)<0
    assert d.count_roots(lo,hi)==1
    assert d.count_roots(w*gap,lo)==int(gap==0)
    # No root of either energy-level polynomial anywhere in the bracket.
    assert left<U.subs(p,lo)<right
    for target in (left,right):
        assert Poly(U-target,p).count_roots(lo,hi)==0
    return left,right


def stress(row, displacement, gap, fine):
    # At cutoff keep a,H,mu,D,rho,e fixed. Pay for displacement from x.
    mu=row['mu']
    V=donor.potential(displacement)[0]
    x=sqrt(row['x']**2-2*V)
    def rhs(t,y):
        a,H,p,u,x,D,rho=y
        pot,force=donor.potential(p)
        e=pot+(u*u+x*x)/2+D+rho
        # Stop at D/M² = START. Before then only the main coupling acts.
        b=b_field(p,0.,(4.7/a)**2,START,2e-7,50.,gap)
        return [a*H,a**-2-2*mu/a**4-(1+e)*(3*u*u+2*x*x+4*(D+rho)),
                u,b*x-force-(3*H+1)*u,-b*u-(2*H+LAMBDA)*x,
                LAMBDA*x*x-4*H*D,u*u-4*H*rho]
    def gate(t,y):
        return y[5]*(y[0]/4.7)**4-START
    def exit_field(t,y):
        return y[2]-W
    gate.terminal=exit_field.terminal=True
    sol=solve_ivp(rhs,(0.,.01),[row['a'],row['H'],displacement,0.,x,row['D'],row['rho']],
                  method='DOP853',events=[gate,exit_field],max_step=5e-6 if fine else 1e-5,
                  rtol=1e-11 if fine else 1e-9,atol=1e-17 if fine else 1e-15)
    assert sol.success and sol.status==1 and min(sol.y[1])>-.017
    for a,H,p,u,x,D,rho in sol.y.T:
        E=donor.potential(p)[0]+(u*u+x*x)/2+D+rho
        assert abs(H**2-E*(2+E)-mu/a**4+a**-2)<1e-10
    return bool(len(sol.t_events[1])),sol.t[-1]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    unguarded=barrier(0,('4.3629e-9','4.3630e-9'),('1.6812e-13','1.6813e-13'))
    guarded=barrier(Rational('.04'),('1.6806e-6','1.6807e-6'),('7.2387e-8','7.2388e-8'))
    assert guarded[0]>430000*unguarded[1]
    q=Q(1,750)
    assert Q('.01272')*q*q*(3-2*q)>Q('6.77e-8')
    data=json.loads((HERE/'AUTONOMOUS.json').read_text())
    counts = [0,0]
    for name in ('center','offset','orthogonal'):
        row=next(r for r in data['volume'] if r['name']==name)
        for gap in (0.,.04):
            for displacement in (1e-8,1e-7,5e-7,1e-6,1.5e-6):
                early,t=stress(row,displacement,gap,True)
                b,s=stress(row,displacement,gap,False)
                assert b==early and abs(t-s)<1e-9
                counts[int(gap>0)] += int(early)
                if gap:
                    assert not early
                print(name,gap,displacement,'early exit' if early else 'gate first',round(t,10))
    assert counts == [8,0]
