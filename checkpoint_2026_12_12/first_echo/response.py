"""Compute the first-echo response as a scaled functional, not a difference of clocks."""
import argparse
import json
from math import asinh, atan2, cos, exp, log, pi, sin, sinh, sqrt, tan
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'wave_capture'
sys.path.insert(0, str(PARENT))
import simulate as src  # archived launch, potential and moving-wall action


def snapshot(name):
    data = json.loads((PARENT/'RESULTS.json').read_text())
    snap = data['t12000'][name+'_adjusted']
    i = 0 if name == 'center' else 1
    mu = next(r['mu'] for r in data['mixtures'] if r['factor'] == i)
    y, r, u, x, d, H, eta = [snap[k] for k in ('y','r','u','x','d','H','eta')]
    E = (u*u+src.M2*x*x)/2
    L = E+src.M2*(x*u+x*x/2)
    assert abs(H*H-(E+r)*(2+E+r)+y-mu*y*y) < 1e-20
    assert E+r+L+d*d < 1.9e-8 and (L+d*d)/r < 1e-10
    assert .0 < H < .0002 and abs(x) < .1 and 0 <= mu < 10 and mu*y < .5
    assert 1e34 < 1/sqrt(y) < 1e35 and abs(d) < 1e-100
    R0, T = r/y**2, eta+atan2(H,sqrt(y))-5
    assert 1e128 < R0 < 1e130 and 4.5 < eta < 4.6 and 1.10 < T < 1.15
    return R0, T, mu


class History:
    """Use conformal time throughout, and a matrix exponential for the donor."""
    def __init__(self, name, fine):
        w, g1, g2 = src.OMEGA, src.G1, src.G2
        matrix = np.array([[0,0,w,0],[0,0,0,4*w],
                           [-w,0,-g1*g1/2,-g1*g2/2],[0,-4*w,-g1*g2/2,-g2*g2/2]])
        self.freq, self.basis = np.linalg.eig(matrix)
        angle = src.ANGLE0 if name == 'center' else src.ANGLE1
        self.coef = np.linalg.solve(self.basis,[cos(angle),sin(angle),0.,0.])
        beta = src.MU0/(4*src.E0)+src.E0/src.R0**2
        alpha = asinh(sqrt(beta*beta-1-src.R0**2)/sqrt(1+src.R0**2))
        initial = [*src.arrive(), *([0.]*10), src.R0, alpha, 0., 0.]
        stop = 4*pi/w

        def rhs(t,z):
            a, radius = z[0], z[12]
            rest, v, beta, mu, ds, j = self.donor(z)
            R = self.wave(z,j)
            return [*(a*src.wall(z,mu,j,True)), a*ds*v,
                    a*ds*(-radius*beta/(1+radius**2)-2*rest/radius**3),
                    a*ds, R*R]

        def cut(t,z): return z[14]-stop
        cut.terminal=True
        options = dict(method='DOP853', dense_output=True, rtol=8e-13 if fine else 2e-11,
                       atol=5e-16 if fine else 1e-14)
        self.lead = solve_ivp(rhs,(0.,.004),initial,events=cut,
                              max_step=4e-6 if fine else 1.2e-5,**options)
        assert self.lead.status == 1
        self.cut = self.lead.t[-1]
        end = self.lead.y[:,-1]
        self.mu = self.donor(end)[3]
        assert self.mu > 9 and abs(end[8]-self.cut)<1e-13
        def coast(t,z):
            return [*(z[0]*src.wall(z,self.mu,0.,True)),self.wave(z,0.)**2]
        self.tail = solve_ivp(coast,(self.cut,2.),np.r_[end[:12],end[-1]],
                              max_step=.002 if fine else .006,**options)
        assert self.tail.success and self.tail.y[-1,-1] < 1

    def donor(self,z):
        R, alpha, s = z[12:15]
        x1,x2,v1,v2 = (self.basis@(self.coef*np.exp(self.freq*s))).real
        rest = src.E0*(1+x1*x1+x2*x2+v1*v1+v2*v2)/2
        v = sqrt(1+R*R)*sinh(alpha+log(rest/src.E0))
        beta = sqrt(1+R*R+v*v)
        mu = 4*rest*(beta-rest/R**2)
        ds = (beta+v-2*rest/R**2)/(z[0]*(1+src.energy(z)+z[1]))
        j = -ds*sqrt(src.E0/z[0]**3)*(src.G1*v1+src.G2*v2)
        return rest,v,beta,mu,ds,j

    @staticmethod
    def wave(z,j):
        a,H,phi,u,r,B,D = z[:7]
        g = src.adjustment(phi,True)[0]
        return a**2.5*(j-src.coupling(phi)*u-3*H*((B+D)/2-g))

    def value(self,t,region):
        if region == 0:
            return 0.
        if region == 1:
            z = self.lead.sol(t)
            return self.wave(z,self.donor(z)[-1])
        return self.wave(self.tail.sol(t),0.)

    def region(self,t):
        return 0 if t < 0 else (1 if t < self.cut else 2)


def integrate(wave, T, gain, delay, fine):
    """Advance the rescaled equations on each smooth piece of the signed input."""
    # p, angular coefficient, G coefficient, W_h, W_j, integral of v*p^2
    z0 = np.zeros(6)
    # Include rapid variation just after cutoff, and the delayed copy of it.
    cuts = {0.,T}
    for shift in (0.,delay):
        for offset in (0., wave.cut, .005, .015):
            if 0 < shift+offset < T:
                cuts.add(shift+offset)
    points = sorted(cuts)
    for left,right in zip(points,points[1:]):
        middle=(left+right)/2
        rh,rj = wave.region(middle),wave.region(middle-delay)
        def rhs(t,z):
            p = z[0]
            h = wave.value(t,rh)
            j = gain*wave.value(t-delay,rj) if gain else 0.
            v = tan(T-t)
            power = 2.25*v*p*p-3*p*j
            return h+j-1.5*v*p, power, 2*v*power,h*h,j*j,v*p*p
        step = (2e-6 if 1 in (rh,rj) else .003) * (1 if fine else 3)
        sol = solve_ivp(rhs,(left,right),z0,method='DOP853',max_step=step,
                        rtol=1e-12 if fine else 2e-11,atol=2e-16 if fine else 2e-14)
        assert sol.success
        z0=sol.y[:,-1]
    p, delta, size, wh, wj, integral = z0
    assert abs(wh-wave.tail.sol(T)[-1]) < 1e-10
    assert wj <= wh+1e-10
    if abs(gain)==1 and delay==0:
        assert abs(wh-wj) < 1e-12
        wj=wh  # The two squared integrands agree pointwise.
    return dict(gain=gain,delay=delay,p_end=p,clock_coefficient=delta,
                radius_squared_coefficient=size,W_h=wh,W_j=wj,
                leading_bulk_mass_gain=2*(wh-wj),integral=integral)


def calculate():
    results={}
    for name in ('center','offset'):
        R0,T,mu=snapshot(name)
        fine,coarse = History(name,True),History(name,False)
        assert abs(fine.mu-mu) < 2e-10
        rows=[]
        for gain,delay in [(0,0),(1,0),(-1,0),(1,.02),(-1,.02),(1,.4),(-1,.4)]:
            r = integrate(fine,T,gain,delay,True)
            check = integrate(coarse,T,gain,delay,False)
            for k in r:
                assert abs(r[k]-check[k]) < 1e-9,(k,r[k],check[k])
            rows.append(r)
        p = rows[0]['p_end']
        assert abs(rows[0]['clock_coefficient']-2.25*rows[0]['integral'])<1e-12
        assert abs(rows[1]['clock_coefficient']+3*p*p)<1e-11
        assert abs(rows[2]['clock_coefficient'])<1e-15
        assert rows[0]['clock_coefficient']>0 and rows[1]['clock_coefficient']<0
        assert rows[3]['clock_coefficient'] < 0 < rows[4]['clock_coefficient']
        assert rows[5]['clock_coefficient'] < 0 < rows[6]['clock_coefficient']
        assert abs(rows[3]['W_j']-rows[4]['W_j'])<1e-10
        # Independent clock-window sensitivity controls for the no-response case.
        for dt in (-2e-8,2e-8):
            shifted = integrate(fine,T+dt,0,0,True)
            assert abs(shifted['clock_coefficient']/rows[0]['clock_coefficient']-1)<1e-5
        values=[fine.tail.sol(t)[-1] for t in [T-2e-8,T,T+2e-8]]
        results[name]=dict(T=T,mu=mu,R0=R0,echo_radius_estimate=sqrt(2*R0)*cos(T),
             W_at_2=fine.tail.y[-1,-1], W_clock_window=values, cases=rows)
    return results


def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:
            compare(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):
            compare(x,y)
    else:
        assert np.isclose(a,b,rtol=2e-8,atol=2e-12), (a,b)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    opts=parser.parse_args()
    result=calculate()
    if opts.output:
        opts.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    else:
        compare(result,json.loads((HERE/'RESPONSE.json').read_text()))
    print('PASS  Two launches, fourteen signed responses, cutoff and mass checks')
