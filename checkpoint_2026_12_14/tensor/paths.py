"""Match the end of the pulse to a quiet dust donor and trace radial null paths."""
from fractions import Fraction as Q
from math import asinh, atan, cos, isqrt, log, log1p, sin, sinh, sqrt
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if not (ROOT/'checkpoint_2026_12_13/bath').is_dir():
    ROOT = ROOT/'Unified-Theory-of-Everything'
BATH = ROOT/'checkpoint_2026_12_13/bath'
sys.path.insert(0, str(BATH))
import bath
from autonomous import END, donor

LAUNCH = {r['name']: r for r in bath.ROWS}
TURNS = {r['name']: r for r in json.loads((BATH/'BATH.json').read_text()) if r['rate'] == 100}


def horizon(mu):
    return sqrt((sqrt(1+4*mu)-1)/2)


def tortoise(r, mu):
    """Exterior radial null coordinate x, normalized to 0 at spatial infinity."""
    r = np.asarray(r)
    a = horizon(mu)
    b = sqrt(1+a*a)
    return -(a*np.arctanh(a/r)+b*np.arctan(b/r))/(a*a+b*b)


def emission(angle, fine):
    """Replay just the incident matter, retaining the donor at last emission."""
    E0, R0, G1, G2, omega = donor.E0, donor.R0, donor.G1, donor.G2, donor.OMEGA
    beta0 = donor.MU0/(4*E0)+E0/R0**2
    alpha0 = asinh(sqrt(beta0**2-1-R0**2)/sqrt(1+R0**2))

    def unpack(y):
        R, alpha, X, Y, u, v = y
        m = E0*(1+X*X+Y*Y+u*u+v*v)/2
        dR = sqrt(1+R*R)*sinh(alpha+log(m/E0))
        return m, dR, sqrt(1+R*R+dR*dR)

    def system(s, y):
        R, alpha, X, Y, u, v = y
        m, dR, beta = unpack(y)
        q = -G1*u-G2*v
        return dR, -R*beta/(1+R*R)-2*m/R**3, omega*u, 4*omega*v, \
            -omega*X+G1*q/2, -4*omega*Y+G2*q/2

    sol = solve_ivp(system, (0., END), [R0,alpha0,cos(angle),sin(angle),0.,0.],
                    method='DOP853', max_step=END/(640 if fine else 320),
                    rtol=3e-12 if fine else 3e-11, atol=1e-16 if fine else 1e-15)
    assert sol.success
    y = sol.y[:, -1]
    R = y[0]
    m, dR, beta = unpack(y)
    assert 4.6931 < R < 4.6966 and dR < 0
    return R, m, dR, 4*m*(beta-m/R**2)


def _wall(row, fine):
    mu = row['mu']
    t0 = 0.
    y0 = np.array([row['a'],row['H'],0.,0.,row['x'],row['D'],row['rho'],0.,0.,0.])
    gate = -50*log1p(-2*(bath.START*(4.7/row['a'])**4-row['D'])/row['x']**2)
    active = False
    times, states, slopes = [], [], []
    max_error = 0.

    def rates(y):
        a,H,p,u,x,D,r,Z,E,t = y
        V,dV = donor.potential(p)
        c = a/4.7
        F = 1+a*a-mu/a**2
        R = x*x/2+D+r+E/c**4
        e = V+u*u/2+R
        v = H/(1+e)
        g = bath.g(p)
        b = bath.b_field(p,D,1/c**2,bath.START,bath.RISE,bath.SEED,.04) if active else 0.
        dt = F/(a*(1+e))
        Qm = 3*u*u+4*R
        dH = a**-2 - 2*mu/a**4 - (1+e)*Qm
        derivative = np.array([a*H,dH,u,x*b-dV-3*H*u-g*Z/c**4,
                              -b*u-(2*H+.01)*x,.01*x*x-4*H*D,-4*H*r,
                              100*(g*u-Z/c),g*Z*u,1.])*dt
        dv = dt*(dH/(1+e)+v*v*Qm)
        return derivative, [a,v,t], [F*v,dv,dt], abs(H*H+a**-2-mu/a**4-e*(2+e))

    def segment(index, level, step):
        nonlocal t0, y0, max_error
        def hit(T, y):
            return y[index]-level
        hit.direction = 1
        hit.terminal = True
        sol = solve_ivp(lambda T,y:rates(y)[0], (t0,2.), y0, method='DOP853',
                        max_step=step if fine else 2*step, events=hit,
                        rtol=2e-12 if fine else 2e-11, atol=1e-16 if fine else 1e-15)
        assert sol.status == 1
        for T, y in zip(sol.t, sol.y.T, strict=True):
            if times and T == times[-1]:
                continue
            _, state, slope, error = rates(y)
            max_error = max(error, max_error)
            times.append(T)
            states.append(state)
            slopes.append(slope)
        t0, y0 = sol.t[-1], sol.y[:, -1]

    segment(9,gate,2e-5)
    active = True
    segment(2,bath.W,1e-6)
    segment(2,bath.CREST,1e-5)
    segment(2,bath.SHOULDER,1e-6)
    segment(1,0.,5e-4)
    assert max_error < 1e-9 and min(np.array(states)[:,1]) > -.017
    return CubicHermiteSpline(times,states,slopes), t0, max_error


class History:
    def __init__(self, name, fine):
        row = LAUNCH[name]
        self.name = name
        self.mu = mu = row['mu']
        self.horizon = horizon(mu)
        self.emission_R,self.m,self.emission_speed,mcheck = emission(row['angle'], fine)
        assert abs(mu-mcheck) < 1e-10
        self._wall,self.end,self.constraint = _wall(row, fine)
        self.delay = tortoise(row['a'],mu)-tortoise(self.emission_R,mu)
        assert 0 < self.delay < .0004
        self._donor = self._dust(fine)
        a,v,t = self.wall(self.end)
        assert abs(t-TURNS[name]['end']) < 3e-7
        assert abs(a-TURNS[name]['radius']) < 1e-8 and abs(v) < 1e-13

    def _dust(self,fine):
        m,mu = self.m,self.mu
        def rhs(T,y):
            R = y[0]
            bi = mu/(4*m)+m/R**2
            bo = bi-2*m/R**2
            F = 1+R**2-mu/R**2
            w = -sqrt(1-F/bo**2)
            return w*F, F*bi/(bo*(1+R**2))

        def segment(start, end, R):
            sol = solve_ivp(rhs,(start,end),[R,0.],method='DOP853',
                            max_step=.0004 if fine else .0008,
                            rtol=1e-13 if fine else 1e-12,atol=1e-15)
            assert sol.success
            return sol
        r0 = segment(-self.delay,0.,self.emission_R).y[0,-1]
        sol = segment(0.,self.end,r0)
        R,ti = sol.y
        assert np.min(R) > self.horizon
        bi = mu/(4*m)+m/R**2
        bo = bi-2*m/R**2
        F = 1+R**2-mu/R**2
        w = -np.sqrt(1-F/bo**2)
        assert np.all(w<-.09) and np.min(w)>-1.
        dw = -F/(2*bo**2)*(2*R+2*mu/R**3-4*m*F/(R**3*bo))
        return CubicHermiteSpline(sol.t, np.column_stack((R,w,ti)),
                                   np.column_stack((w*F,dw,F*bi/(bo*(1+R**2)))))

    def _sample(self, curve, T):
        if np.ndim(T)==0:
            if not -1e-10 <= T <= self.end+1e-10:
                raise ValueError('Outside the sampled interval')
            return tuple(curve(T))
        T = np.asarray(T)
        if np.any((T < -1e-10) | (T > self.end+1e-10)):
            raise ValueError('Outside the sampled interval')
        return tuple(np.moveaxis(curve(T),-1,0))

    def wall(self,T):
        """Wall radius, tortoise speed and elapsed wall proper time."""
        return self._sample(self._wall,T)

    def donor(self,T):
        """Donor radius, exterior tortoise speed and elapsed interior time."""
        return self._sample(self._donor,T)


def history(name='center',fine=True):
    return History(name,fine)


def clock_bound():
    """Endpoint inequalities in PATHS.md. All inputs here are exact rationals."""
    c, l, u = Q('4.82'), Q('1.61'), Q('4.6966')
    m0 = Q('0.9781151496823585')/2
    m1 = m0*Q('1.000001')
    assert l*l*(1+l*l)<Q('9.391')
    assert Q('9.391')/(4*m1)+m0/u**2>c
    assert c**2>1+u*u
    # Magnitude of the donor speed is always larger than 0.08.
    assert Q('9.402')/(4*m0)<5
    assert Q('9.391')/(4*m1)-m1/l**2>Q('4.59')
    assert c**2-1-u*u>Q('.08')**2*25
    # Maximum increase in exterior advanced time from emission to horizon.
    dr = (u-l)/256
    budget = Q(0)
    for j in range(1,257):
        k2 = c*c-1-(l+j*dr)**2
        k = Q(isqrt(int(k2*10**18)),10**9)
        assert k*k<=k2
        budget += dr/(k*(Q('4.59')+k))
    assert budget < Q('.1625')
    assert Q('.1625')*Q('4.7')*Q('1.033')<Q('.79')
    a = Q('4.7')
    assert a*a<4*Q('9.391')
    assert (a**-2-2*Q('9.391')/a**4)*Q('1.97')<Q('.01340')
    # Upper bound on tan of the sweep. Use the monotonicity of atan.
    x, y = Q('1.751'), Q('54.22')
    assert (c*l)**2>x*x*(c*c-1-l*l)
    assert (c*u)**2<y*y*(c*c-1-u*u)
    d = Q('.501')
    sin_lo, sin_hi = d-d**3/6, d-d**3/6+d**5/120
    cos_hi, cos_lo = 1-d*d/2+d**4/24, 1-d*d/2+d**4/24-d**6/720
    assert (y-x)/(1+x*y)<sin_lo/cos_hi
    assert (l-Q('.56'))/(1+l*Q('.56'))>sin_hi/cos_lo
    r = Q('1.36')
    b = Q('4.6931')
    A, B = (b-r)/(1+b*r), (l-r)/(1+l*r)
    assert 0<A*B<1 and (A+B)/(1-A*B)>sin_hi/cos_lo


def diagnostics(h):
    mu, m, end = h.mu,h.m,h.end
    def a(T):
        return tortoise(h.wall(T)[0],mu)
    def x(T):
        return tortoise(h.donor(T)[0],mu)
    def zero(f):
        return brentq(f,0.,end,xtol=1e-15)
    hit = zero(lambda T:T+x(T)-a(0.))
    back = zero(lambda T:T-a(T)-hit+x(hit))
    last = zero(lambda T:T-x(T)-end+a(end))
    send = zero(lambda T:T+a(T)-last-x(last))
    assert 0<hit<back<send<last<end
    r_in,_,T_in = h.donor(hit)
    r_out,_,T_out = h.donor(last)
    early, late = atan(r_in)+T_in, atan(r_out)-T_out
    Ri = h.donor(0.)[0]
    Rb,wb,Tb = h.donor(end)
    ab,_,tb = h.wall(end)
    # Check the two clocks by independent quadratures in R, not in T.
    def inv_speed(R,inside):
        F = 1+R*R
        beta = mu/(4*m)+m/R**2
        speed = sqrt(beta*beta-F)
        if not inside:
            beta -= 2*m/R**2
            F -= mu/R**2
        return beta/(F*speed)
    def integral(lo,hi,inside):
        return quad(inv_speed,lo,hi,args=(inside,),epsabs=1e-13,epsrel=1e-13)[0]
    assert abs(integral(Rb,Ri,True)-Tb)<1e-10
    assert abs(integral(Rb,Ri,False)-end)<1e-10
    assert abs(integral(Ri,h.emission_R,False)-h.delay)<1e-10
    crossing = integral(h.horizon,h.emission_R,True)
    assert 0<Tb<crossing<.501
    assert np.tan(late)>.56 and np.tan((early+late)/2)>1.36
    T = np.linspace(0.,end,2001)
    radius,v,t = h.wall(T)
    R,w,ti = h.donor(T)
    F = 1+radius**2-mu/radius**2
    B = 1+R**2-mu/R**2
    assert min(radius-R)>0 and max(w)<min(v)
    de = max(abs(h._donor(T,1)[:,0]/B-w))
    we = max(abs(h._wall(T,1)[:,0]/F-v))
    assert de<1e-8 and we<1e-8, (de,we)
    return dict(name=h.name,mu=mu,m=m,R_emission=h.emission_R,
                dR_ds_emission=h.emission_speed,last_ray_delay=h.delay,
                R_at_zero=Ri,horizon=h.horizon,R_at_turn=Rb,w_at_turn=wb,
                a_turn=ab,T_turn=end,t_turn=tb,Ti_at_turn=Tb,
                Ti_emission_to_horizon=crossing,
                T_hit=hit,T_return=back,t_return=h.wall(back)[2],
                T_last_launch=send,t_last_launch=h.wall(send)[2],
                T_last_donor=last,R_last_donor=r_out,Ti_last_donor=T_out,
                initial_radius=np.tan(late),return_radius=np.tan((early+late)/2),
                wall_residual=h.constraint,wall_speed_error=we,donor_speed_error=de)


def compare(row, ref):
    assert row.keys()==ref.keys() and row['name']==ref['name']
    for key in row:
        if key not in ('name','wall_residual','wall_speed_error','donor_speed_error'):
            np.testing.assert_allclose(row[key],ref[key],atol=2e-9,rtol=2e-9,
                                       err_msg=str((key, row['name'])))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    clock_bound()
    rows = []
    for name in LAUNCH:
        coarse, fine = history(name,False),history(name,True)
        row = diagnostics(fine)
        compare(row,diagnostics(coarse))
        T = np.linspace(0.,min(coarse.end,fine.end),2049)
        for attr in ('wall','donor'):
            np.testing.assert_allclose(getattr(coarse,attr)(T),getattr(fine,attr)(T),
                                       atol=1e-9,rtol=1e-9)
        rows.append(row)
        print(name,row['t_return'],row['return_radius'],flush=True)
    path=HERE/'PATHS.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        for row,ref in zip(rows,json.loads(path.read_text()),strict=True):
            compare(row,ref)
    else:
        raise SystemExit('usage: paths.py [--write]')
    print('Matched dust and wall on',len(rows),'launches at two resolutions')
