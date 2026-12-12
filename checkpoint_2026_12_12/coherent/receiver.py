"""Capped capture and finite rotation, using physical energies and donor rapidity."""
import json
from math import asinh, cos, pi, sin, sqrt, log
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp, quad

from check_gate import threshold, reserve, deadline_y, barrier_threshold

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'wave_capture'))
import simulate as s

CAPS = np.array([40., 50., 60., 80., 100., 200., 400., 500., 800.])
COUNT = len(CAPS)
DURATION = 4*pi/s.OMEGA
RATE = 5000.


def launch_rhs(t, z):
    a, H, e, R, alpha, X1, X2, v1, v2 = z[:9]
    m = s.E0*(1+X1*X1+X2*X2+v1*v1+v2*v2)/2
    v = sqrt(1+R*R)*np.sinh(alpha+log(m/s.E0))
    beta = sqrt(1+R*R+v*v)
    mu = 4*m*(beta-m/R**2)
    bs = beta+v-2*m/R**2
    sigma = bs/(a*(1+e+H))
    signal = -s.G1*v1-s.G2*v2
    J = sigma*sqrt(s.E0*a)*signal
    power = J*J/a**4
    X = z[11:11+COUNT]
    gap = abs(J)-CAPS*X
    # Branch form avoids the removable zero-over-zero at first light.
    unmatched = np.maximum(gap, 0.)
    rate = CAPS*(abs(J)+gap)
    np.divide(J*J, X, out=rate, where=gap < 0)
    return np.array([H*a/sigma,
                     (1/a**2-2*mu/a**4-4*(1+e)*e-power)/sigma,
                     (power-4*H*e)/sigma, v,
                     -R*beta/(1+R*R)-2*m/R**3, s.OMEGA*v1, 4*s.OMEGA*v2,
                     -s.OMEGA*X1+s.G1*signal/2, -4*s.OMEGA*X2+s.G2*signal/2,
                     -2*s.E0*signal**2*bs, 1/sigma, *(rate/sigma),
                     *(unmatched**2/sigma)])


def launch(factor, fine):
    angle = s.ANGLE0+factor*(s.ANGLE1-s.ANGLE0)
    beta0 = s.MU0/(4*s.E0)+s.E0/s.R0**2
    alpha = asinh(sqrt(beta0**2-1-s.R0**2)/sqrt(1+s.R0**2))
    state = [*s.arrive(), 0., s.R0, alpha, cos(angle), sin(angle), 0., 0.,
             s.MU0, 0., *np.zeros(2*COUNT)]
    sol = solve_ivp(launch_rhs, [0., DURATION], state, method="DOP853",
                    max_step=DURATION/(512 if fine else 220),
                    rtol=1e-12 if fine else 3e-10, atol=2e-17 if fine else 2e-15)
    assert sol.success
    z = sol.y
    a, H, e, R, alpha, X1, X2, v1, v2, mu = z[:10]
    m = s.E0*(1+X1*X1+X2*X2+v1*v1+v2*v2)/2
    beta = np.sqrt(1+R*R)*np.cosh(alpha+np.log(m/s.E0))
    assert max(abs(mu-4*m*(beta-m/R**2))) < 1e-9
    assert min(a-R) > 0 and max(H) < 0 and min(e) >= 0
    X, S = z[11:11+COUNT], z[11+COUNT:]
    balance = np.max(abs(S+.5*X**2-a**4*e))
    constraint = max(abs(H**2+1/a**2-e*(2+e)-mu/a**4))
    assert balance < 1e-8 and constraint < 1e-10
    assert np.min(np.diff(S)) > -1e-12
    a, H, e, mu = a[-1], H[-1], e[-1], mu[-1]
    # Use the accumulated loss integral to preserve a small, nonzero thermal seed.
    loss = S[:, -1]/(e*a**4)
    assert np.all(np.diff(loss) < 0) and 0 < min(loss) and max(loss) < 1
    return dict(factor=factor, a=a, H=H, e=e, mu=mu, elapsed=z[10,-1],
                threshold=threshold(a,H,mu,e), barrier=barrier_threshold(a,H,mu,e),
                eta=list(1-loss), loss=list(loss),
                constraint=constraint, balance=balance)


def release(row, cap, law, fine, rotation=RATE, wait=0.):
    a, H, mu, e = (row[k] for k in ('a','H','mu','e'))
    loss = row["locked"] if cap is None else row["loss"][list(CAPS).index(cap)]
    eta = 1-loss
    initial = [a,H,0.,0.,sqrt(2*eta*e),loss*e]
    t0 = 0.
    drive = False
    climbing = True
    assert law in ('thermal','constant','free','staged')
    def equation(t, z):
        a, H, phi, u, x, r = z
        if climbing:
            # Continue the cubic for trial steps overshooting the crest event.
            q = phi/s.WIDTH
            V, slope = s.HEIGHT*q*q*(3-2*q), 6*s.HEIGHT*q*(1-q)/s.WIDTH
        else:
            V, slope = s.potential(phi)
        E = V+(u*u+x*x)/2+r
        g = 500*max(0.,r)**.75 if law=='thermal' else float(law=='constant')
        if law=='staged':
            g = 1+7*min(1.,max(0.,(phi-s.WIDTH)/s.SHOULDER))
        omega = rotation*sin(rotation*(t-wait))**2 if drive else 0.
        return [a*H, 1/a**2-2*mu/a**4-(1+E)*(3*u*u+2*x*x+4*r),
                u, -slope-(3*H+g)*u+omega*x, -omega*u-2*H*x, g*u*u-4*H*r]
    def crest(t, z):
        return z[2]-s.WIDTH
    def shoulder(t, z):
        return z[2]-s.WIDTH-s.SHOULDER
    def stall(t, z):
        return z[3]
    def turn(t, z):
        return z[1]
    def fall(t, z):
        return z[1]
    def inner(t, z):
        return z[0]-sqrt(2*mu)
    shoulder.terminal = crest.terminal = stall.terminal = fall.terminal = inner.terminal = True
    turn.direction = 1
    stall.direction = fall.direction = inner.direction = -1
    segments = []
    def evolve(end, step, events=None):
        nonlocal initial,t0
        res = solve_ivp(equation, [t0,end], initial, method="DOP853", events=events,
                        rtol=1e-11 if fine else 5e-10, atol=1e-16 if fine else 3e-15,
                        max_step=step if fine else 2*step)
        assert res.success
        initial, t0 = res.y[:,-1], res.t[-1]
        segments.append(res.y)
        return res
    if wait > 0:
        res = evolve(wait,.002)
        assert max(res.y[1]) < 0 and initial[0] > sqrt(2*mu)
    drive = True
    rot = evolve(wait+pi/rotation, .025/rotation)
    assert min(rot.y[3]) >= -1e-14 and max(rot.y[2]) < s.WIDTH
    drive = False
    up = evolve(t0+.2,.00009,[crest,stall,inner])
    assert up.status == 1 and max(up.y[1]) < 0
    bounce = turn_radius = None
    if len(up.t_events[0]) == 0:
        assert len(up.t_events[1]) and initial[2] < s.WIDTH
        status = 'stalled'
    else:
        climbing = False
        smooth = evolve(t0+.2,.00003,[shoulder,stall,inner])
        assert len(smooth.t_events[0]) and max(smooth.y[1]) < 0
        arc = evolve(120.,.09,[turn,fall,inner])
        if len(arc.t_events[0]):
            bounce = arc.t_events[0][0]
            turn_radius = arc.y_events[0][0,0]
            status = 'temporary' if len(arc.t_events[1]) else 'expanding'
            assert status=='temporary' or (t0==120 and initial[1]>0)
        else:
            assert len(arc.t_events[2]) and initial[1] < 0
            status = 'failed'
    radius, rate, phi, u, x, r = np.hstack(segments)
    energy = np.array([s.potential(z)[0] for z in phi])+(u*u+x*x)/2+r
    constraint = max(abs(rate**2+radius**-2-mu/radius**4-energy*(2+energy)))
    assert constraint < 1e-9 and min(r) > 0
    assert min(np.diff(radius**4*r)) > -1e-9
    slack = reserve(a,H,mu,e,eta)
    if bounce is not None:
        assert slack > 0 and eta > row["barrier"]
    return dict(factor=row['factor'],cap=cap,law=law,rotation=rotation,wait=wait,
                seed=loss*e,status=status,turn=bounce,turn_radius=turn_radius,
                stop=t0,radius=initial[0],H=initial[1],phi=initial[2],
                constraint=constraint,slack=slack)


def deadline(row, cap):
    a, H, mu, e = (row[k] for k in ('a','H','mu','e'))
    eta = row['eta'][list(CAPS).index(cap)]
    lo = a**-2
    hi = deadline_y(a,H,mu,e,eta)
    total = a**4*e
    def clock(y):
        value = H*H+(mu+2*total)*(y*y-lo*lo)+total**2*(y**4-lo**4)-(y-lo)
        return .5/(y*sqrt(value))
    return quad(clock,lo,hi,epsabs=1e-13,epsrel=1e-13)[0]


def calculate(fine):
    rows, release_rows, controls = [], [], []
    for i in range(-6,11):
        row = launch(i/4,fine)
        rows.append(row)
        if i in (0,4):
            for cap in CAPS:
                for law in ('constant','thermal'):
                    release_rows.append(release(row,int(cap),law,fine))
            row['deadlines'] = [deadline(row,cap) for cap in CAPS]
            for cap in (100,500,800):
                controls.append(release(row,cap,'free',fine))
            for rotation in (1000.,2500.,10000.):
                controls.append(release(row,100,'constant',fine,rotation))
            for wait in (.05,.1,.15,.2):
                controls.append(release(row,100,'constant',fine,wait=wait))
        else:
            release_rows.append(release(row,100,'constant',fine))
    return dict(caps=[int(f) for f in CAPS],launches=rows,release=release_rows,controls=controls)


def compare(first, second):
    assert first.keys()==second.keys() and first['caps']==second['caps']
    for key in ['launches','release','controls']:
        assert len(first[key])==len(second[key])
        for row,ref in zip(first[key],second[key]):
            assert row.keys()==ref.keys()
            for k,x in row.items():
                if isinstance(x,str) or x is None:
                    assert x==ref[k]
                elif k not in ('constraint','balance'):
                    np.testing.assert_allclose(x,ref[k],rtol=5e-6,atol=2e-10 if k!='loss' else 1e-13)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    coarse, fine = calculate(False), calculate(True)
    compare(coarse,fine)
    if len(sys.argv)==3 and sys.argv[1]=='--output':
        Path(sys.argv[2]).write_text(json.dumps(fine,indent=2,allow_nan=False)+'\n')
    elif len(sys.argv)==1:
        compare(fine,json.loads((HERE/'RECEIVER.json').read_text()))
    else:
        raise SystemExit("usage: receiver.py [--output PATH]")
    print("Launches and post-pulse comparisons",len(fine['launches']),len(fine['release']),len(fine['controls']))
