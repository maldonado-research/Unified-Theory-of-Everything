"""Independent conformal-time replay of the Drude bath from archived cutoff data."""
import json
from fractions import Fraction as Q
from math import log1p, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
CUTOFF = HERE.parents[1]/'checkpoint_2026_12_12/autonomous/AUTONOMOUS.json'
RATES = (.01,.05,.055,.06,.1, 1., 10., 100., 1000., 10000., 1e6)
A0, W, WIDTH, LOSS = 4.7, 4e-5, 2e-7, .01
GAP, TRIGGER, CREST, HEIGHT = .04, 2.4e-6, .0012, .01272
SHOULDER, MASS2 = 3e-5, .0025
STAR = CREST+SHOULDER/2+sqrt(2*HEIGHT/MASS2)


def clip(s):
    return max(0.,min(1.,s))


def smooth(s):
    return s*s*(3-2*s)


def field(phi):
    """Return potential, slope and coupling to the reservoir."""
    if phi <= CREST:
        v = phi/CREST
        return HEIGHT*smooth(v), 6*HEIGHT*v*(1-v)/CREST, 1.
    if phi < CREST+SHOULDER:
        s = (phi-CREST)/SHOULDER
        r = STAR-CREST-SHOULDER/2 - SHOULDER*s**3*(1-s/2)
        return MASS2*r*r/2, -MASS2*r*smooth(s), sqrt(1+7*s)
    r = STAR-phi
    return MASS2*r*r/2, -MASS2*r, sqrt(8.)


def transfer(phi, d):
    if phi >= W:
        return 0.
    q = clip(phi/W)
    v = clip((q-GAP)/(1-GAP))
    chi = smooth(clip((d-TRIGGER)/WIDTH))
    return 30*.161/(W*(1-GAP))*(v*(1-v))**2 + 50*chi*smooth(1-q)


def crossing(i, level, sign=1, stop=True):
    def test(eta, y):
        return y[i]-level
    test.direction = sign
    test.terminal = stop
    return test


def run(row, rate, fine):
    assert (row['cap'],row['gap'],row['seed'],row['start_density'],row['rise']) == (
        220.,GAP,50.,TRIGGER,WIDTH)
    c0 = row['a']/A0
    unmatched = c0**4*row['rho']
    mu = row['mu']
    y = np.array([0.,c0,c0**2*row['H'],0.,0.,c0**2*row['x'],
                  c0**4*row['D'],0.,0.,0.,c0**4*row['e']])
    # Exact closed-gate time from Xdot=-LOSS X and dd/dt=LOSS X².
    start = -log1p(-2*(TRIGGER-y[6])/y[5]**2)/(2*LOSS)
    eta = 0.
    active = False
    residuals = []

    def rates(z):
        t,c,K,phi,P,X,d,Z,J,B,T = z
        c2, c4 = c*c, c**4
        H,u = K/c2,P/c**3
        V,slope,g = field(phi)
        h = transfer(phi,d) if active else 0.
        R = (X*X/2+d+unmatched+J+Z*Z/(2*rate))/c4
        e = V+u*u/2+R
        kdot = c2*(2*e*(2+e)-(1+e)*(3*u*u+4*R))-1/A0**2
        dphi = P/c2
        rhs = (c,K,c*kdot,dphi,h*X-c4*slope-g*Z,
               -c*LOSS*X-h*dphi,c*LOSS*X*X,rate*(g*dphi-Z),
               Z*Z,g*Z*dphi,c**5*H*(4*V-u*u))
        constraint = H*H+1/(A0*c)**2-mu/(A0*c)**4-e*(2+e)
        return rhs,(constraint,c4*e-T,J+Z*Z/(2*rate)-B)

    rtol = 2e-10 if fine else 4e-9
    atol = rtol*np.array([1e-5,1e-4,1e-5,1e-8,1e-6,1e-5,1e-9,1e-7,1e-9,1e-9,1e-5])

    def segment(duration,step,events=()):
        nonlocal eta,y
        sol=solve_ivp(lambda s,z:rates(z)[0],(eta,eta+duration),y,
                      method='Radau',events=events,rtol=rtol,atol=atol,
                      max_step=step if fine else step*2)
        assert sol.success and sol.status==int(any(ev.terminal for ev in events))
        assert min(sol.y[1])>0 and min(sol.y[6])>0
        assert min(sol.y[8])>-1e-16 and min(sol.y[9])>-1e-16
        residuals.extend(rates(z)[1] for z in sol.y.T)
        eta,y = sol.t[-1],sol.y[:,-1]
        return sol

    segment(.02,.0005,[crossing(0,start)])
    assert abs(y[6]-TRIGGER)<1e-17 and y[3]==y[4]==y[7]==0
    active = True
    init = segment(1e-4,1e-5)
    assert min(init.y[4])>-1e-17 and y[4]>0 and y[3]<W
    out = dict(name=row['name'],rate=rate,start=start)
    for label,level,step in [('exit',W,2e-5),('crest',CREST,.00008),
                             ('shoulder',CREST+SHOULDER,.00005)]:
        sol=segment(.2,step,[crossing(3,level),crossing(4,0.,-1)])
        assert max(sol.y[2])<0 and len(sol.t_events[0])==1
        if label=='crest' and rate>=38:
            assert .0068<y[4]<.18 and y[1]>.92
            assert 0<=y[7]<=rate*CREST
        out[label]=y[0]
        out['u_'+label]=y[4]/y[1]**3
        out['bath_'+label]=y[9]
    sol=segment(70.,.03,[crossing(2,0.),crossing(1,sqrt(2*mu)/A0,-1),
                          crossing(3,CREST+SHOULDER,-1,False),
                          crossing(3,CREST,-1,False),crossing(4,0.,-1,False),
                          crossing(7,0.,0,False),crossing(4,0.,1,False),
                          crossing(3,W,-1,False),crossing(3,CREST,1,False)])
    turn = bool(len(sol.t_events[0]))
    t,c,K,phi,P,X,d,Z,J,B,T = y
    H,u = K/(c*c),P/c**3
    slope = rates(y)[0][2]/c**3-2*H*H
    assert (slope>0 and abs(H)<1e-14) if turn else H<0
    # Extrema of the comoving bath energy after the shoulder occur at
    # u=0 or Z=0 as g>0, c>0. Sum each decrease in chronological order.
    extrema = sorted((sol.t_events[i][j], z[9])
                     for i in (4,5,6) for j,z in enumerate(sol.y_events[i]))
    energies = [out['bath_shoulder'], *(p[1] for p in extrema), B]
    returned = sum(max(0.,a-b) for a,b in zip(energies,energies[1:]))
    if len(sol.t_events[3]):
        out['down_time'] = sol.y_events[3][0,0]
    if len(sol.t_events[8]):
        out['up_time'] = sol.y_events[8][0,0]
    if rate>=38:
        assert min(sol.y[4])>0 and min(sol.y[7])>0 and returned==0
    checks = np.max(np.abs(residuals),axis=0)
    assert max(checks)<2e-9,checks
    return dict(out,event='turn' if turn else 'contracts',end=t,radius=A0*c,
                slope=slope,H=H,phi=phi,u=u,Z=Z,bath=B,dissipated=J,
                recrossings=len(sol.t_events[3]),shoulder_returns=len(sol.t_events[2]),
                reversals=len(sol.t_events[4]),minima=len(sol.t_events[6]),
                transfer_returns=len(sol.t_events[7]),returned=returned,
                upward=len(sol.t_events[8]),total_gain=B+returned,
                constraint=checks[0],work=checks[1],balance=checks[2])


def cases():
    data = json.loads(CUTOFF.read_text())['guarded']
    return [(r,v) for r in data if r['name'] in ('center','offset','orthogonal')
            for v in RATES]


def cone():
    """Exact endpoint checks for the post-crest invariant region."""
    c, delta, R = Q('.92'), Q('.06'), Q('.1')
    f = Q('.00251')
    assert c**2*Q('4.7')**2 < 2*Q('9.391')
    assert 32/c**2 < 38
    assert 32*Q('.0012')**2 < Q('.0068')**2
    assert (Q('3.17')+Q('.000015'))**2 < 2*Q('.01272')/Q('.0025')
    assert Q('.0025')*(1+Q('.000015')/Q('3.17')) < f
    assert Q('.18')<delta*Q('3.17') and delta<R
    assert 1-delta/c**2>0 and delta*(38-3)>f
    assert f-(R-delta)+R*R/c**2<0


def compare(rows,ref):
    for a,b in zip(rows,ref,strict=True):
        assert a.keys()==b.keys()
        for k,v in a.items():
            if k in ('work','balance','constraint'):
                continue
            if isinstance(v,(int,str)) or k=='rate':
                assert v==b[k]
            else:
                np.testing.assert_allclose(v,b[k],rtol=2e-5,atol=2e-10)
        assert abs(a['end']-b['end'])<3e-5
        assert abs(a['radius']-b['radius'])<1e-8


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    cone()
    samples=cases()
    assert len(samples)==33
    trials=[[run(row,rate,fine) for row,rate in samples] for fine in (False,True)]
    compare(*trials)
    rows=trials[1]
    assert sum(r['event']=='turn' for r in rows)==25
    assert sum(r['transfer_returns'] for r in rows)==12
    assert all(r['recrossings']==r['upward']==r['transfer_returns'] for r in rows)
    assert [r['event'] for r in rows if r['rate']==.055]==['contracts','contracts','turn']
    path=HERE/'RADAU.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        compare(rows,json.loads(path.read_text()))
    else:
        raise SystemExit('usage: radau.py [--write]')
    print('Comoving Drude bath, 33 matched cases and post-crest invariant region passed')
