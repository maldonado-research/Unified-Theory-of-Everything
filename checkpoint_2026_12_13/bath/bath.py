"""Conformal oscillator reservoir in the physical time shell equations."""
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
OLD=HERE.parents[1]/'checkpoint_2026_12_12'/'autonomous'
sys.path.insert(0,str(OLD))
from autonomous import START, W, RISE, SEED, b_field, donor

ROWS=json.loads((OLD/'AUTONOMOUS.json').read_text())['guarded']
CREST, SHOULDER=donor.WIDTH,donor.WIDTH+donor.SHOULDER
RATES=(.01,.05,.055,.06,.1,1.,10.,100.,1000.,10000.,1.e6)


def g(p):
    return sqrt(1+7*min(1.,max(0.,(p-CREST)/donor.SHOULDER)))


def run(row,rate,fine=True,sample=False):
    """Rate is per conformal time, normalized so c=1 at a=4.7."""
    mu=row['mu']
    def rhs(t,y):
        a,H,p,u,x,D,r,Z,E,eta,I=y
        c=a/4.7
        V,slope=donor.potential(p)
        R=x*x/2+D+r+E/c**4
        e=V+u*u/2+R
        b=b_field(p,D,1/c**2,START,RISE,SEED,.04)
        G=g(p)
        return (a*H,a**-2-2*mu/a**4-(1+e)*(3*u*u+4*R),
                u,x*b-slope-3*H*u-G*Z/c**4,
                -b*u-(2*H+.01)*x,.01*x*x-4*H*D,-4*H*r,
                rate*(G*u-Z/c),G*Z*u,1/c,Z*Z/c)

    def stop(i,value,direction):
        def check(t,y):
            return y[i]-value
        check.terminal=True
        check.direction=direction
        return check

    def crossed(t,y):
        return y[2]-CREST

    t=0.
    y=[row['a'],row['H'],0.,0.,row['x'],row['D'],row['rho'],0.,0.,0.,0.]
    residual=work=0.
    blocks=[]
    def evolve(end,dt,events):
        nonlocal t,y,residual,work
        sol=solve_ivp(rhs,(t,end),y,method='DOP853' if sample else 'LSODA',
                      max_step=dt if fine else 2*dt,events=events,
                      rtol=2.e-12 if fine else 2.e-11,
                      atol=np.array([1e-12,1e-14,1e-16,1e-15,1e-15,1e-18,1e-18,1e-15,
                                     1e-18,1e-13,1e-18])*(.1 if fine else 1))
        assert sol.success and sol.status==int(bool(events))
        a,H,p,u,x,D,r,Z,E,eta,I=sol.y
        c=a/4.7
        e=np.array([donor.potential(z)[0] for z in p])+(.5*(u*u+x*x)+D+r+E/c**4)
        residual=max(residual,max(abs(H**2+a**-2-mu/a**4-e*(2+e))))
        work=max(work,max(abs(E-I-Z**2/(2*rate))))
        assert residual<2e-8 and work<2e-8 and min(E)>-2e-10
        if sample:
            blocks.append(sol.y[:,int(bool(blocks)):])
        t,y=sol.t[-1],sol.y[:,-1]
        return sol
    # While the field rests, c²x decays at rate .01 and c⁴(D+x²/2) is constant.
    tgate=-50*np.log1p(-2*(START*(4.7/y[0])**4-y[5])/y[4]**2)
    evolve(tgate,.00005,[])
    assert abs(y[5]*(y[0]/4.7)**4-START)<1e-15
    out=dict(name=row['name'],rate=rate,start=t)
    for key,level,dt in [('exit',W,5.e-7 if sample else 8e-6),
                         ('crest',CREST,3e-6 if sample else 5e-5),
                         ('shoulder',SHOULDER,3e-6 if sample else 1e-5)]:
        sol=evolve(t+.08,dt,[stop(2,level,1)])
        assert min(sol.y[3])>-1e-10 and max(sol.y[1])<0
        out[key]=t
    sol=evolve(60.,.00025 if sample else (.001 if rate<.5 else .02),
               [stop(1,0.,1),stop(0,sqrt(2*mu),-1),crossed])
    if sample:
        a,H,p,u,x,D,r,Z,E,eta,I=np.hstack(blocks)
        return dict(eta=eta,drive=a/4.7*u*np.array([g(z) for z in p]),Z=Z,E=E,
                    splits=np.cumsum([len(b[0]) for b in blocks])[:-1]-1)
    turn=bool(sol.t_events[0].size)
    slope=rhs(t,y)[1]
    assert slope>0 if turn else y[1]<0
    return dict(out,event='turn' if turn else 'contracts',end=t,radius=y[0],H=y[1],
                slope=slope,phi=y[2],u=y[3],Z=y[7],bath=y[8],eta=y[9],dissipated=y[10],
                recross=sol.t_events[2].tolist(),constraint=residual,work=work)


def center_history():
    return run(ROWS[0],100.,sample=True)


def grid(fine):
    for i,r in enumerate(ROWS):
        for rate in (RATES if i<3 else (.05,.055,.06,.1,100.)):
            trial=run(r,rate,fine)
            print(r['name'],rate,trial['event'],trial['end'],len(trial['recross']),flush=True)
            yield trial


def compare(rows,ref):
    for a,b in zip(rows,ref,strict=True):
        assert a.keys()==b.keys()
        for key in ('name','rate','event'):
            assert a[key]==b[key]
        for key in ('start','exit','crest','shoulder','end','radius','recross','bath','dissipated','phi','u'):
            np.testing.assert_allclose(a[key],b[key],atol=2e-9,rtol=2e-5)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    coarse=list(grid(False))
    fine=list(grid(True))
    compare(fine,coarse)
    path=HERE/'BATH.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(fine,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        compare(fine,json.loads(path.read_text()))
    else:
        raise SystemExit('usage: bath.py [--write]')
    print('Matched',len(fine),'cases')
