"""A single conformally coupled field in the homogeneous sector."""
from math import sqrt
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp
from bath import ROWS, HERE, CREST, SHOULDER, g, W, START, RISE, SEED, b_field, donor

OMEGA=1/4.7


def evolve(row,weight,fine=True,trace=False):
    mu=row['mu']
    coupling=sqrt(weight)
    def rhs(t,y):
        a,H,p,u,x,D,r,Y,L,eta,work=y
        c=a/4.7
        V,slope=donor.potential(p)
        R=x*x/2+D+r+(Y**2+L**2)/(2*c**4)
        e=V+u*u/2+R
        b=b_field(p,D,1/c**2,START,RISE,SEED,.04)
        drive=coupling*g(p)
        return (a*H,a**-2-2*mu/a**4-(1+e)*(3*u*u+4*R),
                u,x*b-slope-3*H*u-drive*Y/c**4,
                -b*u-(2*H+.01)*x,.01*x*x-4*H*D,-4*H*r,
                drive*u-OMEGA*L/c,OMEGA*Y/c,1/c,Y*drive*u)

    def target(i,value,direction=1,stop=True):
        def event(t,y):
            return y[i]-value
        event.direction=direction
        event.terminal=stop
        return event

    t=0.
    y=[row['a'],row['H'],0.,0.,row['x'],row['D'],row['rho'],0.,0.,0.,0.]
    residual=balance=0.
    blocks=[]
    def solve(end,dt,events):
        nonlocal t,y,residual,balance
        sol=solve_ivp(rhs,[t,end],y,method='LSODA',events=events,
                      rtol=3e-12 if fine else 3e-11,atol=1e-16 if fine else 1e-15,
                      max_step=dt if fine else 2*dt)
        assert sol.success
        a,H,p,u,x,D,r,Y,L,eta,work=sol.y
        E=(Y*Y+L*L)/2
        R=x*x/2+D+r+E/(a/4.7)**4
        e=np.array([donor.potential(z)[0] for z in p])+u*u/2+R
        residual=max(residual,max(abs(H*H+a**-2-e*(2+e)-mu/a**4)))
        balance=max(balance,max(abs(E-work)))
        assert residual<1e-8 and balance<1e-8 and min(D)>0 and min(r)>0
        blocks.append((sol.t,sol.y))
        t,y=sol.t[-1],sol.y[:,-1]
        return sol
    assert solve(.03,5e-6,[target(2,W)]).status==1
    assert solve(.1,.00006,[target(2,CREST)]).status==1
    crest=t
    assert solve(.11,1e-5,[target(2,SHOULDER)]).status==1
    sol=solve(50.,.003,[target(1,0.),target(0,sqrt(2*mu),-1),target(2,CREST,0,False)])
    assert sol.status==1
    turn=bool(len(sol.t_events[0]))
    slope=rhs(t,y)[1]
    assert slope>0 if turn else y[1]<0.
    result=dict(name=row['name'],weight=weight,event='turn' if turn else 'contracts',
                crest=crest,recross=sol.t_events[2].tolist(),end=t,radius=y[0],
                slope=slope,H=y[1],phi=y[2],u=y[3],bath=y[10],eta=y[9])
    if turn and row['name']=='center' and weight in (.055,.1,.3):
        later=solve(100.,.01,[target(1,0.,-1),target(0,100.)])
        event='maximum' if len(later.t_events[0]) else ('radius100' if len(later.t_events[1]) else 'horizon')
        result.update(later=event,late_time=t,late_radius=y[0],late_H=y[1])
    if trace:
        return np.concatenate([v[0] for v in blocks]),np.hstack([v[1] for v in blocks])
    return dict(result,constraint=residual,work=balance)


def grid(fine):
    for i,r in enumerate(ROWS):
        weights=(0.,.05,.055,.06,.1,.3,10.) if i<3 else (.05,.055,.1)
        for w in weights:
            a=evolve(r,w,fine)
            print(r['name'],w,a['event'],a['end'],len(a['recross']),a.get('later',''),flush=True)
            yield a


def compare(a,b):
    for x,y in zip(a,b,strict=True):
        assert x.keys()==y.keys()
        for k,v in x.items():
            if type(v)==str:
                assert v==y[k]
            elif k not in ('constraint','work'):
                np.testing.assert_allclose(v,y[k],rtol=3e-5,atol=3e-8 if x['weight']==10 and k=='phi' else 1e-8,err_msg=str((x['name'],x['weight'],k)))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    a=list(grid(False))
    b=list(grid(True))
    compare(a,b)
    path=HERE/'SINGLE.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(b,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        compare(b,json.loads(path.read_text()))
    else:
        raise SystemExit('usage: single.py [--write]')
    print('Matched',len(b),'cases')
