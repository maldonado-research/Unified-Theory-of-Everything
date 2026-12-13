"""Independent treatment of the sensor split from cutoff in comoving variables."""
import json
from math import exp, log, sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from positive import potential

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parents[1]/'checkpoint_2026_12_12/autonomous/AUTONOMOUS.json'
DATA={r['name']:r for r in json.loads((HERE/'SENSOR.json').read_text()) if r['tau']==.388}
STARTS={r['name']:r for r in json.loads(SOURCE.read_text())['guarded']}


def step(w):
    q=min(1.,max(0.,w))
    return q*q*(3-2*q)


def replay(name):
    reference=DATA[name]
    row=STARTS[name]
    mu=row['mu']
    def rhs(t,v):
        N,H,p,U,X,d,r,y,E=v
        s=exp(N)
        a=4.7*s
        u=U/s**3
        q=p/4e-5
        w=min(1.,max(0.,(q-.04)/.96))
        h=30*.161/(.96*4e-5)*(w*(1-w))**2+50*step((y-2.4e-6)/2e-7)*(1-step(q))
        V,slope,gamma=potential(p)
        R=(.5*X*X+d+r)/s**4
        return [H,1/a**2-2*mu/a**4-(1+E/s**4)*(3*u*u+4*R),u,
                h*X/s-s**3*slope-gamma*U,-.01*X-h*u,.01*X*X,
                gamma*(s*s*u)**2,(d-y)/.388,s**4*H*(4*V-u*u)]
    def limit(i,value,direction=1):
        def event(t,v):
            return v[i]-value
        event.direction=direction
        event.terminal=True
        return event
    c=row['a']/4.7
    y=[log(c),row['H'],0.,0.,row['x']*c*c,row['D']*c**4,row['rho']*c**4,
       reference['initial'],c**4*row['e']]
    t=0.
    trajectory=[]
    for label,events,dt in [
        ('gate',[limit(7,2.4e-6)],.001),
        ('exit',[limit(2,.00004)],2e-5),
        ('crest',[limit(2,.0012)],.0002),
        ('shoulder',[limit(2,.00123)],.00005),
        ('end',[limit(1,0.),limit(0,log(sqrt(2*mu)/4.7),-1)],.06)]:
        sol=solve_ivp(rhs,(t,t+50),y,method='Radau',events=events,
                      max_step=dt,rtol=5e-10,atol=1e-16)
        assert sol.success and sol.status==1
        N,H,p,U,X,d,r,_,E=sol.y
        c=np.exp(N)
        e=np.array([potential(z)[0] for z in p])+.5*(U/c**3)**2+(.5*X*X+d+r)/c**4
        assert max(abs(e-E/c**4))<1e-10
        assert max(abs(H*H+(4.7*c)**(-2)-e*(2+e)-mu/(4.7*c)**4))<1e-10
        trajectory.extend(zip(sol.t,4.7*c,H))
        t,y=sol.t[-1],sol.y[:,-1]
        assert abs(t-reference[label])<(2e-5 if label=='end' else 1e-8)
    turn=bool(len(sol.t_events[0]))
    assert turn==(reference['outcome']=='turn')
    assert rhs(t,y)[1]>0 if turn else y[1]<0
    return np.array(trajectory)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    assert len(DATA)==13 and sum(r['outcome']=='turn' for r in DATA.values())==6
    differences=[]
    for name in DATA:
        curve=replay(name)
        differences.append(abs(curve[-1,0]-DATA[name]['end']))
        print(name,DATA[name]['outcome'],curve[-1,0],max(curve[:,2]))
    print('Maximum time difference at final event',max(differences))
