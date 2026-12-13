"""LSODA replay of delayed release on a closed shell. Times run from cutoff."""
from math import sqrt
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
OLDER = HERE.parents[1]/'checkpoint_2026_12_12'
sys.path.insert(0,str(OLDER/'wave_capture'))
from simulate import potential

LAUNCH = json.loads((OLDER/'autonomous/AUTONOMOUS.json').read_text())['guarded']
W, GAP, START, RISE, K = 4e-5, .04, 2.4e-6, 2.e-7, 5.e-14
CREST, SHOULDER = .0012, .00123


def profile(p,d,area):
    q = min(max(p/W, 0.), 1.)
    v = max(0.,(q-GAP)/(1-GAP))
    w = min(max((d-START)/RISE,0.),1.)
    chi, cut = w*w*(3-2*w), (1-q)**2*(1+2*q)
    A = 30*area/(W*(1-GAP))
    h = A*(v*(1-v))**2 + 50*chi*cut
    hp = (2*A*v*(1-v)*(1-2*v)/(1-GAP) - 300*chi*q*(1-q))/W
    hd = 300*w*(1-w)*cut/RISE
    return h,hp,hd


def run(row, tau, kappa=K, normalized=True, area=.161, fine=True, follow=False):
    mu = row['mu']
    def flux(y):
        a,H,p,u,x,D,r,B,cost = y
        V,slope = potential(p)
        M = (4.7/a)**2
        h,hp,hd = profile(p,D/M**2,area)
        b = M*h
        gap = B-b
        Q = kappa*gap*gap/2
        R = .5*x*x+D+r
        J = 1-kappa*gap*hd/M
        enthalpy3 = 3*u*u + 4*R + (4*Q if normalized else -2*kappa*gap*b)
        return V+u*u/2+R+Q,slope,M,hp,J,gap,Q,R,enthalpy3,b

    def rhs(t,y):
        a,H,p,u,x,D,r,B,cost = y
        e,slope,M,hp,J,gap,Q,R,w,b = flux(y)
        gamma = 1+7*min(1.,max(0.,(p-CREST)/(SHOULDER-CREST)))
        heat = 2*Q/tau
        return [a*H,a**-2-2*mu/a**4-(1+e)*w,u,
                x*B-slope-(3*H+gamma)*u+kappa*gap*M*hp,
                -B*u-(.01+2*H)*x,.01*x*x/J-4*H*D,
                gamma*u*u+heat-4*H*r,-gap/tau-(2*H*B if normalized else 0),heat/M**2]

    def event(i, value, sign=1):
        def f(t,y):
            return y[i]-value
        f.direction = sign
        f.terminal = True
        return f

    t = 0.
    y = np.array([row['a'],row['H'],0.,0.,row['x'],row['D'],row['rho'],0.,0.])
    # Before activation x/M decays at rate .01 and (D+x²/2)/M² is constant.
    M0 = (4.7/y[0])**2
    tgate = -50*np.log1p(-2*(START*M0**2-y[5])/y[4]**2)
    residual = 0.
    lowJ, maxQ, minmargin = 1.,0.,1.
    def step(end, maxstep, events):
        nonlocal t,y,residual,lowJ,maxQ,minmargin
        sol = solve_ivp(rhs,(t,end),y,method='LSODA',max_step=maxstep*(1 if fine else 2),
                        atol=np.array([1e-12,1e-14,1e-16,1e-15,1e-15,1e-19,1e-19,1e-10,1e-21])*(1 if fine else 10),
                        rtol=2e-11 if fine else 4e-10,events=events)
        assert sol.success
        for z in sol.y.T:
            e,_,_,_,J,_,Q,R,_,b = flux(z)
            residual = max(residual,abs(z[1]**2+z[0]**-2-mu/z[0]**4-e*(2+e)))
            lowJ, maxQ = min(lowJ,J),max(maxQ,Q)
            minmargin=min(minmargin,R-kappa*(z[7]*b-b*b/2))
        t,y = sol.t[-1],sol.y[:,-1]
        assert lowJ>0 and minmargin>0 and residual<2e-8, (t,lowJ,minmargin,residual)
        if events:
            assert sol.status==1, (t,y)
            return next(i for i,v in enumerate(sol.t_events) if len(v))

    out = dict(name=row['name'],tau=tau,kappa=kappa,normalized=normalized,area=area)
    step(tgate, .0001, [])
    assert abs(y[5]*(y[0]/4.7)**4-START)<1e-15 and abs(y[2])<1e-15
    step(.08,1.e-5,[event(2,W)])
    out.update(exit=t,x_exit=y[4],B_exit=y[7])
    stall = step(.28,4e-5,[event(2,CREST),event(3,0.,-1)])
    out.update(event=t,phi=y[2],x=y[4],u=y[3],heat=y[8],climb='stall' if stall else 'crest')
    if not stall:
        step(t+.05,1.e-5,[event(2,SHOULDER)])
        out.update(shoulder=t)
    if not stall or follow:
        contracts=step(20.,.0003 if stall else .02,[event(1,0.),event(0,sqrt(2*mu),-1)])
        out.update(outcome='contracts' if contracts else 'turn',end=t,radius=y[0],H=y[1])
    return dict(out,constraint=residual,min_J=lowJ,max_Q=maxQ,min_margin=minmargin)


def experiments():
    # A crossed design on the whole angle sample. Only two stalled center
    # cases are followed all the way to the geometric stopping condition.
    for r in LAUNCH:
        for tau in (1.e-6, 1.e-4, 1.e-3):
            for area in (.161,.12,.06):
                follow = r['name']=='center' and area==.161 and tau>1.e-6
                yield r,tau,K,True,area,follow
    for tau in (3e-6,1e-5,2e-5,3e-5,4e-5):
        yield LAUNCH[0],tau,K,True,.161,False
    for tau in (1.e-4,1.e-3):
        for area in (.05,.07,.08,.09,.10,.11,.13,.14,.15,.16):
            yield LAUNCH[0],tau,K,True,area,False


def compute():
    rows = []
    for r,tau,k,n,a,f in experiments():
        first,second = (run(r,tau,k,n,a,refine,f) for refine in (False,True))
        assert first.keys()==second.keys()
        for key in ('climb','outcome'):
            assert first.get(key)==second.get(key)
        for key in ('exit','event','x','x_exit','phi','u','heat','radius','end'):
            if key in second:
                tolerance = 1.e-4 if key=='end' and second['climb']=='stall' else 2e-6
                np.testing.assert_allclose(first[key],second[key],rtol=tolerance,atol=2.e-10)
        rows.append(second)
        if f:
            print('Continuation',tau,first['end'],second['end'],flush=True)
    return rows


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    results=compute()
    path=HERE/'RESPONSE.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        for a,b in zip(results,json.loads(path.read_text()),strict=True):
            assert a.keys()==b.keys()
            for key,value in a.items():
                if isinstance(value,(bool,str)):
                    assert b[key]==value
                elif key not in ('constraint','max_Q','min_margin','min_J'):
                    np.testing.assert_allclose(value,b[key],rtol=2e-6,atol=2e-10)
    else:
        raise SystemExit('usage: response.py [--write]')
    for tau in (1.e-6,1.e-4,1.e-3):
        for area in (.161,.12,.06):
            subset=[r for r in results if r['tau']==tau and r['area']==area]
            print(tau,area,len(subset),sum(r.get('outcome')=='turn' for r in subset))
    print('Number checked',len(results))
