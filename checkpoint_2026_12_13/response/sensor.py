"""Delayed density sensor. Integrate the sensor from first light in wall time."""
from math import pi, sqrt
from pathlib import Path
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp

from response import profile, potential, HERE, OLDER, W, START, CREST, SHOULDER
sys.path.insert(0,str(OLDER/'autonomous'))
import independent as driver


def integrate(fine, rhs, t, end, state, step, events=()):
    sol=solve_ivp(rhs,(t,end),state,max_step=step*(1 if fine else 2),
                  method='DOP853',rtol=3e-12 if fine else 1e-10,
                  atol=1e-17 if fine else 1e-15,events=events)
    assert sol.success and sol.status==int(bool(events))
    return sol


def launch(name, times, fine):
    def rhs(s,y):
        base=driver.donor(s,y[:16])
        return np.r_[base,base[7]*(y[13]-y[16:])/times]
    T=4*pi/driver.k.OMEGA
    initial=np.r_[driver.arrival(driver.CASES[name]),np.zeros(len(times))]
    sol=integrate(fine,rhs,0,T,initial,T/640)
    driver.check(sol.y[8:16],sol.y[6])
    assert max(sol.y[13])<START and np.max(sol.y[16:])<START
    cutoff=sol.y[:,-1]
    a,H,p,u,x,D,r,*_=driver.physical(cutoff[8:16])
    return cutoff[6], [a,H,p,u,x,D,r], cutoff[16:]


def follow(name, mu, start, readout, tau, fine):
    y0=[*start,readout]
    t=0.
    residual=0.
    def rhs(t,y):
        a,H,p,u,x,D,r,s=y
        M=(4.7/a)**2
        b=M*profile(p,s,.161)[0]
        V,slope=potential(p)
        e=V+(x*x+u*u)/2+D+r
        gamma=1+7*min(1.,max(0.,(p-CREST)/(SHOULDER-CREST)))
        return [a*H, a**-2-2*mu/a**4-(1+e)*(3*u*u+2*x*x+4*(D+r)),
                u,x*b-slope-(3*H+gamma)*u,-b*u-(2*H+.01)*x,
                .01*x*x-4*H*D,gamma*u*u-4*H*r,(D/M**2-s)/tau]

    def stop(i,target,direction=1):
        def test(t,y):
            return y[i]-target
        test.direction=direction
        test.terminal=True
        return test

    def advance(duration,step,*events):
        nonlocal y0,t,residual
        sol=integrate(fine,rhs,t,t+duration,y0,step,events)
        a,H,p,u,x,D,r,s=sol.y
        e=np.array([potential(v)[0] for v in p])+(x*x+u*u)/2+D+r
        residual=max(residual,max(abs(H*H-e*(2+e)-mu/a**4+1/a**2)))
        assert residual<1e-9 and min(D)>0 and min(r)>0
        y0,t=sol.y[:,-1],sol.t[-1]
        return next(i for i,v in enumerate(sol.t_events) if len(v))

    advance(.3,.0005,stop(7,START))
    out=dict(name=name,tau=tau,initial=readout,gate=t)
    assert abs(y0[2])<1e-14 and t<.25
    for key,level,step in [('exit',W,1e-5),('crest',CREST,.0001),('shoulder',SHOULDER,.00004)]:
        assert advance(.08,step,stop(2,level),stop(3,0.,-1))==0
        assert y0[1]<0
        out[key]=t
    contracts=advance(90.,.04,stop(1,0.),stop(0,sqrt(2*mu),-1))
    assert (y0[1]<0 if contracts else rhs(t,y0)[1]>0)
    if tau<=.15:
        assert not contracts and t<9.42 and y0[0]>4.462 and rhs(t,y0)[1]>.00049
    if tau>=.551:
        assert contracts
    return dict(out,outcome='contracts' if contracts else 'turn',
                end=t,radius=y0[0],H=y0[1],constraint=residual)


def series(fine):
    times=np.array([.014,.15,.2,.25,.3,.35,.385,.388,.390,.4,.45,.5,.551,.60,1.,3.2])
    rows=[]
    for name in driver.CASES:
        times_row = times if name in ("center","offset","orthogonal") else np.array([.388])
        mu,start,values=launch(name,times_row,fine)
        for tau,readout in zip(times_row,values,strict=True):
            r=follow(name,mu,start,readout,tau,fine)
            if fine:
                print(name,tau,round(r['gate'],7),r['outcome'],round(r['end'],6))
            rows.append(r)
    return rows


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    coarse=series(False)
    fine=series(True)
    path=HERE/'SENSOR.json'
    if sys.argv[1:]==['--write']:
        refs=[coarse]
    elif not sys.argv[1:]:
        refs=[coarse,json.loads(path.read_text())]
    else:
        raise SystemExit('usage: sensor.py [--write]')
    for ref in refs:
        for a,b in zip(fine,ref,strict=True):
            assert a.keys()==b.keys()
            for k,v in a.items():
                if isinstance(v,str):
                    assert v==b[k]
                elif k!='constraint':
                    np.testing.assert_allclose(v,b[k],rtol=2e-6,atol=1e-10)
    if sys.argv[1:]:
        path.write_text(json.dumps(fine,indent=2,allow_nan=False)+'\n')
