"""Narrow radial packet limits and an independent ray-width check."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

import paths

HERE = Path(__file__).resolve().parent
BRANCHES = ('inside_again', 'reflected_outside', 'outgoing_outside')


class Rays:
    def __init__(self, name, fine):
        self.h = h = paths.history(name, fine)
        self.end = h.end
        self.last_out = brentq(lambda u: self.retarded(u)-self.wall_out(h.end),
                               0., h.end, xtol=1e-15)
        self.last_in = brentq(lambda u: self.wall_in(u)-self.advanced(h.end),
                              0., h.end, xtol=1e-15)
        self.first_cut = brentq(lambda u: self.retarded(u)-self.wall_out(self.last_in),
                                0., self.last_in, xtol=1e-15)
        assert 0 < self.first_cut < self.last_in < self.last_out < h.end

    def retarded(self,t):
        return t-paths.tortoise(self.h.donor(t)[0], self.h.mu)

    def advanced(self,t):
        return t+paths.tortoise(self.h.donor(t)[0], self.h.mu)

    def wall_out(self,t):
        return t-paths.tortoise(self.h.wall(t)[0], self.h.mu)

    def wall_in(self,t):
        return t+paths.tortoise(self.h.wall(t)[0], self.h.mu)

    def invert(self,fn,y):
        lo,hi=np.zeros_like(y),np.full_like(y,self.end)
        for _ in range(54):
            mid=(lo+hi)/2
            left=fn(mid)<y
            lo,hi=np.where(left,mid,lo),np.where(left,hi,mid)
        assert np.max(np.abs(fn(mid)-y))<1e-13
        return mid

    def trace(self,branch,t):
        R,w,ti=self.h.donor(t)
        start=np.arctan(R)-ti
        m,mu=self.h.m,self.h.mu
        outer=mu/(4*m)-m/R**2
        gain=1/(1+2*m/(R**2*outer*(1+w)))
        if branch==2:
            return start, self.end-self.retarded(t), gain
        hit=self.invert(self.wall_out,self.retarded(t))
        _,v,_=self.h.wall(hit)
        gain*=(1-v)/(1+v)
        assert np.all(hit>t)
        if branch==1:
            return start,self.wall_in(hit)-self.end,gain
        back=self.invert(self.advanced,self.wall_in(hit))
        Ri,wi,tau=self.h.donor(back)
        assert np.all(back>hit)
        outer=mu/(4*m)-m/Ri**2
        gain*=1+2*m/(Ri**2*outer*(1-wi))
        finish=np.arctan(Ri)+tau-self.h.donor(self.end)[2]
        assert np.all(finish>0)
        return start,finish,gain

    def sample(self,n):
        edges=[0.,self.first_cut,self.last_out,self.end]
        for i,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
            # Endpoints are one-sided continuations of each branch.
            t=np.linspace(lo,hi,n+1)
            start,finish,gain=self.trace(i,t)
            assert np.all(np.diff(start)<0)
            assert np.all((1 if i<2 else -1)*np.diff(finish)>0)
            yield t,start,finish,gain


def survey(name,fine):
    r=Rays(name,fine)
    ans=dict(name=name,end=r.end,last_out=r.last_out,first_cut=r.first_cut,
             last_in=r.last_in)
    # A central difference in the outgoing crossing time differentiates two
    # independently traced point maps. No derivatives across branch edges.
    for i,(t,x,z,gain) in enumerate(r.sample(500 if fine else 250)):
        delta=1e-6
        x1,z1,_=r.trace(i,t[1:-1]+delta)
        x0,z0,_=r.trace(i,t[1:-1]-delta)
        jac=abs((x1-x0)/(z1-z0))
        error=max(abs(gain[1:-1]-jac))
        assert error<2e-6, (name,i,error)
        print(name,BRANCHES[i],min(gain),max(gain),error)
        ans[BRANCHES[i]]=dict(min_grid=min(gain),max_grid=max(gain),first=gain[0],
                              last=gain[-1],width_error=error)
    return ans


def compare(a,b):
    for u,v in zip(a,b,strict=True):
        assert u.keys()==v.keys() and u['name']==v['name']
        for k in u:
            if k in BRANCHES:
                np.testing.assert_allclose([u[k]['first'],u[k]['last']],
                                           [v[k]['first'],v[k]['last']],atol=5e-8,rtol=0)
                for j in ('min_grid','max_grid'):
                    assert abs(u[k][j]-v[k][j])<3e-4
            elif k!='name':
                assert abs(u[k]-v[k])<1e-7


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    names=('center','offset','orthogonal')
    a,b=([survey(n,fine) for n in names] for fine in (False,True))
    compare(a,b)
    path=HERE/'PACKETS.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(b,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        compare(b,json.loads(path.read_text()))
    else:
        raise SystemExit('usage: packets.py [--write]')
    print("Narrow packets and independently differenced ray widths passed")
