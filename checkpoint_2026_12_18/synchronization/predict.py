"""Launch a local rule. No target ray or inverse solution is used."""
from pathlib import Path
import sys
from contextlib import contextmanager

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_15'/'incident'))
import receiver as rr
from transport import Transfer, iterate, primitive, norm


class Free(rr.Receiver):
    def solve(self, arrival=None):
        # Also force the initial background calculation onto the freely driven branch.
        if arrival is None:
            arrival = np.zeros_like(self.t)
        return super().solve(arrival)


@contextmanager
def experiment(ell=20, n=200, shrink=1, eps=.025):
    old = rr.WIDTH, rr.DURATION
    rr.WIDTH, rr.DURATION = np.array(old)/shrink
    try:
        r = Free(ell, eps, n)
        r.width, r.duration = rr.WIDTH, rr.DURATION
        r.h = r.width/(.01*r.init[4]**2)
        yield r, Transfer(r)
    finally:
        rr.WIDTH, rr.DURATION = old


def gate(z, eps=.025, order=4):
    """Rounded switch, derivative and two zero-based primitives.

    Split the compact kernel into its constant and cubic portions. Gauss
    quadrature integrates every piece including the quintic exactly in R.
    """
    y = np.asarray(z)[..., None]
    m = 1+2*eps
    u = m*y-eps
    nodes, weights = leggauss(order+3)
    weights = weights/(weights @ (1-nodes**2)**order)
    lo, hi = np.clip((u-1)/eps,-1,1), np.clip(u/eps,-1,1)
    def interval(a,b):
        t = (b+a+(b-a)*nodes)/2
        return u-eps*t, (b-a)*weights*(1-t*t)**order/2
    x,w = interval(lo,hi)
    a,b = interval(-1,lo)
    S = (w*x*x*(3-2*x)+b).sum(-1)
    Sp = m*(6*w*x*(1-x)).sum(-1)
    I = (w*x**3*(1-.5*x)+b*(a-.5)).sum(-1)/m
    J = (w*x**4*(.25-.1*x)+b*(.15+.5*a*(a-1))).sum(-1)/m**2
    return S,Sp,I,J


def coefficients(r):
    a, H, phi, u, X, d, Z, E = r.init[:8]
    assert phi==u==Z==E==0
    k = r.m+3
    c = a/4.7
    R = (.5*X**2+d+rr.R0)/c**4
    return 50*X/c**4,-4*d/(3*.01*X**2),-1-R,k/(4*R*a**2),2*k*r.m/(9*a**3.5)


def shape(r,z,law,retained=True):
    F,l,beta,B,gain = coefficients(r)
    h = r.h
    S,Sp,I,J = law(z)
    w = h if retained else 0.
    s = l*S+w*(2*I-4*z*S/3)
    ds = l*Sp+w*(2*S-4*z*Sp)/3
    chi = l*I+w*(10*J-4*z*I)/3
    scale = h*F**2/gain
    return (scale*((2*beta-B/3)*I*s-B*S*chi),
            scale*((2*beta-B/3)*(S*s+I*ds)-B*(Sp*chi+S*s)))


def launch(r, kind='retained', delay=0., law=gate):
    shift = r.h*r.dui[0]
    z = (r.Ui-r.Ui[0])/shift-delay
    assert delay>=0.
    if kind=="local":
        from material import local
        if delay:
            nz = np.flatnonzero(z>0.)
            p,dp = np.zeros_like(z),np.zeros_like(z)
            if len(nz):
                y,dy = local(r,np.r_[0.,z[nz]])
                p[nz],dp[nz] = y[1:],dy[1:]
        else:
            p,dp = local(r,z)
    elif kind=="second":
        from next_order import corrected
        p, dp = corrected(r,z,law)
    else:
        assert kind in ('retained','strict')
        p, dp = shape(r,z,law,kind=='retained')
    assert np.all(p[z<=0]==0.) and np.all(dp[z<=0]==0.)
    return p,dp/shift


def ray(tr,data,exact=False):
    """Use the exact velocity primitive only for v=-p_x, or trapezoids."""
    r = tr.r
    value,velocity = data
    integral = value-value[0] if exact else primitive(velocity,r.Ui)
    front = np.maximum(0,r.n-np.arange(len(tr.vcore)))
    free = ((value+integral)[:,None]+(value-integral)[front][None,:])/2
    edge = np.arange(r.n+1),np.arange(r.n,-1,-1)
    def core(field):
        a = primitive(tr.pc*field,tr.vcore,1)
        raw = primitive(a[edge][:,None]-a,r.Ui)
        return free+raw-raw[front,np.arange(len(front))][None,:]
    return iterate(free,core)[:,-1]


def expansion(tr, data=None, exact=False):
    """Pass through the moving dust, vacuum gap and driven material."""
    r = tr.r
    trace = ray(tr,data,exact) if data is not None else np.zeros_like(r.t)
    def propagate(inc):
        traces, _ = tr.layer(*inc,False)
        def gap(field):
            c = primitive(primitive(tr.pg*field,r.U),tr.vgap,1)
            return (traces[0]+c.diagonal())[:,None]-c
        ann = iterate(traces[0][:,None],gap)
        arrived = tr.donor.solve(traces[1],trace,False)
        inner = CubicSpline(r.t,arrived)(r.t,1)/tr.factor
        outer = -r.dcut*primitive(tr.pg*ann,r.U).diagonal()/tr.factor
        return np.array([outer,inner]), ann[:,-1]
    inputs = iterate(np.zeros((2,r.n+1)),lambda inc: propagate(inc)[0],1.e-10)
    f = propagate(inputs)[1]
    def arrive(I):
        y = r.solve(I)[0][1]
        return tr.wall.solve(y,f,False)
    return r.solve(iterate(f,arrive,2.e-10))[0][2]
