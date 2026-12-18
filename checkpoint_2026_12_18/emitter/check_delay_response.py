"""Coherent clock delay, exact vacuum translation, then free two-interface evolution."""
import numpy as np
from scipy.interpolate import CubicSpline
from check_clocks import Receiver, Transfer, b0
from transport import norm, iterate, primitive


def setup(n):
    r = Receiver(20,.025,n)
    tr = Transfer(r)
    data, _ = tr.inverse()
    # Independent ray at V0 by evolving the initial data, including the vacuum potential.
    value,velocity = data
    integral = primitive(velocity,r.Ui)
    front = np.maximum(0,n-np.arange(len(tr.vcore)))
    free = ((value+integral)[:,None]+(value-integral)[front][None,:])/2
    edge = np.arange(n+1),np.arange(n,-1,-1)

    def core(field):
        a = primitive(tr.pc*field,tr.vcore,1)
        raw = primitive(a[edge][:,None]-a,r.Ui)
        return free+raw-raw[front,np.arange(len(front))][None,:]

    wave = iterate(free,core)
    v0 = r.Vi[0]
    assert v0==tr.vcore[-1] and v0-b0>-r.Ui[0]
    ray = CubicSpline(r.Ui,wave[:,-1])
    # Derivative at delay zero is -(partial_U + partial_V) Phi.
    derivative = -ray(r.Ui,1)+primitive(tr.pc[:,-1]*wave[:,-1],r.Ui)

    def delayed(delta):
        assert 0 <= delta <= b0
        if delta==0:
            return wave[:,-1]
        u = r.Ui
        v = np.linspace(v0-delta,v0,9)
        p = (1/4)*((r.m+3.75)/np.sin((v[None,:]-u[:,None])/2)**2
                   -.25/np.cos((v[None,:]-u[:,None])/2)**2)
        def back(field):
            j = primitive(p*field,v,1)
            return wave[:,[-1]]+primitive(j[:,[-1]]-j,u)
        strip = iterate(wave[:,[-1]]+np.zeros_like(p),back)
        def shift_u(raw):
            return np.where(u-delta>u[0],CubicSpline(u,raw)(np.maximum(u[0],u-delta)),0.)
        result = shift_u(strip[:,0])
        if n==200:
            direct = CubicSpline(tr.vcore,wave,axis=1)(v0-delta)
            assert norm(result-shift_u(direct))<1.e-11*norm(result)
            if delta==b0:
                assert norm(result-shift_u(wave[:,-1]))>1.e-8*norm(result)
        return result

    def rate(trace):
        def propagate(inc):
            Io, Ii = inc
            traces, _ = tr.layer(Io,Ii,False)
            def gap(field):
                c = primitive(primitive(tr.pg*field,r.U),tr.vgap,1)
                return (traces[0]+c.diagonal())[:,None]-c
            ann = iterate(traces[0][:,None],gap)
            arrived = tr.donor.solve(traces[1],trace,False)
            inner = CubicSpline(r.t,arrived)(r.t,1)/tr.factor
            outer = -r.dcut*primitive(tr.pg*ann,r.U).diagonal()/tr.factor
            return np.array([outer,inner]), ann[:,-1]
        inputs = iterate(np.zeros((2,n+1)),lambda inc: propagate(inc)[0],1.e-10)
        f = propagate(inputs)[1]
        def arrive(I):
            y = r.solve(I)[0][1]
            return tr.wall.solve(y,f,False)
        return r.solve(iterate(f,arrive,2.e-10))[0][2]

    quiet = rate(np.zeros(n+1))
    return delayed,rate,derivative,quiet


def minimax(y, w):
    """Minimize max |y_i + a w_i| by finding the two active samples."""
    den = abs(w[:,None])+abs(w[None,:])
    lower = abs(y[:,None]*w[None,:]-w[:,None]*y[None,:])
    ratio = np.divide(lower,den,out=np.zeros_like(lower),where=den>0)
    err = ratio.max()
    nz = w!=0
    if not np.any(nz):
        return norm(y),0.,(0,0)
    lo = np.full_like(w,-np.inf)
    hi = np.full_like(w,np.inf)
    lo[nz] = -y[nz]/w[nz]-err/abs(w[nz])
    hi[nz] = -y[nz]/w[nz]+err/abs(w[nz])
    mult = (lo.max()+hi.min())/2
    assert abs(norm(y+mult*w)-err)<1.e-10*max(norm(y),1.e-18)
    return err,mult,tuple(map(int,np.unravel_index(ratio.argmax(),ratio.shape)))


def probe(n):
    delayed,rate,derivative,quiet = setup(n)
    assert 3.61e-5<norm(quiet)<3.611e-5
    base = rate(delayed(0))
    # rate includes the response to the fixed marker.
    slope = rate(b0*derivative)-quiet
    peak = norm(quiet)
    q = quiet/peak
    slope /= peak
    print('grid',n,'base',norm(base)/peak,'sensitivity',norm(slope),
          'retuned slope',minimax(slope,-q),flush=True)
    for frac in [.01,.1,1.]:
        y = rate(delayed(frac*b0))
        err,gain,pair = minimax(q,(y-quiet)/peak)
        assert pair[1]==n and .74<=pair[0]/n<=.79
        ix = [.01,.1,1.].index(frac)
        ref = [[.00546455,.00081825,1.00631732],[.05399259,.00822505,1.06576865],[.47131326,.08452583,2.05135811]][ix]
        assert np.max(abs(np.array([norm(y)/peak,err,gain])-ref))<.00015*(200/n)**2
        assert .085<norm((y-base)/peak-frac*slope)/frac**2<.089
        print(n,frac,'fixed',norm(y)/peak,'linearization error',norm((y-base)/peak-frac*slope),
              'opt',err,gain,pair,flush=True)

    return norm(base)/peak, norm(slope), minimax(slope,-q)[0], err


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable checks")
    assert minimax(np.array([1.,.3,-1.]),np.array([0.,1.,1.]))[0]==1.
    rows = np.array([probe(n) for n in [200,400,800]])
    assert np.all(abs(rows[:-1,0]/rows[1:,0]-4)<.01)
    assert np.max(abs(rows[:,1]-.5473366))<5e-7
    assert np.max(abs(rows[:,2]-.0818773))<5e-6
    assert np.max(abs(rows[:,3]-.084526))<2.2e-5
    assert abs(rows[-1,3]-.08452583)<1.e-7
