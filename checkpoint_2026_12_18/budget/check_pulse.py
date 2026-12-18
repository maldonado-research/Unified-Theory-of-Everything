"""Compare compact Cauchy evolution with the original shrinking-domain solver."""
import numpy as np

from pulse import B0, K, Launch, frames
import check_stress as previous


def relative(a,b):
    """Scale each component by its own absolute peak over the sample times."""
    peak = np.max(abs(b),axis=-1)
    assert np.all(peak>0)
    return np.max(abs(a-b),axis=-1)/peak


def cauchy(a,field):
    # Independent sampling in the original outgoing-ray coordinate.
    x = np.linspace(a.last,a.front,1001)
    ref = np.array([field(x,i) for i in range(3)])
    errors = relative(a.cauchy(x),ref)
    assert np.all(errors < [1.e-11,1.e-9,2.e-6])
    assert not np.any(a.cauchy(np.array([a.start-B0,a.start,a.front,a.front+B0])))
    print('Cauchy relative errors for value and two derivatives',errors)


def causal(a,n=160):
    # Change both width and order of the extension beyond the last ray.
    # The interval [x+t,x-t] at T=0 must fit inside the original band.
    b = Launch(tail=.5,order=9)
    peak = np.zeros((2,6))
    error = np.zeros_like(peak)
    changed = 0.
    for left,right in zip(frames(a,n),frames(b,n),strict=True):
        r,t,S,D = left
        q,u,H,G = right
        assert t==u and np.array_equal(r[-len(q):],q)
        x = np.arctan(q)
        outside = (x+t>b.front+1.e-14)|(x-t<b.start-1.e-14)
        assert not np.any(H[:,outside]) and not np.any(G[:,outside])
        keep = (x+t>=a.last)&(x-t<=a.front)
        assert keep.any()
        first = np.stack([S,D])[:,:,-len(q):]
        delta = first-np.stack([H,G])
        error = np.maximum(error,np.max(abs(delta[:,:,keep]),axis=-1))
        peak = np.maximum(peak,np.max(abs(first[:,:,keep]),axis=-1))
        changed = max(changed,np.max(abs(delta[0,1,x<a.last])))
    assert changed>peak[0,1]  # a nontrivial change in the tapered region
    errors = np.max(error/peak,axis=1)
    assert np.all(errors < [1.e-9,1.e-8])
    print('maximum in-band relative changes in stress and rate',errors)


def compare(a,inputs,n):
    mid,field,m = inputs
    rows,rates = [],[]
    for i,(r,t,S,D) in enumerate(frames(a,n)):
        if i==0:
            x = np.arctan(r)
            probes = [mid,a.last,(a.start+a.last)/2]
            j = [np.argmin(abs(x-v)) for v in probes]
            assert max(abs(x[j]-probes))<=B0/(2*n)
        assert np.isclose(t,-i*B0/n,rtol=0.,atol=1.e-18)
        rows.append(S[:,j].T)
        rates.append(D[:,j].T)
    y = np.stack(rows,axis=-1)
    dy = np.stack(rates,axis=-1)
    assert y.shape==dy.shape==(3,6,n+1)

    # The reference differentiates Phi in time and space separately.
    # Use its c=1 design at the actual nearest grid point, without shifting
    # the orbit or interpolating the stress in the new evolution.
    def reference(factor):
        raw,s,b = previous.stresses((x[j[0]],field,m),n*factor,1)
        assert b==B0 and np.allclose(s[::factor],np.linspace(1.,0.,n+1))
        return raw[2,:,::factor]
    coarse,fine = reference(1),reference(2)
    diff = relative(y[0],coarse)
    extrapolated = relative(y[0],(4*fine-coarse)/3)
    assert max(extrapolated)<5.e-5

    # The array is ordered in decreasing T. Differentiate at fixed radius,
    # with a centered five-point stencil inside the switching window.
    fd = (y[...,4:]-8*y[...,3:-1]+8*y[...,1:-3]-y[...,:-4])/(12*B0/n)
    err = relative(fd,dy[...,2:-2])
    print('steps',n,'shrinking-domain errors',diff,'extrapolated max',max(extrapolated))
    print('rate errors at band center, last ray and tail center',np.max(err,axis=1))
    return diff,err


if __name__=='__main__':
    a = Launch()
    inputs = previous.data(1600)
    assert inputs[2]+3==K and abs(inputs[0]-(a.last+a.front)/2)<1.e-14
    cauchy(a,inputs[1])
    causal(a)
    stress,rate = map(np.array,zip(*(compare(a,inputs,n) for n in (80,160,320))))
    # Near second- and fourth-order refinement, respectively, in every component.
    assert np.all((stress[:-1]/stress[1:]>3.5)&(stress[:-1]/stress[1:]<4.5))
    assert np.all((rate[:-1]/rate[1:]>14)&(rate[:-1]/rate[1:]<18))
    assert max(stress[-1])<.0017 and np.max(rate[-1])<1.6e-7
